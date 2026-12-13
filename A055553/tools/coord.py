#!/usr/bin/env python3
"""Coordinator for the distributed Carmichael count.

Splits the unit list into blocks, hands blocks to workers over HTTP, stores the
result block files and keeps a journal so that it can be stopped and restarted
at any time.  Standard library only.

  coord.py --units units.bin --dir state --port 8025 --nblocks 3000

Endpoints
  GET  /next?host=H            -> {"block": id, "ids": [...]} | {"wait": seconds} | {"done": true}
  POST /result?block=ID&host=H&secs=S   (body: result file)   -> {"ok": true}
  GET  /status                 -> progress summary
"""
import argparse, json, os, random, struct, threading, time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse, parse_qs

UNIT_HDR = struct.Struct("<8sIIdQ")      # magic, bexp, pad, x0, nunits
UNIT = struct.Struct("<BBH6IIIf")        # type, k, pad, pr[6], ia, ib, cost


def load_units(path):
    with open(path, "rb") as f:
        data = f.read()
    magic, bexp, _, x0, n = UNIT_HDR.unpack_from(data, 0)
    if magic != b"CARMUNIT":
        raise SystemExit("not a unit file")
    costs = [UNIT.unpack_from(data, UNIT_HDR.size + i * UNIT.size)[-1] for i in range(n)]
    return bexp, x0, costs


def make_blocks(costs, nblocks, seed=12345):
    """Deterministic shuffle, then cut into blocks of roughly equal estimated cost."""
    ids = list(range(len(costs)))
    random.Random(seed).shuffle(ids)
    target = sum(costs) / nblocks
    blocks, cur, acc = [], [], 0.0
    for u in ids:
        cur.append(u)
        acc += costs[u]
        if acc >= target:
            blocks.append(sorted(cur))
            cur, acc = [], 0.0
    if cur:
        blocks.append(sorted(cur))
    return blocks


class State:
    def __init__(self, args):
        self.dir = args.dir
        self.ttl = args.ttl
        os.makedirs(os.path.join(self.dir, "results"), exist_ok=True)
        self.bexp, self.x0, self.costs = load_units(args.units)
        bpath = os.path.join(self.dir, "blocks.json")
        if os.path.exists(bpath):
            with open(bpath) as f:
                self.blocks = json.load(f)
        else:
            self.blocks = make_blocks(self.costs, args.nblocks)
            with open(bpath + ".tmp", "w") as f:
                json.dump(self.blocks, f)
            os.replace(bpath + ".tmp", bpath)
        self.bcost = [sum(self.costs[u] for u in b) for b in self.blocks]
        self.total_cost = sum(self.bcost)
        self.done = {}       # block -> (host, nfound, secs)
        self.assigned = {}   # block -> (host, time)
        self.jpath = os.path.join(self.dir, "journal.txt")
        if os.path.exists(self.jpath):
            with open(self.jpath) as f:
                for line in f:
                    p = line.split()
                    if len(p) >= 6 and p[0] == "DONE":
                        self.done[int(p[1])] = (p[2], int(p[4]), float(p[5]))
        # audit: a fixed pseudo-random subset of the blocks is computed a second time on a different host
        self.audit_frac = args.audit
        self.audit_set = {b for b in range(len(self.blocks)) if random.Random(b * 7919 + 17).random() < self.audit_frac}
        self.audited = {}            # block -> (host, "MATCH" | "MISMATCH")
        self.audit_assigned = {}     # block -> (host, time)
        self.nreq = {}               # host -> number of /next requests
        if os.path.exists(self.jpath):
            with open(self.jpath) as f:
                for line in f:
                    p = line.split()
                    if len(p) >= 4 and p[0] == "AUDIT":
                        self.audited[int(p[1])] = (p[2], p[3])
        self.lock = threading.Lock()
        self.start = time.time()
        self.done_at_start = sum(self.bcost[b] for b in self.done)
        # hand out the costliest blocks first so that the tail of the run consists of small ones
        self.order = sorted(range(len(self.blocks)), key=lambda b: -self.bcost[b])
        print(f"B=1e{self.bexp}: {len(self.costs)} units in {len(self.blocks)} blocks, {len(self.done)} already done")

    def _audit_candidate(self, host, now):
        for b in self.audit_set:
            if b in self.done and b not in self.audited and self.done[b][0] != host:
                a = self.audit_assigned.get(b)
                if a is None or now - a[1] > self.ttl:
                    self.audit_assigned[b] = (host, now)
                    return {"block": b, "ids": self.blocks[b]}
        return None

    def next_block(self, host):
        with self.lock:
            now = time.time()
            self.nreq[host] = self.nreq.get(host, 0) + 1
            all_done = len(self.done) == len(self.blocks)
            if all_done or self.nreq[host] % 20 == 0:
                # every 20th request (and at the end) re-do a block that another host has finished
                j = self._audit_candidate(host, now)
                if j:
                    return j
            if all_done:
                pending = [b for b in self.audit_set if b not in self.audited]
                return {"wait": 60} if pending and len({h for h, _, _ in self.done.values()}) > 1 else {"done": True}
            for b in self.order:
                if b in self.done:
                    continue
                a = self.assigned.get(b)
                if a is None or now - a[1] > self.ttl:
                    self.assigned[b] = (host, now)
                    return {"block": b, "ids": self.blocks[b]}
            return {"wait": 60}

    def result(self, block, host, secs, body):
        if block < 0 or block >= len(self.blocks):
            return {"ok": False, "error": "bad block"}
        # sanity check of the payload: header and unit ids
        try:
            magic, bexp, nids = struct.unpack_from("<8sII", body, 0)
            ids = list(struct.unpack_from(f"<{nids}I", body, 16))
            (nfound,) = struct.unpack_from("<Q", body, 16 + 4 * nids)
        except struct.error:
            return {"ok": False, "error": "short payload"}
        if magic != b"CARMRES1" or bexp != self.bexp or sorted(ids) != self.blocks[block]:
            return {"ok": False, "error": "payload does not match block"}
        if len(body) != 16 + 4 * nids + 8 + 17 * nfound:
            return {"ok": False, "error": "payload length"}
        with self.lock:
            if block in self.done and block in self.audit_set and block not in self.audited and self.done[block][0] != host:
                # second, independent computation of an audited block: the sets of numbers must coincide
                path = os.path.join(self.dir, "results", f"block_{block:06d}.bin")
                with open(path, "rb") as f:
                    first = f.read()
                def recs(buf):
                    _, _, k = struct.unpack_from("<8sII", buf, 0)
                    off = 16 + 4 * k + 8
                    return sorted(buf[i:i + 17] for i in range(off, len(buf), 17))
                verdict = "MATCH" if recs(first) == recs(body) else "MISMATCH"
                if verdict == "MISMATCH":
                    with open(os.path.join(self.dir, "results", f"block_{block:06d}.audit_{host}.bin"), "wb") as f:
                        f.write(body)
                with open(self.jpath, "a") as f:
                    f.write(f"AUDIT {block} {host} {verdict} {int(time.time())} first={self.done[block][0]}\n")
                    f.flush()
                    os.fsync(f.fileno())
                self.audited[block] = (host, verdict)
                self.audit_assigned.pop(block, None)
                return {"ok": True, "audit": verdict}
            if block not in self.done:
                path = os.path.join(self.dir, "results", f"block_{block:06d}.bin")
                with open(path + ".tmp", "wb") as f:
                    f.write(body)
                    f.flush()
                    os.fsync(f.fileno())
                os.replace(path + ".tmp", path)
                with open(self.jpath, "a") as f:
                    f.write(f"DONE {block} {host} {int(time.time())} {nfound} {secs:.1f}\n")
                    f.flush()
                    os.fsync(f.fileno())
                self.done[block] = (host, nfound, secs)
            self.assigned.pop(block, None)
        return {"ok": True}

    def release(self, host):
        """A (re)starting worker gives back whatever was still assigned to it."""
        with self.lock:
            mine = [b for b, a in self.assigned.items() if a[0] == host]
            for b in mine:
                del self.assigned[b]
            mine_a = [b for b, a in self.audit_assigned.items() if a[0] == host]
            for b in mine_a:
                del self.audit_assigned[b]
            return {"released": len(mine) + len(mine_a)}

    def status(self):
        with self.lock:
            dc = sum(self.bcost[b] for b in self.done)
            frac = dc / self.total_cost
            el = time.time() - self.start
            rate = (dc - self.done_at_start) / el if el > 0 else 0
            eta = (self.total_cost - dc) / rate if rate > 0 else None
            hosts = {}
            for b, (h, nf, secs) in self.done.items():
                d = hosts.setdefault(h, {"blocks": 0, "secs": 0.0, "cost": 0.0})
                d["blocks"] += 1
                d["secs"] += secs
                d["cost"] += self.bcost[b]
            return {
                "bexp": self.bexp, "blocks": len(self.blocks), "done": len(self.done),
                "in_progress": {str(b): a[0] for b, a in self.assigned.items() if b not in self.done},
                "cost_fraction_done": frac, "numbers_found": sum(v[1] for v in self.done.values()),
                "eta_hours": None if eta is None else eta / 3600, "hosts": hosts,
                "audit": {"planned": len(self.audit_set), "match": sum(1 for v in self.audited.values() if v[1] == "MATCH"),
                          "MISMATCH": sorted(b for b, v in self.audited.items() if v[1] != "MATCH")},
            }


class Handler(BaseHTTPRequestHandler):
    state = None

    def _send(self, obj, code=200):
        body = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        u = urlparse(self.path)
        q = parse_qs(u.query)
        if u.path == "/next":
            self._send(self.state.next_block(q.get("host", ["?"])[0]))
        elif u.path == "/release":
            self._send(self.state.release(q.get("host", ["?"])[0]))
        elif u.path == "/status":
            self._send(self.state.status())
        else:
            self._send({"error": "unknown"}, 404)

    def do_POST(self):
        u = urlparse(self.path)
        q = parse_qs(u.query)
        if u.path != "/result":
            self._send({"error": "unknown"}, 404)
            return
        n = int(self.headers.get("Content-Length", "0"))
        body = self.rfile.read(n)
        self._send(self.state.result(int(q["block"][0]), q.get("host", ["?"])[0], float(q.get("secs", ["0"])[0]), body))

    def log_message(self, fmt, *args):
        pass


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--units", required=True)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--port", type=int, default=8025)
    ap.add_argument("--nblocks", type=int, default=3000)
    ap.add_argument("--ttl", type=float, default=6 * 3600, help="seconds before an unfinished block is handed out again")
    ap.add_argument("--audit", type=float, default=0.03, help="fraction of blocks that are recomputed on a second host and compared")
    args = ap.parse_args()
    Handler.state = State(args)
    srv = ThreadingHTTPServer(("0.0.0.0", args.port), Handler)
    print(f"coordinator listening on port {args.port}")
    srv.serve_forever()


if __name__ == "__main__":
    main()
