#!/usr/bin/env python3
"""Worker loop for the distributed Carmichael count (standard library only).

Repeatedly asks the coordinator for a block of units, runs the engine on it and
uploads the result block.  Safe to kill and restart at any time: an unfinished
block is simply handed out again by the coordinator after its time-to-live.

  worker.py --coord http://10.1.30.41:8025 --exe ./carm_gpu --units units.bin -e 25 -t 40 --gpu
"""
import argparse, json, os, socket, subprocess, sys, time, urllib.request, urllib.error


def http(url, data=None, timeout=120):
    req = urllib.request.Request(url, data=data, method="POST" if data is not None else "GET")
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode())


def retry(fn, what):
    delay = 5
    while True:
        try:
            return fn()
        except (urllib.error.URLError, socket.timeout, ConnectionError, OSError) as e:
            print(f"[worker] {what} failed ({e}); retrying in {delay}s", flush=True)
            time.sleep(delay)
            delay = min(delay * 2, 300)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coord", required=True)
    ap.add_argument("--exe", required=True)
    ap.add_argument("--units", required=True)
    ap.add_argument("-e", type=int, required=True)
    ap.add_argument("-t", type=int, default=16)
    ap.add_argument("--gpu", action="store_true")
    ap.add_argument("--extra", default="", help="extra engine arguments")
    ap.add_argument("--work", default="work")
    ap.add_argument("--host", default=socket.gethostname())
    ap.add_argument("--stopfile", default="STOP", help="finish the current block and exit when this file exists (comma-separated list: any of them)")
    ap.add_argument("--no-release", action="store_true", help="do not hand back this host's unfinished blocks at start (for an additional worker on a host)")
    args = ap.parse_args()
    os.makedirs(args.work, exist_ok=True)
    ids_path = os.path.join(args.work, "ids.txt")
    res_path = os.path.join(args.work, "res.bin")
    stopfiles = [s for s in args.stopfile.split(",") if s]

    def stop_requested():
        return any(os.path.exists(s) for s in stopfiles)

    if args.no_release:
        print(f"[worker] started on {args.host} (additional worker, work dir {args.work})", flush=True)
    else:
        # blocks that a previous incarnation of this worker left unfinished go back to the pool
        r = retry(lambda: http(f"{args.coord}/release?host={args.host}"), "release")
        print(f"[worker] started on {args.host}; released {r.get('released', 0)} stale block(s)", flush=True)
    while not stop_requested():
        job = retry(lambda: http(f"{args.coord}/next?host={args.host}"), "next")
        if job.get("done"):
            print("[worker] all blocks done", flush=True)
            return
        if "wait" in job:
            time.sleep(job["wait"])
            continue
        block, ids = job["block"], job["ids"]
        with open(ids_path, "w") as f:
            f.write("\n".join(str(i) for i in ids) + "\n")
        if os.path.exists(res_path):
            os.remove(res_path)
        cmd = [args.exe, "-e", str(args.e), "-t", str(args.t), "-units", args.units, "-ids", ids_path, "-res", res_path]
        if args.gpu:
            cmd.append("-gpu")
        cmd += args.extra.split()
        t0 = time.time()
        with open(os.path.join(args.work, "engine.log"), "a") as log:
            log.write(f"=== block {block} ({len(ids)} units) {time.ctime()}\n")
            log.flush()
            rc = subprocess.call(cmd, stdout=subprocess.DEVNULL, stderr=log)
        secs = time.time() - t0
        if rc != 0 or not os.path.exists(res_path):
            print(f"[worker] block {block}: engine failed (rc={rc}); see {args.work}/engine.log", flush=True)
            time.sleep(30)
            continue
        with open(res_path, "rb") as f:
            body = f.read()
        r = retry(lambda: http(f"{args.coord}/result?block={block}&host={args.host}&secs={secs:.1f}", data=body, timeout=600), "upload")
        if not r.get("ok"):
            print(f"[worker] block {block}: coordinator rejected the result: {r}", flush=True)
            time.sleep(30)
            continue
        print(f"[worker] block {block}: {len(ids)} units, {secs:.0f}s, {(len(body) - 24 - 4 * len(ids)) // 17} numbers", flush=True)
    print("[worker] stop file found; exiting", flush=True)


if __name__ == "__main__":
    sys.exit(main())
