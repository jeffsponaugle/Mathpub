#!/usr/bin/env python3
"""Farm q3g search pieces out to several Macs (v3 of dispatch.py).

Every piece runs detached on its host, this Mac included: it writes its result
to jobs/<tag>.out and its exit status to jobs/<tag>.rc in that host's work
directory, and the dispatcher collects finished pieces on a later cycle.  A
dropped ssh connection, a Wi-Fi change or a restart of this dispatcher costs
no work; a host that cannot be reached is simply not fed until it is back.

hosts.txt and runs.txt are re-read every cycle, so they can be edited live:
  hosts.txt:  name  ssh-target|-  slots  work-dir|-     ("-" = this Mac / ROOT)
  runs.txt:   n  k  N  parts  [nosym]                   (priority order)
Don't list the same (n, k, N, parts) both with and without nosym: running
pieces are recognised by their arguments, which don't show NOSYM.

A piece is claimed by writing runs/<run>/<p>.txt = "CLAIMED <host> <time>"
(the convention of dispatch.py / dispatch2.py); when every piece of a run has
a valid result, a validated FINAL line is appended to results.txt.
`touch STOP`: launch nothing new, exit once the pieces this process started
have been collected (detached pieces from an earlier run are collected by
the next start).
"""
import fcntl
import os
import re
import subprocess
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
SSH_OPTS = ['-o', 'BatchMode=yes', '-o', 'ConnectTimeout=10',
            '-o', 'ServerAliveInterval=15', '-o', 'ServerAliveCountMax=4']
CYCLE = 20
STALE = 180  # seconds before a placeholder with no live piece may be reclaimed
TAG = re.compile(r'^k(\d+)_n(\d+)_N(\d+)_P(\d+)(_nosym)?_p(\d+)$')


def log(msg):
    with open(os.path.join(ROOT, 'dispatch3.log'), 'a') as fh:
        fh.write(time.strftime('%Y-%m-%d %H:%M:%S ') + msg + '\n')


def read_table(name):
    rows = []
    try:
        with open(os.path.join(ROOT, name)) as fh:
            for line in fh:
                row = line.split('#', 1)[0].split()
                if row:
                    rows.append(row)
    except OSError:
        pass
    return rows


def load_hosts():
    return [(r[0], None if r[1] == '-' else r[1], int(r[2]), ROOT if r[3] == '-' else r[3])
            for r in read_table('hosts.txt') if len(r) >= 4]


def load_runs():
    return [(int(r[0]), int(r[1]), int(r[2]), int(r[3]), len(r) > 4 and r[4] == 'nosym')
            for r in read_table('runs.txt') if len(r) >= 4]


def rundir(run):
    n, k, N, P, nosym = run
    return os.path.join(ROOT, 'runs', f'k{k}_n{n}_N{N}' + ('_nosym' if nosym else ''))


def tag_of(run, p):
    n, k, N, P, nosym = run
    return f'k{k}_n{n}_N{N}_P{P}{"_nosym" if nosym else ""}_p{p}'


def piece_args(run, p):
    n, k, N, P, _ = run
    return tuple(map(str, (n, k, N, P, p)))


def final_prefix(run):
    n, k, N, P, nosym = run
    return f'FINAL k={k} n={n} N={N}{" nosym" if nosym else ""} parts='


def result_ok(line, run, p):
    n, k, N, P, _ = run
    return (line.startswith(f'n={n} K={k} N={N} ') and f' jobs={P} job={p} ' in line
            and ' orbits=' in line)


def piece_path(run, p):
    return os.path.join(rundir(run), f'{p}.txt')


def read_piece(run, p):
    try:
        with open(piece_path(run, p)) as fh:
            return fh.read().strip()
    except OSError:
        return None


def write_piece(run, p, text, mode=0o644):
    """Atomic write; replaces read-only placeholders too (needs a writable dir)."""
    path = piece_path(run, p)
    tmp = f'{path}.d3tmp'
    with open(tmp, 'w') as fh:
        fh.write(text + '\n')
    os.chmod(tmp, mode)
    os.replace(tmp, path)


def shell(target, script, timeout=90):
    """Run a POSIX sh script on a host (stdin-fed, so the login shell doesn't matter)."""
    cmd = ['sh', '-s'] if target is None else ['ssh'] + SSH_OPTS + [target, 'sh -s']
    try:
        r = subprocess.run(cmd, input=script, capture_output=True, text=True,
                           timeout=timeout, cwd=ROOT)
    except subprocess.TimeoutExpired:
        return None
    return r.stdout if r.returncode == 0 else None


STATUS = r'''cd "{wd}" && mkdir -p jobs || exit 1
ps -axo args= | awk '$1 ~ /(^|\/)q3(d|g|g_new)$/'
echo '=== finished'
for f in jobs/*.rc; do
  [ -e "$f" ] || continue
  t=${{f%.rc}}; t=${{t#jobs/}}
  printf '%s|%s|%s|%s|%s\n' "$t" "$(cat "$f")" "$(cat "jobs/$t.start" 2>/dev/null)" \
    "$(head -c 300 "jobs/$t.out" 2>/dev/null | tr '\n' ' ')" \
    "$(head -c 200 "jobs/$t.err" 2>/dev/null | tr '\n' ' ')"
done
'''


def status(target, wd):
    """(list of q3 process arg lists, list of finished-job tuples) or None."""
    out = shell(target, STATUS.format(wd=wd))
    if out is None or '=== finished' not in out:
        return None
    procs_txt, fin_txt = out.split('=== finished', 1)
    procs = [l.split() for l in procs_txt.splitlines() if l.strip()]
    finished = []
    for l in fin_txt.splitlines():
        f = l.split('|', 4)
        if len(f) == 5:
            finished.append(f)
    return procs, finished


def launch_line(run, p):
    tag = tag_of(run, p)
    env = 'env NOSYM=1' if run[4] else 'env -u NOSYM'
    args = ' '.join(piece_args(run, p))
    inner = (f'date +%s > jobs/{tag}.start; {env} nice -n 10 caffeinate -i ./q3d {args} '
             f'> jobs/{tag}.out 2> jobs/{tag}.err; echo "$? $(date +%s)" > jobs/{tag}.rc')
    return f"nohup sh -c '{inner}' > /dev/null 2>&1 < /dev/null &\n"


def old_dispatchers():
    """Python processes of dispatch.py / dispatch2.py still alive, with child count.
    (Uses args only: ps truncates the comm column when other columns follow.)"""
    out = subprocess.run(['ps', '-axo', 'pid=,ppid=,args='], capture_output=True,
                         text=True).stdout
    rows = [l.split(None, 2) for l in out.splitlines() if len(l.split(None, 2)) == 3]
    def prog(r):
        return os.path.basename(r[2].split()[0]).lower()
    olds = [r for r in rows if prog(r).startswith('python')
            and re.search(r'(^|\s|/)dispatch2?[.]py\s*$', r[2])]
    res = []
    for pid, _, _ in olds:
        kids = [r for r in rows if r[1] == pid and prog(r) != 'caffeinate']
        res.append((pid, len(kids)))
    return res


def check_complete(run, finals):
    if any(f.startswith(final_prefix(run)) for f in finals):
        return True
    n, k, N, P, nosym = run
    orbits = total = 0
    for p in range(P):
        line = read_piece(run, p)
        if not line or not result_ok(line, run, p):
            return False
        f = dict(t.split('=', 1) for t in line.split() if '=' in t)
        orbits += int(f['orbits'])
        total += int(f['total'])
    extra = f' labeled_total={total}' if nosym else ''
    msg = f'{final_prefix(run)}{P}/{P} orbits={orbits}{extra} (validated by dispatch3.py)'
    with open(os.path.join(ROOT, 'results.txt'), 'a') as fh:
        fh.write(msg + '\n')
    finals.append(msg)
    log(msg)
    return True


def main():
    lockf = open(os.path.join(ROOT, 'dispatch3.lock'), 'w')
    try:
        fcntl.flock(lockf, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        print('another dispatch3.py is already running here')
        return
    log('dispatch3 start')
    launched = {}  # (run, p) -> (host, time) for pieces this process started
    stats = {}
    last_stats = time.time()
    while True:
        stop = os.path.exists(os.path.join(ROOT, 'STOP'))
        hosts, runs = load_hosts(), load_runs()
        snaps = {name: status(target, wd) for name, target, _, wd in hosts}

        # Collect finished pieces from every reachable host.
        for name, target, _, wd in hosts:
            if snaps[name] is None:
                continue
            cleanup = []
            for tag, rc_end, start, out, err in snaps[name][1]:
                m = TAG.match(tag)
                if not m:
                    continue
                k, n, N, P, nosym, p = m.groups()
                run, p = (int(n), int(k), int(N), int(P), bool(nosym)), int(p)
                rc, _, end = rc_end.partition(' ')
                line = out.strip()
                dt = (int(end) - int(start)) if end.isdigit() and start.isdigit() else -1
                what = f'k={k} n={n} N={N}{" nosym" if nosym else ""} part {p}/{P}'
                os.makedirs(rundir(run), exist_ok=True)
                if rc == '0' and result_ok(line, run, p):
                    cur = read_piece(run, p)
                    if not (cur and result_ok(cur, run, p)):
                        write_piece(run, p, line)
                    s = stats.setdefault(name, [0, 0])
                    s[0] += 1
                    s[1] += max(dt, 0)
                    log(f'{name} done {what} in {dt}s')
                else:
                    cur = read_piece(run, p)
                    if cur is not None and not result_ok(cur, run, p):
                        os.remove(piece_path(run, p))  # free it for a retry
                    log(f'{name} FAILED {what} rc={rc!r} out={line[:150]!r} err={err[:150]!r}')
                launched.pop((run, p), None)
                cleanup.append(tag)
            if cleanup:
                files = ' '.join(f'jobs/{t}.{e}' for t in cleanup
                                 for e in ('rc', 'out', 'err', 'start'))
                shell(target, f'cd "{wd}" && rm -f {files}\n')

        try:
            with open(os.path.join(ROOT, 'results.txt')) as fh:
                finals = [l.strip() for l in fh if l.startswith('FINAL ')]
        except OSError:
            finals = []
        active = [run for run in runs if not check_complete(run, finals)]

        # Older dispatchers: keep them from claiming anything new (read-only
        # RESERVED placeholders make their claim fail) and stop them once idle.
        olds = old_dispatchers()
        for run in active:
            d = rundir(run)
            os.makedirs(d, exist_ok=True)
            if not os.access(d, os.W_OK):
                os.chmod(d, 0o755)
        busy = set()
        for snap in snaps.values():
            if snap:
                busy |= {tuple(t[1:6]) for t in snap[0] if len(t) >= 6}
        if olds:
            for run in active:
                for p in range(run[3]):
                    if piece_args(run, p) in busy or (run, p) in launched:
                        continue
                    line = read_piece(run, p)
                    if line is None:
                        write_piece(run, p, f'RESERVED dispatch3 {time.ctime()}', 0o444)
            for pid, kids in olds:
                if kids == 0:
                    subprocess.run(['kill', pid])
                    log(f'stopped idle older dispatcher pid {pid}')

        # Forget pieces we started that are neither running nor finished.
        now = time.time()
        for (run, p), (h, t0) in list(launched.items()):
            snap = snaps.get(h)
            if snap is None or now - t0 < STALE:
                continue
            if piece_args(run, p) not in {tuple(t[1:6]) for t in snap[0] if len(t) >= 6}:
                launched.pop((run, p))
                log(f'{h} lost {tag_of(run, p)} (not running, no result); will be reclaimed')

        # Launch into free slots.
        for name, target, slots, wd in hosts if not stop else []:
            snap = snaps[name]
            if snap is None:
                continue
            visible = {tuple(t[1:6]) for t in snap[0] if len(t) >= 6}
            pending = sum(1 for (run, p), (h, t0) in launched.items()
                          if h == name and piece_args(run, p) not in visible and now - t0 < 60)
            free = slots - len(snap[0]) - pending
            batch = []
            for run in active:
                if free <= 0:
                    break
                P = run[3]
                for p in (range(P - 1, -1, -1) if target else range(P)):
                    if free <= 0:
                        break
                    if piece_args(run, p) in busy or (run, p) in launched:
                        continue
                    line = read_piece(run, p)
                    if line and result_ok(line, run, p):
                        continue
                    if line and line.startswith('CLAIMED'):
                        owner = line.split()[1] if len(line.split()) > 1 else ''
                        age = now - os.path.getmtime(piece_path(run, p))
                        if snaps.get(owner, ()) is None or age < STALE:
                            continue  # owner unreachable, or claimed moments ago
                    write_piece(run, p, f'CLAIMED {name} {time.ctime()}', 0o444)
                    launched[(run, p)] = (name, now)
                    busy.add(piece_args(run, p))
                    batch.append((run, p))
                    free -= 1
            if batch:
                script = f'cd "{wd}" && mkdir -p jobs || exit 1\n' + ''.join(
                    launch_line(run, p) for run, p in batch)
                if shell(target, script) is None:
                    log(f'{name} launch of {len(batch)} pieces failed; releasing them')
                    for run, p in batch:
                        launched.pop((run, p), None)
                        os.remove(piece_path(run, p))
                else:
                    log(f'{name} launched ' + ', '.join(f'{tag_of(r, p)}' for r, p in batch))

        if stop and not launched and all(s is not None and not s[1] for s in snaps.values()):
            log('dispatch3 stopped (STOP file)')
            return
        if time.time() - last_stats > 1800:
            last_stats = time.time()
            log('stats ' + ', '.join(f'{h}: {c} pieces, avg {s / max(c, 1):.0f}s'
                                     for h, (c, s) in stats.items()))
        time.sleep(CYCLE)


if __name__ == '__main__':
    main()
