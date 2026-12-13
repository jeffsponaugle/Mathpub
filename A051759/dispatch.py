#!/usr/bin/env python3
"""Farm q3g search parts out to this Mac and to remote Macs over ssh.

Each run (n, k, N, parts, nosym) is split into `parts` independent pieces by
q3g's own round-robin split, and piece p is done once runs/<run>/<p>.txt holds
its q3g result line.  The older local queue (run.sh via xargs) works through
pieces in ascending order and skips any piece whose .txt is non-empty, so a
piece is claimed by writing a placeholder there.  Remote workers take pieces
from the top down; local workers start only while fewer than LOCAL_SLOTS
q3g processes are running here.  When every piece of a run is done, a
validated FINAL line is appended to results.txt.
"""
import os
import subprocess
import threading
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
LOCAL_SLOTS = 14
REMOTES = [  # (name, ssh target, slots, remote dir holding q3d)
    ('studio', 'jeffsponauglejbs@10.1.10.6', 24, 'A051759'),
]
RUNS = [  # priority order: (n, k, N, parts, nosym)
    (13, 3, 30, 280, False),
    (17, 2, 32, 560, False),
    (11, 3, 24, 1120, True),   # re-check a(11) without symmetry pruning
    (18, 2, 35, 140, False),   # 2n-1 queens: expect no solutions
    (18, 2, 34, 1120, False),
]
SSH_OPTS = ['-o', 'BatchMode=yes', '-o', 'ServerAliveInterval=30',
            '-o', 'ServerAliveCountMax=10']

lock = threading.Lock()
claimed = set()
finished = set()
stats = {}


def log(msg):
    with open(os.path.join(ROOT, 'dispatch.log'), 'a') as fh:
        fh.write(time.strftime('%Y-%m-%d %H:%M:%S ') + msg + '\n')


def rundir(ri):
    n, k, N, P, nosym = RUNS[ri]
    return os.path.join(ROOT, 'runs', f'k{k}_n{n}_N{N}' + ('_nosym' if nosym else ''))


def result_ok(line, ri, p):
    n, k, N, P, _ = RUNS[ri]
    return (line.startswith(f'n={n} K={k} N={N} ') and f' jobs={P} job={p} ' in line
            and ' orbits=' in line)


def read_result(ri, p):
    try:
        with open(os.path.join(rundir(ri), f'{p}.txt')) as fh:
            line = fh.read().strip()
    except OSError:
        return None
    return line if result_ok(line, ri, p) else None


def q3g_procs():
    out = subprocess.run(['ps', '-axo', 'args='], capture_output=True, text=True).stdout
    procs = []
    for line in out.splitlines():
        tok = line.split()
        if tok and os.path.basename(tok[0]) in ('q3g', 'q3g_new', 'q3d'):
            procs.append(tok)
    return procs


def claim(desc, host, procs):
    """Pick and claim the next unfinished piece.  Caller holds `lock`."""
    running = {tuple(t[1:6]) for t in procs if len(t) >= 6}
    for ri, (n, k, N, P, _) in enumerate(RUNS):
        if ri in finished:
            continue
        d = rundir(ri)
        for p in (range(P - 1, -1, -1) if desc else range(P)):
            if (ri, p) in claimed or read_result(ri, p):
                continue
            if tuple(map(str, (n, k, N, P, p))) in running:
                continue  # the older local queue is working on it
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, f'{p}.txt'), 'w') as fh:
                fh.write(f'CLAIMED {host} {time.ctime()}\n')
            claimed.add((ri, p))
            return ri, p
    return None


def check_complete(ri):
    """Append a FINAL line once every piece of run ri is done.  Caller holds `lock`."""
    if ri in finished:
        return
    n, k, N, P, nosym = RUNS[ri]
    orbits = total = 0
    for p in range(P):
        line = read_result(ri, p)
        if not line:
            return
        f = dict(t.split('=', 1) for t in line.split() if '=' in t)
        orbits += int(f['orbits'])
        total += int(f['total'])
    finished.add(ri)
    extra = f' labeled_total={total}' if nosym else ''
    msg = (f'FINAL k={k} n={n} N={N}{" nosym" if nosym else ""} parts={P}/{P} '
           f'orbits={orbits}{extra} (validated by dispatch.py)')
    with open(os.path.join(ROOT, 'results.txt'), 'a') as fh:
        fh.write(msg + '\n')
    log(msg)


def command(host, target, rdir, ri, p):
    n, k, N, P, nosym = RUNS[ri]
    args = f'{n} {k} {N} {P} {p}'
    if host == 'local':
        env = dict(os.environ)
        if nosym:
            env['NOSYM'] = '1'
        else:
            env.pop('NOSYM', None)
        return ['nice', '-n', '10', './q3d'] + args.split(), env
    remote = f'cd {rdir} && exec {"env NOSYM=1 " if nosym else ""}nice -n 10 caffeinate -i ./q3d {args}'
    return ['ssh'] + SSH_OPTS + [target, remote], None


def worker(host, target, rdir, desc, start_lock):
    fails = 0
    while True:
        proc = None
        with lock:
            if len(finished) == len(RUNS):
                return
            procs = q3g_procs()
            c = None
            if host != 'local' or len(procs) < LOCAL_SLOTS:
                c = claim(desc, host, procs)
            if c and host == 'local':
                cmd, env = command(host, target, rdir, *c)
                proc = subprocess.Popen(cmd, cwd=ROOT, env=env, text=True,
                                        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if c is None:
            time.sleep(60)
            continue
        ri, p = c
        if proc is None:
            with start_lock:  # stagger ssh logins (sshd MaxStartups)
                cmd, env = command(host, target, rdir, ri, p)
                proc = subprocess.Popen(cmd, cwd=ROOT, text=True,
                                        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                time.sleep(0.5)
        t0 = time.time()
        out, err = proc.communicate()
        line = out.strip()
        dt = time.time() - t0
        n, k, N, P, nosym = RUNS[ri]
        tag = f'k={k} n={n} N={N}{" nosym" if nosym else ""} part {p}/{P}'
        with lock:
            claimed.discard((ri, p))
            path = os.path.join(rundir(ri), f'{p}.txt')
            if proc.returncode == 0 and result_ok(line, ri, p):
                tmp = path + f'.{host}'
                with open(tmp, 'w') as fh:
                    fh.write(line + '\n')
                os.replace(tmp, path)
                s = stats.setdefault(host, [0, 0.0])
                s[0] += 1
                s[1] += dt
                log(f'{host} done {tag} in {dt:.0f}s')
                check_complete(ri)
                fails = 0
            else:
                if read_result(ri, p) is None:
                    try:
                        os.remove(path)  # drop our placeholder so the piece is retried
                    except OSError:
                        pass
                log(f'{host} FAILED {tag} rc={proc.returncode} out={line[:200]!r} '
                    f'err={err.strip()[:200]!r}')
                fails += 1
        if fails:
            time.sleep(min(30 * fails, 600))


def main():
    log('dispatcher start')
    threads = []
    for _ in range(LOCAL_SLOTS):
        threads.append(threading.Thread(target=worker, daemon=True,
                                        args=('local', None, None, False, threading.Lock())))
    for name, target, slots, rdir in REMOTES:
        start_lock = threading.Lock()
        for _ in range(slots):
            threads.append(threading.Thread(target=worker, daemon=True,
                                            args=(name, target, rdir, True, start_lock)))
    for t in threads:
        t.start()
    last = 0
    while any(t.is_alive() for t in threads):
        time.sleep(30)
        with lock:
            for ri in range(len(RUNS)):
                check_complete(ri)
            if time.time() - last > 1800:
                last = time.time()
                log('stats ' + ', '.join(f'{h}: {c} parts, avg {s / max(c, 1):.0f}s'
                                         for h, (c, s) in stats.items()))
    log('dispatcher finished: all runs complete')


if __name__ == '__main__':
    main()
