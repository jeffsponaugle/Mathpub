#!/usr/bin/env python3
"""Farm q3g search parts out to several Macs (v2 of dispatch.py).

hosts.txt and runs.txt are re-read every cycle, so machines and runs can be
added, removed or reordered while this is running:
  hosts.txt:  name  ssh-target|-  slots  remote-dir|-     ("-" = this Mac)
  runs.txt:   n  k  N  parts  [nosym]                     (priority order)
Don't list the same (n, k, N, parts) both with and without nosym: running
processes are recognised by their arguments, which don't show NOSYM.

Every cycle counts the q3d/q3g processes actually running on each host and
fills only the free slots, so it can share machines with other queues.  A
piece is claimed with a placeholder in runs/<run>/<p>.txt (the convention
dispatch.py and run.sh already use); this Mac takes pieces bottom-up, remote
hosts top-down.  When every piece of a run is done, a validated FINAL line
is appended to results.txt.  `touch STOP` to stop launching new pieces; the
dispatcher exits once the pieces in flight have finished.
"""
import os
import subprocess
import threading
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
SSH_OPTS = ['-o', 'BatchMode=yes', '-o', 'ConnectTimeout=10',
            '-o', 'ServerAliveInterval=30', '-o', 'ServerAliveCountMax=10']
CYCLE = 20
STALE = 180  # seconds before a placeholder with no live process may be reclaimed
EXES = ('q3g', 'q3g_new', 'q3d')

lock = threading.Lock()
inflight = {}      # (run, p) -> host name
start_locks = {}   # host name -> Lock, to stagger ssh logins (sshd MaxStartups)
stats = {}


def log(msg):
    with open(os.path.join(ROOT, 'dispatch2.log'), 'a') as fh:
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
    return [(r[0], None if r[1] == '-' else r[1], int(r[2]), None if r[3] == '-' else r[3])
            for r in read_table('hosts.txt') if len(r) >= 4]


def load_runs():
    return [(int(r[0]), int(r[1]), int(r[2]), int(r[3]), len(r) > 4 and r[4] == 'nosym')
            for r in read_table('runs.txt') if len(r) >= 4]


def rundir(run):
    n, k, N, P, nosym = run
    return os.path.join(ROOT, 'runs', f'k{k}_n{n}_N{N}' + ('_nosym' if nosym else ''))


def final_prefix(run):
    n, k, N, P, nosym = run
    return f'FINAL k={k} n={n} N={N}{" nosym" if nosym else ""} parts='


def result_ok(line, run, p):
    n, k, N, P, _ = run
    return (line.startswith(f'n={n} K={k} N={N} ') and f' jobs={P} job={p} ' in line
            and ' orbits=' in line)


def read_piece(run, p):
    try:
        with open(os.path.join(rundir(run), f'{p}.txt')) as fh:
            return fh.read().strip()
    except OSError:
        return None


def read_result(run, p):
    line = read_piece(run, p)
    return line if line and result_ok(line, run, p) else None


def snapshot(target):
    """Argument lists of the q3 processes on a host, or None if it is unreachable."""
    cmd = ['ps', '-axo', 'args='] if target is None else \
        ['ssh'] + SSH_OPTS + [target, 'ps -axo args=']
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    except subprocess.TimeoutExpired:
        return None
    if out.returncode != 0:
        return None
    procs = []
    for line in out.stdout.splitlines():
        tok = line.split()
        if tok and os.path.basename(tok[0]) in EXES:
            procs.append(tok)
    return procs


def piece_args(run, p):
    n, k, N, P, _ = run
    return tuple(map(str, (n, k, N, P, p)))


# The original dispatch.py has a fixed run list ending with OLD_LAST_RUN and
# nothing in it may start after that, so the directories of its later runs
# are kept read-only (its claim then fails and its workers exit).  This
# dispatcher waits while dispatch.py can still claim pieces, stops it once
# OLD_LAST_RUN is complete, and then opens those directories up.
OLD_LAST_RUN = (11, 3, 24, 1120, True)


def old_alive():
    return subprocess.run(['pgrep', '-f', 'dispatch[.]py'], capture_output=True).returncode == 0


def all_claimed(run):
    for p in range(run[3]):
        line = read_piece(run, p)
        if not line or not (line.startswith('CLAIMED') or result_ok(line, run, p)):
            return False
    return True


def unlock_dir(d, old):
    if os.access(d, os.W_OK):
        return True
    if old:
        return False
    os.chmod(d, 0o755)
    return True


def claim(runs, desc, host, busy, old, snaps):
    """Claim the next free piece.  Caller holds `lock`.  A placeholder whose
    host could not be checked this cycle is left alone."""
    now = time.time()
    for run in runs:
        d = rundir(run)
        os.makedirs(d, exist_ok=True)
        if not unlock_dir(d, old):
            continue
        P = run[3]
        for p in (range(P - 1, -1, -1) if desc else range(P)):
            if (run, p) in inflight or piece_args(run, p) in busy:
                continue
            line = read_piece(run, p)
            if line and result_ok(line, run, p):
                continue
            path = os.path.join(d, f'{p}.txt')
            if line and line.startswith('CLAIMED'):
                owner = line.split()[1] if len(line.split()) > 1 else ''
                if snaps.get(owner, []) is None or now - os.path.getmtime(path) < STALE:
                    continue  # owner unreachable, or just claimed and not yet visible
            with open(path, 'w') as fh:
                fh.write(f'CLAIMED {host} {time.ctime()}\n')
            return run, p
    return None


def check_complete(run, finals):
    """True if run is finished; writes its FINAL line if needed.  Caller holds `lock`."""
    if any(f.startswith(final_prefix(run)) for f in finals):
        return True
    n, k, N, P, nosym = run
    orbits = total = 0
    for p in range(P):
        line = read_result(run, p)
        if not line:
            return False
        f = dict(t.split('=', 1) for t in line.split() if '=' in t)
        orbits += int(f['orbits'])
        total += int(f['total'])
    extra = f' labeled_total={total}' if nosym else ''
    msg = (f'{final_prefix(run)}{P}/{P} orbits={orbits}{extra} (validated by dispatch2.py)')
    with open(os.path.join(ROOT, 'results.txt'), 'a') as fh:
        fh.write(msg + '\n')
    finals.append(msg)
    log(msg)
    return True


def job(host, target, rdir, run, p):
    n, k, N, P, nosym = run
    args = ' '.join(piece_args(run, p))
    if target is None:
        env = dict(os.environ)
        env.pop('NOSYM', None)
        if nosym:
            env['NOSYM'] = '1'
        proc = subprocess.Popen(['nice', '-n', '10', './q3d'] + args.split(), cwd=ROOT, env=env,
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    else:
        remote = (f'cd {rdir} && exec {"env NOSYM=1 " if nosym else ""}'
                  f'nice -n 10 caffeinate -i ./q3d {args}')
        with start_locks.setdefault(host, threading.Lock()):
            proc = subprocess.Popen(['ssh'] + SSH_OPTS + [target, remote], cwd=ROOT, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            time.sleep(0.5)
    t0 = time.time()
    out, err = proc.communicate()
    line, dt = out.strip(), time.time() - t0
    tag = f'k={k} n={n} N={N}{" nosym" if nosym else ""} part {p}/{P}'
    with lock:
        inflight.pop((run, p), None)
        path = os.path.join(rundir(run), f'{p}.txt')
        if proc.returncode == 0 and result_ok(line, run, p):
            tmp = f'{path}.{host}'
            with open(tmp, 'w') as fh:
                fh.write(line + '\n')
            os.replace(tmp, path)
            s = stats.setdefault(host, [0, 0.0])
            s[0] += 1
            s[1] += dt
            log(f'{host} done {tag} in {dt:.0f}s')
        else:
            if read_result(run, p) is None:
                try:
                    os.remove(path)  # drop our placeholder so the piece is retried
                except OSError:
                    pass
            log(f'{host} FAILED {tag} rc={proc.returncode} out={line[:200]!r} '
                f'err={err.strip()[:200]!r}')


def main():
    log('dispatch2 start')
    last_stats = time.time()
    while True:
        stop = os.path.exists(os.path.join(ROOT, 'STOP'))
        hosts, runs = load_hosts(), load_runs()
        snaps = {name: snapshot(target) for name, target, _, _ in hosts}
        busy = set()
        for procs in snaps.values():
            busy |= {tuple(t[1:6]) for t in procs or [] if len(t) >= 6}
        with lock:
            if stop and not inflight:
                log('dispatch2 stopped (STOP file)')
                return
            try:
                with open(os.path.join(ROOT, 'results.txt')) as fh:
                    finals = [l.strip() for l in fh if l.startswith('FINAL ')]
            except OSError:
                finals = []
            active = [run for run in runs if not check_complete(run, finals)]
            old = old_alive()
            hold = False
            if old and check_complete(OLD_LAST_RUN, finals):
                subprocess.run(['pkill', '-f', 'dispatch[.]py'])
                log('stopped dispatch.py: its last run is complete')
                old = False
            elif old and not all_claimed(OLD_LAST_RUN):
                hold = True  # dispatch.py still refills its slots; don't compete
            for host, target, slots, rdir in hosts if not (stop or hold) else []:
                procs = snaps[host]
                if procs is None:
                    continue
                visible = {tuple(t[1:6]) for t in procs if len(t) >= 6}
                pending = sum(1 for (run, p), h in inflight.items()
                              if h == host and piece_args(run, p) not in visible)
                for _ in range(slots - len(procs) - pending):
                    c = claim(active, target is not None, host, busy, old, snaps)
                    if c is None:
                        break
                    inflight[c] = host
                    busy.add(piece_args(*c))
                    threading.Thread(target=job, args=(host, target, rdir) + c,
                                     daemon=True).start()
            if time.time() - last_stats > 1800:
                last_stats = time.time()
                log('stats ' + ', '.join(f'{h}: {c} parts, avg {s / max(c, 1):.0f}s'
                                         for h, (c, s) in stats.items())
                    + f'; in flight {len(inflight)}')
        time.sleep(CYCLE)


if __name__ == '__main__':
    main()
