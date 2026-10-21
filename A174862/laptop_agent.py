#!/usr/bin/env python3
"""laptop_agent.py: lets the A174862 coordinator (coord.py, on the studio) use this laptop's GPU.

THEORY OF OPERATION
-------------------
The coordinator normally starts jobs over ssh. It cannot ssh INTO this laptop, so the laptop polls
the coordinator instead, using only laptop -> studio ssh. In the coordinator's JOBDIR (~/A174862/jobs
on the studio), for worker NAME:
  heartbeat  NAME.ready   touched every <= 30 s while the agent is willing to work. The coordinator
                          assigns work only while it is fresh (< 180 s) and releases a job whose
                          agent goes silent.
  job        NAME.job     {"id", "cmd"} written by the coordinator; cmd runs here in this directory
                          (GPU jobs: ./gpu/a174862_gpu ...).
  result     NAME.result  {"id", "rc", "out", "err"} written atomically by the agent (tmp + mv).
A job is identified by its id: the agent runs each id once, and the coordinator accepts only the
result carrying the id it is waiting for.

Battery guard (the 140 W charger cannot sustain full CPU+GPU load for long):
  * a new job starts only while the power adapter is attached and the battery is >= MIN_START %;
  * a running job is killed only if the battery falls below MIN_RUN %. Unplugging mid-job lets the
    job finish (a few minutes), and no new one starts;
  * "Battery Power" while the adapter is attached is transient (load briefly above what the charger
    delivers) and is tolerated;
  * while not willing to work, the agent sends no heartbeat, so the coordinator stops assigning work.
Each job runs in its own process group, so a kill stops the GPU binary itself, not just its shell.

usage: laptop_agent.py [--once]      (env AGENT_NAME overrides the worker name; log: laptop_agent.log)
Run it in the background: nohup python3 laptop_agent.py > laptop_agent.out 2>&1 &
Stop it:                  pkill -f laptop_agent.py   (a job in flight is reassigned after ~3 minutes)
"""
import json, os, re, signal, subprocess, sys, time

STUDIO = "jeffsponauglejbs@10.1.10.6"
NAME = os.environ.get("AGENT_NAME", "laptop-gpu")
RDIR = "A174862/jobs"                          # JOBDIR on the studio, relative to the remote home
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, "laptop_agent.log")
MIN_START, MIN_RUN = 50, 20                    # battery %: start new jobs / kill a running job


def log(msg):
    """Append a timestamped line to laptop_agent.log."""
    with open(LOG, "a") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")


def ssh(cmd, inp=None):
    """Run cmd on the studio (optionally feeding inp on stdin); returns CompletedProcess."""
    return subprocess.run(["ssh", "-o", "ServerAliveInterval=30", "-o", "ConnectTimeout=20", STUDIO, cmd],
                          input=inp, capture_output=True, text=True)


def battery():
    """(power adapter attached, battery percent)."""
    out = subprocess.run(["pmset", "-g", "batt"], capture_output=True, text=True).stdout
    ac = subprocess.run(["pmset", "-g", "ac"], capture_output=True, text=True).stdout
    m = re.search(r"(\d+)%", out)
    return ("Wattage" in ac or "AC Power" in out), int(m.group(1)) if m else 0


def heartbeat():
    """Tell the coordinator this agent is alive and willing to work."""
    ssh(f"mkdir -p {RDIR} && touch {RDIR}/{NAME}.ready")


def run_job(cmd):
    """Run a job in its own process group, heartbeating every 30 s and applying the battery guard.
    Returns (rc, out, err, note)."""
    p = subprocess.Popen(f"cd {HERE} && {cmd}", shell=True, start_new_session=True,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    killed = ""
    while True:
        try:
            out, err = p.communicate(timeout=30)
            break
        except subprocess.TimeoutExpired:
            heartbeat()
            ac, pct = battery()
            if pct < MIN_RUN and not killed:
                killed = f"battery guard: {pct}%"
                try:
                    os.killpg(p.pid, signal.SIGKILL)   # the shell AND the GPU binary
                except ProcessLookupError:
                    pass
    if p.returncode == 0:              # finished before the kill took effect: the result is good
        killed = ""
    return p.returncode, out, err, killed


def main(once):
    """Poll for jobs forever (or one round with --once)."""
    last, idle_note = None, 0          # id of the last job run; time of the last "waiting" log line
    while True:
        ac, pct = battery()
        if not ac or pct < MIN_START:
            if time.time() - idle_note > 1800:
                log(f"waiting: {'adapter' if ac else 'no adapter'}, {pct}% (need adapter and >= {MIN_START}%)")
                idle_note = time.time()
            if once:
                return
            time.sleep(60)
            continue
        heartbeat()
        r = ssh(f"cat {RDIR}/{NAME}.job 2>/dev/null")
        try:
            job = json.loads(r.stdout) if r.returncode == 0 and r.stdout.strip() else None
        except ValueError:
            job = None
        if not job or job.get("id") == last:
            if once:
                return
            time.sleep(20)
            continue
        last = job["id"]
        log(f"job {last}: {job['cmd'][:150]}")
        t0 = time.time()
        rc, out, err, killed = run_job(job["cmd"])
        res = {"id": last, "rc": rc, "out": out, "err": err + ("\n" + killed if killed else "")}
        log(f"job {last} rc={rc} {time.time() - t0:.0f}s {killed}")
        payload = json.dumps(res)
        for attempt in range(60):          # keep trying to report (heartbeats keep the job alive)
            if ssh(f"cat > {RDIR}/{NAME}.result.tmp && mv {RDIR}/{NAME}.result.tmp {RDIR}/{NAME}.result",
                   inp=payload).returncode == 0:
                break
            heartbeat()
            time.sleep(20)
        if once:
            return


if __name__ == "__main__":
    main("--once" in sys.argv)
