# A398436 extension

a(n) = smallest composite c > a(n-1) such that a(1)*...*a(n-1) + c is prime.

## Files
- `a398436.c`: the search program (C, GMP, pthreads). Coordinator, or `-worker` for a remote that runs PRP tests.
- `analyze.py`: re-derives the semiprime certificate from a b-file (a(n) < q0^3, where q0 = least prime dividing no earlier term).
- `plot_exponent.py`: draws `exponent.svg`, log a(n)/log q0(n) for every term so far (run `python3 plot_exponent.py` after `./fetch_results.sh`; hover a dot for its details).
- `skip_odds.py`: heuristic odds that the smallest unused prime q0 is skipped all the way to q0^3; checks the model on past waits, then projects forward (`python3 skip_odds.py results/a398436_log.tsv`).
- `verify_step.gp`: independent PARI/GP brute-force check of individual steps.
- `run_worker.sh`: laptop side. Lends all cores to the M5 whenever the laptop is awake.
- `fetch_results.sh`: pulls `results/b398436.txt` and the per-term log from the M5, then runs the analysis.

## Running setup
- M5 (10.1.1.212), `~/a398436`: coordinator
  `./a398436 -n 100000 -r m5run.bfile.txt -o m5run -listen 5599`
  It writes `m5run.bfile.txt` (verified terms), `m5run.log.tsv` (per-term stats) and `m5run.out`.
  To resume after stopping, run the same command again.
- Laptop: `nohup caffeinate -i ./run_worker.sh >> worker.log 2>&1 &`
- Stop the laptop worker: `pkill -f run_worker.sh; pkill -f "a398436 -worker"`
- Stop the run: `ssh jbs@10.1.1.212 'pkill -f "a398436 -n 100000"'`

## Build
    cc -O3 -I/opt/homebrew/include a398436.c -L/opt/homebrew/lib -lgmp -lpthread -lm -o a398436
