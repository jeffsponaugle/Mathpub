#!/bin/sh
# run_dim7.sh -- the dimension-7 lower bounds on one machine.
#
#   1. extend every 6-dimensional Q-class of CARAT's catalog by a 7th
#      coordinate (trivial, sign character, or an extra -1) with extend1, and
#      keep one group per Q-class fingerprint (dedup_q7.py): all 7-dim
#      Q-classes with a one-dimensional rational constituent;
#   2. split each into Z-classes (CARAT q2z via enantio -k) and count the
#      space groups of every Z-class with zverify (run7.py);
#   3. certify the Z-classes of each Q-class pairwise non-conjugate:
#      Z-fingerprints (extend1 -z), then CARAT's Z_equiv on look-alikes
#      (zdedup7.py);
#   4. recompute the normalizers of the TOP largest contributors from
#      scratch and recount (renorm7.py);
#   5. print the bounds (finalize7.py; also saved as $R/bound.txt).
#
# Cost: about 7 CPU-hours, mostly step 2, with a heavy tail: a few groups
# with huge spaces of invariant forms take hours in CARAT's normalizer step.
# SPLIT_LIMIT (seconds per Q-class, default 3600) caps them; a Q-class that
# hits the limit is excluded, which only lowers the bound.
# The published run was spread over two machines by splitting the list of
# Q-classes (step 1 output) and running run7.py on each part with static
# binaries (make static); finalize7.py accepts several result directories.
#
# Environment: J=<jobs>; NREPS=<n> to run only the first n Q-classes
# (testing); W=<dir> for work files (default work/, about 6 GB for the full
# run); R=<dir> for results (default results/dim7); TOP=<n> for step 4.
set -e
cd "$(dirname "$0")/.."
ROOT=$PWD
J=${J:-$(sysctl -n hw.ncpu 2>/dev/null || nproc)}
R=${R:-results/dim7}
TOP=${TOP:-20000}
W=${W:-work}
mkdir -p "$R" "$W/ext7"
make enantio zverify extend1 > /dev/null
[ -f results/qfiles_dim6.txt ] || find carat/tables/qcatalog/dim6 -type f \( -name 'group.*' -o -name 'min.*' -o -name 'max.*' \) | sort > results/qfiles_dim6.txt

tr '\n' '\0' < results/qfiles_dim6.txt | xargs -0 -P "$J" -n 10 ./extend1 -o "$W/ext7" > "$R/ext7_from6.tsv"
python3 scripts/dedup_q7.py "$R/ext7_from6.tsv" "$R/ext7_reps.tsv"
if [ -n "$NREPS" ]; then head -n "$NREPS" "$R/ext7_reps.tsv" > "$R/reps_run.tsv"; else cp "$R/ext7_reps.tsv" "$R/reps_run.tsv"; fi

python3 scripts/run7.py "$R/reps_run.tsv" "$W/z7" "$R" run -j "$J" --split-limit "${SPLIT_LIMIT:-3600}"

find "$W/z7" -type f -name 'x__*__Z*' ! -name '*.N2' -print0 | xargs -0 -P "$J" -n 200 ./extend1 -z > "$R/zfp7_run.tsv"
python3 scripts/zdedup7.py "$R/zfp7_run.tsv" "$R/zdups_run.tsv" -j "$J"

sort -t "$(printf '\t')" -k4,4nr "$R/z_run.tsv" | head -n "$TOP" \
    | awk -F'\t' '{z=$1; q=substr(z,4); sub(/__Z[0-9]+$/,"",q); print q "/" z}' > "$R/renorm_list.txt"
python3 scripts/renorm7.py "$R/renorm_list.txt" "$W/z7" "$R/renorm_run.tsv" -j "$J" --limit 900

python3 scripts/finalize7.py "$R/reps_run.tsv" "$R" | tee "$R/bound.txt"
