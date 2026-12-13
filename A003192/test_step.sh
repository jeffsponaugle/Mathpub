#!/bin/bash
# Tests of uk -step / -part against layers made in one piece by the normal pipeline.
# usage: test_step.sh SCRATCHDIR   (run in the project directory)
set -u
S=$1
mkdir -p $S/w10o $S/w10c $S/w11o
: > $S/runs.log
fail=0
# reference layers, made by the usual top half (-T above the maximum: no search to speak of)
./uk 10 10 open   -T 99  -cache $S/w10o > /dev/null 2> $S/ref_w10o.log
./uk 10 10 closed -T 100 -cache $S/w10c > /dev/null 2> $S/ref_w10c.log
./uk 11 11 open   -T 120 -cache $S/w11o > /dev/null 2> $S/ref_w11o.log
python3 layerhdr.py $S/w10o $S/w10c $S/w11o > $S/ref.txt
echo "reference layers:"; sed 's/^/    /' $S/ref.txt

ref() { grep "^$1  " $S/ref.txt; }
# run OUTFILE COMMAND...
run() { local out=$1; shift; echo "+ $*" >> $S/runs.log; "$@" > $out 2>> $S/runs.log || { echo "FAIL  exit code $? of: $*"; fail=1; }; }
# check NAME LAYER FILES...: the parts in FILES must add up to the reference LAYER
check() {
  local name=$1 want; want=$(ref "$2"); shift 2
  local got; got=$(python3 addparts.py "$@")
  if [ -n "$want" ] && [ "$got" == "$want" ]; then echo "ok    $name"; else echo "FAIL  $name: got '$got', want '$want'"; fail=1; fi
}

T=$S/t; mkdir -p $T; rm -f $T/*.txt
# 1. without -part the step is the layer, with both row steps, in both builds
run $T/1a.txt ./uk   10 10 open -step 3 -cache $S/w10o;            check "uk   w10 open  F3->F4 split, whole" "w10 open sym F4" $T/1a.txt
run $T/1b.txt ./uk   10 10 open -step 3 -cache $S/w10o -nosplit;   check "uk   w10 open  F3->F4 plain, whole" "w10 open sym F4" $T/1b.txt
run $T/1c.txt ./uk14 11 11 open -step 4 -cache $S/w11o -nosplit;   check "uk14 w11 open  F4->F5 plain, whole" "w11 open sym F5" $T/1c.txt
# 2. two parts, older row step
for i in 0 1; do run $T/2.$i.txt ./uk 10 10 open -step 3 -cache $S/w10o -nosplit -part $i/2; done
check "uk   w10 open  F3->F4 plain, 2 parts" "w10 open sym F4" $T/2.*.txt
# 3. three parts, split step
for i in 0 1 2; do run $T/3.$i.txt ./uk 10 10 open -step 3 -cache $S/w10o -part $i/3; done
check "uk   w10 open  F3->F4 split, 3 parts" "w10 open sym F4" $T/3.*.txt
# 4. closed tours, two parts, older row step
for i in 0 1; do run $T/4.$i.txt ./uk 10 10 closed -step 3 -cache $S/w10c -nosplit -part $i/2; done
check "uk   w10 closed F3->F4 plain, 2 parts" "w10 closed sym F4" $T/4.*.txt
# 5. an early step (no header of layer m-1, table far too small at first: rebuilt bigger)
for i in 0 1; do run $T/5.$i.txt ./uk 10 10 open -step 1 -cache $S/w10o -nosplit -part $i/2; done
check "uk   w10 open  F1->F2 plain, 2 parts" "w10 open sym F2" $T/5.*.txt
# 6. the 128-bit build, as on the big machines: two parts, older row step, and split step
for i in 0 1; do run $T/6.$i.txt ./uk14 11 11 open -step 4 -cache $S/w11o -nosplit -part $i/2; done
check "uk14 w11 open  F4->F5 plain, 2 parts" "w11 open sym F5" $T/6.*.txt
for i in 0 1; do run $T/7.$i.txt ./uk14 11 11 open -step 4 -cache $S/w11o -part $i/2; done
check "uk14 w11 open  F4->F5 split, 2 parts" "w11 open sym F5" $T/7.*.txt
# 8. a missing part must be noticed
if python3 addparts.py $T/6.0.txt > /dev/null; then echo "FAIL  a missing part was not noticed"; fail=1; else echo "ok    a missing part is noticed"; fi
echo "the two parts of test 6:"; sed 's/^/    /' $T/6.0.txt $T/6.1.txt
[ $fail = 0 ] && echo "ALL STEP TESTS PASSED" || echo "SOME STEP TESTS FAILED"
exit $fail
