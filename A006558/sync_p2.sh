#!/bin/zsh
# Pass 2: every 30 s, mirror the M5's pass-2 done/run/progress files into runs/a11_pass2/ (pull only).
cd "$(dirname "$0")"
REMOTE=${REMOTE:-jbs@10.1.1.212}
RDIR=src/math/A006558/runs/a11_pass2
SSH=(ssh -o BatchMode=yes -o ConnectTimeout=10 -o ControlMaster=auto -o ControlPath=/tmp/a6-ssh-%r@%h:%p -o ControlPersist=600)
L=runs/a11_pass2
mkdir -p $L/.pull
FILES=(done_m5_cpu.txt done_m5_gpu.txt runs_m5_cpu.txt runs_m5_gpu.txt progress_m5_cpu.log progress_m5_gpu.log)
while true; do
  rm -f $L/.pull/r.tar
  "${SSH[@]}" $REMOTE "cd $RDIR 2>/dev/null && tar cf - \$(ls ${FILES[*]} 2>/dev/null)" > $L/.pull/r.tar 2>/dev/null
  if [[ -s $L/.pull/r.tar ]]; then
    (cd $L/.pull && tar xf r.tar 2>/dev/null)
    for f in $FILES; do [[ -f $L/.pull/$f ]] && mv $L/.pull/$f $L/$f; done
  fi
  sleep 30
done
