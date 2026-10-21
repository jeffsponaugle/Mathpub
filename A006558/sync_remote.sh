#!/bin/zsh
# Every 10 s: pull the remote workers' done/run/progress files, push the local done files.
# Files are replaced atomically (temp + mv) so readers never see a half-copied file.
cd "$(dirname "$0")"
REMOTE=${REMOTE:-jbs@10.1.1.212}
RDIR=src/math/A006558/runs/a11
SSH=(ssh -o BatchMode=yes -o ConnectTimeout=10 -o ControlMaster=auto -o ControlPath=/tmp/a6-ssh-%r@%h:%p -o ControlPersist=600)
L=runs/a11
mkdir -p $L/.pull
while true; do
  rm -f $L/.pull/r.tar
  "${SSH[@]}" $REMOTE "cd $RDIR 2>/dev/null && tar cf - \$(ls done_remote_cpu.txt done_remote_gpu.txt runs_remote_cpu.txt runs_remote_gpu.txt progress_remote_cpu.log progress_remote_gpu.log 2>/dev/null)" > $L/.pull/r.tar 2>/dev/null
  if [[ -s $L/.pull/r.tar ]]; then
    (cd $L/.pull && tar xf r.tar 2>/dev/null)
    for f in done_remote_cpu.txt done_remote_gpu.txt runs_remote_cpu.txt runs_remote_gpu.txt progress_remote_cpu.log progress_remote_gpu.log; do
      [[ -f $L/.pull/$f ]] && mv $L/.pull/$f $L/$f
    done
  fi
  tar cf - -C $L done.txt done_gpu.txt 2>/dev/null | "${SSH[@]}" $REMOTE "mkdir -p $RDIR/.in && cd $RDIR/.in && tar xf - && mv done.txt ../done_local_cpu.txt && mv done_gpu.txt ../done_local_gpu.txt" 2>/dev/null
  sleep 10
done
