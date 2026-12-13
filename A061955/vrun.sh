#!/bin/sh
# vrun.sh FAM B N -- brute2 -v N with this machine's search paused meanwhile, so that brute2
# gets every core (the scheduler splits CPU between login sessions, whatever their nice).
# The search is resumed on any exit of this script.  SIGPIPE is ignored: if the ssh client
# that started this goes away, writing to its closed pipe must not kill the shell before
# the resume.
cd "$(dirname "$0")" || exit 1
trap '' PIPE
trap 'pkill -CONT -x concat' EXIT
trap 'pkill -CONT -x concat; exit 1' HUP INT TERM
pkill -STOP -x concat
./brute2 "$1" "$2" -v "$3"
