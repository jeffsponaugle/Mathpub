#!/bin/bash
# a(5) odd case on one machine: its parts of the 1e31 run (24 parts), then of the 1e32 run
# (48 parts).  usage: scripts/k3chain.sh TAG THREADS   (part lists: runs/k3/todo.TAG, todo.TAG_32)
cd "$(dirname "$0")/.."
./scripts/k3work.sh "$1" 1e31 24 "$2"
./scripts/k3work.sh "${1}_32" 1e32 48 "$2"
