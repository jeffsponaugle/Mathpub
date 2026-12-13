#!/bin/zsh
# laptop: after the GPU job on [1e18, 2e18) finishes, continue with [3e18, 6.5e18) (tagged kernels)
cd /Users/jbs/src/math/A385316
while pgrep -f "p3g 1000000000000000000 2000000000000000000" > /dev/null; do sleep 60; done
gpu/p3gt 3000000000000000000 6500000000000000000 -w 42 -v 26 -r 4 -s 2 -o runs/g3 > runs/g3.log 2>&1
