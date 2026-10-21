#!/bin/zsh
# restart_studio.sh (runs ON the studio) -- (re)start the studio's work after a pause or reboot.
# Kills any running chain and search (they resume from their state files, losing at most ~10 s of
# work), then starts studio_chain.sh in the background and shows the end of its log.
# The pkill patterns are anchored (^) so they cannot match this script's own command line or an ssh
# shell that merely contains the text.
cd ~/A232865
pkill -f "^/bin/zsh ./run/studio_chain.sh"; pkill -f "bin/a232865 --state" && sleep 5
(nohup ./run/studio_chain.sh >> run/studio_chain.log 2>&1 < /dev/null &)
sleep 5; tail -3 run/studio_chain.log
