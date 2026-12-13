#!/bin/bash
# usage: after_q3.sh   waits for q3.done (3342 to 10^28), then runs the queues q4, q5 and q6 in turn.
# Each queue holds one 10^24 sizing run (9922, 8326, 5466), so a run that hits its cap does not skip the others.
cd "$(dirname "$0")" || exit 1
echo $$ > after_q3.pid
rm -f after_q3.done
while [ ! -f q3.done ]; do sleep 60; done
for Q in q4 q5 q6; do ./queue.sh $Q; done
touch after_q3.done
