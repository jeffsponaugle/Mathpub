#!/bin/sh
# ssh_to.sh NAME [COMMAND...] -- ssh to one of the run's machines by name (math1, mathi, math2,
# math3); math2/math3 by the address resolve.sh finds, checked against the .local host key.
D=$(cd "$(dirname "$0")" && pwd); name=$1; shift
case "$name" in
    math1) exec ssh -o BatchMode=yes -o ConnectTimeout=10 jbs@10.1.30.2 "$@" ;;
    mathi) exec ssh -o BatchMode=yes -o ConnectTimeout=10 jbs@10.1.30.28 "$@" ;;
    math2|math3)
        ip=$(sh "$D/resolve.sh" "$name.local")
        exec ssh -o BatchMode=yes -o ConnectTimeout=10 -o HostKeyAlias="$name.local" "jbs@${ip:-$name.local}" "$@" ;;
    *) echo "ssh_to.sh: unknown machine $name" >&2; exit 2 ;;
esac
