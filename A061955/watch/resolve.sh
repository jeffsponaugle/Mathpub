#!/bin/sh
# resolve.sh NAME -- print NAME's address: from mDNS when it answers (and remember it in
# watch/hosts.cache), else the last address seen.  Covers a .local name that fails to resolve
# and an address that changed after a reboot.  The IPv6 address (fd... ULA, made from the
# network card's MAC) comes first: it stays the same when DHCP hands out a new IPv4 address, and
# an IPv4 conflict cannot hijack it (on Nov 10 another device answered ARP for math2's 10.1.1.65,
# so the Mac's IPv4 traffic for math2 went to that device).  IPv4 is used when there is no IPv6.
D=$(cd "$(dirname "$0")" && pwd); C=$D/hosts.cache; touch "$C"
ans=$(dscacheutil -q host -a name "$1" 2>/dev/null)
ip=$(echo "$ans" | awk '/^ipv6_address: [0-9a-f]+:/ && $2 !~ /^fe80/ {print $2; exit}')
[ -n "$ip" ] || ip=$(echo "$ans" | awk '/^ip_address: [0-9]+\./ {print $2; exit}')
if [ -n "$ip" ]; then
    { grep -v "^$1 " "$C"; echo "$1 $ip"; } > "$C.tmp" && mv "$C.tmp" "$C"
else
    ip=$(awk -v h="$1" '$1 == h {print $2}' "$C")
fi
[ -n "$ip" ] && echo "$ip"
