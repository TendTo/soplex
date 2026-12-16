#!/bin/bash
# Solve each LP in this directory exactly with two SoPlex binaries and print both outcomes.
# usage: compare.sh <soplex built with GMP> <soplex built with LIGHT_RAT=on>
dir=$(cd "$(dirname "$0")" && pwd)
set=$dir/../../settings/exact.set
outcome() {
   out=$("$1" --loadset="$set" -t60 "$2" 2>&1); rc=$?
   st=$(echo "$out" | sed -n 's/^SoPlex status *: //p')
   ex=$(echo "$out" | sed -n "s/.*what(): *//p; s/.*Assertion \`\(.*\)' failed.*/assertion \1/p")
   echo "${st:-${ex:-exit $rc}}"
}
for lp in "$dir"/*.lp; do
   printf '%-36s GMP: %-30s LightRat: %s\n' "$(basename "$lp")" "$(outcome "$1" "$lp")" "$(outcome "$2" "$lp")"
done
