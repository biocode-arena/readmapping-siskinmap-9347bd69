#!/bin/sh
# usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>
set -eu
here=$(cd "$(dirname "$0")" && pwd)
[ -x "$here/bin/siskinmap-generic" ] || sh "$here/build.sh" >&2
exe="$here/bin/siskinmap-generic"
if [ -x "$here/bin/siskinmap-avx2" ] && grep -qw avx2 /proc/cpuinfo 2>/dev/null && grep -qw bmi2 /proc/cpuinfo; then
    exe="$here/bin/siskinmap-avx2"
fi
exec "$exe" "$@"
