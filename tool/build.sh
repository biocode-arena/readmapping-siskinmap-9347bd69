#!/bin/sh
# Builds bin/siskinmap-* from src/.  Only a C++17 compiler is needed.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
cxx=${CXX:-}
if [ -z "$cxx" ]; then
    for c in /opt/nbb-agent-env/bin/g++ g++ c++ clang++; do
        if command -v "$c" >/dev/null 2>&1; then cxx=$c; break; fi
    done
fi
[ -n "$cxx" ] || { echo "build.sh: no C++ compiler found" >&2; exit 1; }
flags="-std=c++17 -O3 -fno-math-errno -Wall -Wno-psabi -pthread -s"
static=
echo 'int main(){}' > .probe.cpp
if "$cxx" -static-libstdc++ -static-libgcc .probe.cpp -o .probe 2>/dev/null; then static="-static-libstdc++ -static-libgcc"; fi
mkdir -p bin
"$cxx" $flags src/*.cpp -o bin/siskinmap-generic $static &
generic=$!
if "$cxx" -march=x86-64-v3 .probe.cpp -o .probe 2>/dev/null; then
    "$cxx" $flags -march=x86-64-v3 -mtune=znver3 src/*.cpp -o bin/siskinmap-avx2 $static
fi
wait $generic
rm -f .probe .probe.cpp
