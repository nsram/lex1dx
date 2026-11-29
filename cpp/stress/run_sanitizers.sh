#!/usr/bin/env bash
# Sanitizer pass over the unit tests and the parallel-path tests.
# usage: bash cpp/stress/run_sanitizers.sh asan|tsan [output-dir]
#   asan = -fsanitize=address,undefined (halts on the first report); tsan = -fsanitize=thread.
# Needs g++ or clang++ (CXX) and Boost.Sort headers on the include path (BOOST_SORT_INC), as the library does.
set -u
CFG=${1:?usage: run_sanitizers.sh asan|tsan [output-dir]}
HERE=$(cd "$(dirname "$0")" && pwd)
L=$(cd "$HERE/../.." && pwd)
CXX=${CXX:-g++}
O=${2:-$PWD/sanitizers_$CFG}; B=$O/build
rm -rf "$O"; mkdir -p "$B"
case $CFG in
  asan) SAN="-fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer"
        export ASAN_OPTIONS=detect_leaks=1:abort_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 ;;
  tsan) SAN="-fsanitize=thread"; export TSAN_OPTIONS=halt_on_error=1:second_deadlock_stack=1 ;;
  *) echo "unknown config $CFG" >&2; exit 2 ;;
esac
FLAGS="-std=c++17 -O1 -g -ffp-contract=off -pthread $SAN"
{ date; uname -a; $CXX --version | head -1; echo "FLAGS=$FLAGS"; echo "tree=$L"; } > "$O/env.txt"
SRCS=$(ls "$L"/cpp/src/*.cpp "$L"/third_party/kmeans1d/*.cpp)
INC="-I$L/cpp/include -I$L/cpp/src -I$L/third_party/kmeans1d ${BOOST_SORT_INC:+-I$BOOST_SORT_INC}"
objs=""
for f in $SRCS; do o=$B/$(basename "$f" .cpp).o; $CXX $FLAGS $INC -c "$f" -o "$o" & objs="$objs $o"; done; wait
ar rcs "$B/liblex1dx.a" $objs || { echo "BUILD FAIL lib" >> "$O/summary.txt"; exit 2; }
for t in edge quality agree review pool_ex pool_ctor_fail prof_isolation weighted_guard; do
  $CXX $FLAGS $INC "$L/cpp/tests/test_$t.cpp" "$B/liblex1dx.a" -ldl -o "$B/test_$t" &
done
for t in stress_refine stress_collapse; do $CXX $FLAGS $INC "$L/cpp/stress/$t.cpp" "$B/liblex1dx.a" -o "$B/$t" & done
wait
run() { # name timeout_s cmd...
  local name=$1 to=$2; shift 2; local s=$(date +%s)
  timeout "$to" "$@" > "$O/$name.log" 2>&1; local rc=$?
  local san=$(grep -c -E "ERROR: (AddressSanitizer|LeakSanitizer)|runtime error:|WARNING: ThreadSanitizer" "$O/$name.log")
  echo "$name exit=$rc wall=$(( $(date +%s)-s ))s sanitizer_reports=$san" >> "$O/summary.txt"
}
# unit tests at 8 threads with every parallel path on and a minimum parallel size of 1
for t in edge quality agree review; do
  LEX1DX_PAR_THREADS=8 LEX1DX_PAR_SORT=1 LEX1DX_PAR_COLLAPSE=1 LEX1DX_PAR_MISC=1 LEX1DX_PAR_MINPAR=1 run "test_${t}_t8" 3600 "$B/test_$t"
done
run test_pool_ex 600 "$B/test_pool_ex"
run test_pool_ctor_fail 900 "$B/test_pool_ctor_fail"
run test_prof_isolation 1800 "$B/test_prof_isolation"
run test_weighted_guard 600 "$B/test_weighted_guard"
run stress_refine 3600 "$B/stress_refine"
[ "$CFG" = asan ] && run stress_collapse 3600 "$B/stress_collapse"
echo DONE >> "$O/summary.txt"
