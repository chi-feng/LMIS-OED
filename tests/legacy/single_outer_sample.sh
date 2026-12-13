#!/bin/sh
# Runs the three inner estimators (LMIS, single importance sampling, prior sampling) with a
# single outer sample, N = 1.
#
# With one sample the importance weights are a vector of length one, and the weighted mean
# of the samples still has to be a vector of the 4 parameters. Each run must finish with a
# finite EIG.
#
# usage: single_outer_sample.sh [path/to/Driver]    (default: build/Driver of this repository)

driver=${1:-$(dirname "$0")/../../build/Driver}
case $driver in /*) ;; *) driver=$PWD/$driver ;; esac
[ -x "$driver" ] || { echo "no Driver at $driver, build it first"; exit 1; }

tmp=$(mktemp -d) || exit 1
trap 'rm -rf "$tmp"' EXIT
cd "$tmp" || exit 1

failed=0

check() # label estimator-flags...
{
  label=$1
  shift
  if ! "$driver" -experiment linear -dim 4 -poi 1 -sigeps 0.4 -design 0.8 -N 1 -M1 100 -M2 100 \
                 -seed 1 -showProgressBar 0 "$@" > "$label.log" 2>&1; then
    echo "FAIL $label N=1: Driver did not finish: $(tail -n 1 "$label.log")"
    failed=1
    return
  fi
  eig=$(sed -n 's/^EIG = //p' "$label.log")
  case $eig in
    '' | *nan* | *inf*)
      echo "FAIL $label N=1: EIG = '$eig'"
      failed=1
      return ;;
  esac
  echo "ok   $label N=1: EIG = $eig"
}

check lmis  -useMIS 1
check is    -useMIS 0 -useIS 1
check prior -useMIS 0 -useIS 0

exit $failed
