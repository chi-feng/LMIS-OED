#!/bin/sh
# Runs the three inner estimators (LMIS, single importance sampling, prior sampling) with
# unequal inner sample sizes, M1 < M2 and M1 > M2, and dumps the marginal-likelihood samples.
#
# The marginal-likelihood samples of each outer sample take M1 rows and the
# conditional-likelihood samples M2 rows. Each run must finish with a finite EIG, and the
# X_ML dump must hold N * M1 samples of the 4 parameters (two ints, then doubles).
# N = 20 is enough for LMIS to reuse earlier biasing distributions with this seed.
#
# usage: inner_sample_sizes.sh [path/to/Driver]    (default: build/Driver of this repository)

driver=${1:-$(dirname "$0")/../../build/Driver}
case $driver in /*) ;; *) driver=$PWD/$driver ;; esac
[ -x "$driver" ] || { echo "no Driver at $driver, build it first"; exit 1; }

tmp=$(mktemp -d) || exit 1
trap 'rm -rf "$tmp"' EXIT
cd "$tmp" || exit 1

N=20
dim=4
failed=0

check() # label M1 M2 estimator-flags...
{
  label=$1 M1=$2 M2=$3
  shift 3
  name="$label M1=$M1 M2=$M2"
  prefix=$tmp/${label}_${M1}_${M2}_
  if ! "$driver" -experiment linear -dim $dim -poi 1 -sigeps 0.4 -design 0.8 -N $N -M1 "$M1" -M2 "$M2" \
                 -seed 1 -showProgressBar 0 -verbose 1 -dumpfile "$prefix" "$@" > "${prefix}log" 2>&1; then
    echo "FAIL $name: Driver did not finish: $(tail -n 1 "${prefix}log")"
    failed=1
    return
  fi
  eig=$(sed -n 's/^EIG = //p' "${prefix}log")
  case $eig in
    '' | *nan* | *inf*)
      echo "FAIL $name: EIG = '$eig'"
      failed=1
      return ;;
  esac
  want=$((8 + N * M1 * dim * 8))
  got=$(($(wc -c < "${prefix}X_ML")))
  if [ "$got" -ne "$want" ]; then
    echo "FAIL $name: X_ML dump has $got bytes, expected $want"
    failed=1
    return
  fi
  echo "ok   $name: EIG = $eig, X_ML dump has $got bytes"
}

for sizes in "3 5" "5 3"; do
  set -- $sizes
  check lmis  "$1" "$2" -useMIS 1
  check is    "$1" "$2" -useMIS 0 -useIS 1
  check prior "$1" "$2" -useMIS 0 -useIS 0
done

exit $failed
