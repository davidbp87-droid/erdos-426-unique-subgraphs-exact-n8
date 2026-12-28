#!/bin/sh
set -e
cd "$(dirname "$0")"
cc -O3 -march=native -o census census.c
cc -O3 -march=native -o verify2 verify2.c
cc -O3 -march=native -o invariant invariant.c
./census 8
python3 verify.py
./verify2 8 14597755 8
./verify2 9 66429506463 9
./invariant 10 25 301 6132967534972
echo "ALL CHECKS PASS"
