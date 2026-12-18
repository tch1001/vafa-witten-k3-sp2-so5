#!/bin/sh
# Run every script in this folder and keep the output in ../output/ (Macaulay2 1.22, Python 3).
cd "$(dirname "$0")"
for s in rr_x1 rr_slice coordpts conorm pair p2germ fcheck grcheck genchk dualgr diagchk grlocal calibY grEu; do
  echo "== $s"; M2 --script $s.m2 > ../output/$s.out.txt 2>&1; tail -3 ../output/$s.out.txt
done
python3 localise.py > ../output/localise.out.txt 2>&1; cat ../output/localise.out.txt
