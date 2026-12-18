#!/bin/sh
# Run from this folder's scripts/ directory: sh run_all.sh
set -e
O=../output
python3 census4.py > $O/census4.out.txt
python3 slice4.py; python3 slice4md.py; python3 slicenc.py
for k in K3a K3b; do M2 --script betest.m2 $k > $O/be_$k.out.txt; done
for k in K4a K6a K6b K8; do M2 --script stage1.m2 $k 2> $O/germ_$k.out.txt; done
M2 --script tcE.m2 2> $O/tcE.out.txt
for k in K3c K4b; do M2 --script localgerm.m2 $k 2> $O/localgerm_$k.out.txt; done
# tcbe.m2 and tc2.m2 read ncgerm_<name>.m2; for contracting germs, strip the Degrees option from germ_<name>.m2 first
for k in K3a K6a K6b; do sed -E 's/, Degrees => .*\];/];/' germ_$k.m2 > ncgerm_${k}x.m2; done
M2 --script tcbe.m2 K3ax 2> $O/tcbe_K3a.out.txt
M2 --script tcbe.m2 K3c 2> $O/tcbe_K3c.out.txt
for k in K6a K6b; do M2 --script tc2.m2 ${k}x 2> $O/tc_$k.out.txt; M2 --script split6c.m2 $k 2> $O/split_$k.out.txt; done
python3 count4.py > $O/count4.out.txt
