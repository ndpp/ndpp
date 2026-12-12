#!/bin/bash
source ~/cases/ndpp2_pin_test/venv/bin/activate
export OPENMC_CROSS_SECTIONS=$HOME/xs/endfb71/cross_sections.xml
cd ~/cases/ndpp2_pin_test/study/diag
for N in U238 U235; do for E in 1.5e6 2.0e6 5.0e6; do
  d=$(python d2_model.py $N $E 1000000 10)
  rm -f $d/statepoint.*.h5
  ( cd $d && s=$(date +%s.%N); ~/cases/ndpp2_pin_test/openmc/build/bin/openmc -s 24 model.xml > run.log 2>&1; e=$(date +%s.%N); echo "$N $E $(echo "$e - $s" | bc)" >> ../../d2_walltimes.txt )
done; done
echo DONE >> d2_walltimes.txt
