#!/bin/bash
source ~/cases/ndpp2_pin_test/venv/bin/activate
export OPENMC_CROSS_SECTIONS=$HOME/xs/endfb71/cross_sections.xml
cd ~/cases/ndpp2_pin_test/study/diag
for E in 0.01 0.0253 0.1 0.5 1.0 3.0; do
  python d1_model.py $E 1000000 10
  d=d1/E$(python -c "print(f'{$E:g}')")
  rm -f $d/statepoint.*.h5
  ( cd $d && s=$(date +%s.%N); ~/cases/ndpp2_pin_test/openmc/build/bin/openmc -s 24 model.xml > run.log 2>&1; e=$(date +%s.%N); echo "$E $(echo "$e - $s" | bc)" >> ../../d1_walltimes.txt )
done
echo DONE >> d1_walltimes.txt
