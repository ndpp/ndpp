#!/bin/bash
source ~/cases/ndpp2_pin_test/venv/bin/activate
export OPENMC_CROSS_SECTIONS=$HOME/xs/endfb71/cross_sections.xml
cd ~/cases/ndpp2_pin_test/study/diag
for N in U238; do for E in $(python -c "import numpy as np; print(' '.join(f'{x:.6g}' for x in np.geomspace(1.37e6,4.25e6,24)))"); do
  d=$(python d2_model.py $N $E 400000 5)
  rm -f $d/statepoint.*.h5
  ( cd $d && ~/cases/ndpp2_pin_test/openmc/build/bin/openmc -s 24 model.xml > run.log 2>&1 )
done; done
