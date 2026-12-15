#!/bin/bash

set -ex

#scf
srun ${QE_PATH}/pw.x -npool 4 -i Si.scf.in -use_qe_scf

#wannier pp
srun -n1 ${QE_PATH}/wannier90.x -pp Si

#pw2wannier
srun -n1 ${QE_PATH}/pw2wannier90.x -i Si.pw2wann.in

#wannier
srun -n1 ${QE_PATH}/wannier90.x Si
srun -n1 cat Si.wout

#crpa
srun ${QE_PATH}/hp.x -i Si.crpa.in -npool 4
source /user-environment/venv/bin/activate
for iq in 1 2 3 4 5 6 7 8; do
  srun -n1 python3 ../crpa_diff.py crpa_iq${iq}.ref.yml crpa_iq${iq}.yml
done
