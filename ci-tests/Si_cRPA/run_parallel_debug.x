#!/bin/bash

export OMP_NUM_THREADS=2

set -ex

#scf
srun -N1 -n2 -c2 pw.x -npool 2 -i Si.scf.in -use_qe_scf

#wannier pp
srun -N1 -n1 -c2   wannier90.x -pp Si

#pw2wannier
srun -N1 -n1 -c2 pw2wannier90.x -i Si.pw2wann.in

#wannier
srun -N1 -n1 -c2 wannier90.x Si
srun -N1 -n1 -c2 cat Si.wout

#crpa
srun -N1 -n2 -c2 hp.x -i Si.crpa.in -npool 2
#source /user-environment/venv/bin/activate
#for iq in 1 2 3 4 5 6 7 8; do
#  srun -n1 python3 ../crpa_diff.py crpa_iq${iq}.ref.yml crpa_iq${iq}.yml
#done
