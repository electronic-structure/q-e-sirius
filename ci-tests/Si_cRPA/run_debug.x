#!/bin/bash

export OMP_NUM_THREADS=2

set -ex

#scf
pw.x -npool 1 -i Si.scf.in -use_qe_scf

#wannier pp
wannier90.x -pp Si

#pw2wannier
pw2wannier90.x -i Si.pw2wann.in

#wannier
wannier90.x Si

#crpa
hp.x -i Si.crpa.in

for iq in 1 2 3 4 5 6 7 8; do
  python3 ../crpa_diff.py crpa_iq${iq}.ref.yml crpa_iq${iq}.yml
done
