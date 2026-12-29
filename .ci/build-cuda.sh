#!/bin/bash

set -xeuo pipefail

export SPACK_SYSTEM_CONFIG_PATH=/user-environment/config

SPACK_INSTALL_TREE=/dev/shm/spack-install

# make sure we keep the stage direcorty

spack env create -d ./spack-env
# add local repository with current sirius recipe
spack -e ./spack-env config add "packages:all:variants:[cuda_arch=${CUDA_ARCH},+cuda]"

spack -e ./spack-env config add config:install_tree:root:$SPACK_INSTALL_TREE
spack -e ./spack-env config add 'config:install_tree:projections:all:"{name}-{version}"'

# take the dependencies from the uenv, otherwise spack may build its own MPI, CUDA, ...
for pkg in cray-mpich cuda fftw hdf5 libxc spfft spla costa umpire spglib gsl nvpl-blas nvpl-lapack nvpl-scalapack cmake; do
    spack -e ./spack-env config add "packages:${pkg}:buildable:false"
done
spack -e ./spack-env config add "packages:mpi:require:[cray-mpich]"
spack -e ./spack-env external find --not-buildable git

spack -e ./spack-env add $SPEC



# build sirius from source
spack -e ./spack-env develop -p $PWD q-e-sirius@=develop-ristretto +cuda ^sirius@git.${SIRIUS_BRANCH:-develop}=develop+cuda

# display spack.yaml
cat ./spack-env/spack.yaml

spack -e ./spack-env concretize
spack -e ./spack-env install

# keep SIRIUS and the executables used in ci-tests as artifact
# (with nvhpc +cuda all executables together are 2 GB, more than gitlab accepts)
tar -cf installdir.tar $SPACK_INSTALL_TREE/sirius-* $SPACK_INSTALL_TREE/q-e-sirius-*/bin/{pw,hp,kcw,wannier90,pw2wannier90}.x
