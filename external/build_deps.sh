#!/bin/bash
# Build OpenBLAS and SuiteSparse from the submodules into external/install.
# Run once per machine. Usage: ./external/build_deps.sh [N_JOBS]

set -e

EXT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PREFIX="${EXT_DIR}/install"
BUILD_DIR="${PREFIX}/_build"
JOBS="${1:-4}"

if [ ! -f "${EXT_DIR}/OpenBLAS/Makefile" ] || [ ! -f "${EXT_DIR}/SuiteSparse/CMakeLists.txt" ]; then
    echo "Error: submodules missing. Run: git submodule update --init"
    exit 1
fi

mkdir -p "${BUILD_DIR}"
# Keep the build output out of git
echo "*" > "${PREFIX}/.gitignore"

# --- OpenBLAS ---
# NOFORTRAN + C_LAPACK: no gfortran needed. DYNAMIC_ARCH: picks the kernels at run time, so
# it also runs on nodes with a different CPU from the one it was built on.
echo "Building OpenBLAS..."
rm -rf "${BUILD_DIR}/OpenBLAS"
cp -r "${EXT_DIR}/OpenBLAS" "${BUILD_DIR}/OpenBLAS"
rm -rf "${BUILD_DIR}/OpenBLAS/.git"
OPENBLAS_OPTS="NOFORTRAN=1 C_LAPACK=1 NO_LAPACKE=1 DYNAMIC_ARCH=1 USE_OPENMP=0 NUM_THREADS=64"
# One target at a time: libs and netlib write the same archive, so they must not run in parallel
for target in libs netlib shared; do
    make -C "${BUILD_DIR}/OpenBLAS" -j "${JOBS}" ${OPENBLAS_OPTS} "${target}"
done
make -C "${BUILD_DIR}/OpenBLAS" ${OPENBLAS_OPTS} PREFIX="${PREFIX}" OPENBLAS_LIBRARY_DIR="${PREFIX}/lib" install

# --- SuiteSparse: only cholmod, umfpack and what they depend on ---
echo "Building SuiteSparse..."
cmake -S "${EXT_DIR}/SuiteSparse" -B "${BUILD_DIR}/SuiteSparse" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_INSTALL_RPATH='$ORIGIN' \
    -DCMAKE_PREFIX_PATH="${PREFIX}" \
    -DSUITESPARSE_ENABLE_PROJECTS="suitesparse_config;amd;camd;colamd;ccolamd;cholmod;umfpack" \
    -DBLA_VENDOR=OpenBLAS \
    -DSUITESPARSE_USE_FORTRAN=OFF \
    -DSUITESPARSE_USE_CUDA=OFF \
    -DSUITESPARSE_DEMOS=OFF \
    -DBUILD_STATIC_LIBS=OFF
cmake --build "${BUILD_DIR}/SuiteSparse" -j "${JOBS}"
cmake --install "${BUILD_DIR}/SuiteSparse"

rm -rf "${BUILD_DIR}"
echo "Done. Dependencies installed in ${PREFIX}"
echo "Delete any existing build folder, so CMake picks them up."
