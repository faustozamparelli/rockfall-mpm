#!/bin/bash
# First-time setup, run once after cloning. Usage: ./setup.sh [N_JOBS] [CONTAINER.sif]
# If the code runs in an Apptainer container, pass it: the libraries must be built in there.

set -e

BRANCH="update-quadgrid-thrust"
JOBS="${1:-4}"
CONTAINER="${2:-}"

cd "$(dirname -- "${BASH_SOURCE[0]}")"

git checkout "${BRANCH}"
git submodule update --init --recursive

if [ -f external/install/lib/cmake/UMFPACK/UMFPACKConfig.cmake ]; then
    echo "external/install already exists, not rebuilding it."
elif [ -n "${CONTAINER}" ]; then
    apptainer exec "${CONTAINER}" bash -lc "cd '${PWD}' && ./external/build_deps.sh ${JOBS}"
else
    ./external/build_deps.sh "${JOBS}"
fi

echo "Setup finished. Run a case with: ./run.sh CASE"
