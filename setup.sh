#!/bin/bash
# First-time setup, run once after cloning. Usage: ./setup.sh [N_JOBS] [CONTAINER.sif]
# If the code runs in an Apptainer container, pass it: the libraries must be built in there,
# through apptainer/shell.sh, so that external/install holds the /workspace paths that the
# build of TWINFALL in the container sees.

set -e

BRANCH="update-quadgrid-thrust"
JOBS="${1:-4}"
CONTAINER="${2:-}"

cd "$(dirname -- "${BASH_SOURCE[0]}")"

git checkout "${BRANCH}"
# on the host: the container has no git credentials
git submodule sync --recursive
git submodule update --init --recursive
git submodule status --recursive

if [ -f external/install/lib/cmake/UMFPACK/UMFPACKConfig.cmake ]; then
    echo "external/install already exists, not rebuilding it."
elif [ -n "${CONTAINER}" ]; then
    echo "Building the dependencies in ${CONTAINER} with ${JOBS} jobs"
    bash apptainer/shell.sh -i "${CONTAINER}" -- ./external/build_deps.sh "${JOBS}"
else
    echo "Building the dependencies on the host with ${JOBS} jobs"
    ./external/build_deps.sh "${JOBS}"
fi

if [ -n "${CONTAINER}" ]; then
    echo "Setup finished. Run a case with: source apptainer/shell.sh -- ./run.sh CASE"
else
    echo "Setup finished. Run a case with: ./run.sh CASE"
fi
