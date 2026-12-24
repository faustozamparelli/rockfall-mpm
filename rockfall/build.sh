#!/bin/bash
# Build everything, on Linux, macOS and Windows with WSL.
# Usage: ./rockfall/build.sh [--test]     --test also runs the tests
set -e

HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname -- "${HERE}")"
JOBS="$(getconf _NPROCESSORS_ONLN)"

if [[ "${ROOT}" == *" "* ]]; then
    echo "Error: the path '${ROOT}' contains a space, and OpenBLAS cannot be built there."
    echo "Rename the folder and run this script again."
    exit 1
fi

# The code needs GCC. On macOS "g++" is Apple's compiler, so look for the one from Homebrew.
if [[ -z "${CXX:-}" ]]; then
    CXX="g++"
    if [[ "$(uname)" == "Darwin" ]]; then
        CXX="$(ls "$(brew --prefix)"/bin/g++-[0-9]* 2>/dev/null | sort -V | tail -1)"
        if [[ -z "${CXX}" ]]; then
            echo "Error: GCC not found. Run: brew install gcc cmake"
            exit 1
        fi
    fi
fi
if [[ "$(uname)" == "Darwin" ]]; then
    export SDKROOT="${SDKROOT:-$(xcrun --show-sdk-path)}"
fi

# Libraries of the original code: only the first time, about 5 to 15 minutes
if [[ ! -f "${ROOT}/external/install/lib/cmake/UMFPACK/UMFPACKConfig.cmake" ]]; then
    "${ROOT}/setup.sh" "${JOBS}"
fi

# Same numerical flags as run.sh in the original code, without -march=native, so that every
# machine builds with the same settings
cmake -S "${HERE}" -B "${HERE}/build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="${CXX}" \
    -DCMAKE_CXX_FLAGS="-funroll-loops -ffast-math"
cmake --build "${HERE}/build" -j "${JOBS}"

if [[ "${1:-}" == "--test" ]]; then
    OPENBLAS_NUM_THREADS=1 ctest --test-dir "${HERE}/build" -j "${JOBS}" --output-on-failure
fi
