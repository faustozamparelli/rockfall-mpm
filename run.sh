#!/bin/bash
# Shortcut script to build and run TWINFALL

set -e

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

print_usage() {
        cat <<EOF
Usage:
  ./run.sh [N_STEPS] [START_STEP]
    ./run.sh [N_STEPS] [START_STEP] [EXPORT_EVERY]
  ./run.sh [N_STEPS] [START_STEP] [DATA_FILE]
    ./run.sh [N_STEPS] [START_STEP] [DATA_FILE] [EXPORT_EVERY]
  ./run.sh [DATA_FILE] [N_STEPS] [START_STEP]   (legacy)

Arguments:
    N_STEPS     Number of steps to run in this execution (default: from src/main.cpp)
    START_STEP  Starting global step index for output naming/restart (default: from src/main.cpp)
        EXPORT_EVERY  Export visualization every N steps (default: from src/main.cpp)
    DATA_FILE   Optional explicit input JSON file override

Automatic input file selection:
    If DATA_FILE is not provided, the executable default in src/main.cpp is used
    (settings.data_dir + "DATA.json").

Examples:
    ./run.sh
    ./run.sh 10 0
    ./run.sh 100 100
    ./run.sh 100 100 data/Test00_square_gravity_and_compression/DATA_restart_latest.json
EOF
}

if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then
        print_usage
        exit 0
fi

is_integer() {
    [[ "$1" =~ ^[0-9]+$ ]]
}

N_STEPS="100"
START_STEP="0"
EXPORT_EVERY="10"
DATA_FILE=""

ARG1="${1:-}"
ARG2="${2:-}"
ARG3="${3:-}"
ARG4="${4:-}"
USE_INTERNAL_DEFAULTS=false

if [[ -z "${ARG1}" && -z "${ARG2}" && -z "${ARG3}" && -z "${ARG4}" ]]; then
    USE_INTERNAL_DEFAULTS=true
fi

if [[ -n "${ARG1}" && -z "${ARG2}" && -z "${ARG3}" ]]; then
    if is_integer "${ARG1}"; then
        N_STEPS="${ARG1}"
    else
        DATA_FILE="${ARG1}"
    fi
elif [[ -n "${ARG1}" && -n "${ARG2}" && -z "${ARG3}" ]]; then
    if is_integer "${ARG1}" && is_integer "${ARG2}"; then
        N_STEPS="${ARG1}"
        START_STEP="${ARG2}"
    else
        DATA_FILE="${ARG1}"
        N_STEPS="${ARG2}"
    fi
elif [[ -n "${ARG1}" && -n "${ARG2}" && -n "${ARG3}" ]]; then
    if is_integer "${ARG1}" && is_integer "${ARG2}"; then
        N_STEPS="${ARG1}"
        START_STEP="${ARG2}"
        if is_integer "${ARG3}"; then
            EXPORT_EVERY="${ARG3}"
        else
            DATA_FILE="${ARG3}"
        fi
    else
        DATA_FILE="${ARG1}"
        N_STEPS="${ARG2}"
        START_STEP="${ARG3}"
    fi
fi

if [[ -n "${ARG4}" ]]; then
    if is_integer "${ARG1}" && is_integer "${ARG2}"; then
        if [[ -z "${DATA_FILE}" ]]; then
            if ! is_integer "${ARG3}"; then
                DATA_FILE="${ARG3}"
            fi
        fi
        if is_integer "${ARG4}"; then
            EXPORT_EVERY="${ARG4}"
        else
            echo "Error: EXPORT_EVERY must be a positive integer. Got '${ARG4}'."
            exit 1
        fi
    else
        echo "Error: 4-argument mode is supported only as [N_STEPS] [START_STEP] [DATA_FILE] [EXPORT_EVERY]."
        exit 1
    fi
fi

if [[ -n "${DATA_FILE}" && "${DATA_FILE}" != /* ]]; then
    CANDIDATE_FROM_ROOT="${SCRIPT_DIR}/${DATA_FILE}"
    CANDIDATE_FROM_BUILD="${SCRIPT_DIR}/build/${DATA_FILE}"

    if [[ -f "${CANDIDATE_FROM_ROOT}" ]]; then
        DATA_FILE="${CANDIDATE_FROM_ROOT}"
    elif [[ -f "${CANDIDATE_FROM_BUILD}" ]]; then
        DATA_FILE="${CANDIDATE_FROM_BUILD}"
    else
        DATA_FILE="${CANDIDATE_FROM_ROOT}"
    fi
fi

if ! is_integer "${N_STEPS}"; then
    echo "Error: N_STEPS must be a non-negative integer. Got '${N_STEPS}'."
    exit 1
fi

if ! is_integer "${START_STEP}"; then
    echo "Error: START_STEP must be a non-negative integer. Got '${START_STEP}'."
    exit 1
fi

if ! is_integer "${EXPORT_EVERY}" || [[ "${EXPORT_EVERY}" -lt 1 ]]; then
    echo "Error: EXPORT_EVERY must be a positive integer. Got '${EXPORT_EVERY}'."
    exit 1
fi

if [[ -n "${DATA_FILE}" && ! -f "${DATA_FILE}" ]]; then
    echo "Error: input file not found: ${DATA_FILE}"
    exit 1
fi

echo "Building and running TWINFALL..."
if [[ "${USE_INTERNAL_DEFAULTS}" == true ]]; then
    echo "Input/steps/export cadence: <from src/main.cpp defaults>"
elif [[ -n "${DATA_FILE}" ]]; then
    echo "Input file: ${DATA_FILE}"
else
    echo "Input file: <from src/main.cpp defaults>"
fi
if [[ "${USE_INTERNAL_DEFAULTS}" != true ]]; then
    echo "Steps this run: ${N_STEPS}"
    echo "Start step index: ${START_STEP}"
    echo "Export visualization every: ${EXPORT_EVERY} step(s)"
fi

# Create build directory if it doesn't exist
if [ ! -d "build" ]; then
    echo "Creating build directory..."
    mkdir build
fi

cd build || exit 1

if [ ! -f "CMakeCache.txt" ]; then
    echo "Configuring with CMake..."
    
    # Detect compiler
    if command -v g++ &>/dev/null; then
        CXX_COMPILER="g++"
    elif command -v clang++ &>/dev/null; then
        CXX_COMPILER="clang++"
    fi

    # Base flags (work on both GCC and Clang)
    PERF_FLAGS="-O3 -march=native -funroll-loops -ffast-math -DNDEBUG"

    # GCC-specific extras
    if [[ "${CXX_COMPILER}" == "g++"  ]]; then
        PERF_FLAGS="${PERF_FLAGS} -ftree-vectorize -fomit-frame-pointer"
    fi

    cmake .. \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_CXX_COMPILER="${CXX_COMPILER}" \
        -DCMAKE_CXX_FLAGS="${PERF_FLAGS}"
fi

# Incremental build (only compiles changed files)
echo "Building (incremental)..."
cmake --build .

echo "Build successful! Running TWINFALL..."
if [[ "${USE_INTERNAL_DEFAULTS}" == true ]]; then
    ./TWINFALL
elif [[ -n "${DATA_FILE}" ]]; then
    ./TWINFALL "${DATA_FILE}" "${N_STEPS}" "${START_STEP}" "${EXPORT_EVERY}"
else
    ./TWINFALL "${N_STEPS}" "${START_STEP}" "${EXPORT_EVERY}"
fi