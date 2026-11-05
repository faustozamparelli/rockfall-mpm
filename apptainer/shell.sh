# Open a shell inside the TWINFALL image, with this repository bind-mounted at
# /workspace: sources, submodules, external/install, the build folder and the
# runs (data/<case>/RUN_<ts>) all live on the host.
#
#     source apptainer/shell.sh          # the usual way
#     bash apptainer/shell.sh [options] [-- command ...]
#
# Options:
#   -i, --image PATH    image to use (default apptainer/twinfall.sif)
#   -b, --bind SRC:DST  extra bind, repeatable
#   -a, --apptainer BIN apptainer executable
#
# Or set these in the environment before sourcing:
#   APPTAINER_BIN    apptainer executable (default: apptainer on PATH, then
#                    /opt/mox/apptainer/bin/apptainer)
#   TWINFALL_IMAGE   image to use
#   TWINFALL_BUILD   build folder of run.sh (default build-apptainer, so that it
#                    never mixes with a build made on the host in build/)
#   TWINFALL_CONFIG  config file of run.sh, see ./run.sh -h
#   TWINFALL_SKIP_BUILD
#                    1: run.sh uses the existing build without compiling (set by
#                    apptainer/submit.sh on the jobs that follow its build job)
#
# Runs with --containall --no-home --writable-tmpfs: nothing of the host is
# visible except the binds, and anything written outside /workspace is lost on
# exit. Always build inside the container: CMake caches and external/install
# hold /workspace paths.
#
# Written to be safe when sourced: no exec, no exit, no `set -e` leaking into
# your interactive shell.

twinfall_shell() {
    local here repo image apptainer_bin bind sub
    local -a binds=() bind_args=() isolation=()

    here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    repo=$(cd "${here}/.." && pwd)
    apptainer_bin="${APPTAINER_BIN:-}"
    image="${TWINFALL_IMAGE:-${here}/twinfall.sif}"
    binds=("${repo}:/workspace")

    while [ $# -gt 0 ]; do
        case "$1" in
            -i|--image)     image=$2;  shift 2 ;;
            -b|--bind)      binds+=("$2"); shift 2 ;;
            -a|--apptainer) apptainer_bin=$2; shift 2 ;;
            -h|--help)      sed -n '2,30p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; return 0 ;;
            --)             shift; break ;;
            *)              echo "unknown option: $1 (use -- before a command)" >&2; return 1 ;;
        esac
    done

    if [ -z "${apptainer_bin}" ]; then
        if command -v apptainer >/dev/null 2>&1; then
            apptainer_bin=apptainer
        elif [ -x /opt/mox/apptainer/bin/apptainer ]; then
            apptainer_bin=/opt/mox/apptainer/bin/apptainer
        else
            echo "apptainer not found: put it on PATH, set APPTAINER_BIN, or pass -a" >&2
            return 1
        fi
    fi
    if [ ! -e "${image}" ]; then
        echo "image not found: ${image}" >&2
        echo "build it first: source apptainer/build.sh" >&2
        return 1
    fi
    # a clone without --recurse-submodules leaves these empty, and CMake then
    # fails far from the cause
    for sub in quadgrid/include external/eigen/Eigen external/json/single_include \
               external/OpenBLAS/Makefile external/SuiteSparse/CMakeLists.txt; do
        if [ ! -e "${repo}/${sub}" ]; then
            echo "submodule missing: ${sub}" >&2
            echo "on the host: git -C ${repo} submodule update --init --recursive" >&2
            return 1
        fi
    done

    for bind in "${binds[@]}"; do
        bind_args+=(--bind "${bind}")
    done

    # --containall implies --cleanenv: what the run needs from the host
    # environment is passed back in by hand
    isolation=(--containall --no-home --writable-tmpfs --pwd /workspace)
    isolation+=(--env "TWINFALL_BUILD=${TWINFALL_BUILD:-build-apptainer}")
    [ -n "${TWINFALL_CONFIG:-}" ] && isolation+=(--env "TWINFALL_CONFIG=${TWINFALL_CONFIG}")
    [ -n "${TWINFALL_SKIP_BUILD:-}" ] && isolation+=(--env "TWINFALL_SKIP_BUILD=${TWINFALL_SKIP_BUILD}")
    [ -n "${PBS_JOBID:-}" ] && isolation+=(--env "PBS_JOBID=${PBS_JOBID}")

    echo "runtime: ${apptainer_bin}"
    echo "image:   ${image}"
    echo "binds:   ${binds[*]}"
    echo "build:   ${TWINFALL_BUILD:-build-apptainer}"
    echo "commit:  $(git -C "${repo}" log -1 --format='%h %s' 2>/dev/null) ($(git -C "${repo}" branch --show-current 2>/dev/null))"

    if [ $# -eq 0 ]; then
        "${apptainer_bin}" shell "${isolation[@]}" "${bind_args[@]}" "${image}"
    else
        "${apptainer_bin}" exec "${isolation[@]}" "${bind_args[@]}" "${image}" "$@"
    fi
}

twinfall_shell "$@"
