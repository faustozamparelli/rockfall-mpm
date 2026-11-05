# TWINFALL on the cluster (Apptainer)

The image holds only the toolchain (gcc, cmake, zlib). The repository is
bind-mounted at `/workspace`; OpenBLAS and SuiteSparse (`external/install`) and
TWINFALL (`build-apptainer/`) are compiled from it, inside the container. A
change of the code needs no new image. Every script prints its options with `-h`.

## Once

```bash
git clone --recurse-submodules -b update-quadgrid-thrust git@github.com:twinfall-repo/mpm-repo.git
cd mpm-repo
source apptainer/build.sh                      # -> apptainer/twinfall.sif
./setup.sh 16 apptainer/twinfall.sif           # submodules (on the host) + OpenBLAS/SuiteSparse (in the container)
```

`setup.sh` runs `git submodule update --init --recursive` on the host, so a
clone without `--recurse-submodules` works too. After a `git pull` that moves a
submodule, run `git submodule update --init --recursive` again.

## Run

```bash
source apptainer/shell.sh -- ./run.sh kakouris_1          # here
apptainer/submit.sh -- ./run.sh kakouris_1                # PBS job, logs in logs/
TWINFALL_NAME=torrioni TWINFALL_NCPUS=4 TWINFALL_MEM_GB=64 \
    apptainer/submit.sh -- ./run.sh Torrioni --transient
```

`run.sh` compiles TWINFALL incrementally before each run, with `-march=native`:
compile where you run (in the job on the compute nodes), not on a login node
with a different CPU. The results are in `data/<case>/RUN_<timestamp>/`.
