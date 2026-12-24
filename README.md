# Frictional contact for rockfall

A 2D simulation of a rock block resting on a slope, written in C++ with the Material Point Method
(MPM). Both the block and the slope are elastic bodies made of particles. Between them acts Coulomb
friction, so the block can stick to the slope, slide down it or separate from it.

This is the project of Fausto Zamparelli and Antonello Di Rita for the course Advanced Methods for
Scientific Computing at Politecnico di Milano. It extends TWINFALL, an MPM code for rockfall and
cliff collapse (see [Credits](#credits)).

## The project

In MPM the particles carry the material, and a background grid is used to solve the equations of
motion at every time step. In TWINFALL all particles share one velocity field on that grid, so two
bodies that meet in the same cell stick together. The project adds contact in these steps:

1. give each body its own velocity field on the grid;
2. find the grid nodes where the two bodies touch, and the direction normal to the contact;
3. correct the velocities there, so that the bodies do not enter each other and the friction force
   stays within the Coulomb limit.

The method follows Bardenhagen et al., *An improved contact algorithm for the material point method
and application to stress propagation in granular material*, CMES 2(4), 2001. The main check is a
block on an incline of angle θ with friction coefficient μ: it must stay still when tan θ ≤ μ, and
otherwise slide with acceleration g (sin θ − μ cos θ).

**Status:** the original code builds and passes its tests. The contact algorithm is not implemented
yet. The detailed specification will be added to this repository before the implementation starts.

## Contents

| Path | What it is |
|---|---|
| `src/` | the solver |
| `quadgrid/` | the background grid and the particle-grid transfers |
| `data/` | the test cases, one folder each |
| `tests/` | the automatic tests |
| `report/` | the project report, in LaTeX |
| `apptainer/` | scripts to run on a cluster ([instructions](apptainer/README.md)) |
| `external/` | the libraries, as git submodules |

## 1. What you need

- `git`, CMake 3.16 or newer, zlib and GCC 10 or newer (the code uses C++20). The steps below install them.
- ParaView, to look at the results.
- MATLAB, only to generate the input of the original test cases again.

The other libraries (Eigen, nlohmann/json, quadgrid, OpenBLAS, SuiteSparse, GoogleTest) come as
git submodules, each fixed to one version. You don't install them yourself.

## 2. Setup (once)

Choose a folder whose full path has no spaces, because the OpenBLAS build fails otherwise.
`setup.sh` compiles OpenBLAS and SuiteSparse into `external/install`, which takes several minutes.
Its argument is the number of parallel compile jobs.

### Linux

On Ubuntu or Debian:

```bash
sudo apt install build-essential cmake git zlib1g-dev
git clone --recurse-submodules https://github.com/faustozamparelli/mpm-repo.git
cd mpm-repo
./setup.sh 8
```

### Windows

Use the Windows Subsystem for Linux (WSL). In PowerShell, run `wsl --install -d Ubuntu`, restart if
asked, and open Ubuntu. Then follow the Linux steps in the Ubuntu terminal. Clone inside the Linux
home folder (`~`), not under `/mnt/c`, where file access is much slower.

### macOS

Apple's compiler does not provide the parallel algorithms of the C++ standard library that the code
uses, so use GCC from [Homebrew](https://brew.sh):

```bash
brew install gcc cmake
git clone --recurse-submodules https://github.com/faustozamparelli/mpm-repo.git
cd mpm-repo
export SDKROOT="$(xcrun --show-sdk-path)"
./setup.sh 8
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++-16 \
    -DCMAKE_CXX_FLAGS="-O3 -march=native -funroll-loops -ffast-math -DNDEBUG"
```

Replace `16` with the version Homebrew installed, if it is different. `run.sh` then keeps using this
compiler. Set `SDKROOT` again in every new terminal in which you compile.

After a `git pull` that moves a submodule, run `git submodule update --init --recursive` on any system.

## 3. Run a case

Each test case is a folder under `data/`. Run it with:

```bash
./run.sh Hanging_block --static
./run.sh Hanging_block --transient
```

`run.sh` compiles TWINFALL in `build/` (the first time it compiles everything, then only what
changed) and runs the case. `./run.sh -h` prints every option and the list of available cases.

A case folder holds:

| File | What it is |
|---|---|
| `DATA.json` or `DATA.json.gz` | the input: particles, grid, materials, boundary conditions |
| `config.json` | the run parameters (solver, time step, number of steps, outputs) |
| `config_static.json`, `config_transient.json` | used instead of `config.json` with `--static` or `--transient` |
| `point_generator.m` | the MATLAB script that writes the `DATA` file |

Cases with only one config run without a flag. Cases with `config_static.json` and
`config_transient.json` need `--static` or `--transient`. You can also give the path of a
config file: `./run.sh data/Hanging_block/my_config.json`.

Everything about a run (input file, number of steps, start step, output cadence) is set in the
config, never on the command line. The copy of the config in the run folder is then a complete
record of the run.

## 4. Results

Each run writes to a new folder, `data/<case>/RUN_<timestamp>/`, so runs never overwrite each other.
It contains:

- `particles_time_<n>.vtp`: particle fields, such as displacement, stress, phase field and
  history field (`.csv` if `particle_export_format` is `"csv"`)
- `grid_time_<n>.vts`: grid fields
- `kinetic_energy.csv` (transient runs): kinetic energy and maximum velocity at every step
- `residuals_elasticity.csv`, `residuals_phasefield.csv`, `equilibrium_defect.csv` (quasi-static
  runs): convergence of the solver at every step
- `load_path_diagram.csv` (only when a displacement is imposed): reaction force at every step
- `step_timings.csv`: computing time of every step, for performance checks
- `DATA_restart_step_<n>.json.gz`: restart checkpoints
- a copy of the config and of the input `DATA` file, so you can always tell what produced the
  results

Open the `particles_time_*.vtp` series in ParaView. The fields written are listed in
`particle_fields_to_export` and `grid_fields_to_export` in the config. With `is_phase_field`
false, the phase-field fields (phase field, history field, Gc, ell0, k) are not written.

## 5. Restart a run

Checkpoints are written every `restart_every_steps` steps, in the run folder. To continue a run
from step `n`, set `start_step` to `n` in the config, together with the number of steps to run:

```
"n_time_it": 14000,      // 14000 more steps
"start_step": 5000,      // from the checkpoint of step 5000
```

and run the case as usual (`./run.sh Hanging_block --transient`). The code looks for
`DATA_restart_step_5000.json.gz` in the case folder and in all its `RUN_*/` folders:

- **one found**: the run restarts from it and prints which file it is;
- **more than one** (two runs both reached step 5000): the run stops and lists them. Choose one by
  setting `data_file` to it, for example `"data_file": "RUN_<timestamp>/DATA_restart_step_5000.json.gz"`;
- **none**: the run stops and lists the checkpoints that exist, folder by folder.

If `data_file` names a checkpoint, `start_step` must be its step, or the run stops. Remember to
set `start_step` back to 0 (and `data_file` back to the input) for a fresh run. The restarted run
writes to its own new `RUN_<timestamp>/` folder in the case folder.

A run made on the cluster is packed into `RUN_<timestamp>.tar.zst`: unpack it in the case folder
first (`tar -I zstd -xf RUN_<timestamp>.tar.zst`).

## 6. The config file

The config is JSON with `//` comments, and each key is explained by its comment. Every key is
required: if one is missing, the run stops and lists it. The struct `RunConfig` in
[src/RunConfig.h](src/RunConfig.h) documents every key.

The keys you will change most often:

| Key | Meaning |
|---|---|
| `is_transient`, `dt` | quasi-static or explicit dynamic, and the time step |
| `isMPM` | `true`: particles move (MPM); `false`: particles stay fixed |
| `is_phase_field`, `is_elasticity` | which problems are solved (`is_elasticity` is read only by quasi-static runs) |
| `n_time_it`, `start_step` | number of steps, and the step to start from (0 = fresh run) |
| `export_every_steps`, `restart_every_steps` | how often results and checkpoints are written |
| `data_file` | the input file, relative to the config |

## 7. A new case

1. Make a folder `data/<new_case>/`.
2. Write `point_generator.m` in that folder (start from the one of a similar case) and run it in
   MATLAB to produce `DATA.json`.
3. Copy a `config.json` from a similar case and set `data_file` and the parameters.
4. Run `./run.sh <new_case>`.

## 8. Tests

On Linux and WSL:

```bash
./run.sh --test            # builds the test suite in build-tests/ and runs it
./run.sh --test -L unit    # only the unit tests
```

On macOS:

```bash
cmake -S . -B build-tests -DCMAKE_BUILD_TYPE=Release -DTWINFALL_TESTS=ON \
    -DCMAKE_CXX_COMPILER=g++-16 -DCMAKE_CXX_FLAGS="-funroll-loops -ffast-math"
cmake --build build-tests -j 8
OPENBLAS_NUM_THREADS=1 ctest --test-dir build-tests -j 8
```

The tests also run on GitHub, on Linux and macOS, for every pull request.

## Notes

- Large cases need several GB of RAM. Check how much is free before you start one on a laptop.
- `TWINFALL_BUILD=<folder> ./run.sh ...` builds in another folder, for example to keep a
  different version of the binary.

## Credits

The project starts from [TWINFALL](https://github.com/twinfall-repo/mpm-repo), which provides the MPM
solver, the phase-field model of fracture and the original test cases.
