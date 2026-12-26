# Rockfall: a block sliding on a slope with friction

This project simulates a rock block on a slope. Both are elastic bodies made of particles, and
Coulomb friction acts between them, so the block can stick, slide or separate. The code is C++20 and
uses the Material Point Method (MPM): particles carry the material, and a grid is used at every time
step to solve the equations of motion.

![The block on the slope, and the simplified setup of the first tests](doc/figures/problem.png)

It extends [TWINFALL](../README.md), an MPM code for rockfall and cliff collapse. In TWINFALL all
particles share one velocity on the grid, so two bodies that touch stick together:

![Without contact the block does not slide](doc/figures/baseline.png)

**Goal:** add a contact and friction model that matches the exact motion of a block on an incline,
does not create energy, and runs in parallel.

**Status:** the project is specified and the original code builds and passes its tests. The contact
model is not implemented yet. The input of all the tests is ready.

| Where | What |
|---|---|
| [doc/specification.md](doc/specification.md) | what we build: method, code design, parallel strategy, tests, limits |
| [doc/design-log.md](doc/design-log.md) | every choice we made, the alternatives and the reasons |
| `doc/report/` | the report, in LaTeX |
| `cases/` | the simulations, one folder each |
| `tests/` | our automatic tests |
| `scripts/` | Python scripts that create the cases and draw the figures |

Everything we write is in this folder. The rest of the repository is the original code.

## Install

You need Git, CMake 3.22 or newer, Python 3, zlib and GCC 10 or newer. OpenBLAS 0.3.30 and
SuiteSparse 7.8.3 come with the repository and are built automatically.

| System | Command |
|---|---|
| Linux (Ubuntu, Debian) | `sudo apt install build-essential cmake git python3 zlib1g-dev` |
| Windows | run `wsl --install -d Ubuntu` in PowerShell, open Ubuntu, then use the Linux command |
| macOS | `brew install gcc cmake` (with [Homebrew](https://brew.sh)) |

## Build and test

The same commands work on every system. The path of the folder must not contain spaces.

```bash
git clone --recurse-submodules https://github.com/faustozamparelli/rockfall-mpm.git
cd rockfall-mpm
./rockfall/build.sh --test
```

The first build also compiles the libraries, which takes several minutes. Later builds only compile
what changed. `ctest --test-dir rockfall/build -L rockfall` runs only our tests. A new test is a `.cpp` file
in `tests/`: CMake finds it by itself.

## Run a case

```bash
python3 rockfall/scripts/make_case.py rockfall/cases/no_contact_baseline
./rockfall/build/twinfall/TWINFALL --config="$PWD/rockfall/cases/no_contact_baseline/config.json"
```

The first command writes the particles, the second runs the original solver on them in about a
minute. The results go to a new `RUN_<date>` folder inside the case. Open its `particles_time_*.vtp`
files in [ParaView](https://www.paraview.org) to see the motion.

The tests V1 to V8 of the [specification](doc/specification.md#8-verification) have a case each:

```bash
python3 rockfall/scripts/make_case.py rockfall/cases/V5 --test V5
```

This writes the particles and the settings. `--help` lists the tests and what can be changed. Until the contact
model is ready only the original solver can run them, and it ignores the friction coefficient.

To draw the figures of this page again: `pip install matplotlib numpy vtk`, then
`python3 rockfall/scripts/plot_overview.py`.

## Authors

Fausto Zamparelli and Antonello Di Rita, for the course Advanced Methods for Scientific Computing at
Politecnico di Milano, 2026/27.
