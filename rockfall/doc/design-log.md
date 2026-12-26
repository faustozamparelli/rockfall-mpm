# Design log

Every choice we make, in order, with the alternatives and the reason. When a choice changes, we add a new
entry that names the old one. The report is written from this file.

| # | Date | Choice | Alternatives | Why |
|---|---|---|---|---|
| 1 | 24 Dec 2026 | Work in a fork of TWINFALL | separate repository | The researchers asked for a fork, and it can take their updates |
| 2 | 24 Dec 2026 | Everything of ours in `rockfall/` | add files to `src/` and `data/` | The rule is to add and never change what exists. One folder makes our part easy to find, and it can be merged back later |
| 3 | 24 Dec 2026 | Our CMake project includes the original one | edit the original `CMakeLists.txt` | No original build file changes |
| 4 | 24 Dec 2026 | One build script for Linux, macOS and WSL | instructions for each system | The only real difference is where GCC is, and the script finds it |
| 5 | 24 Dec 2026 | GCC on macOS too | Apple's compiler | Apple's library lacks the parallel algorithms that the original code uses |
| 6 | 24 Dec 2026 | Build without `-march=native` | tune for the local processor | The same build settings everywhere. To revisit in the performance study |
| 7 | 24 Dec 2026 | Elastic slope made of particles | rigid slope given by a formula | Agreed in the first meeting. Both bodies use the same code. To be confirmed |
| 8 | 24 Dec 2026 | Contact method of Bardenhagen 2001 | the 2000 version; penalty springs | The 2000 version was found to add a little energy in collisions. Springs allow overlap and need a stiffness to tune |
| 9 | 24 Dec 2026 | One normal per node, taken from the slope, opposite for the block | a separate normal for each body, as in the paper; the average of the two | Separate normals are not exactly opposite, and momentum is not kept. The average was our first idea, but it is tilted at the corners of the block (check C) |
| 10 | 24 Dec 2026 | Normal from the mass gradient | the known slope angle | It works for any shape. The known angle is used to check it |
| 11 | 24 Dec 2026 | One contact decision per node for both bodies | each body decides from its own stress, as in the paper | If only one body were corrected, momentum would not be kept |
| 12 | 24 Dec 2026 | Friction limit written with a minimum, without dividing by the normal velocity | the ratio used in the paper | It gives the same result when the bodies press on each other, and it is defined when the normal force is zero |
| 13 | 24 Dec 2026 | At a node that is compressed but moving apart, correct the normal velocity without friction | act only when the bodies approach; friction from the size of the correction | The paper corrects these nodes too, to keep contact during small oscillations. That step pulls, and Coulomb's law gives no friction for a pull. Friction may come out too large, so we will measure both variants |
| 14 | 24 Dec 2026 | Contact applied once per step, after the forces | also before the strain update | It is the simplest order and that of the textbook. To revisit if V2 or V3 show errors |
| 15 | 24 Dec 2026 | One set of particles and nodal values per body | one set with a tag, and new transfer functions | The original functions then work unchanged on each body (check A below) |
| 16 | 24 Dec 2026 | Sliding only, with a low and wide block | also tumbling | The original stress update does not rotate the stress. Tumbling needs a new one |
| 17 | 24 Dec 2026 | OpenMP on one machine | MPI; standard parallel algorithms | A 2D problem fits on one machine. OpenMP gives control over the number of threads and over shared writes |
| 18 | 24 Dec 2026 | Compare private copies and atomic additions | pick one now | Which is faster depends on the grid size and the number of threads, so we measure |
| 19 | 24 Dec 2026 | First tests on a flat surface with tilted gravity | a real slope from the start | Same physics, but the surface follows the grid, so an error in the contact step is not mixed with one in the normal |
| 20 | 24 Dec 2026 | Cases generated with Python | MATLAB or Octave, as in the original code | Free, available everywhere, and it needs only the standard library |
| 21 | 24 Dec 2026 | $`E`$ = 50 MPa in the tests | the stiffness of real rock | The largest time step falls with the square root of the stiffness. The block still behaves almost like a rigid one |
| 22 | 24 Dec 2026 | Every picture in the repository is used by a document | no pictures at all; a folder with every plot we make | Pictures help the reader, but files that nothing points to only add clutter |
| 23 | 26 Dec 2026 | One script with a table of the tests | one script per test, as in the original code; input files in the repository | The tests differ in six numbers. The files are large and can be made again in seconds |
| 24 | 26 Dec 2026 | Gravity grows over 0.1 s when the block starts in contact, and is constant when it falls | always constant; always growing | The block settles without bouncing. A fall needs constant gravity to compare with $`v = gt`$ and to check the energy |
| 25 | 26 Dec 2026 | μ = 0.5 in V4 and V6, 0.3 in V5 | one value for all | V4 at 20° is 6.6° below the angle where sliding starts, and V5 at 30° is 13.3° above it, so each has one clear answer. V6 covers what is in between |
| 26 | 26 Dec 2026 | V6 at 1° and 2° on each side of arctan μ | a finer list of angles | 1° is our target. At + 1° the block moves by about 0.8 cells, well above the drift that we allow for a still block |
| 27 | 26 Dec 2026 | Real slope: vertical columns of particles, spread evenly from the bottom up to the surface | rows of particles turned with the slope; particles aligned with the grid and cut along the surface | Our first version had turned rows, and it became unstable (check E). The cut gives a surface with steps. The columns follow the slope and fill the grid up to its sides |
| 28 | 26 Dec 2026 | The time step is scaled with the grid spacing and the stiffness | the same step for all | A finer grid needs a smaller step to stay stable |
| 29 | 26 Dec 2026 | Our tests use GoogleTest, in `rockfall/tests/`, and run with those of the original code | a separate framework or command | It is already in the repository, and `build.sh --test` runs everything |
| 30 | 26 Dec 2026 | The automatic tests write the cases with cells of 0.05 m | the 0.025 m of the specification | Four times fewer particles, and the same geometry |

## Checks behind the choices

**A. Two separate bodies with the original functions (choice 15).** We gave the block and the slope their own
particles and nodal values, and called the original functions once for each, without contact. After 2000
steps with gravity tilted by 30°, the block had a velocity of (0.490500000000, −0.849570921113) m/s. The
exact free fall gives the same value in all the digits shown.

**B. The original solver on two bodies (the reason for the project).** The case `no_contact_baseline`
puts a block on a surface tilted by 30°, with no friction defined. After 0.5 s the original solver has moved
the block by 0.26 mm. Without friction it should have moved by 499 mm.

**C. Normal at the corners of the block (choice 9).** We computed the normals for the block and slope of the
first case. At the bottom corners the average of the two normals is tilted by 22.5° at the start, although
the surface is flat, and by more after the block has moved by a part of a cell. A tilted normal turns sliding into a false collision. The normal
of the slope is exactly vertical at the same nodes. Inside the slope its gradient is zero, which is why the
specification has a second choice there.

**D. The cases with the original solver (choice 23).** The original solver reads all the cases and runs their
first 200 steps. V1 needs no contact model, so we ran it to the end: after 4000 steps every particle of the
block has the exact velocity $`gt`$ = 1.962 m/s, with an error below $`10^{-14}`$ m/s.

**E. Particles of the real slope (choice 27).** We ran V7 at 30° with the original solver for the whole 0.5 s.
With rows of particles turned with the slope, single particles near the sides became unstable after about
0.1 s, and their stress reached 420 MPa, eight times $`E`$. With vertical columns the largest stress stays
at 0.12 MPa, and up to 0.2 s half the time step gives nearly the same values. The limit of section 5 of the
specification did not warn us: it looks at the size of the cells, not at how the particles are placed in them.

## Observations

- In V8 the original solver, which has no contact model, gives a few particles near the surface very high
  stresses after the block hits the slope: 150 MPa at the end of the run, and 9 MPa with half the time step.
  When our contact model runs V8, we have to check that the result does not depend on the time step.
- The original functions print timing lines at every step. With two bodies this fills the log, so our program
  has to silence them.
- In the case `Hanging_block` of the original code, with fracture on, the kinetic energy grows after the block hits
  the floor: about 34 before the impact, 8 just after, 81 at the end of the run (in the units of the case).
  There is no contact model there, and we will watch for the same behaviour in our tests.
