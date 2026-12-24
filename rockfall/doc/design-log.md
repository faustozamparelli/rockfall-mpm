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
| 6 | 24 Dec 2026 | Build without `-march=native` | tune for the local processor | The program can be copied to another machine. To revisit in the performance study |
| 7 | 24 Dec 2026 | Elastic slope made of particles | rigid slope given by a formula | Agreed in the first meeting. Both bodies use the same code. To be confirmed |
| 8 | 24 Dec 2026 | Contact method of Bardenhagen 2001 | the 2000 version; penalty springs | The 2000 version was found to add a little energy in collisions. Springs allow overlap and need a stiffness to tune |
| 9 | 24 Dec 2026 | One shared normal per node | a separate normal for each body | With separate normals the forces are not exactly opposite, and momentum is not kept |
| 10 | 24 Dec 2026 | Normal from the mass gradient | the known slope angle | It works for any shape. The known angle is used to check it |
| 11 | 24 Dec 2026 | One contact decision per node for both bodies | each body decides from its own stress, as in the paper | If only one body were corrected, momentum would not be kept |
| 12 | 24 Dec 2026 | Friction limit written with a minimum, without dividing by the normal velocity | the ratio used in the paper | It gives the same result when the bodies press on each other, and it is defined when the normal force is zero |
| 13 | 24 Dec 2026 | No friction when the bodies move apart at a node that is still compressed | friction from the size of the normal correction | The normal impulse of that step pulls instead of pushing, and Coulomb's law gives no friction for it |
| 14 | 24 Dec 2026 | Contact applied once per step, after the forces | also before the strain update | It is the simplest order and that of the textbook. To revisit if V2 or V3 show errors |
| 15 | 24 Dec 2026 | One set of particles and nodal values per body | one set with a tag, and new transfer functions | The original functions then work unchanged on each body (check A below) |
| 16 | 24 Dec 2026 | Sliding only, with a low and wide block | also tumbling | The original stress update does not rotate the stress. Tumbling needs a new one |
| 17 | 24 Dec 2026 | OpenMP on one machine | MPI; standard parallel algorithms | A 2D problem fits on one machine. OpenMP gives control over the number of threads and over shared writes |
| 18 | 24 Dec 2026 | Compare private copies and atomic additions | pick one now | Which is faster depends on the grid size and the number of threads, so we measure |
| 19 | 24 Dec 2026 | First tests on a flat surface with tilted gravity | a real slope from the start | Same physics, but the surface follows the grid, so an error in the contact step is not mixed with one in the normal |
| 20 | 24 Dec 2026 | Cases generated with Python | MATLAB or Octave, as in the original code | Free, available everywhere, and it needs only the standard library |
| 21 | 24 Dec 2026 | $E$ = 50 MPa in the tests | the stiffness of real rock | The largest time step falls with the square root of the stiffness. The block still behaves almost like a rigid one |

## Checks behind the choices

**A. Two separate bodies with the original functions (choice 15).** We gave the block and the slope their own
particles and nodal values, and called the original functions once for each, without contact. After 2000
steps with gravity tilted by 30°, the block had a velocity of (0.490500000000, −0.849570921113) m/s. The
exact free fall gives the same value in all the digits shown.

**B. The original solver on two bodies (the reason for the project).** The case `no_contact_baseline`
puts a block on a surface tilted by 30°, with no friction defined. After 0.5 s the original solver has moved
the block by 0.26 mm. Without friction it should have moved by 499 mm.

## Observations

- The original functions print timing lines at every step. With two bodies this fills the log, so our program
  has to silence them.
- In the case `Hanging_block` of the original code, with fracture on, the kinetic energy grows after the block hits
  the floor: about 34 before the impact, 8 just after, 81 at the end of the run (in the units of the case).
  There is no contact model there, and we will watch for the same behaviour in our tests.
