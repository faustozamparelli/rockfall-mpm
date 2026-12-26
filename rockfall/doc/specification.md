# Specification

What we build, how, and how we check it. The reasons behind the choices are in the
[design log](design-log.md).

## 1. Goal and scope

We simulate in 2D a block that starts in contact with a slope and moves under gravity. The block and
the slope are both linear elastic bodies made of particles. The two bodies must not enter each other,
and Coulomb friction acts between them.

**Included:** two bodies, sticking, sliding, separation and new contact, energy record, parallel
execution on one machine.

**Not included:** fracture (the phase field of the original code stays off), more than two bodies,
contact of a body with itself, a block that rolls or tumbles, 3D, runs on several machines.

## 2. Model

Each body $`b`$ (1 is the block, 2 is the slope) follows the balance of momentum with plane strain and
linear elasticity:

```math
\rho\,\dot{\mathbf v} = \nabla\cdot\boldsymbol\sigma + \rho\,\mathbf g,
\qquad \boldsymbol\sigma = \mathbf D\,\boldsymbol\varepsilon .
```

On the surface where they touch, let $`t_n`$ be the normal traction (negative when the bodies press on
each other) and $`t_t`$ the tangential one:

- the bodies do not overlap, and $`t_n \le 0`$: they push but never pull;
- $`|t_t| \le \mu\,|t_n|`$. Below the limit the surfaces stick. At the limit they slide, and friction
  opposes the motion.

## 3. One time step

The two bodies share the grid but keep separate nodal values. They only interact in step 5.

```mermaid
flowchart LR
    P["Particles of each body"] --> A["1. Mass and momentum to the grid"]
    A --> B["2. Nodal velocity"]
    B --> C["3. Strain, stress, volume"]
    C --> D["4. Forces and trial velocity"]
    D --> E["5. Contact and friction"]
    E --> F["6. Back to the particles, which move"]
    F --> P
```

For body $`b`$, node $`I`$ and particle $`p`$, with shape functions $`N_{Ip} = N_I(\mathbf x_p)`$:

1. $`m_I^b = \sum_p N_{Ip} m_p`$ and $`(m\mathbf v)_I^b = \sum_p N_{Ip} m_p \mathbf v_p`$.
2. $`\mathbf v_I^b = (m\mathbf v)_I^b / m_I^b`$, and zero on fixed nodes and on nodes with negligible mass.
3. The strain increment comes from $`\Delta t\,\mathbf v_I^b`$, then stress, deformation gradient and volume
   are updated (this order is called *update stress first*).
4. $`\tilde{\mathbf v}_I^b = \mathbf v_I^b + \Delta t\,(\mathbf f^{ext} - \mathbf f^{int})_I^b / m_I^b`$,
   with $`\mathbf f^{int}{}_I^b = \sum_p V_p\,\boldsymbol\sigma_p \nabla N_{Ip}`$.
5. The contact step below turns $`\tilde{\mathbf v}`$ into $`\mathbf v^{new}`$.
6. Particles move with $`\mathbf v^{new}`$. Their velocity blends 99% FLIP, which adds the change of the grid
   velocity, and 1% PIC, which takes the grid velocity itself and damps noise.

Steps 1 to 4 and 6 are those of the original code, called once per body.

## 4. Contact step

The method is that of Bardenhagen et al. (2001). It runs on every node that has mass from both bodies.

![Velocities at a shared node before and after the contact step](figures/contact_node.png)

**Normal.** The gradient of the mass points out of each body. We take it from the slope, and use the
opposite direction for the block:

```math
\mathbf n^2 = \frac{\sum_{p\in 2} m_p \nabla N_{Ip}}{\big|\sum_{p\in 2} m_p \nabla N_{Ip}\big|},
\qquad \mathbf n^1 = -\mathbf n^2 = \mathbf n .
```

The slope has no corners where the block slides. The gradient of the block turns diagonal at its bottom
corners, and would brake the block even without friction. Inside the slope the gradient vanishes, so when it
is below a tolerance we use the block's own normal. If both are too small, the node has no contact and is
counted in the output.

**Relative velocity.** With the velocity of the centre of mass
$`\mathbf v^{cm} = (m^1\tilde{\mathbf v}^1 + m^2\tilde{\mathbf v}^2)/(m^1+m^2)`$:

```math
\Delta\mathbf v^b = \tilde{\mathbf v}^b - \mathbf v^{cm}, \qquad
\Delta v_n = \Delta\mathbf v^b\cdot\mathbf n^b, \qquad
\Delta\mathbf v_t^b = \Delta\mathbf v^b - \Delta v_n\,\mathbf n^b .
```

**When contact acts.** If the bodies approach ($`\Delta v_n > 0`$), or if the material at the node is still
compressed ($`t_n < 0`$). Otherwise the bodies are free to separate and nothing changes. The nodal
$`t_n = \mathbf n\cdot\boldsymbol\sigma_I\cdot\mathbf n`$ uses the volume-weighted average of the
stress of both bodies, so both follow the same decision.

A node that is compressed but moving apart is also corrected, which pulls the bodies together for that
step. The paper needs this to avoid losing contact because of small oscillations, but it is not strictly the
law of section 2. Friction then counts only the pushes, so it can come out too large. We record the pull
separately, and compare with the variant that acts only when the bodies approach.

**Correction.**

```math
\mathbf v^{new,b} = \tilde{\mathbf v}^b - s\left[\Delta v_n\,\mathbf n^b
+ \min\big(|\Delta\mathbf v_t^b|,\ \mu\max(\Delta v_n,0)\big)\,
\frac{\Delta\mathbf v_t^b}{|\Delta\mathbf v_t^b|}\right].
```

The first term gives both bodies the same normal velocity. The second is friction: it stops the
sliding completely (stick) or reduces it by the most that Coulomb's law allows (slip). There is no
division by $`\Delta v_n`$, so the formula also holds when the normal force vanishes. When
$`\Delta\mathbf v_t^b = 0`$ the friction term is zero.

**Limiter.** If a body has very little mass on a node, the correction can be huge. As in the paper,
$`s = \min(1, \gamma/(\dot\varepsilon_{max}\Delta t))`$, where $`\dot\varepsilon_{max}`$ is the largest strain rate that
the correction would cause in the cells around the node, for either body. Both bodies use the same
$`s`$, which keeps the momentum. When $`s < 1`$ the two normal velocities are not yet equal. We start from $`\gamma = 0.5`$, and the paper
recommends values from 0.5 to 1.

**Properties to test.** With opposite normals and the same $`s`$, the correction keeps the total momentum of the node, and
it can never increase the kinetic energy of the grid.

## 5. Time step

```math
\Delta t \le \alpha\,\frac{h}{c + |\mathbf v|_{max}}, \qquad
c = \sqrt{\frac{E(1-\nu)}{\rho(1+\nu)(1-2\nu)}}, \qquad \alpha = 0.4 .
```

The program checks this at the start and stops with a clear message if the time step is too large.

## 6. Code

All our code is in `rockfall/`. It uses the library `twinfall_core` of the original code, and no
original source file changes.

| Part | Responsibility |
|---|---|
| `Body` | the particles and the nodal values of one body |
| `ContactModel` | the contact step on plain nodal arrays. It knows nothing about particles, so it can be tested alone |
| `Transfers` | our parallel versions of the loops between particles and grid |
| `Solver` | the time step: calls the parts above in order |
| `EnergyMonitor` | the energy record |
| `rockfall` | the program: reads a case, runs the solver, writes the results |
| `scripts/make_case.py` | places the particles and marks each one with its body |

**Input.** The JSON format of the original code, plus the integer particle field `body` (0 for the slope, 1
for the block). Our settings, in `config.json`, are the friction coefficient `mu`, the limiter `gamma` and the parallel
strategy.

**Output.** ParaView files with the particles, and one CSV file with time, position and velocity of the
block, contact forces, energies and overlap.

**Wrong input** (missing `body`, negative `mu`, time step too large, contact on a fixed node) stops the run
with a message that names the problem.

## 7. Parallel strategy

We use OpenMP on one machine. Loops where each particle or node writes only its own values are
simple parallel loops. In the particle-to-grid loops, several particles write to the same node, so we
implement two strategies and measure both:

1. **Private copies:** each thread fills its own copy of the grid, and the copies are then added.
2. **Atomic additions:** all threads write to the same grid, and each addition is protected.

The contact step loops over nodes, and each node is independent.

We first profile the serial code to see which loops matter. Then we measure the time against the number of
threads for a fixed problem (strong scaling) and for a problem that grows with the threads (weak
scaling). We repeat every measurement and report the spread. The parallel result must match the serial
one with a relative difference below $`10^{-10}`$ over a short run.

## 8. Verification

The first tests use a flat surface with gravity tilted by θ. This is the same physics as a slope,
but the surface follows the grid, so errors are easy to locate.

| # | Case | Expected | Target |
|---|---|---|---|
| V0 | Contact step on a single node: stick, slip, separation, zero normal force, very small mass | formulas of section 4, momentum kept, no energy gain | round-off |
| V1 | Free fall of the block | $`v = gt`$ | round-off |
| V2 | Block resting on a flat surface | contact force equal to the weight | 2% after it settles |
| V3 | Block hitting a flat surface without friction | no overlap, total energy never grows | overlap below $`h/2`$, energy gain below 0.1% |
| V3b | Tilted gravity, $`\mu = 0`$ | acceleration $`g\sin\theta`$, so no braking at the corners | 1% |
| V4 | Tilted gravity, $`\tan\theta < \mu`$ | the block stays still | drift below $`0.01\,h`$ after it settles |
| V5 | Tilted gravity, $`\tan\theta > \mu`$ | acceleration $`g(\sin\theta-\mu\cos\theta)`$ | 5%, and smaller on finer grids |
| V6 | Same as V4 and V5, for several θ around $`\arctan\mu`$ | sliding starts at $`\tan\theta=\mu`$ | within 1° |
| V7 | A real slope across the grid | same results as V4 and V5 | 10% |
| V8 | Demonstration: the block falls on the slope, then slides | path, contact force and energy over time | described, no exact solution |

V0 to V3b and a short version of V4 and V5 run automatically with every pull request. V5 is repeated for
different grid spacing, time step, particles per cell, μ and FLIP share. The targets are our own first
estimate. If we have to change one, the design log says why.

`scripts/make_case.py` writes the input of V1 to V8. V0 works on a single node and needs no input. The
angle, μ and the grid can be changed from the command line for the studies.

![Particles at the start of four tests](figures/cases.png)

| Name in the script | θ | μ | Gap under the block | Simulated time | Gravity |
|---|---|---|---|---|---|
| `V1` | 0° | 0 | 0.25 m | 0.2 s | constant |
| `V2` | 0° | 0.3 | none | 0.3 s | grows over 0.1 s |
| `V3` | 0° | 0 | 0.1 m | 0.4 s | constant |
| `V3b` | 30° | 0 | none | 0.5 s | grows over 0.1 s |
| `V4` | 20° | 0.5 | none | 0.5 s | grows over 0.1 s |
| `V5` | 30° | 0.3 | none | 0.5 s | grows over 0.1 s |
| `V6_-2`, `V6_-1`, `V6_+1`, `V6_+2` | arctan μ − 2°, − 1°, + 1°, + 2° | 0.5 | none | 0.5 s | grows over 0.1 s |
| `V7_stick`, `V7_slide` | those of V4 and V5 | those of V4 and V5 | none | 0.5 s | grows over 0.1 s |
| `V8` | 30° | 0.3 | 0.2 m | 0.8 s | constant |

**Energy.** We record kinetic, elastic and gravitational energy and the work lost to friction. What
is left over is numerical dissipation, which we report separately from friction.

**Reference parameters.** Block 1.0 m × 0.5 m, density 2500 kg/m³, $`E`$ = 50 MPa, $`\nu`$ = 0.3,
$`h`$ = 0.025 m, 4 particles per cell, $`\Delta t = 5\cdot10^{-5}`$ s. This material is softer than rock, which allows
a larger time step, and it still deforms very little under its own weight.

## 9. Known limits

- The stress does not rotate with the body, so results are wrong if the block turns by a large angle. The
  test block is low and wide, so that it slides without tipping over.
- Contact is resolved on the grid. The bodies interact at a distance of up to about one cell, and the
  error in the normal grows where the surface bends.
- When a particle moves from one cell to the next, the bilinear shape functions cause a small jump in the
  force. This adds noise to the stress.
- FLIP and PIC add a small numerical damping, which has to be separated from friction.

## 10. Still to confirm

The project brief describes a rigid slope, while in our first meeting we agreed on two elastic bodies. If the
slope has to be rigid, the contact step stays the same with $`\mathbf v^{cm}`$ equal to the velocity of the
slope.

## References

1. S. G. Bardenhagen et al., *An improved contact algorithm for the material point method and
   application to stress propagation in granular material*, CMES 2(4), 509-522, 2001. The contact method.
2. S. G. Bardenhagen, J. U. Brackbill, D. Sulsky, *The material-point method for granular materials*,
   CMAME 187, 529-541, 2000. The earlier version.
3. V. P. Nguyen, A. de Vaucorbeil, S. Bordas, *The Material Point Method*, Springer, 2023. Section 8.1.
