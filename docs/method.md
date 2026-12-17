# Numerical method and data formats

This example follows the growth of a two-dimensional cylinder wake from an initial disturbance to periodic vortex shedding. It uses a fixed case so the velocity record, shedding estimate and animation can all be reproduced from one command.

## Flow configuration

The cylinder diameter $D$, inlet speed $U$ and kinematic viscosity $\nu$ set the Reynolds number $Re = UD/\nu$. The lattice spacing and time step are both one in lattice units. The [solver](../src/lattice.jl) uses the following values.

| Quantity | Value |
| --- | --- |
| Reynolds number | 165 |
| Diameter | 36 lattice cells |
| Inlet speed | 0.075 lattice units per step |
| Kinematic viscosity | $UD/Re \approx 0.01636$ |
| Grid | 792 × 432 nodes, or 22 × 12 diameters |
| Cylinder center | (180.5, 216.5) in one-based grid coordinates |
| Time scale | $D/U = 480$ steps |
| Duration | 46,080 steps, or $tU/D = 96$ |
| Probe location | Node (252, 216), or $(1.9861, -0.0139)D$ relative to the center |

The initial velocity outside the cylinder is the potential flow around a circle. A localized perturbation in the transverse velocity breaks the symmetry. For coordinates $X$ and $Y$ measured from the cylinder center in diameters, the added velocity is

$$
\frac{\Delta v}{U}=0.08\exp\left[-2\left((X-1.2)^2+Y^2\right)\right].
$$

The solver applies this perturbation only at initialization.

## Lattice Boltzmann update

The D2Q9 lattice has one rest direction, four axial directions and four diagonals. The code stores the nine populations at each node as single-precision values. It pulls populations from neighboring nodes and then applies a single-relaxation-time collision. For direction $i$, let $g_i$ denote the incoming population with lattice velocity $\mathbf{c}_i$. The local density and velocity follow from their moments.

$$
\rho = \sum_i g_i, \qquad \rho\mathbf{u} = \sum_i g_i\mathbf{c}_i.
$$

The equilibrium distribution and collision update are

$$
f_i^{\mathrm{eq}} = w_i\rho\left[1 + 3a_i + \frac{9}{2}a_i^2 - \frac{3}{2}|\mathbf{u}|^2\right],
\qquad a_i=\mathbf{c}_i\cdot\mathbf{u},
$$

$$
f_i^{\mathrm{new}} = g_i + \frac{f_i^{\mathrm{eq}}-g_i}{\tau},
\qquad \tau=\frac{1}{2}+3\nu.
$$

The weights are $4/9$ at rest, $1/9$ along the axes and $1/36$ along the diagonals. The collision rate in the code is $1/\tau \approx 1.82119$. The model follows [Qian, d’Humières and Lallemand (1992)](https://doi.org/10.1209/0295-5075/17/6/001). The boundary updates below describe this particular implementation.

- **Cylinder.** A node is solid if its distance from the center is less than $D/2$. Each fluid–solid link reflects the outgoing population into its opposite direction. This approximates a stationary no-slip boundary.
- **Inlet.** The first column uses the equilibrium populations for unit density and velocity $(U,0)$.
- **Transverse boundaries.** Streaming wraps between the first and last rows.
- **Outlet.** Each population in the final column takes 90% of its previous value and 10% of the updated value one column upstream. This simple outlet may reflect disturbances.

## Shedding period

The solver records both velocity components every eight steps. The [analysis](../src/analysis.jl) uses samples from $55 \leq tU/D \leq 96$. It linearly interpolates each pair of neighboring samples with $v_j \leq 0 < v_{j+1}$ to locate the upward crossing. If $s_1$ and $s_N$ are the first and last crossing times in units of $D/U$, the mean nondimensional period and Strouhal number are

$$
\frac{TU}{D} = \frac{s_N-s_1}{N-1}, \qquad St = \frac{N-1}{s_N-s_1}.
$$

In the included record, the first and last crossings occur at 59.87105 and 95.26324. The seven intervening periods range from 5.05455 to 5.05774. This method assumes one rising crossing per cycle. A noisy or multi-frequency signal may have additional crossings.

## Working with the output

The CSV header is `step,u_over_U,v_over_U`. Divide the step number by 480 to obtain $tU/D$. To analyze a different portion of the record, run the following in a Julia session started with `julia --project=.` at the repository root.

```julia
using CylinderWakeLBM
result = analyze_probe("data/probe.csv"; start=65.0)
result.St
diff(result.crossings)
```

For the full simulation, the solver writes a snapshot every 24 steps from step 43,152 through 46,080. Each file contains a native-endian `Float32` array in Julia column-major order with dimensions (2, 540, 216). The first index selects $u/U$ or $v/U$. The second index increases downstream and the third increases upward. Solid nodes contain zero velocity.

For one-based snapshot indices $i,j$, the coordinates relative to the cylinder center are $X=(i-0.5)/36-3$ and $Y=(j-0.5)/36-3$. The following example reads the probe velocity and computes the signed vorticity from a saved field.

```julia
using CylinderWakeLBM
A = read_field("output/run/fields/43152.f32")
u_over_U, v_over_U = A[:, 180, 108]
omega = vorticity(A)
```

The function uses centered differences for $\omega_z D/U = \partial(v/U)/\partial X - \partial(u/U)/\partial Y$. It returns `NaN` where the stencil crosses the solid boundary or extends beyond the saved window. The [animation](../src/wake.jl) masks a narrow rim at the cylinder, interpolates the plotted colors between nodes and saturates them at ±3. Teal denotes negative vorticity and red denotes positive vorticity.

The GIF shows 101 consecutive fields beginning at step 43,152. The frame count rounds the measured period to the nearest snapshot interval. The frequency estimate comes directly from the probe, independently of playback speed. The [website renderer](https://github.com/meysamrajabi95/meysamrajabi95.github.io/blob/main/assets/portrait-wake.js) uses a reflected half-cycle and compresses downstream distances for display.

## Scope and checks

On the original machine, a fresh run with Julia 1.13.4, eight threads and `-O3` matched all 5,760 original probe samples and all 123 retained fields in this time window. Compiler optimizations, fused operations and hardware can change the last digits on other systems. The tests compare the update with an independent scalar calculation at selected nodes and check the vorticity sign and magnitude in a prescribed rotating flow.

The example uses one resolution, one domain size and periodic transverse boundaries. It does not quantify their effect on shedding frequency. It also does not compute drag or lift, resolve three-dimensional flow or estimate wall vorticity.
