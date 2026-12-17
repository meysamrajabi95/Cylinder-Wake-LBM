# Vortex shedding behind a circular cylinder

How often do vortices detach from a fixed cylinder in a steady current? This Julia example solves the two-dimensional flow at **Re = 165** and measures the shedding frequency from the transverse velocity at a point about two diameters downstream.

The animation shows one shedding cycle. Teal and red indicate clockwise and counterclockwise rotation, respectively. The small dot marks the velocity probe.

![Signed vorticity in the wake of a fixed circular cylinder. Vortices detach from alternating sides and pass the downstream probe.](figures/wake.gif)

This is the simulation behind the wake on my [academic website](https://meysamrajabi95.github.io/) and [GitHub profile](https://github.com/meysamrajabi95). Here the animation uses consecutive simulation fields with equal horizontal and vertical scales. The website uses particle tracers and a shorter downstream view.

## Reproduce the result

The solver, analysis and animation use Julia with no external packages. The project targets Julia 1.10 or later. I tested it with Julia 1.13.4.

```sh
git clone https://github.com/meysamrajabi95/Cylinder-Wake-LBM.git
cd Cylinder-Wake-LBM
```

**Start with the recorded signal.** This command reads the [5,760 probe samples](data/probe.csv), estimates the shedding frequency and writes the plot to `output/probe.svg`.

```sh
julia --project=. examples/analyze.jl
```

**Run the simulation.** This command advances the flow for 46,080 time steps, repeats the analysis and generates the animation.

```sh
julia --project=. --threads=8 -O3 examples/run.jl
```

The run writes `probe.csv`, `probe.svg`, `wake.gif` and 123 velocity snapshots to `output/run/`. Allow about 120 MB for these files. Adjust the thread count to suit your machine. To keep an earlier run, pass a new directory such as `output/run-2` after the script name.

## Measuring the shedding frequency

The plot shows the transverse velocity after the initial transient. Each coral marker identifies a rising zero crossing. The interval between consecutive markers is one shedding period.

![Transverse velocity at the downstream probe, with eight rising zero crossings and one shaded shedding period.](figures/probe.svg)

The eight crossings give seven complete periods. Their mean is **TU/D = 5.0560**, where *D* is the cylinder diameter and *U* is the inlet speed. The resulting Strouhal number is **St = fD/U = 0.1978**.

This value provides a reproducibility check for the specified grid, domain and boundary conditions. The example does not establish grid or domain independence. The simulation was developed for visualization and is independent of the datasets in my research papers.

## Explore the code

- [Numerical method and output formats](docs/method.md) explains the equations, boundary conditions, probe location and field coordinates.
- [Solver](src/lattice.jl) implements D2Q9 streaming, BGK collision and bounce-back at the cylinder.
- [Analysis](src/analysis.jl) computes the shedding period and signed vorticity.
- [Wake animation](src/wake.jl) and [probe plot](src/probeplot.jl) generate the two figures above.

Run the [tests](test/runtests.jl) to check the numerical update, boundaries, short-run behavior, frequency estimate and figure output.

```sh
julia --project=. test/runtests.jl
```

**[Meysam Rajabi](https://meysamrajabi95.github.io/)** · Ocean and Resources Engineering · University of Hawaiʻi at Mānoa
