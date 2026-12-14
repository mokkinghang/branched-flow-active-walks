# Newtonian baseline

Passive particles in a correlated random field, the conservative reference case for the active
walkers. Each particle obeys

$$
\dot{\mathbf x} = \mathbf v,\qquad \dot{\mathbf v} = -\nabla V(\mathbf x),
$$

with unit mass, starting from the origin at unit speed in evenly spaced directions. This is the
classical setting of branched flow of rays in a weak random potential.

## Files

| File | Role |
|---|---|
| `newtonian_baseline.ipynb` | generates and interpolates the field, integrates the particles, plots trajectories, 2-D histograms and kernel-density heat maps |
| `generate_random_potential.py` | Gaussian random field by random-phase synthesis with a Gaussian autocorrelation of length `rho` |

## Workflow

1. `generate_potential(domain, rho, fourier_interval, seed)` calls the generator:

   ```text
   python generate_random_potential.py <domain> <rho> <fourier_interval> <seed>
   ```

   It writes `./data/random_V_<domain>_<rho>_<fourier_interval>/seed_<seed>/random_potential.txt`
   on $[-\text{domain}, \text{domain}]^2$. `fourier_interval` must be even; powers of 2 are
   fastest. The amplitude is set to 1.
2. The array is read and interpolated (nearest, linear, quadratic or cubic B-spline). The
   gradient comes from automatic differentiation (`ForwardDiff`).
3. `solve_and_plot_ode` integrates `n` particles with DifferentialEquations.jl and draws their
   trajectories on the field.
4. `ants_histogram` and `ants_heatmap` show the particle density over time as 2-D histograms
   and as kernel-density estimates (GIF animations).

All outputs go to the folder of the chosen field parameters. The notebook keeps its stored
outputs, including the field and trajectory plots. Four outputs of the two animation cells,
which showed local file paths, were removed; the animations were separate GIF files and are not
included.

## Known issues

- The gridded field is plotted with its array axes possibly transposed relative to the field
  used in the equations of motion; check the orientation before interpreting the overlays.
- The field amplitude is not normalised to a chosen variance.
- `solve_and_plot_ode` reads a global variable instead of its argument, and the loop
  `for theta in 0:n` launches $n + 1$ particles, the first and last in the same direction.
- Not run during curation; the notebook records Julia 1.2.
