# Numerical methods

This page describes how the code in this repository implements the model of
[mathematical_model.md](mathematical_model.md). It describes the code as written; the code was
not rerun during curation.

## Software

- **Language and versions:**
  - Julia, with JLD2 files written by Julia 1.6.1–1.8.0 according to the file headers;
  - the finite-radius notebook, which records Julia 1.4.2;
  - the exploratory notebooks, which record Julia 1.2.0 and 1.5.3;
  - Python 3, for job submission, the random-phase field generators (NumPy; h5py in the
    kernel-steering pipeline) and the symbolic Jacobian (SymPy, Python 3.8);
  - Mathematica 12.2, for the ridge phase portrait.
- **Julia packages loaded:** DifferentialEquations, ForwardDiff, Interpolations, FFTW,
  QuadGK, HCubature, PyCall, ProgressMeter, Distributions, KernelDensity, DelimitedFiles, JLD2, FileIO, JSON, Random,
  Statistics, Dates, Profile, Plots (PyPlot or GR backend) and LaTeXStrings. Each file's `using` lines show
  which it needs.
- **SciPy calls:**
  - The finite-radius code calls `scipy.signal.fftconvolve` through PyCall. It needs a
    Python installation with SciPy.
  - Elsewhere, a few non-default code branches (Maxwell-distributed speeds) call
    `pyimport("scipy.stats")` without PyCall being loaded, so those branches would fail.
- **Versions:** no package environment file (`Project.toml`/`Manifest.toml`) is available, so
  the exact package versions are unknown. The code has not been ported to current package
  versions.

## Integrating the walkers

- **Problem type.** Each walker is an `SDEProblem(deterministic, stochastic, u0, tspan, p)`
  solved with `solve(prob, saveat = time_interval)`.
- **Solver settings.** No algorithm, tolerance or step size is specified, so the integration
  uses DifferentialEquations.jl's automatic algorithm choice with adaptive steps. `saveat`
  only sets the output sampling: 0.01 for the lens runs and 0.1 for the random-field runs.
- **Random seeds.** Field generation in `random_potential_methods.jl` is seeded
  (`Random.seed!`), and so are the random-phase generators. The walker noise and the fields
  of the correlation-radius and field-statistics code are not.
- **Field representation.** A gridded field is turned into a cubic B-spline with periodic
  extrapolation (`interpolate_potential`). Its gradient (and, for caustics, its Hessian) comes
  from forward-mode automatic differentiation of that interpolant. The lens and ridge fields
  are analytic Gaussians and are differentiated in the same way. A spectral-derivative option
  (`diff_mode = "fourier"`) in `random_field_simulation.jl` calls a function that is not
  defined in this repository; use `"forward"`.
- **Boundaries.**
  - **Lens/ridge runs:** a `DiscreteCallback` stops a walker when it leaves the box.
  - **Random-field runs:** the solver variant in `simulations/random_field_ensembles/` has no
    stopping callback. Walkers move through the
    periodically extended field, and y is wrapped when positions are binned.
- **Batches.** A job integrates `n` walkers per batch in `chunks` batches and frees memory
  between batches. This keeps 10⁵ walkers per job within memory limits.

## Densities and observables

- **Density histograms** (`get_freq_array`). Every saved position of every walker is binned
  on a square grid, for example 500 × 500 bins for the lens runs. Out-of-range x values are
  clamped into the edge bin.
- **Velocity variance** (`simulate_get_vy`). For each batch and output time the code stores
  $\sum v_y^2$ and $\sum v_y$ with $v_y = \sin\varphi$.
  `hpc/aggregate_vy_statistics.jl` divides by the number of walkers per job and averages over
  field seeds and repeats. It writes a five-dimensional table $(l_c, m, A, T_0, t)$, the source
  of `analysis/velocity_variance/vy_sq.jld2`.
- **Caustics** (`ODE_solver_caustics.jl`).
  - The 12-component state is integrated, and a `ContinuousCallback` locates the sign change
    of $\cos\varphi M_{22} - \sin\varphi M_{12}$ by root-finding and stops the ray there.
  - `get_last_coor` returns the stopping point of each ray.
  - In this version only the caustic callback is active. The wall callback is defined but not
    combined with it.

## Random fields by FFT

- **Spike field** (`generate_potential_3`, `generate_field_fourier`). `round(N_p)` spikes of
  height $w$ are placed on random grid points of an $N \times N$ unit box. The field is then
  `real(ifft(fft(gauss) .* fft(spikes)))`, a circular convolution, so it is periodic.
- **Alternative spectral generator** (`generate_random_potential.py`, not used for thesis
  results). Uses random-phase
  synthesis: `ifft2(sqrt(fft2(C)) * exp(2πi φ))` with a Gaussian autocorrelation $C$ and
  antisymmetrised random phases.
- **Field-generation driver** (`simulations/random_fields/generate_field.jl`). Writes the field
  and its arguments in the layout that `random_field_simulation.jl` reads. It calls
  `generate_potential_2`: uniform white noise convolved with a Gaussian, seeded, and redrawn
  until it is non-negative. This is **not** the spike field of the thesis, and the driver that
  wrote the thesis spike fields is not available.
- **Calibration** (`analysis/field_statistics/field_statistics.ipynb`). Fields at
  $l_c = 0.01$ on a 2048² grid show mean and variance linear in $m$ (log–log slopes 1.000 and
  1.011) and the mean linear in $w$. A reference field ($m = w = 1$, 100 realisations) then sets
  $m$ and $w$ for a target mean and variance; for the target mean 20 the stored mean is
  20.00003. See the [folder README](../analysis/field_statistics/README.md) for the recorded values
  and limitations.

## Finite detection radius: kernel fields by FFT

The code is in `simulations/finite_radius/` ([folder README](../simulations/finite_radius/README.md)).
The model is in [mathematical_model.md](mathematical_model.md#2-finite-detection-radius-the-kernel-method).
Grid values below are those of the driver notebook `conv.ipynb`.

- **Kernels** (`integrations_and_kernels.jl`). $K$ is the mixed second derivative of
  $e^{-(x^2+y^2)/r^2}$, taken by automatic differentiation (`ForwardDiff.hessian`). Two smooth
  forms replace sharp ones:
  - the step $\Theta(x)$ becomes the logistic function $1/(1+e^{-ax})$;
  - $|K|$ on $x > 0$ becomes $K \tanh(ay)$.

  The driver uses $a = 20$, and both kernels are scaled by $\pi r^2/4$.
- **Reflection and rotation.** Headings run over the grid `φr = 0:0.1π:2π`: 21 values, with both
  0 and $2\pi$ included. For each heading $\varphi$ the kernel arrays are sampled at $(-x, -y)$
  and evaluated at $\mathbf R(-\varphi)(x, y)$.
- **FFT evaluation.** The field and the kernels are sampled on the same grid: spacing 0.05 on
  $[-20, 20]^2$, or 801 × 801 points. The code calls `fftconvolve` from `scipy.signal`
  through PyCall, with `mode="same"`. This gives a linear (zero-padded, not periodic)
  convolution; multiplied by the cell area `dx*dy`, it approximates the integrals.
- **Precomputation.** `fft_convoluted_field` repeats this for every heading and stacks the
  results into two arrays of 801 × 801 × 21 values, one for $R + L$ and one for $R - L$. This
  costs two FFT convolutions per heading, paid once per field and radius.
- **Interpolation during integration.** Each array becomes a cubic B-spline in
  $(x, y, \varphi)$: `BSpline(Cubic(Line(OnCell())))`, scaled to the grid, with periodic
  extrapolation. The heading is wrapped into $[0, 2\pi)$ before each lookup.

  `ODE_solver_conv.jl` evaluates both interpolants at the walker's $(x, y, \varphi)$ in every
  call of the right-hand side. The kernel fields enter the integration only through these
  lookups.
- **Equations of motion.** The state is $(x, y, v_x, v_y, \varphi)$, with
  $\dot v_x = -\alpha v_y$, $\dot v_y = \alpha v_x$, $\dot\varphi = \alpha$ and
  $\alpha = -A (R - L)/(R + L + T_0)$. The rate can optionally be capped at `alpha_max`.

  Integration works as for the other solvers (see [Integrating the walkers](#integrating-the-walkers)):
  one `SDEProblem` per walker, the default algorithm, and a `DiscreteCallback` that stops the
  walker at the box edge.
- **Checks.** Two functions compute reference values at a single point by adaptive cubature
  (`HCubature`):
  - `integrate_with_kernel` computes the kernel integrals over the whole box;
  - `integrated_pheromone` computes the sharp-sector integrals.

  The driver compares the first with the FFT result at one random point.
- **Cost.** Without the precomputation, every evaluation of the right-hand side would need two
  two-dimensional integrals; with it, it needs two interpolations.

  This pays off only for a field that does not change in time. A changing field would need new
  convolutions at every step.

### Recorded accuracy check of the FFT tables

The first version of the method, in `exploratory/kernel_steering_pipeline/`, uses the same
kernels ($a = 20$, $r = 1$), the same FFT convolution and the same interpolation, with the tables
cached per field. Its notebook records two comparisons with `integrate_with_kernel` for random
fields on $[-10, 10]^2$, with tables at spacing 0.1 and $\Delta\varphi = 0.1\pi$
(201 × 201 × 21 values):

| Point | $R + L$ | $R - L$ | $(R - L)/(R + L)$ |
|---|---|---|---|
| interior, (−3.499, 5.890) | 5.9 × 10⁻⁷ | 2.3 × 10⁻⁵ | 2.2 × 10⁻⁵ |
| 0.62 from the edge, facing it, (−9.385, −2.683) | 7.8 × 10⁻² | 8.3 × 10⁻³ | 6.5 × 10⁻² |

*Relative difference between the interpolated FFT table and direct cubature.*

The full values are in the [pipeline README](../exploratory/kernel_steering_pipeline/README.md#recorded-accuracy-check).
This is a limited spot check, not a convergence study in the grid spacing, the heading step or
the kernel sharpness. Both sides use the same smoothed kernel, so the check measures the
discretisation and interpolation error of the tables, not the difference from the sharp
sectors. The cause of the larger difference near the edge was not investigated.

**Timing.** The direct cubature took 4.93 s and 2.50 s per point. Building the tables took
about 11 s and 9 s per field: two FFT convolutions for each of 21 headings. In the final version
the 801 × 801 × 21 tables and their interpolants took 150 s (`conv.ipynb`). The time to evaluate
the interpolated tables was not measured; the timer in the check covers only the print
statement after the evaluation. No speed-up per evaluation and no end-to-end comparison of
simulation times can be derived from the record.

## Scintillation index

`analysis/radial_scintillation/` computes $S(r)$ for walkers released at the origin, in three steps:

1. `ensemble_average.jl` reads the occupancy histogram of every run in a group and writes the
   ensemble mean $\langle I\rangle$ and mean square $\langle I^2\rangle$.
2. `scintillation.jl` interpolates both as piecewise-constant functions on
   $[-40, 40]^2$ (500 bins) and averages them over circles of radius $r$ by adaptive quadrature.
3. $S(r)$ is the ratio of the circle-averaged $\langle I^2\rangle$ to the square of the
   circle-averaged $\langle I\rangle$, minus 1, for $r = 0.1, 0.2, \dots, 40$.

The scripts do not read the output of the ensemble driver as it is provided. The histograms
need its point-source entry point, which the driver's main block does not call, and the
domain and bin count fixed in the scripts must match the run; see the
[folder README](../analysis/radial_scintillation/README.md#use-with-the-ensemble-driver).

The kernel-steering pipeline in `exploratory/` estimates a polar index from kernel density
estimates instead of histograms. The plane-wave index $S(x)$ of thesis Ch. 6 was computed by code
that is not available.

## Validation of the stochastic integration

`validation/pure_diffusion/pure_diffusion_test.jl` is the analytical validation setup of thesis
Appendix C. It integrates $\mathrm dx = \sqrt{2D}\thinspace\mathrm dW$ with the same `SDEProblem`
and `solve` calls as the walker solvers. A `DiscreteCallback` ends a path that leaves $[0, L]$,
so that the binned occupancy can be compared with the analytic density for absorbing walls. The
callback was originally passed under a keyword that `SDEProblem` does not recognise; it is now
passed as `callback`. The corrected script has not been run, and it is not claimed to reproduce
thesis Fig. C.1.

## Correlation radius

`analysis/correlation_radius/correlation_radius_vdot.jl` computes $r_c$ in four steps:

1. It generates a spike field and computes $f = c_y/(c+T_0)$, with $c_y$ from a spectral
   derivative (`grad_fourier_arr`).
2. It computes the autocorrelation of $f$ by FFT (`get_correlation`) and averages it over
   `avg_over = 10` fields (`vdot_radius`).
3. It interpolates the mean autocorrelation and integrates $C_f(x, 0)$ over the unit box with
   adaptive quadrature (`quadgk`).
4. It returns the square root of half that integral.

`analysis/correlation_radius/correlation_radius_study.ipynb` applies the same estimator over a
grid of $m$, $T_0$ and $l_c$ and plots the results and $C_f(0)$. It takes $l_c$ in physical units
($l = l_c/(2\cdot\text{domain})$ on the unit box) and returns $\sqrt{\text{domain}}$ times the
value of step 4. Its data files are not included.

**Theoretical conversion.** The returned value $R$ is in unit-box units: it is half of the
two-sided integral, with the derivative taken per unit-box length. The thesis defines $r_c$ by
the two-sided integral in physical units, on a box of side $2\cdot\text{domain} = 200$.
Converting gives $r_c = R/\sqrt{\text{domain}} = R/10$. This conversion follows from the
definitions alone; the script was not rerun to confirm it.

**Saved arrays: origin and convention not recorded.** The comparisons below are ratios of saved
numbers; neither involves running code. They record what the saved files show and do not
decide which convention the saved arrays use; that question is left open.

- **Saved study array vs thesis convention.** The array `rc_plot.jld2`, written by the
  correlation-radius study notebook (the data behind thesis Fig. 5.5, not included), is
  8.6–10.9 times the stored thesis-convention table at equal $(l_c, m, T_0)$. The median
  ratio is 9.9 over 48 entries. This matches the factor $\sqrt{\text{domain}} = 10$ if the
  array holds the script's value. The notebook in its present form, however, returns
  $\sqrt{\text{domain}}$ times that value, for which a ratio near 100 would be expected. Which
  code produced the array is not recorded, so the comparison neither confirms nor contradicts
  the conversion. Each value is estimated from a small number of random fields.
- **Two thesis-convention tables.** The stored tables in `analysis/velocity_variance/` and
  `analysis/noise_suppression/` are separate estimates in the thesis convention. At
  $l_c = 1, 2$ they agree to within −5 % to +9 %.

**Origin of the stored tables.** Which version of the r_c code produced them is not
recorded; the project used more than one convention. Thesis
Fig. 5.5, which is not reproduced here, uses a different convention from the scaling analysis.
The stored tables are, however, consistent with $\mathrm d\langle v_y^2\rangle/\mathrm dt = A^2 r_c^2$
(see the README).

## Cached workflows

- **Kernel tables.** The kernel-steering pipeline stores the field and its FFT tables in one
  JLD2 file per task, under the field seed. Later runs reload and interpolate them instead of
  recomputing the convolutions, and each run is stored under its own group.
- **Ensembles.** The random-field jobs integrate walkers in batches, add each batch to a
  histogram or to running sums, and free memory before the next batch. Aggregation scripts then
  reduce the per-job files to small tables, which the analysis notebooks read.

## High-performance computing

- **Cluster and submission.** The production runs used a Sun Grid Engine cluster.
  `hpc/submit_parameter_sweep.py` loops over field seeds, repeats and the $(m, l_c, A, T_0)$
  grid and submits one `qsub` job per combination. Each job is one independent Julia
  process (an embarrassingly parallel layout).
- **Resubmission and aggregation.** `hpc/resubmit_missing_runs.py` lists jobs whose output file
  is missing. `hpc/aggregate_vy_statistics.jl` reduces the per-job files to one table.
- **Placeholder.** The cluster queue name is replaced by `QUEUE_NAME`, which must be set to a
  queue of the user's scheduler before submission.
- **Paths.** Scripts expect to be started from the repository root and write to
  `./data/data_files/`, which is listed in `.gitignore`.

No timings, memory figures or cluster sizes were recorded, so none are given here.

## Analysis notebooks

The four notebooks of the thesis analysis are Julia (IJulia) notebooks. Their stored outputs
were removed during curation; the code cells are as written. Each loads the JLD2 files in its own folder, and the layout of
every array is in the folder's `descriptions.txt`.

The field-statistics and correlation-study notebooks and the exploratory notebooks keep their
stored outputs, apart from a few outputs that showed local file paths.

`lens_diffusion.ipynb` also needs `hist.jld2` (56 MB of lens and ridge histograms), which was
left out because of its size.

`scaling_law.ipynb` loads the $r_c$ table `rc.jld2` from its own folder. This data file name is
the only change to notebook code; it is marked with a comment and explained in
[research_notes.md](research_notes.md#curation-changes).
