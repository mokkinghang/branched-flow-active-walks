# Kernel-steering pipeline

Continuous steering by non-local sensing in a Gaussian random field, organised as a cached
workflow of tasks, subtasks and runs. The sensing integrals $R + L$ and $R - L$ are precomputed
once per field by FFT convolution with smoothed quarter-disc kernels, for every heading on a
grid, and stored with the field. This is the first version of the method in
[`simulations/finite_radius/`](../../simulations/finite_radius/README.md), with the same kernel
construction ($a = 20$, $r = 1$, `scipy.signal.fftconvolve`, cubic B-spline interpolation in
$(x, y, \varphi)$).

## Model

State $(x, y, v_x, v_y, \varphi)$ at constant speed. The turning rate is

$$
\alpha = A \frac{R - L}{(R + L)^{\beta}}\quad\text{if } R + L > T_0,\qquad \alpha = 0 \text{ otherwise},
$$

optionally capped at `α_max`, and the velocity rotates with $\dot\varphi = -\alpha$. Walkers stop
within $r$ of the domain edge. For $\beta = 1$ this is the Weber law of the thesis, with the
threshold acting as a cut-off instead of entering the denominator.

## Cached workflow

| Step | Function (`script/random_potential_tasks.jl`) | Stored in `data/random_potential_simulation/<task>/simulation_data.jld2` |
|---|---|---|
| task | `start_rp_task(domain, rho, fourier_interval)` | task parameters |
| subtask | `start_rp_subtask(task, seed, dx, dy, dφ)` | field for one seed; FFT tables $R \pm L$ on the $(x, y, \varphi)$ grid |
| reload | `load_rp_subtask(task, seed)` | builds the interpolants `plus_func`, `minus_func` from the cache |
| run | `run_rp_simulation(task, seed, n; ...)` | walker trajectories under `seed/Run k` |
| analysis | `script/data_analysis.jl` | densities (kernel density estimate), polar scintillation index |

`kernel_steering_main.ipynb` runs these steps from this folder and keeps its stored outputs.
Each new walker run reuses the cached tables, so the convolutions are computed once per field.

## Recorded accuracy check

`check_convoluted_field_accuracy` compares the interpolated FFT tables with a direct adaptive
cubature (`HCubature`) of the same smoothed kernels over the whole box, at one random point and
heading. The notebook records two such checks. The setup is a field on $[-10, 10]^2$ with
correlation length 1, sampled for the tables at spacing 0.1 and $\Delta\varphi = 0.1\pi$
(201 × 201 × 21 values), and $r = 1$.

| Field seed | Point, heading | Quantity | Direct cubature | FFT table | Relative difference |
|---|---|---|---|---|---|
| 1 | (−3.499, 5.890), 310.6° | $R + L$ | 0.03719820804 | 0.03719822993 | 5.9 × 10⁻⁷ |
| | | $R - L$ | 0.00624814568 | 0.00624828753 | 2.3 × 10⁻⁵ |
| | | $(R - L)/(R + L)$ | 0.167969 | 0.167973 | 2.2 × 10⁻⁵ |
| 2 | (−9.385, −2.683), 206.6° | $R + L$ | 0.02411293978 | 0.02600235720 | 7.8 × 10⁻² |
| | | $R - L$ | −0.01789594985 | −0.01804479473 | 8.3 × 10⁻³ |
| | | $(R - L)/(R + L)$ | −0.742 | −0.694 | 6.5 × 10⁻² |

At the interior point the two methods agree to about $10^{-5}$ or better. The second point lies
0.62 from the edge of the box, closer than the detection radius, with the walker facing that
edge; there the table differs from the cubature by up to 8 %. The cause of the edge difference
was not investigated.

This is a **limited spot check** at two points of two fields. It is not a convergence study in
the grid spacing, the heading step or the kernel sharpness. It also compares two evaluations of
the same smoothed kernel, not the kernel with the sharp sectors of the model.

**Recorded times.** The direct cubature took 4.93 s and 2.50 s per point (Julia `@time`; the
first value may include compilation). Building the tables, two FFT convolutions for each of the
21 headings, took about 11 s and 9 s per field (progress-meter time). **The time to evaluate the
interpolated tables was not measured**: the second `@time` in the check measures only the
`println` that follows the evaluation. The record therefore gives no speed-up factor per
evaluation and no end-to-end comparison of simulation times.

## Files

| File | Role |
|---|---|
| `kernel_steering_main.ipynb` | driver: task, subtasks for two seeds, accuracy checks, runs, densities, scintillation plots |
| `script/random_potential_tasks.jl` | task, subtask and run management; accuracy check |
| `script/data_analysis.jl` | densities and polar scintillation index of stored runs |
| `src/integrations_and_kernels.jl` | kernels, FFT tables, interpolation, direct cubature |
| `src/ODE_solver.jl` | walker equations and integration |
| `src/random_potential.jl` | field generation call, field interpolation |
| `src/custom_potential.jl` | simple test fields |
| `src/scintillation_kde.jl` | polar scintillation index from a kernel density estimate (left unfinished) |
| `src/generate_random_potential.py` | Gaussian random field by random-phase synthesis, read from and written to the task folder |

## Known issues

- The noise acts separately on $v_x$, $v_y$ and $\varphi$, so for nonzero noise the speed is not
  conserved and $\varphi$ drifts from the velocity direction.
- Densities and $S(r)$ come from kernel density estimates, and the bandwidth sets the
  small-scale fluctuations. The polar index here is not the estimator of
  [`analysis/radial_scintillation/`](../../analysis/radial_scintillation/README.md).
- The last two functions of `src/scintillation_kde.jl` call names that are not defined.
- The field generator sets the amplitude `V0 = domain * fourier_interval / 1000`.
- All paths are relative to this folder; the notebook must be started here.
- Not run during curation; the notebook records Julia 1.2.
