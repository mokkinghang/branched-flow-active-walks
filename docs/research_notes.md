# Research notes

Computational research on branched flows in active random walks, conducted at the Max Planck
Institute for Dynamics and Self-Organization (MPI-DS). The project formed the basis of an MSc
thesis in physics and a subsequent publication in Physical Review Research (2023).

This repository contains **selected research implementations** with their aggregated results. It
is not a complete reproduction package for the thesis or the published paper. The scientific
implementations originate from the research project. The repository was curated and documented
in 2026.

## Research context and contributions

The research was supervised by Dr. Ragnar Fleischmann (MPI-DS) and developed through ongoing
scientific discussion and collaboration between supervisor and author.

- **Thesis supervisor:** provided the fundamental theoretical foundations, physical insight and
  research direction, and introduced the concept of the correlation radius.
- **Author** (K. H. Mok): developed mathematical models, performed analytical derivations,
  investigated alternative formulations and refined the models through numerical experimentation.
  Developed the numerical algorithms and the scientific software in this repository, ran the
  simulations and performed the statistical analyses.

The published paper (Phys. Rev. Research 5, 043299, 2023) is joint work. It extends the thesis
with pheromone deposition and trail formation. Its noise-suppression figures and its
trail-formation section use simulations that are not in this repository. This repository
follows the **thesis** implementation and conventions.

## Components

| Folder | Scientific purpose | Configuration |
|---|---|---|
| `simulations/lens_and_ridge/` | density of initially parallel walkers behind a Gaussian lens or ridge (thesis Ch. 4) | analytic field; walkers stop at the box boundary; rotational noise $\gamma_2$ |
| `simulations/caustics/` | stability matrix and first-caustic detection; reduced equation on the lens axis | plane-wave caustic condition, root-finding callback |
| `simulations/random_fields/` | correlated random pheromone fields; field-generation driver for the ensembles | spike convolution (thesis method); the driver writes smoothed-noise fields, not the thesis spike fields; random-phase synthesis as an alternative generator, not used for thesis results |
| `simulations/random_field_ensembles/` | walker ensembles in one random field; ⟨v_y²⟩(t) output (thesis Ch. 5) | periodic field, no stopping boundary, 10⁵ walkers per job in batches |
| `simulations/finite_radius/` | finite detection radius $r > 0$: left/right sensing integrals as FFT convolutions with rotated kernels (thesis Appendix A; comparison in Ch. 4) | analytic ridge or lens; kernel fields precomputed for 21 headings and interpolated; separate from the local-limit solvers |
| `hpc/` | parameter sweep, resubmission of missing jobs, aggregation | Sun Grid Engine; one job per (seed, repeat, m, l_c, A, T₀) |
| `analysis/correlation_radius/` | correlation radius $r_c$ of the transverse force: script and parameter-study notebook | FFT autocorrelation over 10 fields; the script returns unit-box units, the notebook multiplies by $\sqrt{\text{domain}}$; the conversion and the open question of the saved arrays are in [numerical_methods.md](numerical_methods.md#correlation-radius) |
| `analysis/field_statistics/` | mean and variance of the spike fields; calibration to a prescribed mean and variance | unit box, $l_c = 0.01$, 2048² grid; stored outputs kept |
| `analysis/radial_scintillation/` | ensemble averages of run histograms and the radial scintillation index $S(r)$ | point-source runs; domain 40, 500 bins |
| `analysis/` thesis notebooks | analysis and plotting of the aggregated results (lens focusing, velocity variance, first-caustic scaling, noise suppression) | Julia (IJulia), stored outputs removed |
| `validation/pure_diffusion/` | analytical validation setup of thesis Appendix C: free diffusion between absorbing walls tests the SDE integration | callback keyword corrected; the corrected script has not been rerun |
| `exploratory/` | earlier models, alternative numerical methods and preliminary studies; some informed the thesis or appear in it | see [exploratory/README.md](../exploratory/README.md); stored outputs kept |

**Two solver variants.** `ODE_solver_reduced.jl` exists in two configurations with the same
equations of motion. The lens/ridge variant stops walkers at the box boundary and has the
interface expected by `lens_density_simulation.jl`. The random-field variant has no stopping
callback, lets walkers move through the periodically extended field, wraps $y$ in the density
histogram, and takes its gradient function from the driver. Each driver is kept with the
variant it was written for.

**Shared I/O helper.** All scripts use `simulations/common/save_data.jl` for JSON and JLD2
files. Its `read_data_from_jld2` takes an optional `key`, and `save_dict_to_jld2` writes several
arrays to one file; the correlation-radius and aggregation scripts rely on these.

## Figures

All seven figures are original thesis figures, not regenerated. The Mermaid workflow diagram in
the README is the only diagram drawn for the repository.

| File | Thesis figure | Shows |
|---|---|---|
| `fig4-2_branched_flow_first_caustics.png` | 4.2 | branched flow and first caustics, plane wave and point source |
| `fig4-11_lens_caustics_on_density.png` | 4.11 | caustic positions on the density behind a Gaussian lens |
| `fig4-14_lens_focus_rotational_noise.png` | 4.14 | lens density for increasing rotational noise |
| `fig5-2_spike_convolution_fields.png` | 5.2 | spike-convolution fields for four values of m* |
| `fig5-6_velocity_variance_growth.png` | 5.6 | scaled growth rate of ⟨v_y²⟩ |
| `fig5-9_first_caustic_scaling_collapse.png` | 5.9 | collapse of first-caustic distances |
| `fig6-9_noise_suppression_collapse.png` | 6.9 | collapse of noise suppression for both noise types |

\* The thesis caption of Fig. 5.2 lists "m = 0.5, 0.1, 1.0, 10.0". The panels themselves are
labelled m = 0.5, 1, 5, 10.

The notebooks contain the plotting code for Figs. 5.6, 5.9 and 6.9. The simulation code behind
Figs. 4.2 and 6.9 is not part of the repository (see [Limitations](#limitations)).

## Data

**Included.** Small aggregated results written by the analysis, as JLD2 files (HDF5-based; key
`"data"` unless stated in each folder's `descriptions.txt`):

| Folder | Content | Size |
|---|---|---|
| `analysis/lens_focusing/` | focus index of the noise-free lens | < 1 KB |
| `analysis/velocity_variance/` | ⟨v_y²⟩(t) on the 336-point grid, r_c table, parameters | ≈ 4 MB |
| `analysis/first_caustic_scaling/` | mean first-caustic distance, r_c table, parameters | small |
| `analysis/noise_suppression/` | peak scintillation values and positions for both noise types, r_c table, parameters | small |

**Not included:**

- `hist.jld2` (56 MB): lens and ridge histograms behind Fig. 4.14, needed by
  `lens_diffusion.ipynb`. Left out because of its size.
- An auxiliary array from the Ch. 6 data that no notebook reads and no description explains.
- Raw per-job simulation output.
- The arrays written by the correlation-radius study notebook (`rc_plot.jld2`,
  `rc_plot_2.jld2`, `C0.jld2`).

## Limitations

**Components that are not available.** The following parts of the thesis have no code in this
repository, and none was rewritten:

- the driver that computed first caustics in random fields (thesis Fig. 4.2; the data of
  Figs. 5.8–5.9), including the point-source caustic condition;
- translational noise ($\gamma_1$) in the walker dynamics;
- the scintillation-index simulations and peak detection of thesis Ch. 6 (the plane-wave index
  $S(x)$); the radial index $S(r)$ for point sources is included;
- the driver that generated the spike fields of the thesis runs. The included driver
  `generate_field.jl` writes the same files for a smoothed-noise field;
- a package environment file.

**Execution status.** The scripts and notebooks were checked for syntax only. They were not run
during curation, and running them with current package versions may need adjustments.

**Known issues in the code.** These were documented rather than changed, so the code is the
research code as used.

*Simulations*

- `lens_density_simulation.jl` starts walkers on $y \in [-\text{domain}/2, \text{domain}/2]$.
  The thesis histograms correspond to starts over the full $y$ range, so this file is not the
  exact configuration of the final lens runs.
- In `ODE_solver_caustics.jl` only the caustic callback is active; the wall callback is
  commented out of the `CallbackSet`. A ray that never meets a caustic runs to the end of the
  time span.
- `caustic_plotter.jl` re-reads the saved command-line arguments in a different order from
  `caustic_finder.jl`. It also compares an integer-parsed argument with strings, and one print
  statement uses an undefined variable on a branch that is never reached.
- `random_field_simulation.jl`: `diff_mode = "fourier"` calls `fourier_derivative_func`, which
  is not defined in this repository.
- In both `ODE_solver_reduced.jl` variants the `newtonian` option is not usable. In the
  random-field variant the periodic wrap of $y$ in the density histogram is off by one bin at
  the edges.
- `simulations/finite_radius/`:
  - The noise term acts separately on $v_x$, $v_y$ and $\varphi$, so for `D2 > 0` the speed
    is not conserved; the driver uses `D2 = 0`.
  - The Maxwell-speed option and `produce_freq_plot` use undefined names.
  - The notebook's last saved parameters differ from those of thesis Figs. 4.5–4.7, and
    the configuration used for those figures is not recorded.
- `random_potential_methods.jl`:
  - `generate_potential()` calls a random-phase field module written by the thesis
    supervisor (`randpot.jl`), which is not included.
  - `generate_potential_3()` fixes $N_p = l_c^{-2}$ and $w = 1$ ($m = 1$).
- `generate_field.jl` calls `generate_potential_2()` (smoothed white noise) and expects the
  run folder to exist.

*Validation*

- `pure_diffusion_test.jl` starts every path at $x = 0$, on the absorbing wall, and counts
  positions outside $[0, L]$ in the edge bins. `simulate_2d` is defined but not called.

*HPC scripts*

- `aggregate_vy_statistics.jl` stops with an error if any expected job file is missing. The
  file-existence check is commented out.
- In `submit_parameter_sweep.py` part of the A list is commented out. In
  `resubmit_missing_runs.py` the submission line is commented out.

*Analysis*

- `radial_scintillation/`: the averaging calls in `ensemble_average.jl` are commented out, so
  the averaged files must exist or the calls be enabled; every `.jld2` file of the group folder
  except the field is read under the key `"data"`; domain, bins and the noise list are fixed in
  the scripts.
- `field_statistics.ipynb`: run out of order over several sessions; the stored calibrated
  variance was not recorded for the target case, and one calibrated field at $l_c = 0.1$ has
  variance 10.2 for a target of 3; the unused `theoretical_mean` is too large by $2\pi$.
- `correlation_radius_study.ipynb`: one plotting cell uses an undefined variable
  (`mean_corr_arrs_m`), and the legend labels give $l_c$ multiplied by 200. Its return
  convention differs from the script; see [numerical_methods.md](numerical_methods.md#correlation-radius).
  The data files it writes (`rc_plot.jld2`, `rc_plot_2.jld2`, `C0.jld2`) are not included.

- `scaling_law.ipynb`: two cells near the top use variables that are defined further down.
  The comment on the r_c line gives its dimensions as (m, T0, lc); the indexing and
  `descriptions.txt` use (m, T0, w).
- `lens_diffusion.ipynb`: the panel labelled $\rho_{sub}(x, y_f)$ plots the ridge density, not
  the subtracted density. The notebook covers the density profiles only; the smoothing and
  peak fits of thesis Sec. 4.6 are not in it.
- `scintillation_scaling.ipynb`:
  - The suppression constant 3.8, the factor 0.8 and the slope 1.228 are typed-in constants,
    not fits.
  - The `Sx0_arr_*` arrays are "adjusted by the bin size for different values of l_c" (see
    `descriptions.txt`). The code for that adjustment is not included.

*Exploratory code*

Known defects of each group are listed in [exploratory/README.md](../exploratory/README.md)
and in the folder READMEs. They include a sensing heading that is never updated in the discrete
model, a possibly transposed field plot in the Newtonian baseline, a sign error in a
linearisation note of the ridge study, and unresolved dependencies of the Cartesian
scintillation functions.

**Correlation radius.** Two questions are kept apart. The conversion of the script's
unit-box value to the thesis definition follows from the definitions, $r_c = R/10$, and was not
confirmed by a rerun. Which code and convention produced the saved study array and the stored
$r_c$ tables is not recorded and is left open; see
[numerical_methods.md](numerical_methods.md#correlation-radius).

**Conventions.** The thesis and the paper use different units, field normalisations and noise
constants. This repository follows the thesis.

## Curation changes

The 2026 curation selected files, organised them by purpose and documented them. The
algorithms and numerical constants were not changed. Defects in the simulation and analysis
logic are documented, not fixed, with one exception: the callback keyword in the pure-diffusion
test, listed below. Specifically:

- descriptive comment headers were added to the scripts, and files were given descriptive
  names in the current folder layout;
- interpreter lines with cluster-specific paths were replaced by `#!/usr/bin/env julia` /
  `python3` (removed from the included-only helper), and one commented-out cluster path was
  removed;
- `include(...)` paths and the script path in the two submission scripts were updated to the
  folder layout, and the cluster queue name was replaced by the placeholder `QUEUE_NAME`;
- stored outputs and execution counts were removed from the four thesis analysis notebooks
  and the finite-radius driver. The other notebooks keep their outputs; eight outputs
  that showed local file paths (animation messages and plotting warnings) were removed from
  three exploratory notebooks;
- in `exploratory/ridge_dynamics/` the `include(...)` paths of the two notebooks point to the
  shared files in `simulations/`, and one dated heading line in `ridge_launch_angles.ipynb` was
  replaced by "Notes:";
- `src/Scintillation (unfinished).jl` of the kernel-steering pipeline was renamed
  `src/scintillation_kde.jl`, and its `include` line updated;
- one correctness correction: in `validation/pure_diffusion/pure_diffusion_test.jl` the
  callback keyword `cb=cb`, which `SDEProblem` does not recognise, was changed to
  `callback=cb` in the two `SDEProblem` calls. The corrected script has not been run, and it is
  not claimed to reproduce thesis Fig. C.1;
- two packaging errors were corrected, each marked in the file:
  - in `analysis/first_caustic_scaling/scaling_law.ipynb` the r_c data file name
    `rc_scaling_law.jld2`, which is not part of the data, was replaced by `rc.jld2` from the same
    folder; its shape (m, T₀, w) = (21, 7, 2) matches the notebook's indexing, and with it the
    notebook's stored result for $a$ is reproduced;
  - in `analysis/lens_focusing/descriptions.txt` the lens centre was corrected from x = 30 to
    x = −30, as stated in thesis Secs. 4.4–4.6 and in the driver's example call.

Data files and figures are byte-for-byte copies. So are the Mathematica notebook and the four
notebooks added with their outputs and without edits (field statistics, correlation-radius
study, kernel-steering driver, symbolic Jacobian). No scientific code was written during the curation.

Correspondence, personal and administrative documents, third-party publications and figures,
material authored by others, and redundant versions of the code are not part of this
repository. Selected earlier implementations are kept in `exploratory/`.
