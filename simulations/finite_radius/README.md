# Finite detection radius: the kernel method

The scaling-law simulations in this repository use the local limit $r \to 0$ of the steering
law, in which a walker responds only to the field and its gradient at its own position. This
folder holds the separate implementation for a **finite detection radius** $r > 0$, the kernel
method of thesis Appendix A.

The method keeps the left and right sensing integrals $L$ and $R$. It writes them as
convolutions of the field with rotated kernels, computes these once by FFT on a grid of
headings, and interpolates them while the walkers are integrated. The thesis uses it in Ch. 4 to
compare rays crossing a Gaussian ridge and a lens at $r = 1$ with the $r \to 0$ model (thesis
Figs. 4.5–4.7).

- Model and derivation:
  [mathematical_model.md, section 2](../../docs/mathematical_model.md#2-finite-detection-radius-the-kernel-method)
- Numerical implementation:
  [numerical_methods.md](../../docs/numerical_methods.md#finite-detection-radius-kernel-fields-by-fft)
- Recorded accuracy check of the first version:
  [numerical_methods.md](../../docs/numerical_methods.md#recorded-accuracy-check-of-the-fft-tables)

## Files

| File | Role |
|---|---|
| `conv.ipynb` | driver: parameters, field, precomputation, check against direct quadrature at one point, walker integration, plots |
| `integrations_and_kernels.jl` | kernels, rotation, FFT convolution and the interpolated fields $R + L$ and $R - L$; direct-quadrature checks |
| `ODE_solver_conv.jl` | equations of motion with the interpolated fields; walker integration, density histogram, plots |
| `random_potential.jl` | interpolation settings (`inter`) used by the interpolants; gridded-field helpers |

The code is kept apart from the local-limit solvers in `../lens_and_ridge/` and
`../random_field_ensembles/`; the two models share no solver code.

## How the parts fit together

1. **Setup (`conv.ipynb`).** The driver defines:
   - the field `v(x, y)`: a Gaussian ridge, or a lens via `snd`;
   - the grid `xr`, `yr` with spacing 0.05 on $[-20, 20]$;
   - the heading grid `φr = 0:0.1π:2π`;
   - the step sharpness `a = 20` and the detection radius `r = 1`.
2. **Precomputation (`fft_convoluted_field(v, r)`).** For each heading, this computes the two
   convolutions that give $R + L$ and $R - L$ on the grid. It returns the interpolants
   `plus_func(x, y, φ)` and `minus_func(x, y, φ)`.
3. **Integration (`ode_solver`).** The solver integrates each walker. At every evaluation of
   the right-hand side it reads the turning rate $\alpha = -A (R - L)/(R + L + T_0)$ from the
   interpolants at the walker's position and heading.

## Running

**Requirements:**
- Julia with DifferentialEquations, ForwardDiff, Interpolations, HCubature, Distributions,
  DelimitedFiles, FileIO, JLD2, ProgressMeter, Plots and PyCall;
- a Python installation with SciPy, for `scipy.signal.fftconvolve`.

**Use:** open the notebook in this folder. It writes plots and a parameter file to
`./data/lens_convolution/`.

**Status:** the notebook records Julia 1.4. During curation the files were checked for syntax
only and not run.

The notebook's last saved parameters describe a narrow ridge: width 0.1 and height 0.05 at
$x = -10$, with $A = 2$, $T_0 = 0.001$ and 11 parallel rays. These differ from the parameters of
thesis Figs. 4.5–4.7 ($A = 1$, $T_0 = 0.05$). The exact configuration used for those figures is
not recorded.

## Limitations

- **Smoothed kernels.** The step function and $|K|$ are replaced by smooth versions with
  sharpness `a = 20`.
- **Grid edges.** The convolution treats the field outside the grid as zero, so walkers near
  the edge sense a truncated field. Walkers stop at $|x| \ge 20$ or $|y| \ge 20$.
- **Memory.** Each precomputed field has 801 × 801 × 21 values, about 108 MB in double
  precision (computed from the grid sizes), plus the interpolation coefficients.
- **Noise.** It acts separately on $v_x$, $v_y$ and $\varphi$. For `D2 > 0` the speed is
  therefore not conserved, and the heading drifts away from the velocity direction. The
  driver uses `D2 = 0`.
- **Accuracy and speed.** The driver compares the FFT result with direct quadrature at one
  random point. In its last recorded run that point lay where the field is negligible (both
  values below $10^{-17}$), so the check carried no accuracy information; building the
  801 × 801 × 21 tables and their interpolants took 150 s. The first version of the method
  (`exploratory/kernel_steering_pipeline/`) records two informative checks: relative
  differences of about $10^{-5}$ or less at an interior point and up to 8 % at a point 0.62
  from the box edge. These are limited spot checks, not a convergence study. The time to
  evaluate the tables was not measured separately from printing and first-call compilation, so
  no speed-up is quoted.
- **Unused options.** The Maxwell-speed option and `produce_freq_plot` use names that the
  driver does not define. `generate_potential` and `load_potential` in `random_potential.jl`
  call a generator script that is not in this folder.
