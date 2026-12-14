# Exploratory implementations

Earlier models, alternative numerical methods and preliminary studies from the research
project, kept to show how the model developed. Some of them informed the thesis or appear in it:
the Mathematica phase portrait is thesis Fig. 4.3, and the kernel-steering pipeline is the first
version of the finite-radius method of thesis Appendix A. They were **not run during curation**.
The algorithms are unchanged; known defects are listed here and in each folder rather than
fixed. Notebooks keep their stored outputs, except for a few outputs that showed local file
paths.

## From a discrete rule to the local dynamical system

1. **Discrete turning rule** ([`discrete_turning_model/`](discrete_turning_model/README.md)).
   Walkers move straight and, at fixed intervals, turn by
   $\alpha = A(L - R)(L + R)^{-\beta}$, capped at $\alpha_{max}$, with $L$ and $R$ integrated
   over the two quarter discs ahead of the walker.
2. **Newtonian baseline** ([`newtonian_baseline/`](newtonian_baseline/README.md)). Particles
   accelerated by the field gradient, $\dot{\mathbf v} = -\nabla c$: the passive, Hamiltonian
   reference case.
3. **Continuous non-local steering** ([`kernel_steering_pipeline/`](kernel_steering_pipeline/README.md)).
   The turning becomes a continuous rate driven by smoothed sensing kernels. The sensing
   integrals are precomputed by FFT for every heading and cached with the field, the first
   version of the method in [`simulations/finite_radius/`](../simulations/finite_radius/README.md).
4. **Local limit and its analysis** ([`ridge_dynamics/`](ridge_dynamics/README.md),
   [`symbolic_jacobian/`](symbolic_jacobian/jacobian_reduced_model.ipynb)). For a small detection
   radius the rate depends only on the field and its gradient. Ridge notebooks, a phase portrait
   and a symbolic Jacobian study the reduced $(x, \theta)$ system that underlies the lens and
   caustic analysis of thesis Ch. 4.

The model of the thesis simulations is described in
[docs/mathematical_model.md](../docs/mathematical_model.md).

## Contents

| Folder | Content | Language |
|---|---|---|
| `discrete_turning_model/` | discrete turning rule with sector integrals; Gaussian random field | Julia notebook, Python generator |
| `newtonian_baseline/` | particles in the gradient of a random field; densities and heat maps | Julia notebook, Python generator |
| `kernel_steering_pipeline/` | continuous steering with FFT sensing tables; cached tasks, runs and analysis; recorded accuracy check of the tables | Julia scripts and notebook, Python generator |
| `ridge_dynamics/` | walkers launched across a Gaussian ridge; offsets and launch angles; Mathematica phase portrait (thesis Fig. 4.3) | Julia notebooks, Mathematica |
| `symbolic_jacobian/` | Jacobian of the walker flow and of the reduced ridge system with SymPy | Python notebook |
| `field_correlation_length/` | correlation length of the spike field itself as a function of the spike number | Julia script |
| `cartesian_scintillation/` | early functions for the scintillation index $S(x)$ across a plane wave | Julia script |

## Notes on two single-file groups

**`symbolic_jacobian/jacobian_reduced_model.ipynb`.** Computes the Jacobian of
$(v\cos\theta, v\sin\theta, \dot\theta)$ and stores the $3\times3$ result as LaTeX. It then
replaces the system by the reduced ridge system $(\dot x, \dot\theta) = (v\cos\theta, -B(x)\sin\theta)$
and solves $f'' = Cf$. Known issues: the turning term has the opposite sign to the solvers;
the stored eigenvalue output belongs to the earlier $3\times3$ matrix, not to the displayed
$2\times2$ one (the cells were run out of order).

**`cartesian_scintillation/scintillation_cartesian.jl`.** The only available code for the
index $S(x) = \langle I^2\rangle_y/\langle I\rangle_y^2 - 1$, averaged over $y$ at fixed $x$. It
is **not** the pipeline behind the thesis Ch. 6 results, which is not available. It cannot run on
its own: its `include("ODE_solver.jl")` refers to a companion solver that is not included, the
functions expect globals defined elsewhere, and `density_mean_cart` integrates a global
`density` instead of its argument.

## Software

The notebooks record Julia 1.2 (discrete, Newtonian and kernel-steering), Julia 1.5 (ridge)
and Python 3.8 with SymPy (Jacobian). The ridge notebooks reuse
`simulations/finite_radius/random_potential.jl`, `integrations_and_kernels.jl` and
`simulations/common/save_data.jl`. The early notebooks call their own field generators, which
differ from `simulations/random_fields/generate_random_potential.py` in arguments and output
paths. Folders with an output directory write to `./data/`, which is listed in `.gitignore`.
