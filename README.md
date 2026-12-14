# Branched flow in active random walks

Computational research on branched flows in active random walks, conducted at the Max Planck
Institute for Dynamics and Self-Organization (MPI-DS). The project formed the basis of my MSc
thesis in physics and our subsequent publication in Physical Review Research (2023).

How do ants that follow pheromone trails end up in narrow, branching channels? The work shows that
walkers steered by a random pheromone field form *branched flow*, the same caustic-driven pattern
as waves and rays in a weakly disordered medium. It derives scaling laws that predict where the
branches form and how much noise destroys them. This repository contains selected simulation code,
analysis notebooks and aggregated results of the project.

![Branched flow and first caustics in a correlated random field](figures/fig4-2_branched_flow_first_caustics.png)

*Walkers launched as a plane wave (left) and from a point source (right) into a correlated
random pheromone field. Green dots mark the first caustic of each trajectory, found from its
stability matrix. Thesis Fig. 4.2.*

## Scientific question

Argentine ants turn towards higher pheromone concentration. In a pheromone field that varies
randomly in space, a group of such walkers is focused into narrow branches. Electron flow in
semiconductors, tsunamis over an uneven sea floor and light in turbulent media show the same
phenomenon, known as branched flow. There, the branches start at *caustics*: lines where the
family of rays folds over and the ray density diverges.

Ant motion, however, is noisy and not Hamiltonian, so the theory of ray caustics does not apply
directly. The project asks:

1. Do caustics form for walkers steered by a random pheromone field, and how far from the start
   do the first ones appear?
2. How does that distance scale with the statistics of the field?
3. How strong must the noise in the walk be to suppress the caustics?

## Model and computational methods

**Steering model.** Each walker moves at unit speed with heading $\varphi$. Its turning rate
follows a Weber law: it responds to the *relative* difference in pheromone concentration $c$
sensed on its left and right, with detection threshold $T_0$. In the limit of short antennae, with
translational noise $\gamma_1$ and rotational noise $\gamma_2$:

$$
\begin{aligned}
\mathrm dx &= \cos\varphi\thinspace\mathrm dt + \gamma_1\thinspace\mathrm dW_x, \cr
\mathrm dy &= \sin\varphi\thinspace\mathrm dt + \gamma_1\thinspace\mathrm dW_y, \cr
\mathrm d\varphi &= A \frac{-\partial_x c \sin\varphi + \partial_y c \cos\varphi}{c+T_0}\thinspace\mathrm dt + \gamma_2\thinspace\mathrm dW_\varphi .
\end{aligned}
$$

**Caustics from the stability matrix.** The stability matrix
$M_{ij}(t) = \partial u_i(t)/\partial u_j(0)$ of $u = (x, y, \varphi)$ obeys
$\dot M = K M$ with $M(0) = I$. Here $K$ is the Jacobian of the deterministic flow along the
trajectory, which involves the gradient and the Hessian of the field.

For walkers that start in parallel and are labelled by their initial transverse position $y_0$,
the vector $(M_{12}, M_{22}) = \partial(x, y)/\partial y_0$ points to the neighbouring trajectory.
A caustic is reached when this vector becomes parallel to the direction of motion
$(\cos\varphi, \sin\varphi)$:

$$
M_{22}\cos\varphi - M_{12}\sin\varphi = 0 .
$$

At that point the map from $(t, y_0)$ to position is singular. The walker density along the
family of trajectories is proportional to $1/|M_{22}\cos\varphi - M_{12}\sin\varphi|$, so it
diverges there.

**Random fields and the correlation radius.** The fields are randomly placed spikes, $m$ per
correlation area $l_c^2$, convolved with a Gaussian of width $l_c$ by FFT. One quantity of the
field controls the dynamics: the correlation radius $r_c$ of the transverse force
$f = \partial_y c/(c+T_0)$. In terms of $r_c$ the thesis derives:

$$
\frac{\mathrm d\langle v_y^2\rangle}{\mathrm dt} \approx A^2 r_c^2,
\qquad r_c^2 = \int C_f(x,0)\thinspace\mathrm dx,
\qquad
\langle d_f\rangle \approx a\left(\frac{l_c}{A r_c}\right)^{2/3},
\qquad
\gamma_1^{\ast} = \sqrt2 (A l_c^2 r_c)^{1/3},\quad \gamma_2^{\ast} = \sqrt2 A r_c .
$$

These are, in order:

- the growth rate of the transverse velocity variance;
- the mean distance $\langle d_f\rangle$ to the first caustic;
- the noise strengths $\gamma_1^{\ast}$ and $\gamma_2^{\ast}$ at which noise competes with focusing.

Derivations are in [docs/mathematical_model.md](docs/mathematical_model.md).

**Numerics.**

- **Equations of motion:** solved as stochastic differential equations with
  `DifferentialEquations.jl`, using its automatic solver selection.
- **Field derivatives:** the field is a periodic cubic B-spline. Its gradient and Hessian come
  from automatic differentiation (`ForwardDiff.jl`).
- **Finite detection radius by FFT:** a separate solver handles a detection radius r > 0 by
  the kernel method of thesis Appendix A. It writes the left and right sensing integrals as
  convolutions of the field with rotated kernels, precomputes them by FFT for a grid of
  headings, and interpolates them during integration. It applies to time-independent
  fields; see [simulations/finite_radius/](simulations/finite_radius/README.md). A recorded
  spot check of the first version agrees with direct cubature to about $10^{-5}$ at an interior
  point and to within 8 % next to the box edge
  ([recorded check](exploratory/kernel_steering_pipeline/README.md#recorded-accuracy-check)).
- **Caustic detection:** the 12-dimensional system of position, heading and stability matrix
  is integrated together. A continuous callback locates the caustic condition by root-finding.
- **Random fields and r_c:** both are computed with FFTs on periodic grids of up to 4096² points.
  A calibration notebook checks the mean and variance of the spike fields against the spike
  density and height and generates fields with a prescribed mean
  ([analysis/field_statistics/](analysis/field_statistics/README.md)). A parameter-study
  notebook maps $r_c$ over $m$, $T_0$ and $l_c$ (`analysis/correlation_radius/`).
- **Scintillation index:** the radial index $S(r)$ of ensemble-averaged walker densities about
  a point source ([analysis/radial_scintillation/](analysis/radial_scintillation/README.md)).
- **Stochastic validation:** the analytical test case of thesis Appendix C, free diffusion
  between absorbing walls, checks the SDE integration. The included script carries a keyword
  correction and has not been rerun
  ([validation/pure_diffusion/](validation/pure_diffusion/README.md)).
- **Cached workflows:** FFT sensing tables are stored with each field and reused by every run;
  ensemble jobs integrate walkers in memory-limited batches and write aggregated JLD2 tables.
- **Large ensembles:** run as independent Julia jobs on a Sun Grid Engine cluster, submitted
  and aggregated by Python and Julia scripts. The velocity-variance campaign was configured
  with 10⁵ walkers per job and 50 jobs for each of the 336 parameter sets, a configured scale
  of about 1.7 × 10⁹ trajectories. The number of jobs that completed is not recorded.

```mermaid
flowchart LR
    F["Random fields<br/>simulations/random_fields"] --> S["Walker ensembles<br/>simulations/random_field_ensembles"]
    H["Cluster sweep<br/>hpc/submit_parameter_sweep.py"] --> S
    S --> AG["Aggregation<br/>hpc/aggregate_vy_statistics.jl"]
    AG -.->|saved results| V["⟨v_y²⟩(t)<br/>analysis/velocity_variance"]
    R["Correlation radius<br/>analysis/correlation_radius"] -.->|stored r_c tables| V
    R -.->|stored r_c tables| D["First-caustic scaling<br/>analysis/first_caustic_scaling"]
    R -.->|stored r_c tables| N["Noise suppression<br/>analysis/noise_suppression"]
    C["Stability matrix and caustics<br/>simulations/caustics"] -.->|saved results| D
    S -.->|saved results| N
    S -.->|needs adaptation| RS["Radial S(r)<br/>analysis/radial_scintillation"]
    F -.->|same field model| FS["Field calibration<br/>analysis/field_statistics"]
```

*Workflow of the repository. Solid arrows: executable links, where one script submits another or
reads its output as provided. Dashed arrows: conceptual links. The analysis reads saved results
or stored tables instead of the output of the script shown, or the scripts need adapting to
each other, as for the radial scintillation index. The field driver writes smoothed-noise
fields; the driver of the thesis spike fields is not available.* Details:
[docs/numerical_methods.md](docs/numerical_methods.md).

## Selected results

| | |
|:---:|:---:|
| ![Caustics of a Gaussian lens](figures/fig4-11_lens_caustics_on_density.png) | ![Lens focus under rotational noise](figures/fig4-14_lens_focus_rotational_noise.png) |
| **Caustics of a Gaussian lens (Fig. 4.11).** First-caustic positions (white) from the stability matrix on the walker density. Red: the caustic of the central trajectory. Yellow: the density maximum. | **Noise blurs the focus (Fig. 4.14).** Walker density behind the lens for increasing rotational noise $\gamma_2$, averaged over about 200 realisations. |
| ![Spike-convolution random fields](figures/fig5-2_spike_convolution_fields.png) | ![Growth of transverse velocity variance](figures/fig5-6_velocity_variance_growth.png) |
| **Correlated random fields (Fig. 5.2).** Spike densities $m = 0.5, 1, 5, 10$ at $l_c = 1$, from sparse peaks to a near-Gaussian field. | **One diffusion rate (Fig. 5.6).** $\mathrm d\langle v_y^2\rangle/\mathrm dt$ divided by $A^2 r_c^2$ collapses onto 1 across the parameter grid. |
| ![Collapse of first-caustic distances](figures/fig5-9_first_caustic_scaling_collapse.png) | ![Collapse of noise suppression](figures/fig6-9_noise_suppression_collapse.png) |
| **First-caustic scaling law (Fig. 5.9).** $\langle d_f\rangle (A r_c/l_c)^{2/3}$ is constant, $a = 2.7423 \pm 0.1497$, across $m$, $w$, $A$ and $T_0$. | **Noise suppression (Fig. 6.9).** The scintillation peak decays with $\gamma_i/\gamma_i^{\ast}$ on one curve for both noise types. The guide curve $e^{-3.8x}$ (with $k_2 = 0.8$) was set by eye. |

All figures are original thesis figures.

During curation, two of these numbers were recomputed from the data files in this repository
with a short independent script, without new simulations:

- The prefactor $a$ = 2.742310628 ± 0.149672501 over 876 parameter sets, the thesis value to all
  printed digits.
- The ratio of $\mathrm d\langle v_y^2\rangle/\mathrm dt$ to $A^2 r_c^2$ over
  $20 l_c \le t \le 60 l_c$: its median over the 336 parameter sets is 0.98, and 80 % of the sets
  lie between 0.88 and 1.08.

## Model development

The [`exploratory/`](exploratory/README.md) folder keeps earlier models, alternative numerical
methods and preliminary studies that show how the model was reached. Some of them informed the
thesis or appear in it, such as the phase portrait of thesis Fig. 4.3 and the first version of
the finite-radius kernel method:

1. a **discrete turning rule** with left and right sector integrals;
2. a **Newtonian baseline** of passive particles in the same random fields;
3. **continuous non-local steering** with FFT sensing tables in a cached task pipeline;
4. the **reduced local system** near a pheromone ridge: simulations, a phase portrait and a
   symbolic Jacobian.

## Publication and thesis

- K. H. Mok and R. Fleischmann, "Branched flows in active random walks and the formation of ant
  trail patterns", *Phys. Rev. Research* **5**, 043299 (2023).
  [doi:10.1103/PhysRevResearch.5.043299](https://doi.org/10.1103/PhysRevResearch.5.043299)
- K. H. Mok, *Branched Flows in Active Random Walks in Random Environments*, MSc thesis
  (physics), University of Göttingen, prepared at the Max Planck Institute for Dynamics and
  Self-Organization (MPI-DS), 2023.

The paper extends the thesis with pheromone deposition and trail formation. Its noise-suppression
results come from a separate set of simulations that is not part of this repository.

## Research materials

- Paper: *Phys. Rev. Research* **5**, 043299 (2023),
  [doi:10.1103/PhysRevResearch.5.043299](https://doi.org/10.1103/PhysRevResearch.5.043299)
- Research presentation, full version (all original slides, static PDF):
  [presentation/research_presentation_full.pdf](presentation/research_presentation_full.pdf)
- Research presentation, concise summary (25 pages):
  [presentation/research_presentation_summary.pdf](presentation/research_presentation_summary.pdf)
- Full MSc thesis (PDF, 19 MB): [thesis/MSc_Thesis_King_Hang_Mok.pdf](thesis/MSc_Thesis_King_Hang_Mok.pdf)

This work was presented online to Prof. Eric J. Heller's research group at Harvard University on
12 April 2023.

## Repository structure

```text
simulations/
  common/                  JSON/JLD2 helpers shared by all scripts
  lens_and_ridge/          walkers behind a Gaussian lens or ridge
  caustics/                stability matrix, caustic detection, reduced axis equation
  random_fields/           spike-convolution fields; smoothed-noise field driver; spectral generator
  random_field_ensembles/  walker ensembles in a random field, <v_y^2>(t) output
  finite_radius/           finite detection radius r > 0: kernel method (thesis App. A)
analysis/
  correlation_radius/      r_c of the transverse force: script and parameter-study notebook
  field_statistics/        mean and variance of the spike fields; calibration notebook
  radial_scintillation/    ensemble averages and the radial scintillation index S(r)
  lens_focusing/           lens and ridge densities (thesis Ch. 4)
  velocity_variance/       <v_y^2>(t) notebook and data (Fig. 5.6)
  first_caustic_scaling/   first-caustic scaling notebook and data (Fig. 5.9)
  noise_suppression/       noise-suppression notebook and data (Ch. 6)
validation/
  pure_diffusion/          analytical diffusion test of the SDE solver (thesis App. C); not rerun
exploratory/               earlier models, alternative methods and preliminary studies: discrete
                           rule, Newtonian baseline, kernel-steering pipeline, ridge dynamics,
                           symbolic Jacobian, field correlation length
hpc/                       cluster sweep, resubmission and aggregation scripts
figures/                   thesis figures shown above
docs/                      model, numerical methods, research notes
presentation/              research presentation as static PDFs (full and summary)
```

Each analysis folder with saved data has a `descriptions.txt` with the layout of its JLD2 arrays.

## Contributions

The research was supervised by Dr. Ragnar Fleischmann (MPI-DS) and developed through ongoing
scientific discussion and collaboration.

- **Supervisor:** provided the fundamental theoretical foundations, physical insight and research
  direction, and introduced the concept of the correlation radius.
- **Author:** developed mathematical models, performed analytical derivations, investigated
  alternative formulations and refined the models through numerical experimentation. Developed the
  numerical algorithms and the scientific software in this repository, ran the simulations and
  performed the statistical analyses.

The published paper is joint work.

The scientific implementations originate from the research project. The repository was
organised and documented in 2026: files were selected, given descriptive headers and documented.
The scientific code is unchanged apart from the corrections listed in
[docs/research_notes.md](docs/research_notes.md#curation-changes).

## Scope and limitations

- **Selected implementations, not a reproduction package.** The repository does not contain
  the complete code behind the thesis or the paper. The driver scripts for the random-field
  caustics (Figs. 4.2 and 5.9) and for the noise-suppression simulations (Ch. 6), including all
  code with translational noise $\gamma_1$, are not available; their saved results are
  included. The caustic code here implements the plane-wave condition. The field-generation
  driver included here produces smoothed-noise fields; the driver that generated the thesis
  spike fields is not available.
- **Software environment.** The code was written for Julia 1.6–1.8 with DifferentialEquations.jl
  and related packages of that time; the finite-radius notebook records Julia 1.4 and the
  exploratory notebooks Julia 1.2–1.5. No package environment file is available, so the exact
  package versions are unknown. During curation the files were checked for syntax only and
  were not executed. Running them with current packages may need adjustments.
- **Code unchanged.** Known quirks and defects are documented rather than fixed. The few
  packaging and correctness corrections made during curation are listed in
  [docs/research_notes.md](docs/research_notes.md).
- **Conventions.** The thesis and the paper use different units, field normalisations and noise
  constants. This repository follows the thesis.

## Citation

```bibtex
@article{Mok2023BranchedFlows,
  author  = {Mok, King Hang and Fleischmann, Ragnar},
  title   = {Branched flows in active random walks and the formation of ant trail patterns},
  journal = {Phys. Rev. Research},
  volume  = {5},
  pages   = {043299},
  year    = {2023},
  doi     = {10.1103/PhysRevResearch.5.043299}
}
```

See also [CITATION.cff](CITATION.cff). No licence has been chosen yet.
