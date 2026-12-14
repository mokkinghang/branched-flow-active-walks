# Mathematical model

This page summarises the model of the MSc thesis *Branched Flows in Active Random Walks in
Random Environments* (2023). For each part it says whether the code in this repository
implements it. The notation and the factors of √2 follow the thesis. The paper uses a
different normalisation; see the end of this page.

## 1. Steering law

An ant detects pheromone to its left ($L$) and right ($R$). Experiments on Argentine ants
(Perna et al., 2012) found that its mean turning rate follows a Weber-type law with a
detection threshold $T_0$:

$$
\frac{\Delta\varphi}{\Delta t} = A \frac{L - R}{L + R + T_0}.
$$

The thesis replaces the sharp left/right sectors by a smooth sensing kernel. It then expands
the field for a small detection radius $r$, rescaling the sensitivity as $A(r) \propto 1/r$. In
the limit $r \to 0$ this gives ordinary differential equations at unit speed (section 2
treats a finite radius):

$$
\dot x = \cos\varphi,\qquad \dot y = \sin\varphi,\qquad
\dot\varphi = A \frac{-c_x\sin\varphi + c_y\cos\varphi}{c+T_0},
$$

with $c_x = \partial_x c$ and $c_y = \partial_y c$. The ant turns towards the side with more
pheromone, and the turning is relative to the local concentration.

*Implemented:* `deterministic()` in both `ODE_solver_reduced.jl` files and in
`simulations/caustics/ODE_solver_caustics.jl`. The parameter `threshold` is $T_0$.

**Earlier forms of the rule.** The law above was reached in steps, which are kept as
exploratory code ([exploratory/README.md](../exploratory/README.md)):

1. *Discrete turning.* Walkers move straight and, at fixed intervals, turn by an angle
   $A(L - R)(L + R)^{-\beta}$, capped at $\alpha_{max}$, with $L$ and $R$ integrated over two
   quarter discs ahead of the walker. The values $\beta = 1.06$ and $\alpha_{max}$ = 35° are
   taken from experiments on Argentine ants.
2. *Newtonian baseline.* Passive particles with $\ddot{\mathbf x} = -\nabla c$, the
   Hamiltonian setting in which branched flow of rays is usually studied.
3. *Continuous non-local steering.* A turning rate $\dot\varphi = A(L - R)(L + R)^{-\beta}$,
   set to zero where $L + R$ is below a cut-off $T_0$, with $L$ and $R$ from smoothed kernels
   evaluated by FFT (section 2).
4. *Local limit.* The equations above. They were first studied for a straight Gaussian ridge,
   where the motion reduces to two variables, the transverse position and the angle to the
   ridge, and walkers oscillate about the ridge.

## 2. Finite detection radius: the kernel method

For a detection radius $r > 0$ the turning rate keeps its integral form,
$\alpha = A (L - R)/(L + R + T_0)$, with $A$ and $T_0$ not rescaled with $r$. Consider a walker
at $(x_a, y_a)$ that faces the $+x$ direction. In its frame the thesis weights the field with
the kernel

$$
K(x, y, r) = \frac{\partial^2}{\partial x \partial y} e^{-(x^2+y^2)/r^2}
= \frac{4xy}{r^4} e^{-(x^2+y^2)/r^2} .
$$

$K$ is positive on the left ($y > 0$) and negative on the right, and it integrates to $\pm 1$
over each quadrant. A step function $\Theta(x)$ restricts it to the half-plane ahead of the
walker:

$$
L - R = \iint \Theta(x) K(x, y, r) c(x_a + x, y_a + y)\thinspace\mathrm dx\thinspace\mathrm dy,\qquad
L + R = \iint \Theta(x) |K(x, y, r)| c(x_a + x, y_a + y)\thinspace\mathrm dx\thinspace\mathrm dy .
$$

**Sensing integrals as convolutions.** For a fixed heading, both integrals are convolutions of
the field with reflected kernels, viewed as functions of the walker position:

$$
(L \pm R)(x_a, y_a) = (k_\pm \ast c)(x_a, y_a),\qquad k_\pm(x, y) = \kappa_\pm(-x, -y),
$$

Here $\kappa_- = \Theta(x) K$ and $\kappa_+ = \Theta(x) |K|$, and the convolution is
$(f \ast g)(\mathbf x) = \int f(\mathbf x - \mathbf y) g(\mathbf y)\thinspace\mathrm d\mathbf y$.
By the convolution theorem, $k \ast c = \mathcal F^{-1}[\mathcal F[k] \mathcal F[c]]$, so one
FFT convolution gives $L \pm R$ at every grid point at once.

**Rotation of the kernels.** A walker with heading $\varphi$ senses with the kernels turned to
its own frame, $\kappa_\pm(x', y')$, where

$$
(x', y') = \mathbf R(-\varphi)(x, y) = (x\cos\varphi + y\sin\varphi, -x\sin\varphi + y\cos\varphi).
$$

$L \pm R$ are therefore functions of $(x_a, y_a, \varphi)$, and each heading needs its own pair
of convolutions.

**Relation to the local limit.** Expanding $c$ to first order about the walker, with
derivatives taken in the walker's frame, gives

$$
L - R = \sqrt\pi r c_y + O(r^2),\qquad L + R = 2c + \sqrt\pi r c_x + O(r^2),
$$

$$
\alpha = A \frac{\sqrt\pi r c_y + O(r^2)}{2c + T_0 + O(r)} \to A' \frac{c_y}{c + T_0'},\qquad
A' = \frac{\sqrt\pi}{2} A r,\quad T_0' = \frac{T_0}{2} .
$$

Written in the fixed frame, $c_y$ becomes $-c_x\sin\varphi + c_y\cos\varphi$, and this is the
law of section 1. That law holds when $A r$ stays fixed as $r \to 0$, that is when
$A(r) \propto 1/r$.

The kernel method evaluates the integrals without this expansion. It therefore does not depend
on the convergence of a Taylor series of the field, and it applies to any $r$ that the grid
resolves and that is small compared with the box.

**Normalisation in the code.** The code multiplies both kernels by $\pi r^2/4$, the area of a
quarter disc of radius $r$. For a uniform field, $L$ and $R$ then equal the pheromone mass in
the left and right quarter discs of the sector model. With this factor the same expansion gives
$A' = (\sqrt\pi/2) A r$ and $T_0' = 2T_0/(\pi r^2)$, so $T_0' \approx 0.64 T_0$ at $r = 1$.
This mapping is derived here from the code; the thesis does not state it.

**Why precompute.** The convolutions depend only on the field, the kernel and the heading, not
on the walker. For a field that does not change in time they are computed once and then serve
every walker and every time step. Each evaluation of the turning rate then becomes an
interpolation instead of a two-dimensional integral.

If the field changed in time, for example through pheromone deposition, the convolutions would
have to be recomputed at every step. The thesis notes that direct integration at the walker
positions is then preferable.

*Implemented:* `simulations/finite_radius/`, described in its
[README](../simulations/finite_radius/README.md) and in
[numerical_methods.md](numerical_methods.md#finite-detection-radius-kernel-fields-by-fft). The
thesis uses the kernel method to compare rays crossing a ridge and a lens at $r = 1$ with the
local model (thesis Figs. 4.5–4.7). The scaling laws and the noise results use the local limit.
A recorded spot check of the first version of the code is summarised in
[numerical_methods.md](numerical_methods.md#recorded-accuracy-check-of-the-fft-tables).

## 3. Noise

The thesis adds independent Wiener noise to position and heading:

$$
\mathrm dx = \cos\varphi\thinspace\mathrm dt + \gamma_1\thinspace\mathrm dW_x,\quad
\mathrm dy = \sin\varphi\thinspace\mathrm dt + \gamma_1\thinspace\mathrm dW_y,\quad
\mathrm d\varphi = (\dots)\thinspace\mathrm dt + \gamma_2\thinspace\mathrm dW_\varphi,\qquad \gamma_i = \sqrt{2D_i}.
$$

*Implemented:* rotational noise only. `stochastic()` sets the noise on $\varphi$ to the
parameter `D2`, which is therefore $\gamma_2$ itself, not a diffusion constant; the naming
predates the thesis notation. **No code with translational noise $\gamma_1$ is available**, so
the $\gamma_1$ results in thesis Ch. 6 have no simulation code here. Their saved results are in
`analysis/noise_suppression/`.

*Validation:* thesis Appendix C tests the stochastic integration on free diffusion,
$\mathrm dx = \sqrt{2D}\thinspace\mathrm dW$, between absorbing walls, for which the
occupancy density is known analytically. The setup is in `validation/pure_diffusion/`; its
script carries a keyword correction and has not been rerun.

## 4. Stability matrix and caustics

The flow has non-zero divergence, so it is not Hamiltonian and the usual caustic theory for
Hamiltonian ray systems cannot be assumed. Caustics are instead found from the stability
matrix

$$
M_{ij}(t) = \frac{\partial u_i(t)}{\partial u_j(0)},\qquad u = (x, y, \varphi),\qquad
\dot M = K M,\quad M(0) = I .
$$

$K$ is the Jacobian of the right-hand side along the trajectory. Writing $D = c + T_0$ and
$S = -c_x\sin\varphi + c_y\cos\varphi$, its non-zero entries are

$$
K_{13} = -\sin\varphi,\qquad K_{23} = \cos\varphi,
$$

$$
K_{31} = \frac{A(-c_{xx}\sin\varphi + c_{xy}\cos\varphi)}{D} - \frac{A c_x S}{D^2},\qquad
K_{32} = \frac{A(c_{yy}\cos\varphi - c_{xy}\sin\varphi)}{D} - \frac{A c_y S}{D^2},
$$

$$
K_{33} = \frac{A(-c_y\sin\varphi - c_x\cos\varphi)}{D}.
$$

The divergence of the flow equals $K_{33}$, which is why the flow is not volume-preserving.

The rays form a one-parameter family, so the offset to the neighbouring ray is a column of
$M$:

- rays that start **parallel** (a plane wave moving along $x$, labelled by the initial
  transverse position $y_0$): $\partial(x,y)/\partial y_0 = (M_{12}, M_{22})$;
- rays from a **point source** (labelled by the initial heading $\varphi_0$):
  $\partial(x,y)/\partial\varphi_0 = (M_{13}, M_{23})$.

A caustic is a point where this offset vector becomes parallel to the direction of motion
$(\cos\varphi, \sin\varphi)$. There, the map from (time, ray label) to position is singular
and infinitesimally neighbouring rays meet. The ray density is proportional to the inverse of
the cross product of the two vectors, so it diverges. The conditions are

- **parallel start:** $M_{22}\cos\varphi - M_{12}\sin\varphi = 0$;
- **point source:** $M_{23}\cos\varphi - M_{13}\sin\varphi = 0$.

On the symmetry axis of a symmetric lens ($y = 0$, $\varphi = 0$) the system reduces to

$$
\ddot M_{22} = K_{33} \dot M_{22} + K_{32} M_{22},
$$

and the first zero of $M_{22}$ gives the focal distance.

*Implemented:* `simulations/caustics/ODE_solver_caustics.jl` integrates the 12-component state
$(x, y, \varphi, M_{11}, \dots, M_{33})$ with the K entries above. It finds the plane-wave
condition by root-finding. The point-source condition is not implemented in this repository.
`ODE_solver_caustics_M22.jl` integrates the reduced axis equation.

## 5. Correlated random fields

The pheromone field is a sum of randomly placed spikes of height $w$, smoothed by a Gaussian:

$$
c(\mathbf r) = w\sum_{i=1}^{N_p} \exp\left(-\frac{|\mathbf r-\mathbf r_i|^2}{l_c^2}\right),
\qquad N_p = m \frac{L^2}{l_c^2}.
$$

$m$ is the mean number of spikes per correlation area $l_c^2$, and $L$ is the side of the
periodic box. Campbell's theorem gives

$$
\langle c\rangle = \pi m w,\qquad \mathrm{Var}(c) = \frac{\pi}{2} m w^2 .
$$

Small $m$ gives a sparse field of isolated peaks; large $m$ approaches a Gaussian random field.
Inverting these relations sets $m$ and $w$ for a prescribed mean and variance.
`analysis/field_statistics/field_statistics.ipynb` checks the scaling numerically and uses it
for this calibration. The closed forms above are stated here; the notebook compares with
reference fields instead.

*Implemented:* `generate_potential_3()` in `simulations/random_fields/random_potential_methods.jl`
(fixed $m$ and $w$) and `generate_field_fourier()` in
`analysis/correlation_radius/correlation_radius_vdot.jl` (free $l_c$, $m$, $w$). Both work in
units of a unit box, so $l_c$ there is $l_c/L$. The convolution is done by FFT on a periodic
grid. `simulations/random_fields/generate_random_potential.py` is a
random-phase spectral generator, an alternative construction that was not used for thesis
results.

## 6. Correlation radius and the first-caustic scaling law

Far from any boundary, a ray moves almost straight along $x$, so $x \approx t$. Its transverse
velocity then obeys $\dot v_y \approx A f(x, y)$ with $f = c_y/(c+T_0)$. If the correlation
length of $f$ is short compared with the distance travelled, $v_y$ performs a random walk and

$$
\frac{\mathrm d\langle v_y^2\rangle}{\mathrm dt} = A^2 r_c^2,\qquad
r_c^2 = \int_{-\infty}^{\infty} C_f(x, 0)\thinspace\mathrm dx,
$$

with $C_f$ the autocorrelation function of $f$. The thesis then uses the standard argument for
the first caustic of rays in a weak random potential, with $r_c$ setting the strength of the
disorder. The mean distance to the first caustic is then

$$
\langle d_f\rangle \approx a\left(\frac{l_c}{A r_c}\right)^{2/3}.
$$

From the saved data the thesis finds $a = 2.7423 \pm 0.1497$ (mean ± standard deviation of the
scaled values). The scaled values collapse onto this constant over the whole parameter grid
(thesis Fig. 5.9).

## 7. Noise strength that suppresses caustics

From the same scales the thesis derives characteristic strengths for the two kinds of noise:

$$
\gamma_1^{\ast} = \sqrt2 (A l_c^2 r_c)^{1/3},\qquad \gamma_2^{\ast} = \sqrt2 A r_c .
$$

**Scintillation index.** With $I$ the walker density of one realisation and
$\langle\cdot\rangle$ the average over realisations of the field, the scintillation index is
the normalised variance

$$
S = \frac{\langle I^2\rangle}{\langle I\rangle^2} - 1 .
$$

For a plane wave moving along $x$ the averages are also taken over $y$, which gives $S(x)$. For
a point source they are taken over circles of radius $r$, which gives $S(r)$. $S$ peaks where
the branches are most pronounced.

Ch. 6 of the thesis measures the peak of $S(x)$ at the noise-free peak position $x_{p,0}$. Scaled this way, the data for
both noise types fall on one curve,

$$
\frac{S(x_{p,0})}{S_0(x_{p,0})} \approx \exp\left(-p k_i \frac{\gamma_i}{\gamma_i^{\ast}}\right),
\qquad p \approx 3.8,\quad k_1 = 1,\quad k_2 = 0.8 .
$$

In the notebook `analysis/noise_suppression/scintillation_scaling.ipynb`, $p$ and $k_2$ are
typed in as constants, not fitted.

*Implemented:* the radial index $S(r)$ in `analysis/radial_scintillation/`. The pipeline that
computed $S(x)$ for the thesis is not available; early functions for $S(x)$ are in
`exploratory/cartesian_scintillation/`.

## 8. Relation to the published paper

The paper (Phys. Rev. Research 5, 043299, 2023) presents the same model with different
conventions:

- a unit box instead of $L = 200$;
- a normalised Gaussian of width $l_c/\sqrt2$ instead of $\exp(-r^2/l_c^2)$, with spike
  density $n = 2m$;
- characteristic noise strengths without the factor √2;
- fitted suppression constants $\eta_1 \approx 3.70$, $\eta_2 \approx 1.32$ instead of the thesis
  form above.

Its noise-suppression figures and its section on trail formation with pheromone deposition
are based on simulations that are not part of this repository.
