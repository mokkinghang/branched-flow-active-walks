# Ridge dynamics

Walkers near a straight Gaussian pheromone ridge $c(x) = V_0 e^{-x^2/2\sigma^2}$, in the local
limit $r \to 0$. A ridge has no gradient along its length, so the motion reduces to the
transverse position $x$ and the angle $\theta$ between the heading and the ridge. Walkers that
cross the ridge are turned back towards it and oscillate about it. These studies preceded the
lens and caustic analysis of thesis Ch. 4.

## Files

| File | Role |
|---|---|
| `ridge_launch_angles.ipynb` | walkers launched from the ridge centre at different angles; heading against time, oscillation amplitude |
| `ridge_offsets.ipynb` | walkers launched along the ridge at different transverse offsets; oscillation amplitude against offset |
| `ODE_solver.jl` | five-variable solver $(x, y, v_x, v_y, \varphi)$ with the local turning rate; Newtonian option; histograms and plotting helpers |
| `phase_portrait_mathematica.nb` | interactive stream plot of the reduced $(x, \theta)$ system (`Manipulate`); the phase portrait of thesis Fig. 4.3 |

The notebooks include the shared files
[`../../simulations/finite_radius/random_potential.jl`](../../simulations/finite_radius/random_potential.jl),
[`integrations_and_kernels.jl`](../../simulations/finite_radius/integrations_and_kernels.jl) and
[`../../simulations/common/save_data.jl`](../../simulations/common/save_data.jl); only their
`include` paths were changed. They keep their stored outputs, except for two warning messages
in `ridge_offsets.ipynb` that showed local file paths. One dated heading line in
`ridge_launch_angles.ipynb` was replaced by "Notes:".

## Known issues

- **Linearisation in `ridge_launch_angles.ipynb`.** A markdown cell linearises the motion about
  the ridge as $\dot x = v\theta$, $\dot\theta = Ax/\sigma^2$ and gives
  $\theta(t) = \theta(0)\cosh Dt$, $D = \sqrt{Av/\sigma^2}$. For a pheromone ridge, which
  attracts the walkers, the sign of $\dot\theta$ is reversed. The linearised motion is then an
  oscillation with frequency $D$, consistent with the simulated trajectories. This is derived
  here; the comparison code in the notebook is commented out.
- **Phase portrait.** The turning term in the Mathematica notebook lacks the factor $1/\sigma^2$
  of $\partial_x c$, which amounts to rescaling $A$ by $\sigma^2$. The notebook also holds a
  stream plot of an unrelated linear test system and three empty input cells, and it contains
  the cached plot output and the cell edit timestamps that Mathematica stores.
- The notebooks write plots and `data.json` to `./data/zero_y_grad_potential/`. One cell reads a
  saved `data.json` that is not included, and one calls `load_data_from_json`, which is not
  defined.
- The noise in `ODE_solver.jl` acts separately on $v_x$, $v_y$ and $\varphi$; the notebooks set
  `D2 = 0`.
- Not run during curation; the notebooks record Julia 1.5.
