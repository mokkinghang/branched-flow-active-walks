# Discrete turning rule

The first form of the steering model. Walkers move in straight lines at constant speed. Every
`turn_period` they turn by

$$
\alpha = A (L - R)(L + R)^{-\beta},\qquad |\alpha| \le \alpha_{max},
$$

or keep their direction if $L + R$ is below `threshold`. $L$ and $R$ are the pheromone amounts
in the two quarter discs of radius `rad` ahead of the walker, integrated by adaptive cubature
(`HCubature`) at every turn. The notebook takes $\beta = 1.06$ and $\alpha_{max}$ = 35° from
experiments on Argentine ants.

## Files

| File | Role |
|---|---|
| `discrete_turning_model.ipynb` | model description, parameters, sector integrals, integration with a `PeriodicCallback`, plots and animations |
| `generate_random_potential.py` | Gaussian random field by random-phase synthesis; called by the notebook with five arguments |

The notebook keeps its stored outputs, including plots of the field and of the trajectories. Two
outputs of the animation cell, which showed local file paths, were removed; the animations
themselves were separate GIF files and are not included. The model sketch that the first
markdown cell refers to (`img/ant_turning_angle.png`) is not available.

## Known issues

- The heading used for sensing is never updated: the callback changes a local copy of the
  angle, so the sensing sectors keep each walker's initial orientation while the velocity
  turns.
- The sector called $L$ in the code is the one clockwise from the heading, which is the
  right-hand side.
- Not run during curation; the notebook records Julia 1.2.
