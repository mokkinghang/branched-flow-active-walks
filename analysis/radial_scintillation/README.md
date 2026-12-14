# Radial scintillation index

Ensemble averaging of walker densities and the scintillation index $S(r)$ about a point source.
The index measures how strongly the density fluctuates between realisations of the random
field. Its peak marks the distance at which branches are most pronounced.

## Estimator

For walkers released at the origin, $I(\mathbf x)$ is the occupancy histogram of one run, and
$\langle\cdot\rangle$ is the average over runs, that is over field realisations. With
$\overline{(\cdot)}(r)$ the average over the circle of radius $r$:

$$
S(r) = \frac{\overline{\langle I^2\rangle}(r)}{\overline{\langle I\rangle}(r)^2} - 1 .
$$

The histograms are interpolated as piecewise-constant functions. The circle averages are
computed by adaptive quadrature (`QuadGK`) for $r = 0.1, 0.2, \dots,$ `domain`.

## Files

| File | Role |
|---|---|
| `scintillation.jl` | histogram interpolation, circle average and $S(r)$; `domain = 40` and 500 bins are fixed at the top |
| `ensemble_average.jl` | collects the run histograms of one group, writes $\langle I\rangle$ and $\langle I^2\rangle$, then computes and saves $S(r)$ |
| `stack_scintillation.jl` | plots $S(r)$ for several rotational-noise strengths $\gamma_2$ (`D2`) on one figure |

```text
julia ensemble_average.jl <group_name> <averaged_group_name>
```

The run histograms come from the density entry point `simulate` of
[`random_field_simulation.jl`](../../simulations/random_field_ensembles/random_field_simulation.jl)
in its point-source mode (`init_mode = "point"`: walkers start at the origin with random headings),
one file per field and run, each storing its histogram under the key `"data"`. Every `.jld2`
file below `data/data_files/<group_name>/` is read, except `random_potential.jld2`.

## Use with the ensemble driver

The scripts do not read the driver's output as it is provided. Using them together needs these
adaptations:

- The driver's main block calls `simulate_get_vy`, which writes $v_y$ statistics. The histogram
  entry point `simulate(n)` is commented out and must be enabled, with `init_mode = "point"`.
- The domain of the field and the histogram size `freq_plot_intervals` of the runs must match
  `domain = 40` and the 500 bins fixed in `scintillation.jl`.
- The group folder may contain only run histograms besides the field (see below).

## Limitations

- The two averaging calls in `ensemble_average.jl` are commented out. The script therefore
  expects `<group>_avg.jld2` and `<group>_avg_sq.jld2` to exist already. Enable the calls for a
  first run.
- Other `.jld2` files in the group folder, such as $v_y$ statistics, must be moved out first.
- `plot_hist` writes to `data/plots/` without creating it.
- The domain, the bin count and the list of noise values are fixed in the scripts.
- This is the radial, point-source form of the index. The noise-suppression results of thesis
  Ch. 6 use the index along the propagation direction for a plane wave. That pipeline is not
  available; its saved results are in [`../noise_suppression/`](../noise_suppression/).
- Not run during curation.
