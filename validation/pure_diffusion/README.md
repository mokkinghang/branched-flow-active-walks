# Pure-diffusion test of the stochastic solver

The original analytical validation setup for the stochastic integration used by the walker
simulations: free diffusion $\mathrm dx = \sqrt{2D}\thinspace\mathrm dW$ on the interval
$[0, L]$, for which the occupancy density is known analytically. Thesis Appendix C reports this
comparison (Fig. C.1). The script included here carries the correction below and has not been
rerun; it has not reproduced that figure.

## File

`pure_diffusion_test.jl` integrates `n` paths per batch with DifferentialEquations.jl, using the
package-default SDE algorithm and output every `dt`. A `DiscreteCallback` ends a path once it
leaves $[0, L]$, so both walls are absorbing. All saved positions are binned into a
one-dimensional occupancy histogram and summed over `chunks` batches.

```text
julia pure_diffusion_test.jl <L> <T> <dt> <bins> <D> <n> <chunks> <label>
```

Run it from the repository root. The output is
`data/data_files/density_simulation/1d_simulate_D=<D>_<label>.jld2`: the histogram under `"data"`
and the number of saved points of each path under `"full_time_steps"`.

The file also defines `simulate_2d`, in which $x$ advances with $\cos\theta$ while $\theta$
diffuses. The main block does not call it.

## Correction and status

The script originally passed the callback as `cb=cb`. `SDEProblem` does not recognise that
keyword, so the absorbing walls were not applied. It now passes `callback=cb`, as the other
solvers in this repository do. This is the only change to the code. **The corrected script has
not been run**, and it is not claimed to reproduce thesis Fig. C.1.

## Limitations

- Paths start at $x = 0$, on the absorbing wall, so a large share of them ends within the
  first steps.
- Positions outside $[0, L]$ are counted in the first or last bin.
- The walker noise is not seeded.
