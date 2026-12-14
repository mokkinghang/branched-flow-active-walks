# Field statistics and calibration

`field_statistics.ipynb` checks how the mean and variance of the spike-convolution field depend
on the spike density $m$ and the spike height $w$. It then uses this to generate fields with a
prescribed mean and variance. The field is
$c = w\sum_i \exp(-|\mathbf r - \mathbf r_i|^2/l_c^2)$ with $N_p = m/l_c^2$ spikes on the
unit box, convolved by FFT ([mathematical_model.md, section 5](../../docs/mathematical_model.md#5-correlated-random-fields)).

The notebook keeps its stored outputs: eight figures and the numerical results below.

## Recorded results

- **Scaling with $m$ and $w$** ($l_c = 0.01$, $N = 2048$, one field per value). The mean is
  linear in $w$, about $3.139\thinspace w$ at $m = 1$. In log–log fits against $m$ the
  slopes are 1.000 for the mean and 1.011 for the variance. The notebook's linear fits are
  $\langle c\rangle \approx 3.139\thinspace m$ and
  $\mathrm{Var}(c) \approx 1.554\thinspace m + 0.033$ at $w = 1$.
- **Reference field** ($m = w = 1$, average over 100 fields): variance 1.5692676591961632.
- **Calibration.** For a target mean $\mu$ and variance $\sigma^2$ the notebook sets
  $w = (\sigma^2/\sigma_0^2)(\mu_0/\mu)$ and $m = (\sigma_0^2/\sigma^2)(\mu/\mu_0)^2$, where
  $\mu_0$ and $\sigma_0^2$ are the mean and variance of the reference field. For the target
  mean 20 (variance 15, $l_c = 0.01$, ten fields) the stored mean is 20.00003350386773.
- **Grid dependence.** The mean at $l_c = 0.005$ is plotted for $N$ from 128 to 4096.

For this kernel, Campbell's theorem gives $\langle c\rangle = \pi m w$ and
$\mathrm{Var}(c) = (\pi/2) m w^2$, that is 3.1416 and 1.5708 at $m = w = 1$. The stored values
agree to about 0.1 %. This comparison is made here; the notebook does not state it.

## Limitations

- The execution counts show that the cells were run out of order and in more than one session.
  The stored outputs are therefore not one consistent run, and two plotting cells use variables
  defined in later cells.
- The variance of the calibrated field was not stored for the target above. One field at
  $l_c = 0.1$ with target variance 3 has the stored sample variance 10.2; the calibration is
  therefore only demonstrated for the mean at $l_c = 0.01$.
- The functions `theoretical_mean` and `theoretical_mean_sq` are not used. The first is larger
  than $\pi m w$ by a factor $2\pi$.
- An unused correlation-radius estimator from an earlier stage is defined in the second cell.
- Fields are not seeded. The notebook records Julia 1.6 and was not run during curation.
