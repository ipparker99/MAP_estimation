The MAP estimation scripts use data summary statistics rather than raw data.
For example, isoiosex_data_stats includes summary statistics for phase lag 
observations. Several circular statistics that are used are listed in the table below.

| Statistic | Meaning |
|---|---|
| `mu` | **Mean phase (circular mean).** The average angle, calculated by averaging the sine and cosine components and converting back to an angle with `atan2`. Unlike an ordinary arithmetic mean, this handles wraparound: for example, angles near \(0\) and \(2\pi\) are close together. |
| `Rbar` | **Mean resultant length**, from 0 to 1. It measures how tightly the angles cluster: values near 1 mean they point in nearly the same direction; values near 0 mean they are broadly spread or cancel each other out. |
| `kappa` | **Estimated concentration** of a von Mises distribution, the circular counterpart of a normal distribution. It is found by solving $I_1(\kappa)/I_0(\kappa)=\bar R$, where $I_0$ and $I_1$ are modified Bessel functions. Small $\kappa$ means a broad distribution; large $\kappa$ means a tight one. |
| `kappa_mu` | A **derived concentration-weighted quantity**, calculated as $N_{\text{rep}}\bar R\kappa$. It increases with the number of repeats and with how concentrated the angles are. It is not one of the usual standalone circular summary statistics; its specific interpretation depends on how the later code uses it. |

Here $N_{\text{rep}}$ is the number of observations along the last dimension (replications).

A couple of edge cases: if the angles cancel almost perfectly, the mean direction can be poorly defined. If `Rbar` is exactly 1, the corresponding estimated $\kappa$ tends toward infinity, which can cause numerical trouble for the solver.
