# PN Lorenz-gauge metric perturbation modes (circular equatorial orbits in Kerr)

Each file `h_<l>_<m>_<N>PN.m` holds one (l, m) mode of the Lorenz-gauge metric perturbation h_ab. The source is a point particle on a circular equatorial orbit of radius r0 around a Kerr black hole (M = 1, spin `a` kept symbolic). The mode is given outside the orbit (r > r0), at theta = Pi/2. `Get` returns an Association, and the file header repeats the conventions.

- `"h"`: the ten projections of h_ab onto the unnormalised Kinnersley tetrad of Dolan et al., arXiv:2306.16459:
  - l+ = ((r^2+a^2)/Delta, 1, 0, a/Delta), l- = (-(r^2+a^2)/Delta, 1, 0, -a/Delta)
  - m+ = (i a sin, 0, 1, i csc), m- = (-i a sin, 0, 1, -i csc)

  The keys are `lplp, lmlm, mpmp, mmmm, lpmp, lpmm, lmmp, lmmm, lplm, mpmm`. Each value is a SeriesData in the PN parameter eta.
- PN bookkeeping, as in Teukolsky`PN`: r -> r/eta^2 and r0 -> r0/eta^2, so eta -> 1 gives the physical value.
- Truncation, "N PN absolute": in an l+m even mode, every component keeps 2N powers of eta beyond its leading power. l+m odd modes stop at the same power of eta, which is half a PN order less relative to their own leading term. Each component's O(eta^T) is stored in `"TruncationOrders"`, and `"Complete"` says whether every component reached it.
- Mode-function convention, as in pybhpt.lorenz_metric: the physical perturbation is the real part of the sum over all (l, m), m = -l..l, of h_lm(r, theta) exp(i m (phi - Omega t)).

## Method

1. The six Lorenz-gauge scalars come from Kernel/LorenzPN.wl (`LorenzFieldPN`), and the trace-sourced scalar kappa from Prototypes/KappaPN_circular.wl.
2. They are fed through the reconstruction operators of Wardell, Kavanagh & Dolan, arXiv:2406.12510 Eq. (62). The operators are taken verbatim from pybhpt-Lorenz by Prototypes/MetricPN_operators.wls.
3. The result is expanded in eta by Prototypes/MetricPN.wl and Prototypes/MetricModePN.wl.

## Validation

The check is Prototypes/MetricPN_validate.wls, against pybhpt-Lorenz `LorenzMetricMode` with kappa, at a = 1/2, r = 1.5 r0 and r0 = 50..400. With inputs at about 3PN, the s=2, s=1 and s=0 sectors of (2,2), (3,1), (3,3) and (4,2) converge as r0^(-7/2), as their truncation predicts. The measured slopes run from -3.44 to -3.50. Each file's header gives its own status.
