# PN expansions of the Lorenz-gauge Teukolsky fields

Output of `Kernel/LorenzPN.wl` (`LorenzAmplitudesPN`, `LorenzFieldPN`) for a point particle on a circular
equatorial orbit of radius `r0` in Kerr spacetime with spin `a` (units G = c = M = 1, mass ratio factored out),
written by `Tools/ExportLorenzPN.wls`.

## Layout

`<order>/<Type>_s<s>_l<l>_m<m>.m`, one file per field and mode, e.g. `5PN/Lorenz_s-1_l2_m2.m`.
Each file is a Mathematica `Association`; read it with `Get["file.m"]`.

| key | content |
|---|---|
| `"s"`, `"l"`, `"m"`, `"Type"` | the field and mode |
| `"Order"` | the PN order at which every series ends (see below) |
| `"Amplitudes"` | `<|"ℐ" -> Z^Up, "ℋ" -> Z^In|>`: amplitudes multiplying the homogeneous solutions of `TeukolskyRadialPN` in its default normalization |
| `"Field"` | `<|"ℐ" -> Psi(r) for r > r0, "ℋ" -> Psi(r) for r < r0|>`: the radial field itself, independent of that normalization |
| `"FieldMethod"` | `"Direct"`, or `"TeukolskyStarobinsky"` when the field was obtained from the one of spin weight -s |

The keys `ℐ` and `ℋ` are written `\[ScriptCapitalI]` and `\[ScriptCapitalH]` in the files.

## Fields

| `Type` | `s` | field (conventions of arXiv:2306.16459 and arXiv:2406.12510) |
|---|---|---|
| `Lorenz` | -2, 2 | (L_T)^-1 of zeta^4 psi_4 and psi_0 |
| `Lorenz` | -1, 1 | zeta^2 phi^T_2 and phi^T_0 |
| `Lorenz` | 0 | chi (worldline-sourced part; kappa is separate, see `Prototypes/KappaPN_results`) |
| `LorenzTrace` | 0 | the trace h^L |

The full field of a mode is `Psi(r) S_slm(theta; a omega) exp(i m phi - i omega t)` with `omega = m Omega`,
`Omega = 1/(r0^(3/2) + a)`.

## The series

All series are in the bookkeeping parameter `eta` of the `Teukolsky` PN package: `eta` marks `r ~ r0 ~ eta^-2`,
`omega ~ eta^3`, `a ~ 1`; one power of `eta` is half a PN order. The coefficients are written in the physical
variables, so setting `eta -> 1` in `Normal[series]` gives the numerical value. A radial derivative of a field
carries `eta^2`.

Every mode ends at the same absolute order: `"5PN"` means 5PN beyond the leading (Newtonian) order of the field.
Modes with `l + m` even start at the leading order (11 terms at 5PN); modes with `l + m` odd start half an order
later (10 terms). chi and h^L vanish identically for `l + m` odd.

The spheroidal harmonics and eigenvalues were expanded in `a omega` into spherical harmonics before the source
integrals were evaluated, so all coefficients are exact.

Only `m > 0` is stored. Static modes (`m = 0`) are outside the formalism, which fixes the metric perturbation
up to a time integral.

## Validation

`Tests/LorenzPNChecks.wls` compares the fields with the numerical Lorenz modes of `TeukolskyPointParticleMode`
at `a = 1/2`, `r0 = 100, 1000, 10^4`, at `r = 3 r0/2` and `r = r0/2`: the relative error falls with `r0` at the
rate of the first neglected order.

## Radial series cache and sweep status

`RadialSeriesCache/R_s<s>_l<l>_m<m>_n<n>.wxf` are the PN homogeneous solutions (`TeukolskyRadialPN` In and Up
series with `n` input terms) that dominate the cost of every mode. They are portable WXF files in the private
symbols of `Teukolsky``LorenzPN```; copy them into `$LorenzPNCacheDirectory` (or point that variable at this
folder) and `LorenzAmplitudesPN` / `LorenzFieldPN` will use them instead of recomputing. s > 0 fields come from
the s < 0 series through the Teukolsky-Starobinsky identities, so no s > 0 files are needed for `LorenzFieldPN`.

Input terms needed: n = 12 for 3PN, n = 20 for 5PN, n = 24 for 5PN with the 3 extra orders the metric
reconstruction needs for s = ±2.

Status on 2026-12-01 (m > 0 only):

| n | s | modes done |
|---|---|---|
| 12 | -2, -1, 0 | all l <= 5 |
| 16 | -2 | all l <= 5 |
| 20 | -1 | l <= 3 all; (4,1), (4,2); l = 5 all; (6,6); (7,7) |
| 20 | 0 | l <= 3 all; (4,1); l = 5 all; (6,6); (7,7) |
| 24 | -2 | (2,1) |

Still to do for 5PN, l <= 7: s = -1, n = 20: (4,3), (4,4), (6,1)-(6,5), (7,1)-(7,6); s = 0, n = 20, l + m even only
(chi and h^L vanish for l + m odd): (4,2), (4,4), (6,2), (6,4), (7,1), (7,3), (7,5); s = -2, n = 24: every mode
with 2 <= l <= 7 except (2,1).
