#!/usr/bin/env wolframscript
(* Checks for the massive MST Up series and the analytic (mu2, lambda) derivatives in Kernel/MassiveMST.wl.
   Run with  wolframscript -file Tests/MassiveMSTUpAnalytic.wls  *)
repo = DirectoryName[$InputFileName, 2];
PacletDirectoryLoad[repo];
Needs["Teukolsky`"]; Needs["SpinWeightedSpheroidalHarmonics`"];
Get["Teukolsky`MassiveMST`"];

wp = 60;
t0 = AbsoluteTime[]; stamp[] := Print["   [", Round[AbsoluteTime[] - t0], " s]"];
{l, m} = {2, 2}; a = 7/10; w = 3/10; gam = 3/10;
lam = SpinWeightedSpheroidalEigenvalue[0, l, m, N[a w, wp]];
Delta[r_] := r^2 - 2 r + a^2; Kr[r_] := (r^2 + a^2) w - m a;
radialOp[{f_, df_}, ddf_, r_, mu2_] := Delta[r] ddf + 2 (r - 1) df + (Kr[r]^2/Delta[r] - lam - mu2 r^2) f;
d2[F_, r_, e_: 10^-20] := (F[r + e][[2]] - F[r - e][[2]])/(2 e);
rel[x_, y_] := Abs[x - y]/Abs[y];
show[l_List] := show /@ l;
show[x_] := If[x == 0, "<1e-" <> ToString[Floor[Accuracy[x]]], ScientificForm[N[x, 3]]];
radii = SetPrecision[{3, 10, 50}, wp];

Print["1. Up solution"];
R = TeukolskyRadial[0, l, m, N[a, wp], N[w, wp], Method -> "MST"];
up0 = MassiveMSTUp[l, m, a, w, lam, 0, "Normalization" -> "Infinity"];
ratios = Table[up0[r][[1]]/R["Up"][r], {r, radii}];
Print["   mu2 = 0: R_up / repo R_up constant in r:  ", show[Abs[ratios/First[ratios] - 1]]];
upM = MassiveMSTUp[l, m, a, w, lam, 1/100];
Print["   mu2 = 0.01: ODE residual (relative):       ",
  show[Table[Abs[radialOp[upM[r], d2[upM, r], r, 1/100]]/Abs[Kr[r]^2/Delta[r] upM[r][[1]]], {r, radii}]]];
inM = MassiveMSTIn[l, m, a, w, lam, 1/100];
Print["   mu2 = 0.01: Wronskian Delta W[in, up] constant: ",
  show[Abs[#/First[#] - 1] &[Table[Delta[r] (inM[r][[1]] upM[r][[2]] - inM[r][[2]] upM[r][[1]]), {r, radii}]]]];

stamp[];
Print["2. Analytic vs finite-difference derivatives (In, horizon normalisation):"];
{tA, kinA} = AbsoluteTiming[KappaParticularAnalytic[l, m, a, w, lam, gam, "In"]];
{tF, kinF} = AbsoluteTiming[KappaParticularIn[l, m, a, w, lam, gam, "Normalization" -> "Horizon"]];
{tA2, vA} = AbsoluteTiming[Table[kinA[r], {r, radii}]];
{tF2, vF} = AbsoluteTiming[Table[kinF[r], {r, radii}]];
Print["   kappa, kappa' relative difference: ", show[MapThread[rel, {vF, vA}, 2]]];
Print["   timing (setup + 3 points): analytic ", Round[tA + tA2, 0.1], " s, finite difference ", Round[tF + tF2, 0.1], " s"];
Print["   precision carried by kappa: analytic ", Round[Precision[vA[[2, 1]]]], ", finite difference ", Round[Precision[vF[[2, 1]]]]];

stamp[];
Print["3. Up particular solution: R kappa - (r^2 + a^2 gamma) R_up, relative:"];
kup = KappaParticularAnalytic[l, m, a, w, lam, gam, "Up"];
Print["   ", show[Table[rel[radialOp[kup[r], d2[kup, r], r, 0], (r^2 + a^2 gam) kup["Radial"][r][[1, 1]]], {r, radii}]]];

stamp[];
Print["4. Against the repo's Up boundary data (KappaUpBC, 40 digits):"];
pr = 40; aN = N[a, pr]; wN = N[w, pr]; lamN = N[lam, pr];
bcI = Teukolsky`LorenzKappa`Private`KappaUpBC[l, m, aN, wN, lamN];
rI = bcI["r\[ScriptCapitalI]"];
(* first asymptotic coefficient d1 of h = e^{i w r} (r/2)^{2 i w} r^-1 (1 + d1/r + ...) *)
Module[{hh, ode, rr, d1s, d2s, ser},
  hh = Exp[I w rr] (rr/2)^(2 I w) (1 + d1s/rr + d2s/rr^2)/rr;
  ode = (rr^2 - 2 rr + a^2) D[hh, rr, rr] + 2 (rr - 1) D[hh, rr] + ((((rr^2 + a^2) w - m a)^2)/(rr^2 - 2 rr + a^2) - lamS) hh;
  ser = Series[Simplify[ode/(Exp[I w rr] (rr/2)^(2 I w))], {rr, Infinity, 2}];
  d1 = d1s /. First[Solve[SeriesCoefficient[ser, 1] == 0, d1s]] /. lamS -> lamN];
Print["   r_inf = ", N[rI, 5], ",  d1 = ", N[d1, 10]];
f = kup["Radial"][rI];
Print["   h vs R_up:                                ", show[{rel[f[[1, 1]], bcI["h\[ScriptCapitalI]"]], rel[f[[1, 2]], bcI["dh\[ScriptCapitalI]"]]}]];
Print["   kappa2 vs (1/2) d_mu2 R_up + i d1/(4 w) R_up: ",
  show[{rel[f[[2, 1]]/2 + I d1/(4 w) f[[1, 1]], bcI["\[Kappa]2\[ScriptCapitalI]"]], rel[f[[2, 2]]/2 + I d1/(4 w) f[[1, 2]], bcI["d\[Kappa]2\[ScriptCapitalI]"]]}]];
Print["   kappa0 vs (1/2) d_lambda R_up:            ",
  show[{rel[f[[3, 1]]/2, bcI["\[Kappa]0\[ScriptCapitalI]"]], rel[f[[3, 2]]/2, bcI["d\[Kappa]0\[ScriptCapitalI]"]]}]];
stamp[];
