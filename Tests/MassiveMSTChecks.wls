#!/usr/bin/env wolframscript
(* Checks for Kernel/MassiveMST.wl: run with  wolframscript -file Tests/MassiveMSTChecks.wls  *)
PacletDirectoryLoad[DirectoryName[$InputFileName, 2]];
Needs["Teukolsky`"]; Needs["SpinWeightedSpheroidalHarmonics`"];
Get["Teukolsky`MassiveMST`"];

wp = 60;
{l, m} = {2, 2}; a = 7/10; w = 3/10; gam = 3/10;
lam = SpinWeightedSpheroidalEigenvalue[0, l, m, N[a w, wp]];
Delta[r_] := r^2 - 2 r + a^2; Kr[r_] := (r^2 + a^2) w - m a;
radialOp[f_, df_, ddf_, r_, mu2_] := Delta[r] ddf + 2 (r - 1) df + (Kr[r]^2/Delta[r] - lam - mu2 r^2) f;
(* second derivative from the analytic first derivative *)
d2[F_, r_, e_: 10^-20] := (F[r + e][[2]] - F[r - e][[2]])/(2 e);
rel[x_, y_] := Abs[x - y]/Abs[y];
(* print exact-zero-to-accuracy results as a bound *)
show[l_List] := show /@ l;
show[x_] := If[x == 0, "<1e-" <> ToString[Floor[Accuracy[x]]], ScientificForm[N[x, 3]]];
radii = SetPrecision[{2.5, 6, 15}, wp];

Print["1. mu2 = 0 coefficients vs repo MST (s = 0):"];
With[{nu = 1.7 + 0.1 I, n = 3, eps = 2 w, k = Sqrt[1 - a^2]},
 Module[{tau = (eps - m a)/k, c},
  c = MassiveMSTCoefficients[m, a, w, lam, 0, nu, n];
  Print["   ", Abs[c - Through[{Teukolsky`MST`MST`Private`\[Alpha], Teukolsky`MST`MST`Private`\[Beta], Teukolsky`MST`MST`Private`\[Gamma]}[a, eps, k, tau, nu, lam, 0, m, n]]]]]];

Print["2. nu at mu2 = 0 vs repo:"];
nuRepo = Teukolsky`MST`RenormalizedAngularMomentum`RenormalizedAngularMomentum[0, l, m, N[a, wp], N[w, wp], lam];
nuM = MassiveRenormalizedAngularMomentum[m, a, w, lam, 0, nuRepo, WorkingPrecision -> wp];
Print["   nu = ", N[nuRepo, 12], ", |diff| ", show[Abs[nuM - nuRepo]]];

Print["3. R_in(mu2 = 0) / repo R_in constant in r:"];
R = TeukolskyRadial[0, l, m, N[a, wp], N[w, wp], Method -> "MST"];
Rin0 = MassiveMSTIn[l, m, a, w, lam, 0];
ratios = Table[Rin0[r][[1]]/R["In"][r], {r, radii}];
Print["   ", show[Abs[ratios/First[ratios] - 1]]];

Print["4. massive ODE residual (mu2 = 0.01), relative:"];
RinM = MassiveMSTIn[l, m, a, w, lam, 1/100];
Print["   ", show[Table[With[{f = RinM[r]}, Abs[radialOp[f[[1]], f[[2]], d2[RinM, r], r, 1/100]]/Abs[Kr[r]^2/Delta[r] f[[1]]]], {r, radii}]]];

Print["5. R kappa_p - (r^2 + a^2 gamma) R_in, relative:"];
kin = KappaParticularIn[l, m, a, w, lam, gam];
Print["   ", show[Table[With[{kp = kin[r], h = kin["In"][r][[1]]},
   rel[radialOp[kp[[1]], kp[[2]], d2[kin, r], r, 0], (r^2 + a^2 gam) h]], {r, radii}]]];

Print["6. same for h = repo R_up (via R_up = cin R_in + cout R_out):"];
hUp = {R["Up"][#], R["Up"]'[#]} &;
cs = KappaHomogeneousDecomposition[kin, hUp, radii[[2]]];
Print["   decomposition check at other radii: ",
  show[Table[rel[cs . {kin["In"][r][[1]], Conjugate[kin["In"][r][[1]]]}, hUp[r][[1]]], {r, radii}]]];
kup = KappaParticular[kin, cs];
Print["   ", show[Table[With[{kp = kup[r]},
   rel[radialOp[kp[[1]], kp[[2]], d2[kup, r], r, 0], (r^2 + a^2 gam) hUp[r][[1]]]], {r, radii}]]];

