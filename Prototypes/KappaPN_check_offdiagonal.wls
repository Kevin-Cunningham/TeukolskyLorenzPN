(* This whole file was written by Claude. *)
(* Purpose: compare the PN series of the coupled modes kappa_lj, j = l +- 2 (KappaPNOffDiagonal in
   Prototypes/KappaPN_circular.wl) with the same closed-form expression evaluated with the numerical TeukolskyRadial
   solutions, at a = 3/5 and r0 = 100, 1000, 10000. *)
dir = DirectoryName[$InputFileName];
PacletDirectoryLoad[ParentDirectory[dir]];
<<Teukolsky`;
Get[FileNameJoin[{dir, "KappaPN_circular.wl"}]];
av = 3/5;
Do[
{l, j, m} = ljm; Pj = 2;
Print[ljm, " time ", AbsoluteTiming[od = KappaPNOffDiagonal[l, j, m, a, Pj];][[1]], " orders ", {#[[4]], #[[5]]} & /@ {od["Up"], od["In"]}];

Do[
 orbit = KerrGeoOrbit[N[av, 34], N[r0v, 34], 0, 1]; wv = m/(r0v^(3/2) + N[av, 34]);
 ups = orbit["Frequencies"][[4]];
 fld[ll_] := Module[{R = TeukolskyRadial[0, ll, m, N[av, 34], wv], S = SpinWeightedSpheroidalHarmonicS[0, ll, m, N[av, 34] wv, Method -> {"SphericalExpansion", "NumTerms" -> 20}], W, c, r0n = N[r0v, 34]},
   W = (r0n^2 - 2 r0n + av^2) (R["In"][r0n] R["Up"]'[r0n] - R["Up"][r0n] R["In"]'[r0n]);
   c = 4 (-4 Pi r0n^2 S[Pi/2, 0])/ups;
   <|"Up" -> (c R["In"][r0n] R["Up"][#]/W &), "In" -> (c R["Up"][r0n] R["In"][#]/W &), "S" -> S|>];
 fl = fld[l]; fj = fld[j];
 q = av^2 (2 Pi NIntegrate[fl["S"][th, 0] fj["S"][th, 0] Cos[th]^2 Sin[th], {th, 0, Pi}, WorkingPrecision -> 30])/(2 (fl["S"]["Eigenvalue"] - fj["S"]["Eigenvalue"]));
 rat = fl["S"][Pi/2, 0]/fj["S"][Pi/2, 0];
 numUp = q (fl["Up"][N[3 r0v/2, 34]] - rat fj["Up"][N[3 r0v/2, 34]]); numIn = q (fl["In"][N[r0v/2, 34]] - rat fj["In"][N[r0v/2, 34]]);
 ev[s_, rv_, P1_] := N[Normal[kpnTrunc[s, s[[4]] + P1 - 1]] /. lr -> Log[r] /. {\[Eta] -> 1, r0 -> r0v, r -> rv, a -> av}, 30];
 Print["  r0=", r0v, " rel err with 1,2,3 orders: Up(3r0/2) ", N[Abs[Table[ev[od["Up"], 3 r0v/2, P1]/numUp - 1, {P1, 3}]], 3], "  In(r0/2) ", N[Abs[Table[ev[od["In"], r0v/2, P1]/numIn - 1, {P1, 3}]], 3]],
 {r0v, {100, 1000, 10000}}], {ljm, {{2, 4, 2}, {3, 1, 1}}}];
