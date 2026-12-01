(* This whole file was written by Claude. *)
(* Purpose: compare the PN series of the diagonal kappa_ll (Prototypes/KappaPN_circular.wl) with the numerical
   KappaPointParticleMode at r0 = 100, 1000, 10000.
   Environment: L, M, P (highest relative order in eta), A (spin: "sym" for symbolic, or an exact number such as 3/5).
   Run from any directory: L=1 M=1 P=5 A=3/5 wolframscript -file Prototypes/KappaPN_check_vs_numerical.wls *)
dir = DirectoryName[$InputFileName];
PacletDirectoryLoad[ParentDirectory[dir]];
<<Teukolsky`;
Get[FileNameJoin[{dir, "KappaPN_circular.wl"}]];
l = ToExpression[Environment["L"]]; m = ToExpression[Environment["M"]]; P = ToExpression[Environment["P"]];
aa = If[Environment["A"] === "sym", a, ToExpression[Environment["A"]]];
tag = "kappa_" <> ToString[l] <> ToString[m] <> "_" <> Environment["A"] <> "_P" <> ToString[P];
Print[tag, "  total time ", AbsoluteTiming[res = KappaPNDiagonal[l, m, aa, P, "UBCacheFile" -> FileNameJoin[{$TemporaryDirectory, "KappaPN_UBcache.m"}], "Verbose" -> True];][[1]]];
Print["orders Up, In: ", {#[[4]], #[[5]]} & /@ (res /@ {"Up", "In"}), "  Up residual: ", res["UpResidual"]];
av = If[aa === a, 3/5, aa];
Do[
 orbit = KerrGeoOrbit[N[av, 34], N[r0v, 34], 0, 1];
 mode = Quiet[Teukolsky`LorenzKappa`KappaPointParticleMode[l, m, orbit]];
 ev[s_, rv_, P1_] := N[Normal[kpnTrunc[s, s[[4]] + P1 - 1]] /. lr -> Log[r] /. {\[Eta] -> 1, r0 -> r0v, r -> rv, a -> av}, 30];
 Print["r0=", r0v];
 Do[Print["   orders kept ", P1, ": rel err Up(3r0/2), Up(r0), In(r0), In(r0/2): ",
   N[Abs[{ev[res["Up"], 3 r0v/2, P1]/mode["Up"][N[3 r0v/2, 34]] - 1, ev[res["Up"], r0v, P1]/mode["Up"][N[r0v, 34]] - 1,
      ev[res["In"], r0v, P1]/mode["In"][N[r0v, 34]] - 1, ev[res["In"], r0v/2, P1]/mode["In"][N[r0v/2, 34]] - 1}], 3]], {P1, Range[Max[1, P - 2], P + 1]}],
 {r0v, {100, 1000, 10000}}];
