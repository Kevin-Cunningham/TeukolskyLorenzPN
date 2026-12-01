#!/usr/bin/env wolframscript
(* [Claude-authored] LorenzFieldPN against the numerical Lorenz modes: Z^I R_up at r = 3 r0/2 and Z^H R_in at r = r0/2.
   The relative error must fall as r0^-(k/2) with k the number of relative orders kept (k = 6 for n = 10).
   Environment (optional): ORD (default 10), MODES (default {{2,2}}), CASES (default all six fields) *)
repo = FileNameDrop[ExpandFileName[First[$ScriptCommandLine]], -2];
PacletDirectoryLoad[repo];
<<Teukolsky`;
env[k_, def_] := With[{e = Environment[k]}, If[StringQ[e], ToExpression[e], def]];
ord = env["ORD", 10]; modes = env["MODES", {{2, 2}}];
cases = env["CASES", {{-2, "Lorenz"}, {-1, "Lorenz"}, {0, "Lorenz"}, {0, "LorenzTrace"}, {1, "Lorenz"}, {2, "Lorenz"}}];
radii = {100, 1000, 10000}; av = 1/2; ok = True;
Do[Module[{s = c[[1]], type = c[[2]], l = lm[[1]], m = lm[[2]], F, t, errs, slopes},
   If[l < Abs[s], Continue[]];
   t = First@AbsoluteTiming[F = LorenzFieldPN[s, l, m, a, r0, {\[Eta], ord}, "Type" -> type]];
   If[F["\[ScriptCapitalI]"][r] === 0, Print[type, " s=", s, " l=", l, " m=", m, "  vanishes identically (l + m odd)"]; Continue[]];
   errs = Table[Module[{orbit, mode, ev},
      orbit = KerrGeoOrbit[N[av, 40], N[rv, 40], 0, 1];
      mode = TeukolskyPointParticleMode[s, l, m, orbit, "SourceType" -> type];
      ev[key_, rf_] := Abs[(Normal[F[key][rf]] /. {r0 -> rv, a -> av, \[Eta] -> 1})/mode["ExtendedHomogeneous" -> key][N[rf, 40]] - 1];
      {ev["\[ScriptCapitalI]", 3 rv/2], ev["\[ScriptCapitalH]", rv/2]}], {rv, radii}];
   slopes = -Log10[errs[[3]]/errs[[2]]];
   If[Min[slopes] < (Floor[ord/2] + 1)/2 - 0.3, ok = False];
   Print[type, " s=", s, " l=", l, " m=", m, " n=", ord, "  ", Round[t, 0.1], " s  errors (I, H) at r0 = 100, 1000, 10^4: ",
     ScientificForm[N[#], 2] & /@ Flatten[errs], "  slopes ", Round[slopes, 0.01]]],
  {c, cases}, {lm, modes}];
Print[If[ok, "PASS", "FAIL"]];
Exit[If[ok, 0, 1]];
