#!/usr/bin/env wolframscript
(* [Claude-generated] Compares MetricPN, fed with the PN Lorenz fields of Kernel/LorenzPN.wl (LorenzFieldPN, outside
   the orbit), with the pybhpt-Lorenz metric modes (no kappa),
   sector by sector, at r = 3 r0/2 outside a circular equatorial orbit.
   Environment: ORD (TeukolskyRadialPN terms, default 8), REF (json from MetricPN_pybhpt_reference.py),
   L, M (default 2, 2), A (default 1/2) *)

dir = DirectoryName[$InputFileName];
PacletDirectoryLoad[ParentDirectory[dir]];
<< Teukolsky`;
Get[FileNameJoin[{dir, "MetricPN.wl"}]];

env[k_, d_] := With[{v = Environment[k]}, If[StringQ[v], ToExpression[v], d]];
ord = env["ORD", 8]; secs = env["SECTORS", {"s2", "s1", "s0"}]; nth = env["NTHETA", 2]; l = env["L", 2]; m = env["M", 2]; av = env["A", 1/2];
ref = Import[Environment["REF"], "RawJSON"];

spec = {{"Psi+2", 2, "Lorenz"}, {"Psi-2", -2, "Lorenz"}, {"Psi+1", 1, "Lorenz"}, {"Psi-1", -1, "Lorenz"},
  {"chi", 0, "Lorenz"}, {"hL", 0, "LorenzTrace"}};
t0 = AbsoluteTime[];
fields = Association @ Table[
  Module[{F},
    F = LorenzFieldPN[f[[2]], l, m, a, r0, {\[Eta], ord}, "Type" -> f[[3]]]["\[ScriptCapitalI]"][r];
    Print[f[[1]], ": orders ", {F[[4]], F[[5]]}/F[[6]], " (", Round[AbsoluteTime[] - t0], " s)"];
    f[[1]] -> F],
  {f, spec}];

num[v_List] := v[[1]] + I v[[2]];
Do[
  Module[{pn, th = If[thn == 1, Pi/2, 1]},
    pn = MetricPN[fields, l, m, {\[Eta]}, "Theta" -> th, "Sectors" -> {sec}, "Frequency" -> m/(r0^(3/2) + a \[Eta]^3)];
    Print["theta=", th, " ", sec, ": PN leading / truncation orders ", (#[[4]]/#[[6]]) & /@ Values[pn], " / ", (#[[5]]/#[[6]]) & /@ Values[pn], " (", Round[AbsoluteTime[] - t0], " s)"];
    Do[
      If[Abs[e["theta"] - N[th]] < 10^-12,
        Module[{rv = Rationalize[e["r0"]], vals, numv, err},
          vals = N[Normal[Values[pn]] /. {\[Eta] -> 1, r0 -> rv, r -> 3 rv/2, a -> av}, 20];
          numv = num /@ e[sec];
          err = Max[Abs[vals - numv]]/Max[Abs[numv]];
          Print["   r0=", rv, ": max rel. difference = ", ScientificForm[N[err], 3]]]],
      {e, ref}]],
  {thn, nth}, {sec, secs}];
Print["total time ", Round[AbsoluteTime[] - t0], " s"];
