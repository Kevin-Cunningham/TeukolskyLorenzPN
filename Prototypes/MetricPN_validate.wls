#!/usr/bin/env wolframscript
(* [Claude-generated] Validation of MetricPN for one (l, m) mode against pybhpt-Lorenz (MetricPN_pybhpt_reference.py),
   at theta = pi/2, r = 3 r0/2: sectors s2, s1 and the full s0 (h^L, chi and kappa), with the PN fields of
   Kernel/LorenzPN.wl (LorenzFieldPN) and kappa of Prototypes/KappaPN_circular.wl (read-only use).
   Environment: L, M, ORD (LorenzFieldPN terms for s = +-1, 0; default 12), ORD2 (s = +-2; default ORD + 4),
   KP (relative order of kappa_ll, default 5: reads KappaPN_results/kappa_<lm>_sym_P<KP>.m if present, else computes),
   A (default 1/2), METHOD (LorenzFieldPN Method, default Automatic), SECTORS, REF (json), OUT (optional: file for a one-line summary) *)

dir = DirectoryName[$InputFileName];
PacletDirectoryLoad[ParentDirectory[dir]];
<< Teukolsky`;
Get[FileNameJoin[{dir, "KappaPN_circular.wl"}]];
Get[FileNameJoin[{dir, "MetricPN.wl"}]];

env[k_, d_] := With[{v = Environment[k]}, If[StringQ[v], ToExpression[v], d]];
l = env["L", 2]; m = env["M", 2]; ord = env["ORD", 12]; ord2 = env["ORD2", ord + 4]; kp = env["KP", 5]; av = env["A", 1/2];
ref = Select[Import[Environment["REF"], "RawJSON"], Abs[#["theta"] - N[Pi/2]] < 10^-12 &];
t0 = AbsoluteTime[];
tm[] := ToString[Round[AbsoluteTime[] - t0]] <> " s";

spec = {{"Psi+2", 2, "Lorenz", ord2}, {"Psi-2", -2, "Lorenz", ord2}, {"Psi+1", 1, "Lorenz", ord}, {"Psi-1", -1, "Lorenz", ord},
  {"chi", 0, "Lorenz", ord}, {"hL", 0, "LorenzTrace", ord}};
meth = env["METHOD", Automatic]; secs = env["SECTORS", {"s2", "s1", "s0"}];
fields = Association @ Table[f[[1]] -> LorenzFieldPN[f[[2]], l, m, a, r0, {\[Eta], f[[4]]}, "Type" -> f[[3]], Method -> meth]["\[ScriptCapitalI]"][r], {f, spec}];
fields = Select[fields, # =!= 0 &];
Print["(", l, ",", m, ") fields: ", KeyValueMap[#1 -> If[Head[#2] === SeriesData, {#2[[4]], #2[[5]]}/#2[[6]], #2] &, fields], " (", tm[], ")"];

(* kappa: diagonal and the j = l +- 2 couplings (all vanish for l + m odd) *)
kappa = If[OddQ[l + m], {},
  Module[{file = FileNameJoin[{dir, "KappaPN_results", "kappa_" <> ToString[l] <> ToString[m] <> "_sym_P" <> ToString[kp] <> ".m"}], kd, js},
    kd = If[FileExistsQ[file], Get[file]["Up"], KappaPNDiagonal[l, m, a, kp]["Up"]];
    js = Select[{l - 2, l + 2}, # >= Abs[m] &];
    Join[{{l, kd}}, Table[{j, KappaPNOffDiagonal[l, j, m, a, Min[4, 2 Min[l, j]]]["Up"]}, {j, js}]]]];
If[kappa =!= {}, fields["kappa"] = kappa;
  Print["kappa modes ", kappa[[All, 1]], ", orders ", ({#[[4]], #[[5]]}/#[[6]]) & /@ kappa[[All, 2]], " (", tm[], ")"]];

num[v_List] := v[[1]] + I v[[2]];
summary = {};
Do[
  Module[{pn, errs, key = If[sec === "s0", "s0k", sec]},
    pn = MetricPN[fields, l, m, {\[Eta]}, "Theta" -> Pi/2, "Sectors" -> {sec}, "KappaNormalization" -> "DDKW",
      "Frequency" -> m/(r0^(3/2) + a \[Eta]^3)];
    errs = Table[
      Module[{rv = Rationalize[e["r0"]], vals, numv},
        vals = N[If[Head[#] === SeriesData, Normal[#], #] & /@ Values[pn] /. {\[Eta] -> 1, r0 -> rv, r -> 3 rv/2, a -> av}, 20];
        numv = num /@ e[key];
        {rv, N[Max[Abs[vals - numv]]/Max[Abs[numv]]]}],
      {e, ref}];
    (* l + m odd: the s = 0 fields vanish exactly for an equatorial orbit; pybhpt's sector is then quadrature noise *)
    If[AllTrue[Values[pn], # === 0 &],
      Print[sec, ": identically zero in PN; pybhpt max |h| = ", ScientificForm[Max[Abs[num /@ #[key]]] & /@ ref, 2]];
      Continue[]];
    Print[sec, ": relative orders ", If[Head[#] === SeriesData, (#[[5]] - #[[4]])/#[[6]], "-"] & /@ Values[pn],
      "; errors ", ScientificForm[#, 2] & /@ errs[[All, 2]], " at r0 = ", errs[[All, 1]],
      "; slope ", NumberForm[Log[errs[[-1, 2]]/errs[[-2, 2]]]/Log[errs[[-1, 1]]/errs[[-2, 1]]], 3], " (", tm[], ")"];
    AppendTo[summary, sec -> {errs[[-1, 2]], Log[errs[[-1, 2]]/errs[[-2, 2]]]/Log[errs[[-1, 1]]/errs[[-2, 1]]]}]],
  {sec, secs}];
If[StringQ[Environment["OUT"]],
  PutAppend[{l, m, ord, ord2, kp, summary}, Environment["OUT"]]];
