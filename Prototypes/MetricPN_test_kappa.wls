#!/usr/bin/env wolframscript
(* [Claude-generated] The full s = 0 sector of MetricPN (h^L, chi and kappa = kappa_ll S_l + kappa_{l,l+2} S_{l+2}) against
   pybhpt-Lorenz with kappa ("s0k" of MetricPN_pybhpt_reference.py), outside a circular equatorial orbit.
   kappa_ll is read from Prototypes/KappaPN_results (KappaPNDiagonal), kappa_{l,l+2} is computed with
   KappaPNOffDiagonal of Prototypes/KappaPN_circular.wl (read-only use).
   Environment: ORD (LorenzFieldPN terms, default 8), REF, L, M (default 2, 2), A (default 1/2), NTHETA (1: pi/2 only) *)

dir = DirectoryName[$InputFileName];
PacletDirectoryLoad[ParentDirectory[dir]];
<< Teukolsky`;
Get[FileNameJoin[{dir, "KappaPN_circular.wl"}]];
Get[FileNameJoin[{dir, "MetricPN.wl"}]];

env[k_, d_] := With[{v = Environment[k]}, If[StringQ[v], ToExpression[v], d]];
ord = env["ORD", 8]; l = env["L", 2]; m = env["M", 2]; av = env["A", 1/2]; nth = env["NTHETA", 2];
ref = Import[Environment["REF"], "RawJSON"];

t0 = AbsoluteTime[];
fields = <|"chi" -> LorenzFieldPN[0, l, m, a, r0, {\[Eta], ord}, "Type" -> "Lorenz"]["\[ScriptCapitalI]"][r],
  "hL" -> LorenzFieldPN[0, l, m, a, r0, {\[Eta], ord}, "Type" -> "LorenzTrace"]["\[ScriptCapitalI]"][r]|>;
kdiag = Get[FileNameJoin[{dir, "KappaPN_results", "kappa_" <> ToString[l] <> ToString[m] <> "_sym_P5.m"}]]["Up"];
koff = KappaPNOffDiagonal[l, l + 2, m, a, 4]["Up"];
Print["kappa_ll orders ", {kdiag[[4]], kdiag[[5]]}/kdiag[[6]], ", kappa_l,l+2 orders ", {koff[[4]], koff[[5]]}/koff[[6]],
  ", hL orders ", {#[[4]], #[[5]]}/#[[6]] &[fields["hL"]], " (", Round[AbsoluteTime[] - t0], " s)"];
fields["kappa"] = {{l, kdiag}, {l + 2, koff}};

num[v_List] := v[[1]] + I v[[2]];
Do[
  Module[{pn, th = If[thn == 1, Pi/2, 1]},
    pn = MetricPN[fields, l, m, {\[Eta]}, "Theta" -> th, "Sectors" -> {"s0"}, "KappaNormalization" -> "DDKW",
      "Frequency" -> m/(r0^(3/2) + a \[Eta]^3)];
    Print["theta=", th, " s0 with kappa: PN leading / truncation orders ", (#[[4]]/#[[6]]) & /@ Values[pn], " / ",
      (#[[5]]/#[[6]]) & /@ Values[pn], " (", Round[AbsoluteTime[] - t0], " s)"];
    Do[
      If[Abs[e["theta"] - N[th]] < 10^-12,
        Module[{rv = Rationalize[e["r0"]], vals, numv},
          vals = N[Normal[Values[pn]] /. {\[Eta] -> 1, r0 -> rv, r -> 3 rv/2, a -> av}, 20];
          numv = num /@ e["s0k"];
          Print["   r0=", rv, ": max rel. difference = ", ScientificForm[N[Max[Abs[vals - numv]]/Max[Abs[numv]]], 3],
            "   (without kappa in PN: ", ScientificForm[N[Max[Abs[(num /@ e["s0"]) - numv]]/Max[Abs[numv]]], 3], " is the size of kappa's contribution)"]]],
      {e, ref}]],
  {thn, nth}];
Print["total time ", Round[AbsoluteTime[] - t0], " s"];
