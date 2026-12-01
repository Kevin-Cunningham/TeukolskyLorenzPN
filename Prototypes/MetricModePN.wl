(* ::Package:: *)

(* [Claude-generated] MetricModePN.wl

   One (l, m) mode of the Lorenz-gauge metric perturbation of a circular equatorial orbit, outside the orbit, complete to
   a requested PN order relative to the mode's own leading term:

     MetricModePN[l, m, a, r0, {\[Eta], PN}]

   returns <|"h" -> <|"lplp" -> .., ...|> (the ten DDKW tetrad projections of h_ab, SeriesData in \[Eta], functions of r, r0, a),
             "RelativeOrders" -> relative order reached by each component (beyond its own leading term),
             "Inputs" -> the LorenzFieldPN orders and kappa orders used|>.

   PN counts 2 relative orders of \[Eta] per PN order (r ~ \[Eta]^-2): 5PN = 10 relative orders.  The input orders are chosen
   automatically and raised until every component reaches 2 PN relative orders (the s = 2 sector loses three orders to an
   internal 1/omega cancellation, so its fields start three orders higher).  Fields: LorenzFieldPN (Kernel/LorenzPN.wl);
   kappa: Prototypes/KappaPN_circular.wl, from the stored results in Prototypes/KappaPN_results when one of high enough
   order exists (otherwise computed).  Requires Teukolsky` (with LorenzPN), KappaPN_circular.wl and MetricPN.wl loaded. *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "MetricPN.wl"}]];

$MetricModePNKappaDir = FileNameJoin[{DirectoryName[$InputFileName], "KappaPN_results"}];

(* LorenzFieldPN with n terms gives Floor[n/2] + 1 relative orders *)
metricModeTerms[rel_] := 2 (rel - 1);

(* kappa_ll: the stored result of the lowest order >= P, else computed *)
metricModeKappaDiag[l_, m_, a_, P_] := metricModeKappaDiag[l, m, a, P] = Module[{files, ps, best},
  files = FileNames["kappa_" <> ToString[l] <> ToString[m] <> "_sym_P*.m", $MetricModePNKappaDir];
  ps = ToExpression[StringCases[FileBaseName[#], "_P" ~~ d : DigitCharacter .. :> d][[1]]] & /@ files;
  best = Select[Transpose[{ps, files}], #[[1]] >= P &];
  If[best =!= {}, Get[SortBy[best, First][[1, 2]]] /. Global`a -> a, KappaPNDiagonal[l, m, a, P]]];

(* the kappa entries of MetricPN: kappa_ll and kappa_lj, j = l +- 2 (all vanish for l + m odd) *)
metricModeKappa[l_, m_, a_, P_] := Module[{kd, js},
  If[OddQ[l + m], Return[{}]];
  kd = metricModeKappaDiag[l, m, a, P];
  js = Select[{l - 2, l + 2}, # >= Abs[m] &];
  Join[{{l, kd["Up"]}}, Table[
    {j, KappaPNOffDiagonal[l, j, m, a, P, "Traces" -> (kpnTraceFromResult /@ {kd, metricModeKappaDiag[j, m, a, P]})]["Up"]},
    {j, js}]]];

(* relative order beyond the true leading term (leading coefficients tested numerically) *)
metricModeRelOrder[x_SeriesData] := Module[{k = 1},
  While[k <= Length[x[[3]]] && metricPNZeroQ[x[[3, k]]], k++];
  If[k > Length[x[[3]]], Infinity, (x[[5]] - x[[4]] - (k - 1))/x[[6]]]];
metricModeRelOrder[0] := Infinity;
metricModeRelOrder[_] := Infinity;   (* exact (no truncation) *)

(* leading powers of \[Eta] of the ten projections for l + m even (the same for every such mode; l + m odd modes start one power
   higher).  "5PN absolute" keeps every component up to and including \[Eta]^(leading + 10). *)
$MetricModePNLeading = {2, 2, -3, -3, -1, -1, -1, -1, 3, -2};

truncTo[x_SeriesData, T_] := x + SeriesData[x[[1]], 0, {}, T, T, 1];
truncTo[x_, T_] := x + SeriesData[Global`\[Eta], 0, {}, T, T, 1];
achieved[x_SeriesData] := x[[5]]/x[[6]];
achieved[_] := Infinity;

Options[MetricModePN] = {"Theta" -> Pi/2, "MaxIterations" -> 3, "Extra" -> <|"s2" -> 4, "s1" -> 1, "s0" -> 1, "kappa" -> 1|>,
  "Verbose" -> True};

MetricModePN[l_Integer, m_Integer, a_, r0_, {\[Eta]_Symbol, pn_}, OptionsPattern[]] := Module[
  {R = Round[2 pn], extra = OptionValue["Extra"], spec, fields, kappa, tot, h, T, ach, it = 0, deficit, inputs, vb = OptionValue["Verbose"], t0 = AbsoluteTime[]},
  T = $MetricModePNLeading + R + 1;   (* the O(\[Eta]^T) of each component *)
  spec = {{"Psi+2", 2, "Lorenz", "s2"}, {"Psi-2", -2, "Lorenz", "s2"}, {"Psi+1", 1, "Lorenz", "s1"}, {"Psi-1", -1, "Lorenz", "s1"},
    {"chi", 0, "Lorenz", "s0"}, {"hL", 0, "LorenzTrace", "s0"}};
  While[True,
    it++;
    inputs = <|"terms" -> AssociationMap[metricModeTerms[R + extra[#]] &, {"s2", "s1", "s0"}], "kappaP" -> R + extra["kappa"]|>;
    fields = Association @ Table[f[[1]] -> LorenzFieldPN[f[[2]], l, m, a, r0, {\[Eta], inputs["terms"][f[[4]]]}, "Type" -> f[[3]]]["\[ScriptCapitalI]"][Global`r], {f, spec}];
    fields = Select[fields, # =!= 0 &];
    kappa = metricModeKappa[l, m, a, inputs["kappaP"]];
    If[kappa =!= {}, fields["kappa"] = kappa];
    If[vb, Print["MetricModePN (", l, ",", m, ") iteration ", it, ": inputs ", inputs, " (", Round[AbsoluteTime[] - t0], " s)"]];
    h = Association @ Table[sec -> MetricPN[fields, l, m, {\[Eta]}, "Theta" -> OptionValue["Theta"], "Sectors" -> {sec},
        "KappaNormalization" -> "DDKW", "Frequency" -> m/(r0^(3/2) + a \[Eta]^3)], {sec, {"s2", "s1", "s0"}}];
    tot = Merge[Values[h], Total];
    ach = achieved /@ Values[tot];
    deficit = Max[T - ach];
    If[vb, Print["  truncation reached ", ach, ", target ", T, " (", Round[AbsoluteTime[] - t0], " s)"]];
    If[deficit <= 0 || it >= OptionValue["MaxIterations"], Break[]];
    (* raise every sector (the total can lose orders to cancellations between sectors) *)
    extra = Map[# + deficit &, extra]];
  If[deficit > 0, Print["MetricModePN: (", l, ",", m, ") is short of the target by ", deficit, " orders of \[Eta]"]];
  <|"h" -> AssociationThread[Keys[tot], MapThread[If[#2 <= #3, truncTo[#1, #2], #1] &, {Values[tot], T, ach}]],
    "Complete" -> deficit <= 0, "TruncationOrders" -> T, "Inputs" -> inputs, "l" -> l, "m" -> m, "PN" -> pn|>
];

(* write one mode to <dir>/h_<l>_<m>_<PN>PN.m (readable; Get returns the association) *)
MetricModePNExport[res_Association, dir_String, a_] := Module[{file, hdr},
  Quiet[CreateDirectory[dir]];
  file = FileNameJoin[{dir, "h_" <> ToString[res["l"]] <> "_" <> ToString[res["m"]] <> "_" <> ToString[res["PN"]] <> "PN.m"}];
  hdr = "(* Lorenz-gauge metric perturbation, mode (l, m) = (" <> ToString[res["l"]] <> ", " <> ToString[res["m"]] <>
    "), circular equatorial orbit of radius r0 in Kerr (M = 1, spin " <> ToString[a, InputForm] <> "), outside the orbit (r > r0), at theta = Pi/2.\n" <>
    "   Ten projections of h_ab onto the unnormalised Kinnersley tetrad of arXiv:2306.16459 (l+, l-, m+, m-):\n" <>
    "   " <> ToString[$MetricPNComponents, InputForm] <> ".\n" <>
    "   PN bookkeeping: r -> r/eta^2, r0 -> r0/eta^2; eta -> 1 gives the physical value. Every component is complete up to and\n" <>
    "   including eta^(T - 1), T = \"TruncationOrders\" (" <> ToString[res["PN"]] <> "PN absolute) when \"Complete\" -> True; otherwise each component\n" <>
    "   is complete up to the O(eta^k) term of its SeriesData, k = \"ReachedOrders\" = " <> ToString[achieved /@ Values[res["h"]], InputForm] <> ".\n" <>
    "   Target T = " <> ToString[res["TruncationOrders"], InputForm] <> ". Mode function convention: the physical\n" <>
    "   perturbation is Re sum_{l,m} h_lm e^{i m (phi - Omega t)}, summed over m = -l..l as in pybhpt.lorenz_metric.\n" <>
    "   Complete -> " <> ToString[res["Complete"]] <> ". Inputs (LorenzFieldPN terms, kappa order): " <> ToString[res["Inputs"], InputForm] <> ".\n" <>
    "   Generated by Prototypes/MetricModePN.wl on " <> DateString[{"Year", "-", "Month", "-", "Day"}] <> ". *)\n\n";
  WriteString[file, hdr, ToString[Append[res, "ReachedOrders" -> (achieved /@ Values[res["h"]])], InputForm], "\n"]; Close[file];
  file];
