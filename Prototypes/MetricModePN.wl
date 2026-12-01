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

(* reference powers of \[Eta] of the ten projections: the leading powers for l + m even (the same for every such mode;
   l + m odd modes start one power higher), except l+l-, whose first two orders cancel (it starts at \[Eta]^4, two powers
   above its natural size m+m-/Delta ~ \[Eta]^2) and is referred to \[Eta]^2.  "N PN absolute" keeps every component up to
   and including \[Eta]^(reference + 2 N). *)
$MetricModePNLeading = {2, 2, -3, -3, -1, -1, -1, -1, 2, -2};

(* The single place that says how many orders beyond the requested absolute PN order each field must carry, in powers of
   \[Eta] ("ExtraOrders" of LorenzFieldPN).  They are the measured order losses of each field's contribution to h_ab
   relative to the target above, the same for every mode tested ((2,1), (2,2), (3,3); Prototypes/MetricPN_losses.wls):
   the s = +-2 contribution carries an internal 1/omega cancellation and starts below the total, s = +-1 and chi lose two
   orders to the cancellation between the sectors, h^L one.  kappa needs relative order P = 2 N (its leading term sits
   two powers below the components it feeds). *)
$MetricModePNExtraOrders = <|"Psi+2" -> 5, "Psi-2" -> 5, "Psi+1" -> 2, "Psi-1" -> 2, "chi" -> 2, "hL" -> 1|>;
metricModeKappaOrder[R_] := R;

$MetricModePNSpec = {{"Psi+2", 2, "Lorenz"}, {"Psi-2", -2, "Lorenz"}, {"Psi+1", 1, "Lorenz"}, {"Psi-1", -1, "Lorenz"},
  {"chi", 0, "Lorenz"}, {"hL", 0, "LorenzTrace"}};
metricModeSector[field_] := $MetricPNFields[field][[1]];
pnString[pn_] := ToString[pn] <> "PN";

truncTo[x_SeriesData, T_] := x + SeriesData[x[[1]], 0, {}, T x[[6]], T x[[6]], x[[6]]];
truncTo[x_, T_] := x + SeriesData[Global`\[Eta], 0, {}, T, T, 1];
achieved[x_SeriesData] := x[[5]]/x[[6]];
achieved[_] := Infinity;

(* assemble the three sectors from the fields (and kappa), compare with the target T *)
metricModeAssemble[fields_, l_, m_, th_] := Module[{h, tot, \[Eta] = Global`\[Eta], a = Global`a, r0 = Global`r0},
  h = Association @ Table[sec -> MetricPN[fields, l, m, {\[Eta]}, "Theta" -> th, "Sectors" -> {sec},
      "KappaNormalization" -> "DDKW", "Frequency" -> m/(r0^(3/2) + a \[Eta]^3)], {sec, {"s2", "s1", "s0"}}];
  tot = Merge[Values[h], Total];
  tot];

metricModeResult[tot_, T_, inputs_, l_, m_, pn_] := Module[{ach = achieved /@ Values[tot]},
  <|"h" -> AssociationThread[Keys[tot], MapThread[If[#2 <= #3, truncTo[#1, #2], #1] &, {Values[tot], T, ach}]],
    "Complete" -> Max[T - ach] <= 0, "TruncationOrders" -> T, "Inputs" -> inputs, "l" -> l, "m" -> m, "PN" -> pn|>];

Options[MetricModePN] = {"Theta" -> Pi/2, "MaxIterations" -> 3, "Verbose" -> True};

(* fields from LorenzFieldPN with an absolute cutoff, so that the order of every input is decided by LorenzPN alone (and
   its radial cache is shared with the Iridis sweeps); a shortfall raises the extra orders, never the term count *)
MetricModePN[l_Integer, m_Integer, a_, r0_, {\[Eta]_Symbol, pn_}, OptionsPattern[]] := Module[
  {R = Round[2 pn], extra = $MetricModePNExtraOrders, kP, T, fields, kappa, tot, ach, it = 0, deficit, inputs, vb = OptionValue["Verbose"], t0 = AbsoluteTime[]},
  T = $MetricModePNLeading + R + 1;
  kP = metricModeKappaOrder[R];
  While[True,
    it++;
    inputs = <|"PN" -> pnString[pn], "ExtraOrders" -> extra, "kappaP" -> kP|>;
    fields = Association @ Table[f[[1]] -> If[OddQ[l + m] && f[[2]] == 0, 0,
        LorenzFieldPN[f[[2]], l, m, a, r0, {\[Eta], pnString[pn]}, "Type" -> f[[3]], "ExtraOrders" -> extra[f[[1]]]]["\[ScriptCapitalI]"][Global`r]],
      {f, $MetricModePNSpec}];
    fields = Select[fields, # =!= 0 &];
    kappa = metricModeKappa[l, m, a, kP];
    If[kappa =!= {}, fields["kappa"] = kappa];
    If[vb, Print["MetricModePN (", l, ",", m, ") iteration ", it, ": inputs ", inputs, " (", Round[AbsoluteTime[] - t0], " s)"]];
    tot = metricModeAssemble[fields, l, m, OptionValue["Theta"]];
    ach = achieved /@ Values[tot];
    deficit = Max[T - ach];
    If[vb, Print["  truncation reached ", ach, ", target ", T, " (", Round[AbsoluteTime[] - t0], " s)"]];
    If[deficit <= 0 || it >= OptionValue["MaxIterations"], Break[]];
    extra = Map[# + deficit &, extra]; kP += deficit];
  If[deficit > 0, Print["MetricModePN: (", l, ",", m, ") is short of the target by ", deficit, " orders of \[Eta]"]];
  metricModeResult[tot, T, inputs, l, m, pn]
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


(* ---------------------------------------------------------------------------------------------------------------- *)
(* The same from stored fields: Results/LorenzPN/<dir>/<Type>_s<s>_l<l>_m<m>.m (Tools/ExportLorenzPN.wls, the Iridis
   sweeps), with the s = +-2 fields from dir2 (e.g. "5PN_extra3"), and kappa from the stored KappaPN results of order
   kappaP (KappaPN_results/kappa_<l><m>_sym_P<kappaP>.m, also for j = l +- 2).  Nothing is recomputed. *)
$MetricModePNFieldDir = FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName]], "Results", "LorenzPN"}];

metricModeFieldFile[dir_, field_, l_, m_, pn_] := Module[{s, type, file, d},
  {s, type} = Rest[SelectFirst[$MetricModePNSpec, #[[1]] === field &]];
  If[OddQ[l + m] && s == 0, Return[0]];   (* chi and h^L vanish exactly for an equatorial orbit *)
  file = FileNameJoin[{$MetricModePNFieldDir, dir, type <> "_s" <> ToString[s] <> "_l" <> ToString[l] <> "_m" <> ToString[m] <> ".m"}];
  If[FileExistsQ[file],
    d = Get[file]; d["Field"]["\[ScriptCapitalI]"] /. Global`eta -> Global`\[Eta],
    (* a missing file is computed exactly as MetricModePN would *)
    Print["MetricModePN: no ", FileNameTake[file], " in ", dir, "; computing it"];
    LorenzFieldPN[s, l, m, Global`a, Global`r0, {Global`\[Eta], pnString[pn]}, "Type" -> type,
      "ExtraOrders" -> $MetricModePNExtraOrders[field]]["\[ScriptCapitalI]"][Global`r]]];

Options[MetricModePNFromFiles] = {"Theta" -> Pi/2, "Verbose" -> True};
(* dirs: field -> directory under Results/LorenzPN, e.g. <|"Psi+2" -> "5PN_extra3", ...|>, or one directory for all *)
MetricModePNFromFiles[l_Integer, m_Integer, dirs_, pn_, OptionsPattern[]] := Module[
  {R = Round[2 pn], T, fields, kappa, tot, kP, t0 = AbsoluteTime[], dirOf},
  T = $MetricModePNLeading + R + 1; kP = metricModeKappaOrder[R];
  dirOf[f_] := If[StringQ[dirs], dirs, dirs[f]];
  fields = Association @ Table[f[[1]] -> metricModeFieldFile[dirOf[f[[1]]], f[[1]], l, m, pn], {f, $MetricModePNSpec}];
  fields = Select[fields, # =!= 0 &];
  kappa = metricModeKappa[l, m, Global`a, kP];
  If[kappa =!= {}, fields["kappa"] = kappa];
  If[OptionValue["Verbose"], Print["MetricModePNFromFiles (", l, ",", m, "): fields ",
    KeyValueMap[#1 -> If[Head[#2] === SeriesData, {#2[[4]], #2[[5]]}/#2[[6]], #2] &, KeyDrop[fields, "kappa"]], " (", Round[AbsoluteTime[] - t0], " s)"]];
  tot = metricModeAssemble[fields, l, m, OptionValue["Theta"]];
  If[OptionValue["Verbose"], Print["  truncation reached ", achieved /@ Values[tot], ", target ", T, " (", Round[AbsoluteTime[] - t0], " s)"]];
  metricModeResult[tot, T, <|"FieldDirectories" -> dirs, "kappaP" -> kP|>, l, m, pn]
];
