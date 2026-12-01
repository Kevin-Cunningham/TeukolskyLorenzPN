#!/usr/bin/env wolframscript
(* [Claude-generated] Export h_ab modes to Results/MetricPN/h_<l>_<m>_<N>PN.m from the stored fields (MetricModePNFromFiles):
   nothing is recomputed unless a field file is missing.
   Environment: PN (default 4), MODES (default all 2 <= l <= 7, 1 <= m <= l), DIR (fields for s = +-1, 0; default "5PN"),
   DIR2 (fields for s = +-2; default "5PN_extra3"), OUT (default Results/MetricPN), OVERWRITE (default False).  Existing outputs are skipped. *)

dir = DirectoryName[$InputFileName];
PacletDirectoryLoad[ParentDirectory[dir]];
<< Teukolsky`;
Get[FileNameJoin[{dir, "KappaPN_circular.wl"}]];
Get[FileNameJoin[{dir, "MetricModePN.wl"}]];

env[k_, d_] := With[{v = Environment[k]}, If[StringQ[v] && v =!= "", ToExpression[v], d]];
envS[k_, d_] := With[{v = Environment[k]}, If[StringQ[v] && v =!= "", v, d]];
pn = env["PN", 4];
modes = env["MODES", Flatten[Table[{l, m}, {l, 2, 7}, {m, 1, l}], 1]];
d1 = envS["DIR", "5PN"]; d2 = envS["DIR2", "5PN_extra3"];
dirs = <|"Psi+2" -> d2, "Psi-2" -> d2, "Psi+1" -> d1, "Psi-1" -> d1, "chi" -> d1, "hL" -> d1|>;
outDir = envS["OUT", FileNameJoin[{ParentDirectory[dir], "Results", "MetricPN"}]];

(* readable coefficients: logarithms split into Log[r], Log[r0], Log[2] (r, r0 > 0) *)
tidy[x_SeriesData] := MapAt[Map[Collect[Together[# /. Log[y_] :> PowerExpand[Log[y]]], {Log[_]}, Together] &, #] &, x, 3];
tidy[x_] := x;

Do[Module[{l = lm[[1]], m = lm[[2]], file, res, t = AbsoluteTime[]},
   file = FileNameJoin[{outDir, "h_" <> ToString[l] <> "_" <> ToString[m] <> "_" <> ToString[pn] <> "PN.m"}];
   If[FileExistsQ[file] && !TrueQ[env["OVERWRITE", False]], Print[lm, ": exists, skipped"]; Continue[]];
   res = MetricModePNFromFiles[l, m, dirs, pn];
   If[!AssociationQ[res], Print[lm, ": FAILED"]; Continue[]];
   res["h"] = tidy /@ res["h"];
   MetricModePNExport[res, outDir, a];
   Print[lm, ": Complete -> ", res["Complete"], " (", Round[AbsoluteTime[] - t], " s)"]],
  {lm, modes}];
