#!/usr/bin/env wolframscript
(* [Claude-authored] Export the PN Lorenz-gauge amplitudes and radial fields of LorenzPN.wl to Results/LorenzPN/<order>/.
   Environment (optional): PN (default "3PN"), LMIN (1), LMAX (5), CASES (all six fields), OVERWRITE (False).
   One file per field and mode, <Type>_s<s>_l<l>_m<m>.m, holding an Association readable with Get. Existing files are
   kept unless OVERWRITE is True. Modes with m < 0 follow from symmetry and static modes (m = 0) are outside the formalism. *)
repo = FileNameDrop[ExpandFileName[First[$ScriptCommandLine]], -2];
PacletDirectoryLoad[repo];
<<Teukolsky`;
env[k_, def_] := With[{e = Environment[k]}, If[StringQ[e], ToExpression[e], def]];
pn = With[{e = Environment["PN"]}, If[StringQ[e], e, "3PN"]];
lmin = env["LMIN", 1]; lmax = env["LMAX", 5]; overwrite = TrueQ[env["OVERWRITE", False]];
cases = env["CASES", {{-2, "Lorenz"}, {-1, "Lorenz"}, {0, "Lorenz"}, {0, "LorenzTrace"}, {1, "Lorenz"}, {2, "Lorenz"}}];
dir = FileNameJoin[{repo, "Results", "LorenzPN", pn}];
If[!DirectoryQ[dir], CreateDirectory[dir, CreateIntermediateDirectories -> True]];
tidy[z_SeriesData] := Assuming[{r0 > 0, r > 0, 1 > a >= 0},
   MapAt[Map[Function[c, TimeConstrained[Simplify[c], 20, Together[c]]]], z, 3]];
tidy[z_] := z;
Do[Module[{s = c[[1]], type = c[[2]], file, Z, F, t},
   If[l < Max[Abs[s], 1], Continue[]];
   file = FileNameJoin[{dir, type <> "_s" <> ToString[s] <> "_l" <> ToString[l] <> "_m" <> ToString[m] <> ".m"}];
   If[FileExistsQ[file] && !overwrite, Continue[]];
   t = First@AbsoluteTiming[
      Z = LorenzAmplitudesPN[s, l, m, a, r0, {eta, pn}, "Type" -> type];
      F = LorenzFieldPN[s, l, m, a, r0, {eta, pn}, "Type" -> type];
      If[Z === $Failed || F === $Failed, Print["failed: ", {s, type, l, m}]; Continue[]];
      Put[<|"s" -> s, "l" -> l, "m" -> m, "Type" -> type, "Order" -> pn,
         "Variables" -> {"a", "r0", "eta", "r"},
         "FieldMethod" -> If[s > 0, "TeukolskyStarobinsky", "Direct"],
         "Amplitudes" -> tidy /@ Z,
         "Field" -> (tidy[#[r]] & /@ F)|>, file]];
   Print[FileNameTake[file], "  ", Round[t, 0.1], " s"]],
  {c, cases}, {l, lmin, lmax}, {m, 1, l}];
