(* [Claude-authored] One task of the Iridis job array (Tools/Iridis/array.sbatch). Not meant to be run by hand, but it can be:
     KIND=amp S=-1 L=4 M=3 EXTRA=0 CACHE=<dir> OUT=<dir> DEPS=<dir1>:<dir2> wolframscript -file Tools/Iridis/run_task.wls
   Environment:
     KIND    "amp" or "kappa"
     amp:    S (-2, -1 or 0), L, M, EXTRA (extra orders beyond 5PN, 3 for s = -2), PN (default "5PN"),
             AMP_POSITIVE ("1" to compute the s > 0 amplitudes too; by default only their fields),
             CHECK ("1", the default, compares with the numerical Lorenz modes at a = 1/2, r0 = 100, 1000, 10^4)
             Writes OUT/<PN>[_extra<EXTRA>]/<Type>_s<s>_l<l>_m<m>.m in the format of Tools/ExportLorenzPN.wls, for the
             field of spin weight S and its partner (s = -1 -> +1, s = -2 -> +2 by Teukolsky-Starobinsky; s = 0 -> chi
             and h^L). The radial series go to CACHE/R_s<s>_l<l>_m<m>_n<n>.wxf.
     kappa:  L, M, P; runs Prototypes/KappaPN_run.wls (with CHECK=1) and writes OUT/kappa/kappa_<L><M>_sym_P<P>.m
     DEPS    colon-separated paclet directories to load first (KerrGeodesics, SpinWeightedSpheroidalHarmonics)
     CACHE   radial-series cache directory (amp)
     OUT     output root *)
repo = FileNameDrop[DirectoryName[$InputFileName], -2];
env[k_, def_] := With[{v = Environment[k]}, If[StringQ[v] && v =!= "", v, def]];
Scan[If[DirectoryQ[#], PacletDirectoryLoad[#], Print["DEPS: no directory ", #]] &,
  Select[StringSplit[env["DEPS", ""], ":"], # =!= "" &]];
PacletDirectoryLoad[repo];
Print["Mathematica ", $VersionNumber, " on ", $MachineName, "; KerrGeodesics ", #["KerrGeodesics"],
    ", SpinWeightedSpheroidalHarmonics ", #["SpinWeightedSpheroidalHarmonics"]] &[
  If[# === {}, "MISSING", #[[1]]["Version"]] & /@ AssociationMap[PacletFind, {"KerrGeodesics", "SpinWeightedSpheroidalHarmonics"}]];
kind = env["KIND", "amp"]; out = env["OUT", FileNameJoin[{repo, "Results", "Iridis"}]];
ok = True;

If[kind === "kappa",
  (* KappaPN_run.wls loads Teukolsky` itself and reads L, M, P, OUT and CHECK *)
  SetEnvironment[{"OUT" -> FileNameJoin[{out, "kappa"}], "CHECK" -> env["CHECK", "1"]}];
  If[!DirectoryQ[FileNameJoin[{out, "kappa"}]], CreateDirectory[FileNameJoin[{out, "kappa"}], CreateIntermediateDirectories -> True]];
  Get[FileNameJoin[{repo, "Prototypes", "KappaPN_run.wls"}]];
  Exit[0]];

<<Teukolsky`;
s = ToExpression[env["S", "-1"]]; l = ToExpression[env["L", "2"]]; m = ToExpression[env["M", "2"]];
extra = ToExpression[env["EXTRA", "0"]]; pn = env["PN", "5PN"];
cache = env["CACHE", None];
If[StringQ[cache], Teukolsky`LorenzPN`$LorenzPNCacheDirectory = cache];
Print["radial cache: ", Teukolsky`LorenzPN`$LorenzPNCacheDirectory];
label = pn <> If[extra == 0, "", "_extra" <> ToString[extra]];
dir = FileNameJoin[{out, label}];
If[!DirectoryQ[dir], CreateDirectory[dir, CreateIntermediateDirectories -> True]];
cases = Switch[s, -2, {{-2, "Lorenz"}, {2, "Lorenz"}}, -1, {{-1, "Lorenz"}, {1, "Lorenz"}}, 0, {{0, "Lorenz"}, {0, "LorenzTrace"}}];

(* as in Tools/ExportLorenzPN.wls *)
tidy[z_SeriesData] := Assuming[{r0 > 0, r > 0, 1 > a >= 0},
   MapAt[Map[Function[c, TimeConstrained[Simplify[c], 20, Together[c]]]], z, 3]];
tidy[z_] := z;

(* the numerical check of Tests/LorenzPNChecks.wls, for an absolute cutoff: the error must fall at least as fast as the
   first neglected half order, r0^-(1/2) per order kept *)
sci[x_] := If[x == 0, "0", With[{e = Floor[Log10[x]]}, ToString[NumberForm[N[x/10^e], {2, 1}]] <> "e" <> ToString[e]]];
check[ss_, type_, F_] := Module[{av = 1/2, radii = {100, 1000, 10000}, errs, slopes},
  errs = Table[Module[{orbit, mode, ev},
     orbit = KerrGeoOrbit[N[av, 40], N[rv, 40], 0, 1];
     mode = TeukolskyPointParticleMode[ss, l, m, orbit, "SourceType" -> type];
     ev[key_, rf_] := Abs[(Normal[F[key][rf]] /. {r0 -> rv, a -> av, eta -> 1})/mode["ExtendedHomogeneous" -> key][N[rf, 40]] - 1];
     {ev["\[ScriptCapitalI]", 3 rv/2], ev["\[ScriptCapitalH]", rv/2]}], {rv, radii}];
  slopes = -Log10[errs[[3]]/errs[[2]]];
  Print["   check ", type, " s=", ss, ": errors (I, H) at r0 = 100, 1000, 10^4: ", sci /@ Flatten[errs],
    "  slopes ", Round[slopes, 0.01]];
  slopes];

Do[Module[{ss = c[[1]], type = c[[2]], file, Z, F, t, sl},
   If[l < Max[Abs[ss], 1], Continue[]];
   file = FileNameJoin[{dir, type <> "_s" <> ToString[ss] <> "_l" <> ToString[l] <> "_m" <> ToString[m] <> ".m"}];
   If[FileExistsQ[file], Print[FileNameTake[file], " exists, skipped"]; Continue[]];
   (* chi and h^L vanish identically for l + m odd: write the zero file without computing the radial series *)
   If[ss == 0 && OddQ[l + m],
     Put[<|"s" -> ss, "l" -> l, "m" -> m, "Type" -> type, "Order" -> pn, "ExtraOrders" -> extra,
        "Variables" -> {"a", "r0", "eta", "r"}, "FieldMethod" -> "Direct",
        "Amplitudes" -> <|"\[ScriptCapitalI]" -> 0, "\[ScriptCapitalH]" -> 0|>,
        "Field" -> <|"\[ScriptCapitalI]" -> 0, "\[ScriptCapitalH]" -> 0|>|>, file];
     Print[type, " s=0 l=", l, " m=", m, ": vanishes (l + m odd), wrote ", file]; Continue[]];
   t = First@AbsoluteTiming[
      (* s > 0: the field comes from s < 0 by Teukolsky-Starobinsky; its own amplitudes would need the s > 0 radial
         series, as costly as the s < 0 ones, so they are left out unless AMP_POSITIVE=1 *)
      Z = If[ss > 0 && env["AMP_POSITIVE", "0"] =!= "1", Missing["NotComputed"],
        LorenzAmplitudesPN[ss, l, m, a, r0, {eta, pn}, "Type" -> type, "ExtraOrders" -> extra]];
      F = LorenzFieldPN[ss, l, m, a, r0, {eta, pn}, "Type" -> type, "ExtraOrders" -> extra]];
   If[Z === $Failed || F === $Failed, Print["FAILED: ", {ss, type, l, m}]; ok = False; Continue[]];
   Print[type, " s=", ss, " l=", l, " m=", m, " ", label, ": ", Round[t, 0.1], " s, memory in use ",
     Round[MaxMemoryUsed[]/2.^30, 0.1], " GB"];
   If[F["\[ScriptCapitalI]"][r] =!= 0 && env["CHECK", "1"] === "1",
     sl = TimeConstrained[check[ss, type, F], 3600, Print["   check timed out"]; {}];
     If[ListQ[sl] && sl =!= {} && Min[sl] < 0.2, Print["   WARNING: slow convergence, inspect this mode"]]];
   Put[<|"s" -> ss, "l" -> l, "m" -> m, "Type" -> type, "Order" -> pn, "ExtraOrders" -> extra,
      "Variables" -> {"a", "r0", "eta", "r"},
      "FieldMethod" -> If[ss > 0, "TeukolskyStarobinsky", "Direct"],
      "Amplitudes" -> If[MissingQ[Z], Z, tidy /@ Z],
      "Field" -> (tidy[#[r]] & /@ F)|>, file];
   Print["   wrote ", file]],
  {c, cases}];
Exit[If[ok, 0, 1]];
