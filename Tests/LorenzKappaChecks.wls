#!/usr/bin/env wolframscript
(* Checks for Kernel/LorenzKappa.wl against the development version Kernel/LorenzKappa_dev.wl.
   Run with  wolframscript -file Tests/LorenzKappaChecks.wls [caseLetters] [precision]
   e.g.  wolframscript -file Tests/LorenzKappaChecks.wls AZDEC 50   (default: all cases, 30 digits) *)
repo = DirectoryName[$InputFileName, 2];
PacletDirectoryLoad[repo];
Needs["Teukolsky`"]; Needs["KerrGeodesics`"]; Needs["SpinWeightedSpheroidalHarmonics`"];
Off[SpinWeightedSpheroidalHarmonicS::numterms];

pr = If[Length[$ScriptCommandLine] > 2, ToExpression[$ScriptCommandLine[[3]]], 30];
(* {description, {a, p, e}, mode}; e and x are exact integers where they are "left out" *)
cases = <|
  "A" -> {"a=0.7 p=6 circular (2,2)",                {7/10, 6, 0}, {2, 2}},
  "Z" -> {"a=0.7 p=6 circular (2,1): must vanish",   {7/10, 6, 0}, {2, 1}},
  "D" -> {"a=0.6 p=8 e=0.2 (2,2,n=1)",               {3/5, 8, 1/5}, {2, 2, 1}},
  "E" -> {"a=0.6 p=8 e=0.2 (3,1,n=-1), small w",     {3/5, 8, 1/5}, {3, 1, -1}},
  "C" -> {"a=0.5 p=20 circular (3,1), small w",      {1/2, 20, 0}, {3, 1}}|>;
which = If[Length[$ScriptCommandLine] > 1, Characters[$ScriptCommandLine[[2]]], Keys[cases]];
Print["Input precision ", pr, " digits (NDSolve goals ", N[0.7 pr, 3], "; MST ", Max[pr + 20, 40], ")"];
orbitOf[c_] := With[{o = cases[c][[2]]}, KerrGeoOrbit[N[o[[1]], pr], N[o[[2]], pr], If[o[[3]] == 0, 0, N[o[[3]], pr]], 1]];
radiiOf[K_] := SetPrecision[Union[{0.95 K["rmin"], K["rmin"], (K["rmin"] + K["rmax"])/2, K["rmax"], 1.05 K["rmax"]}], pr];
(* plain numbers from a KappaParticularMode, so they survive reloading the package *)
extract[K_, radii_] := <|"Amplitudes" -> {K["Amplitudes"]["\[ScriptCapitalI]"], K["Amplitudes"]["\[ScriptCapitalH]"], K["Amplitudes"]["\[Kappa]"]["\[ScriptCapitalI]"], K["Amplitudes"]["\[Kappa]"]["\[ScriptCapitalH]"]},
   "In" -> Table[{K["In"][r], K["In"]'[r], K["HomogeneousRadialFunctions"]["In"][r]}, {r, radii}],
   "Up" -> Table[{K["Up"][r], K["Up"]'[r], K["HomogeneousRadialFunctions"]["Up"][r]}, {r, radii}]|>;
worst[x_, y_] := Module[{d = MapThread[If[#1 == 0 && #2 == 0, 0, Abs[#1 - #2]/Max[Abs[#1], Abs[#2]]] &, {Flatten[Values[x]], Flatten[Values[y]]}]},
  With[{mx = Max[d]}, If[mx == 0, "<1e-" <> ToString[Floor[Min[Accuracy /@ d]]], ToString[ScientificForm[N[mx, 2]], InputForm]]]];
(* amplitudes and kappa, kappa' (not the unscaled homogeneous h) *)
maxAbs[x_] := ToString[ScientificForm[N[Max[Abs[Flatten[{x["Amplitudes"], x["In"][[All, 1 ;; 2]], x["Up"][[All, 1 ;; 2]]}]]], 2]], InputForm];

(* ---- reference: LorenzKappa_dev.wl (same context as LorenzKappa.wl, so clear that first) ---- *)
Unprotect["Teukolsky`LorenzKappa`*"]; ClearAll["Teukolsky`LorenzKappa`*"]; Quiet[Remove["Teukolsky`LorenzKappa`Private`*"]];
Get[FileNameJoin[{repo, "Kernel", "LorenzKappa_dev.wl"}]];
ref = <||>;
Do[Module[{orbit = orbitOf[c], t, K, radii},
   {t, K} = AbsoluteTiming[Teukolsky`LorenzKappa`\[Kappa]ParticularSolution[Sequence @@ cases[c][[3]], orbit]];
   radii = radiiOf[K];
   ref[c] = <|"t" -> t, "radii" -> radii, "vals" -> extract[K, radii]|>;
   Print[c, ": reference (LorenzKappa_dev.wl) ", Round[t, 0.1], " s"]], {c, which}];

(* ---- load LorenzKappa.wl again: it replaces LorenzKappa_dev.wl ---- *)
Get[FileNameJoin[{repo, "Kernel", "LorenzKappa.wl"}]];
Print["\nLoaded LorenzKappa.wl; KappaPointParticleMode defined: ", DownValues[Teukolsky`LorenzKappa`KappaPointParticleMode] =!= {}];

Do[Module[{orbit = orbitOf[c], modes = cases[c][[3]], radii = ref[c]["radii"], run, dom},
   Print["\n", c, ": ", cases[c][[1]]];
   dom = {9/10 Min[radii], 11/10 Max[radii]};
   run[label_, f_] := Module[{t, K, v},
     {t, K} = AbsoluteTiming[f[]];
     v = extract[K, radii];
     Print["   ", label, ": ", Round[t, 0.1], " s;  vs reference ", worst[v, ref[c]["vals"]], If[c === "Z", ";  max |amplitudes, kappa, kappa'| " <> maxAbs[v], ""]];
     v];
   vS = run["Series           ", KappaPointParticleMode[Sequence @@ modes, orbit, "BoundaryCondition" -> "Series"] &];
   vD = run["MST, with Domain ", KappaPointParticleMode[Sequence @@ modes, orbit, "Domain" -> dom] &];
   vM = run["MST, no Domain   ", KappaPointParticleMode[Sequence @@ modes, orbit] &];
   Print["   MST no Domain vs MST with Domain: ", worst[vM, vD]];
   vL = extract[\[Kappa]ParticularSolution[Sequence @@ modes, orbit], radii];
   Print["   legacy name \[Kappa]ParticularSolution vs KappaPointParticleMode: ", worst[vL, vM], ";  reference time was ", Round[ref[c]["t"], 0.1], " s"]],
 {c, which}];
