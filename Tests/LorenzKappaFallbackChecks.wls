#!/usr/bin/env wolframscript
(* Checks that KappaPointParticleMode falls back to the series boundary data for a solution whose MST boundary data
   are not accurate enough.  Run with  wolframscript -file Tests/LorenzKappaFallbackChecks.wls  *)
repo = DirectoryName[$InputFileName, 2];
PacletDirectoryLoad[repo];
Needs["Teukolsky`"]; Needs["KerrGeodesics`"];
Off[SpinWeightedSpheroidalHarmonicS::numterms];

pr = 30;
orbit = KerrGeoOrbit[N[7/10, pr], N[6, pr], 0, 1];
rp = 1 + Sqrt[1 - N[7/10, pr]^2];
radii = SetPrecision[{5.7, 6, 6.3}, pr];
vals[K_] := Flatten[{K["Amplitudes"]["\[ScriptCapitalI]"], K["Amplitudes"]["\[ScriptCapitalH]"], K["Amplitudes"]["\[Kappa]"]["\[ScriptCapitalI]"], K["Amplitudes"]["\[Kappa]"]["\[ScriptCapitalH]"],
    Table[{K["In"][r], K["Up"][r], K["In"]'[r], K["Up"]'[r]}, {r, radii}]}];
worst[x_, y_] := With[{d = Max[Abs[x - y]/Abs[y]]}, If[d == 0, "<1e-" <> ToString[Floor[Accuracy[d]]], ToString[ScientificForm[N[d, 2]], InputForm]]];
run[label_, opts___] := Module[{t, K, msgs},
  {t, K} = AbsoluteTiming[Block[{$MessageList = {}}, K = KappaPointParticleMode[2, 2, orbit, opts]; msgs = $MessageList; K]];
  Print[label, ": ", Round[t, 0.1], " s;  data from ", K["BoundaryDataSource"], ";  boundaries ", N[Values[K["BoundaryLocations"]] /. None -> "-", 5],
   ";  fallback message: ", MemberQ[msgs, HoldForm[KappaPointParticleMode::mstbc]]];
  K];

dom = {27/5, 33/5};
Print["1. Ordinary domain: MST on both sides, no fallback"];
Kmst = run["   MST", "Domain" -> dom];
Kser = run["   Series", "Domain" -> dom, "BoundaryCondition" -> "Series"];
Print["   MST vs Series: ", worst[vals[Kmst], vals[Kser]]];

Print["\n2. Forced fallback (\"MSTWorkingPrecision\" -> 20, below the 21-digit threshold)"];
Kforced = Quiet[run["   MST, 20-digit MST", "Domain" -> dom, "MSTWorkingPrecision" -> 20], KappaPointParticleMode::mstbc];
Print["   fallback vs Series with the same domain: ", worst[vals[Kforced], vals[Kser]]];

Print["\n3. Domain starting at r+ + 1e-15 (MST In kappa loses ~2 digits per decade of r - r+)"];
domH = {rp + 10^-15, 33/5};
KnearH = Quiet[run["   MST", "Domain" -> domH], KappaPointParticleMode::mstbc];
KnearHser = run["   Series", "Domain" -> domH, "BoundaryCondition" -> "Series"];
Print["   MST (with fallback) vs Series: ", worst[vals[KnearH], vals[KnearHser]], ";  vs MST on the ordinary domain: ", worst[vals[KnearH], vals[Kmst]]];

Print["\n4. No domain (circular: MST at r = p)"];
Knod = run["   MST"];
Print["   vs MST with the ordinary domain: ", worst[vals[Knod], vals[Kmst]]];
