#!/usr/bin/env wolframscript
(* Checks of the generic-orbit Lorenz source integrals (Kernel/ConvolveLorenzSource.m):
   Method -> "Separated" (default) against "Folded" and the original "NIntegrate", at 24 digits, at machine
   precision, and for a strong-field orbit.
   Run with  wolframscript -file Tests/GenericLorenzChecks.wls [nointegrate]
   ("nointegrate" skips the comparisons with the slow original method). *)
repo = DirectoryName[$InputFileName, 2];
PacletDirectoryLoad[repo];
Needs["Teukolsky`"]; Needs["KerrGeodesics`"]; Needs["SpinWeightedSpheroidalHarmonics`"];
Off[SpinWeightedSpheroidalHarmonicS::numterms];

gen = Teukolsky`ConvolveLorenzSource`Private`ConvolveLorenzSourcePointParticleGeneric;
withNIntegrate = !MemberQ[$ScriptCommandLine, "nointegrate"];
fails = 0;
amps[s_, mode_, orbit_, method_] := Module[{t, Z},
  SetOptions[gen, Method -> method];
  {t, Z} = AbsoluteTiming[TeukolskyPointParticleMode[s, Sequence @@ mode, orbit, "SourceType" -> "Lorenz"]["Amplitudes"]];
  SetOptions[gen, Method -> Automatic];
  {t, {Z["\[ScriptCapitalI]"], Z["\[ScriptCapitalH]"]}}];
relDiff[x_, y_] := Max[Abs[x - y]/Abs[y]];
check[label_, x_, y_, tol_] := Module[{d = relDiff[x, y]},
  If[!(d <= tol), fails++];
  Print["   ", label, ": relative difference ", ToString[ScientificForm[N[d, 2]], InputForm], If[d <= tol, "  ok", "  FAIL (tolerance " <> ToString[N[tol, 2]] <> ")"]]];

orbitW[pr_] := KerrGeoOrbit[N[9/10, pr], N[10, pr], N[1/5, pr], N[7/10, pr]];
orbitS[pr_] := KerrGeoOrbit[N[9/10, pr], N[5, pr], N[3/10, pr], N[6/10, pr]];
(* {orbit, s, {l, m, n, k}} *)
cases = {
  {"a=0.9 p=10 e=0.2 x=0.7", orbitW, -1, {2, 2, 1, 1}},
  {"a=0.9 p=10 e=0.2 x=0.7", orbitW, 0, {2, 2, 1, 2}},
  {"a=0.9 p=10 e=0.2 x=0.7", orbitW, 1, {2, 2, 1, 1}},
  {"a=0.9 p=5 e=0.3 x=0.6 (strong field)", orbitS, -1, {2, 2, 1, 1}},
  {"a=0.9 p=5 e=0.3 x=0.6 (strong field)", orbitS, 0, {2, 1, -1, 1}},
  {"a=0.9 p=5 e=0.3 x=0.6 (strong field)", orbitS, 1, {3, 2, 2, -1}}};

Do[Module[{label, orb, s, mode, tS, zS, tF, zF, tN, zN, tM, zM},
   {label, orb, s, mode} = c;
   Print["s = ", s, ", (l, m, n, k) = ", mode, ", ", label];
   {tS, zS} = amps[s, mode, orb[24], "Separated"];
   {tF, zF} = amps[s, mode, orb[24], "Folded"];
   Print["   times (whole mode, 24 digits): Separated ", Round[tS, 0.1], " s, Folded ", Round[tF, 0.1], " s"];
   check["Separated vs Folded, 24 digits", zS, zF, 10^-13];
   If[withNIntegrate && StringFreeQ[label, "strong"],
    {tN, zN} = Quiet[amps[s, mode, orb[24], "NIntegrate"], NIntegrate::ncvi];
    Print["   NIntegrate: ", Round[tN, 0.1], " s"];
    (* the original method under-resolves qr, e.g. by ~1e-5 for s = 0, k = 2 *)
    check["NIntegrate vs Separated, 24 digits", zN, zS, 10^-4]];
   {tM, zM} = amps[s, mode, orb[MachinePrecision], Automatic];
   Print["   machine precision: ", Round[tM, 0.1], " s"];
   check["machine precision vs 24 digits", zM, zS, 10^-9]],
 {c, cases}];

(* no Module-local symbols are left behind *)
Module[{before, after, orb = orbitW[24]},
  before = Names["Teukolsky`*`Private`*$" ~~ DigitCharacter ..];
  amps[-1, {2, 2, 1, 1}, orb, "Separated"]; amps[0, {2, 2, 1, 2}, orb, "Folded"];
  after = Names["Teukolsky`*`Private`*$" ~~ DigitCharacter ..];
  Print["Module-local symbols left behind: ", Complement[after, before]];
  If[Complement[after, before] =!= {}, fails++]];

Print[If[fails == 0, "All checks passed.", ToString[fails] <> " check(s) failed."]];
Exit[If[fails == 0, 0, 1]];
