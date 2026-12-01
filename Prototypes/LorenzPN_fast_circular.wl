(* ::Package:: *)

(* [Claude-authored] Fast variant of LorenzPN_circular_prototype.wl.

   The prototype expands the source coefficients A, B of Z = (A R + B R')/W in \[Eta] separately for every
   (l, m). Here the expansion is done once per (s, Type, order) with m, the eigenvalue lam and the harmonic
   values at the equator S0 = S(\[Pi]/2), S1 = S'(\[Pi]/2), S2 = S''(\[Pi]/2) kept as symbols:
     A = Sum_i A_i(\[Eta]; m, lam) S_i,  B = Sum_i B_i(\[Eta]; m, lam) S_i.
   Per mode only cheap substitutions remain: m, lam -> lamPN(\[Eta]) and S_i -> their \[Eta] series (built
   exactly as in the prototype: S truncated at g^kg, then g -> a w), and SeriesData products.

   Truncation: the symbolic A_i, B_i are expanded to (their own leading order) + nIn + 1 + $lorenzPNMargin.
   The margin covers cancellations in the generic leading order that occur for specific m, lam or between
   the S_i terms. Results are checked against the prototype (Prototypes/LorenzPN_fast_check.wls).

   The PN radial series themselves (TeukolskyRadialPN, the dominant cost) are cached per (s, l, m, order)
   in memory and as MX files in Prototypes/cache_radialPN (see radialPNSeries).

   Amplitudes that vanish identically come out as exact 0. This happens for s = 0 when l + m is odd, since
   then S(\[Pi]/2) = 0 by equatorial parity; the prototype mishandles that case (Set::shape, unset A, B).

   Load after Teukolsky` and LorenzPN_circular_prototype.wl (re-uses pnR). *)

$lorenzPNMargin = 4;

ClearAll[lorenzCoeffsSymbolic, $lorenzCoeffCache, LorenzAmplitudesPNFast];

(* Exact symbolic amplitudes with abstract harmonic sh[\[Theta]] e^{i m \[Phi]} and symbolic m, l *)
lorenzSymbolicGeneric[s_, type_] := Module[{fakeIn, fakeUp, SH, orbit, R, Z},
  fakeIn = pnR[<|"F" -> rin, "s" -> s, "l" -> lSym, "m" -> mSym, "a" -> a, "\[Omega]" -> w, "Eigenvalue" -> lam,
     "Method" -> {"MST"}, "Amplitudes" -> <|"Incidence" -> W/(2 I w)|>|>];
  fakeUp = pnR[<|"F" -> rup|>];
  R = <|"In" -> fakeIn, "Up" -> fakeUp|>;
  SH = Function[{th, ph}, sh[th] Exp[I mSym ph]];
  orbit = KerrGeoOrbit[a, p, 0, 1];
  Z = Switch[{type, s},
    {"Lorenz", -2 | 2}, Teukolsky`ConvolveSource`Private`ConvolveSourcePointParticleCircular[s, R, SH, orbit]/(-I w),
    {"Lorenz", -1 | 0 | 1}, Teukolsky`ConvolveLorenzSource`Private`ConvolveLorenzSourcePointParticleCircular[s, R, SH, orbit],
    {"LorenzTrace", 0}, 4 Teukolsky`ConvolveSource`Private`ConvolveSourcePointParticleCircular[0, R, SH, orbit]];
  Z /. {sh[\[Pi]/2] -> S0, sh'[\[Pi]/2] -> S1, sh''[\[Pi]/2] -> S2}
];

(* Series of x in \[Eta] to (leading order) + n *)
seriesRel[x_, n_] := With[{l0 = Series[x, \[Eta] -> 0]},
  If[Head[l0] =!= SeriesData, x, Series[x, {\[Eta], 0, Ceiling[l0[[4]]/l0[[6]] + n]}]]];

(* Symbolic coefficients: key -> {{A_0, A_1, A_2}, {B_0, B_1, B_2}} as \[Eta] series, cached per (s, type, nIn) *)
lorenzCoeffsSymbolic[s_, type_, nIn_] := lorenzCoeffsSymbolic[s, type, nIn] = Module[{Zsym, rules, wM},
  Zsym = lorenzSymbolicGeneric[s, type];
  If[!FreeQ[Zsym, sh | lSym], Print["lorenzCoeffsSymbolic: unexpected sh or l dependence"]; Abort[]];
  wM = mSym \[Eta]^3/(r0^(3/2) + a \[Eta]^3);
  rules = {w -> wM, p -> r0/\[Eta]^2};
  Assuming[{r0 > 0, \[Eta] > 0, 1 > a >= 0, mSym > 0},
   Association @ KeyValueMap[Function[{key, z}, Module[{f, A, B},
     f = If[key === "\[ScriptCapitalI]", rin, rup];
     {A, B} = Expand[W z] /. {f[p] -> {1, 0}, f'[p] -> {0, 1}};
     If[!FreeQ[{A, B}, f | W | rin | rup],
       Print["lorenzCoeffsSymbolic: amplitude not of the form (A R + B R')/W"]; Abort[]];
     key -> Map[Function[c, seriesRel[Together[c /. rules], nIn + 1 + $lorenzPNMargin]],
       Table[Coefficient[Expand[X], Si], {X, {A, B}}, {Si, {S0, S1, S2}}], {2}]]], Zsym]]
];

(* Insert m and the eigenvalue series into a symbolic coefficient, keeping its absolute truncation *)
modeSub[c_SeriesData, m_, lamPN_] := (Normal[c] /. {mSym -> m, lam -> Normal[lamPN]}) + O[\[Eta]]^(c[[5]]/c[[6]]);
modeSub[c_, m_, lamPN_] := c /. {mSym -> m, lam -> lamPN};

(* Cache of the PN radial series. TeukolskyRadialPN dominates the cost (~50-70 s per mode at order 10), so
   its In/Up series as functions of r are kept in memory and on disk, one MX file per (s, l, m, order).
   Delete the directory to force recomputation (e.g. after a change to Kernel/PN.wl). *)
$radialPNCacheDir = FileNameJoin[{DirectoryName[$InputFileName], "cache_radialPN"}];
ClearAll[radialPNSeries];
radialPNSeries[s_, l_, m_, nIn_] := radialPNSeries[s, l, m, nIn] = Module[{file, Rpn, res},
  file = FileNameJoin[{$radialPNCacheDir, StringRiffle[{"R", "s" <> ToString[s], "l" <> ToString[l],
     "m" <> ToString[m], "n" <> ToString[nIn]}, "_"] <> ".mx"}];
  If[FileExistsQ[file], Return[Import[file, "MX"], Module]];
  Rpn = TeukolskyRadialPN[s, l, m, a, \[Omega], {\[Eta], nIn}];
  res = <|"In" -> Rpn["In"][r], "Up" -> Rpn["Up"][r]|>;
  Quiet@CreateDirectory[$radialPNCacheDir];
  Export[file, res, "MX"];
  res];

(* As pnAtOrbit of the prototype, but from the series S = R(r) itself *)
pnAtOrbitSeries[S_, m_] := Module[{top, sub},
  top = S[[5]]/S[[6]];
  sub[e_] := Series[e /. \[Omega] -> m/(r0^(3/2) + a \[Eta]^3), {\[Eta], 0, top - 1}];
  {sub[Normal[S] /. r -> r0], \[Eta]^2 sub[D[Normal[S], r] /. r -> r0]}];

Options[LorenzAmplitudesPNFast]= {"Type" -> "Lorenz"};

LorenzAmplitudesPNFast[s_, l_, m_, nIn_, OptionsPattern[]] := Module[
  {coeffs, Rpn, in, up, wM, Wpn, \[CapitalDelta], lamPN, kg, SHg, Sv, sub, top},
  coeffs = lorenzCoeffsSymbolic[s, OptionValue["Type"], nIn];
  Rpn = radialPNSeries[s, l, m, nIn];
  in = pnAtOrbitSeries[Rpn["In"], m]; up = pnAtOrbitSeries[Rpn["Up"], m];
  wM = m \[Eta]^3/(r0^(3/2) + a \[Eta]^3);
  \[CapitalDelta] = r0^2/\[Eta]^4 - 2 r0/\[Eta]^2 + a^2;
  Wpn = \[CapitalDelta]^(s + 1) (up[[2]] in[[1]] - in[[2]] up[[1]]);
  kg = Ceiling[nIn/3] + 1;
  (* same truncations in g as the prototype; the resulting functions of \[Eta] are expanded well past need *)
  top = Max[Cases[coeffs, HoldPattern[SeriesData[\[Eta], 0, _, _, n_, d_]] :> n/d, Infinity]] + nIn + 10;
  sub[e_] := Series[e, {\[Eta], 0, Ceiling[top]}];
  lamPN = sub[Normal[Series[SpinWeightedSpheroidalEigenvalue[s, l, m, g], {g, 0, kg}]] /. g -> a wM];
  SHg = Normal[Series[SpinWeightedSpheroidalHarmonicS[s, l, m, g][th, 0], {g, 0, kg}]];
  Sv = sub[(# /. th -> \[Pi]/2) /. g -> a wM] & /@ {SHg, D[SHg, th], D[SHg, {th, 2}]};
  Assuming[{r0 > 0, \[Eta] > 0, 1 > a >= 0},
   Association @ KeyValueMap[Function[{key, cAB}, Module[{R, A, B},
     R = If[key === "\[ScriptCapitalI]", in, up];
     {A, B} = Function[row, Total[MapThread[modeSub[#1, m, lamPN] #2 &, {row, Sv}]]] /@ cAB;
     key -> (A R[[1]] + B R[[2]])/Wpn]], coeffs]]
];
