(* ::Package:: *)

(* Prototype: PN expansion of the Lorenz-gauge Teukolsky amplitudes for circular equatorial orbits.

   The PN homogeneous solutions of Teukolsky`PN` (TeukolskyRadialPN) are fed through stand-in radial objects
   into the exact circular-orbit source integrals of ConvolveLorenzSource / ConvolveSource, so no source
   expression is transcribed. Everything is then expanded in the PN bookkeeping parameter \[Eta] of
   Teukolsky`PN`: r ~ \[Eta]^-2, \[Omega] ~ \[Eta]^3, a ~ 1 (\[Eta] -> 1 gives the physical value).

   The spheroidal harmonic is expanded in \[Gamma] = a \[Omega] = O(\[Eta]^3) into spin-weighted spherical
   harmonics (SpinWeightedSpheroidalHarmonics Series), and the eigenvalue likewise, so the result is a pure
   PN series with exact coefficients.

   Fields (DDKW / arXiv:2406.12510 conventions of the Lorenz branch):
     "Lorenz", s = -2, 2 : (L_T)^-1 psi_{4,0}  (Teukolsky amplitude / (-I \[Omega]))
     "Lorenz", s = -1, 1 : phi^T_2, phi^T_0
     "Lorenz", s = 0     : chi
     "LorenzTrace", s = 0: h^L (4 x the s = 0 Teukolsky amplitude)
*)

(* Load with the repository on the paclet path, e.g.
   PacletDirectoryLoad["/Users/koc1e25/TeukolskyLorenzPN"]; <<Teukolsky`; Get[this file] *)

ClearAll[pnR];
pnR[as_Association][k_String] := as[k];
pnR[as_Association][r_] := as["F"][r];
pnR /: Derivative[n_Integer][pnR[as_Association]] := Derivative[n][as["F"]];

$lorenzPNVars = {rin, rup, lam, W, w, g, p};

(* Exact amplitudes in terms of the symbols rin[p], rin'[p], rup[p], rup'[p] (radial functions at the orbit),
   lam (eigenvalue), W (invariant Wronskian), w (frequency) and g (spheroidicity a w). *)
lorenzSymbolic[s_, l_, m_, type_, kg_] := Module[{fakeIn, fakeUp, SH, orbit, R, Z},
  fakeIn = pnR[<|"F" -> rin, "s" -> s, "l" -> l, "m" -> m, "a" -> a, "\[Omega]" -> w, "Eigenvalue" -> lam,
     "Method" -> {"MST"}, "Amplitudes" -> <|"Incidence" -> W/(2 I w)|>|>];
  fakeUp = pnR[<|"F" -> rup|>];
  R = <|"In" -> fakeIn, "Up" -> fakeUp|>;
  SH = Function[{th, ph}, Evaluate[Normal[Series[SpinWeightedSpheroidalHarmonicS[s, l, m, g][th, ph], {g, 0, kg}]]]];
  orbit = KerrGeoOrbit[a, p, 0, 1];
  Z = Switch[{type, s},
    {"Lorenz", -2 | 2}, Teukolsky`ConvolveSource`Private`ConvolveSourcePointParticleCircular[s, R, SH, orbit]/(-I w),
    {"Lorenz", -1 | 0 | 1}, Teukolsky`ConvolveLorenzSource`Private`ConvolveLorenzSourcePointParticleCircular[s, R, SH, orbit],
    {"LorenzTrace", 0}, 4 Teukolsky`ConvolveSource`Private`ConvolveSourcePointParticleCircular[0, R, SH, orbit]];
  Z
];

(* PN radial function -> {value, first derivative} at the orbit r0, as SeriesData in \[Eta] *)
pnAtOrbit[Rf_, m_] := Module[{S = Rf[r], top, sub},
  top = S[[5]]/S[[6]];
  sub[e_] := Series[e /. \[Omega] -> m/(r0^(3/2) + a \[Eta]^3), {\[Eta], 0, top - 1}];
  {sub[Normal[S] /. r -> r0], \[Eta]^2 sub[D[Normal[S], r] /. r -> r0]}];

Options[LorenzAmplitudesPN] = {"Type" -> "Lorenz"};

(* nIn: number of terms requested from TeukolskyRadialPN. The amplitudes come out as SeriesData in \[Eta]
   whose truncation is propagated from the inputs. *)
LorenzAmplitudesPN[s_, l_, m_, nIn_, OptionsPattern[]] := Module[{Rpn, in, up, wM, Wpn, \[CapitalDelta], lamPN, kg, Zsym, rules},
  Rpn = TeukolskyRadialPN[s, l, m, a, \[Omega], {\[Eta], nIn}];
  in = pnAtOrbit[Rpn["In"], m]; up = pnAtOrbit[Rpn["Up"], m];
  wM = m \[Eta]^3/(r0^(3/2) + a \[Eta]^3);
  \[CapitalDelta] = r0^2/\[Eta]^4 - 2 r0/\[Eta]^2 + a^2;
  Wpn = \[CapitalDelta]^(s + 1) (up[[2]] in[[1]] - in[[2]] up[[1]]);
  kg = Ceiling[nIn/3] + 1;
  lamPN = Normal[Series[SpinWeightedSpheroidalEigenvalue[s, l, m, g], {g, 0, kg}]] /. g -> a wM;
  Zsym = lorenzSymbolic[s, l, m, OptionValue["Type"], kg];
  (* Each amplitude is linear in the radial function at the orbit: Z = (A R + B R')/W. Letting Mathematica
     expand the whole expression with SeriesData inside loses orders, so the exact coefficients A, B (which are
     algebraic in \[Eta]) are expanded explicitly to a high order and only then combined with the PN series. *)
  rules = {lam -> lamPN, g -> a wM, w -> wM, p -> r0/\[Eta]^2};
  Assuming[{r0 > 0, \[Eta] > 0, 1 > a >= 0},
   Association @ KeyValueMap[Function[{key, z}, Module[{f, R, A, B},
     {f, R} = If[key === "\[ScriptCapitalI]", {rin, in}, {rup, up}];
     {A, B} = Expand[W z] /. {f[p] -> {1, 0}, f'[p] -> {0, 1}};
     If[!FreeQ[{A, B}, f | W | rin | rup],
       Print["LorenzAmplitudesPN: amplitude not of the form (A R + B R')/W"]; Abort[]];
     (* relative order nIn + 1 beyond the leading term is more than any PN input carries *)
     {A, B} = Function[x, With[{y = x /. rules}, With[{l0 = Series[y, \[Eta] -> 0]},
        If[Head[l0] =!= SeriesData, y, Series[y, {\[Eta], 0, l0[[4]]/l0[[6]] + nIn + 1}]]]]] /@ {A, B};
     key -> (A R[[1]] + B R[[2]])/Wpn]], Zsym]]
];
