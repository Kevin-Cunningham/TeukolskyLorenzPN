(* ::Package:: *)

(* ::Title:: *)
(*Post-Newtonian expansion of the Lorenz-gauge Teukolsky fields*)


(* ::Text:: *)
(*[Claude-authored file]*)
(*PN expansion of the six scalars of the Lorenz-gauge metric reconstruction (arXiv:2306.16459, arXiv:2406.12510)*)
(*for a point particle on a circular equatorial orbit of Kerr spacetime.*)
(**)
(*The PN homogeneous solutions of Teukolsky`PN` (TeukolskyRadialPN) are passed, through stand-in radial objects,*)
(*to the exact circular-orbit source integrals of ConvolveSource and ConvolveLorenzSource, so that no source*)
(*expression is transcribed. Each amplitude has the form Z = (A R + B R')/W with R the homogeneous solution at*)
(*the orbit and W the invariant Wronskian; the coefficients A and B are algebraic and are expanded once per*)
(*(s, type, order) with m, the eigenvalue and the harmonic at the equator kept symbolic.*)
(**)
(*Bookkeeping (as in Teukolsky`PN`): \[Eta] marks r ~ \[Eta]^-2, \[Omega] ~ \[Eta]^3, a ~ 1; the coefficients are in*)
(*physical variables, so \[Eta] -> 1 gives the physical value. d/dr carries \[Eta]^2.*)
(**)
(*The spheroidal harmonic and its eigenvalue are expanded in \[Gamma] = a \[Omega] = O(\[Eta]^3) into spin-weighted*)
(*spherical harmonics, so every coefficient of the result is exact.*)
(**)
(*Order: {\[Eta], n} is passed to TeukolskyRadialPN, whose "Up" series then has Floor[n/2] + 1 terms; the amplitudes*)
(*and fields carry that many relative orders (n = 10: \[Eta]^0 ... \[Eta]^5, complete through 2.5PN).*)
(*A string "xPN" requests n = 4 x.*)


(* ::Section::Closed:: *)
(*Begin package*)


BeginPackage["Teukolsky`LorenzPN`",
  {"Teukolsky`",
   "Teukolsky`PN`",
   "KerrGeodesics`",
   "KerrGeodesics`KerrGeoOrbit`",
   "SpinWeightedSpheroidalHarmonics`"}
];

ClearAttributes[{LorenzAmplitudesPN, LorenzFieldPN}, {Protected, ReadProtected}];

LorenzAmplitudesPN::usage = "LorenzAmplitudesPN[s, l, m, a, r0, {\[Eta], n}] gives the PN expanded amplitudes "<>
  "<|\"\[ScriptCapitalI]\" -> Z^Up, \"\[ScriptCapitalH]\" -> Z^In|> of a Lorenz-gauge Teukolsky field sourced by a point particle on a circular "<>
  "equatorial orbit of radius r0, as series in \[Eta]. They multiply the homogeneous solutions of TeukolskyRadialPN "<>
  "in its default normalization. \"Type\" -> \"Lorenz\" (default) gives (L_T)^-1 psi_0, psi_4 (s = 2, -2), phi^T_0, phi^T_2 "<>
  "(s = 1, -1) and chi (s = 0); \"Type\" -> \"LorenzTrace\" gives h^L (s = 0). n may be a string such as \"2.5PN\".";
LorenzFieldPN::usage = "LorenzFieldPN[s, l, m, a, r0, {\[Eta], n}] gives the PN expanded radial field of a Lorenz-gauge "<>
  "Teukolsky mode as <|\"\[ScriptCapitalI]\" -> f, \"\[ScriptCapitalH]\" -> f|>, pure functions of r valid outside and inside the orbit. "<>
  "With Method -> \"TeukolskyStarobinsky\" (the default for s > 0) the field is obtained from the s < 0 one through the "<>
  "Teukolsky-Starobinsky identity; Method -> \"Direct\" uses the amplitudes and homogeneous solutions of spin weight s.";
$LorenzPNCacheDirectory::usage = "$LorenzPNCacheDirectory is the directory in which the PN radial series used by "<>
  "LorenzAmplitudesPN are stored, one MX file per (s, l, m, n). Set it to None to disable the disk cache.";

LorenzAmplitudesPN::static = "Static modes (m = 0) are outside the Lorenz-gauge formalism, which determines the metric perturbation up to a time integral.";
LorenzAmplitudesPN::args = "Unsupported field: s = `1` with \"Type\" -> `2`.";
LorenzAmplitudesPN::form = "The source integral is not of the form (A R + B R')/W.";
LorenzFieldPN::method = "Unknown Method `1`; use \"Direct\" or \"TeukolskyStarobinsky\".";


Begin["`Private`"];


(* ::Section::Closed:: *)
(*Stand-in radial functions and exact symbolic amplitudes*)


(* internal symbols: aP, r0P (orbit), \[Eta]P (PN parameter), wP (frequency in TeukolskyRadialPN), rP (radius) *)

pnR[as_Association][k_String] := as[k];
pnR[as_Association][x_] := as["F"][x];
pnR /: Derivative[n_Integer][pnR[as_Association]] := Derivative[n][as["F"]];

(* exact amplitudes with an abstract harmonic sh[\[Theta]] e^(i m \[Phi]); S0, S1, S2 are sh, sh', sh'' at the equator *)
symbolicAmplitudes[s_, type_] := Module[{fakeIn, fakeUp, SH, orbit, R, Z},
  fakeIn = pnR[<|"F" -> rin, "s" -> s, "l" -> lSym, "m" -> mSym, "a" -> aP, "\[Omega]" -> w, "Eigenvalue" -> lam,
     "Method" -> {"MST"}, "Amplitudes" -> <|"Incidence" -> W/(2 I w)|>|>];
  fakeUp = pnR[<|"F" -> rup|>];
  R = <|"In" -> fakeIn, "Up" -> fakeUp|>;
  SH = Function[{th, ph}, sh[th] Exp[I mSym ph]];
  orbit = KerrGeoOrbit[aP, p, 0, 1];
  Z = Switch[{type, s},
    {"Lorenz", -2 | 2}, Teukolsky`ConvolveSource`Private`ConvolveSourcePointParticleCircular[s, R, SH, orbit]/(-I w),
    {"Lorenz", -1 | 0 | 1}, Teukolsky`ConvolveLorenzSource`Private`ConvolveLorenzSourcePointParticleCircular[s, R, SH, orbit],
    {"LorenzTrace", 0}, 4 Teukolsky`ConvolveSource`Private`ConvolveSourcePointParticleCircular[0, R, SH, orbit]];
  Z /. {sh[\[Pi]/2] -> S0, sh'[\[Pi]/2] -> S1, sh''[\[Pi]/2] -> S2}
];


(* ::Section::Closed:: *)
(*Source coefficients, expanded once per (s, type, n)*)


(* the generic leading order of a coefficient can cancel for specific m, lam or between the S_i terms *)
$margin = 4;

seriesRel[x_, n_] := With[{l0 = Series[x, \[Eta]P -> 0]},
  If[Head[l0] =!= SeriesData, x, Series[x, {\[Eta]P, 0, Ceiling[l0[[4]]/l0[[6]] + n]}]]];

(* key -> {{A_0, A_1, A_2}, {B_0, B_1, B_2}}: coefficients of S0, S1, S2 in W Z = A R + B R' *)
sourceCoefficients[s_, type_, n_] := sourceCoefficients[s, type, n] = Module[{Zsym, rules},
  Zsym = symbolicAmplitudes[s, type];
  rules = {w -> mSym \[Eta]P^3/(r0P^(3/2) + aP \[Eta]P^3), p -> r0P/\[Eta]P^2};
  Assuming[{r0P > 0, \[Eta]P > 0, 1 > aP >= 0, mSym > 0},
   Association @ KeyValueMap[Function[{key, z}, Module[{f, A, B},
     f = If[key === "\[ScriptCapitalI]", rin, rup];
     {A, B} = Expand[W z] /. {f[p] -> {1, 0}, f'[p] -> {0, 1}};
     If[!FreeQ[{A, B}, f | W | rin | rup | sh | lSym], Message[LorenzAmplitudesPN::form]; Abort[]];
     key -> Map[Function[c, seriesRel[Together[c /. rules], n + 1 + $margin]],
       Table[Coefficient[Expand[X], Si], {X, {A, B}}, {Si, {S0, S1, S2}}], {2}]]], Zsym]]
];

modeSub[c_SeriesData, m_, lamPN_] := (Normal[c] /. {mSym -> m, lam -> Normal[lamPN]}) + O[\[Eta]P]^(c[[5]]/c[[6]]);
modeSub[c_, m_, lamPN_] := c /. {mSym -> m, lam -> lamPN};


(* ::Section::Closed:: *)
(*PN radial series (cached)*)


$LorenzPNCacheDirectory = FileNameJoin[{$UserBaseDirectory, "ApplicationData", "Teukolsky", "LorenzPN"}];

(* TeukolskyRadialPN dominates the cost (about a minute per mode at n = 10): its series are kept in memory and on
   disk. The files hold expressions in the private symbols of this package; delete them after a change to PN.wl. *)
radialSeries[s_, l_, m_, n_] := radialSeries[s, l, m, n] = Module[{file = None, Rpn, res},
  If[StringQ[$LorenzPNCacheDirectory],
    file = FileNameJoin[{$LorenzPNCacheDirectory, StringRiffle[{"R", "s" <> ToString[s], "l" <> ToString[l],
       "m" <> ToString[m], "n" <> ToString[n]}, "_"] <> ".mx"}];
    If[FileExistsQ[file], Return[Import[file, "MX"], Module]]];
  Rpn = TeukolskyRadialPN[s, l, m, aP, wP, {\[Eta]P, n}];
  res = <|"In" -> Rpn["In"][rP], "Up" -> Rpn["Up"][rP]|>;
  If[StringQ[file],
    If[!DirectoryQ[$LorenzPNCacheDirectory], Quiet@CreateDirectory[$LorenzPNCacheDirectory, CreateIntermediateDirectories -> True]];
    Quiet@Export[file, res, "MX"]];
  res];

omegaOrbit[m_] := m/(r0P^(3/2) + aP \[Eta]P^3);   (* \[Omega] = m \[CapitalOmega], with its \[Eta]^3 carried by the series *)
omegaMarked[m_] := m \[Eta]P^3/(r0P^(3/2) + aP \[Eta]P^3);

(* a radial series with the orbital frequency inserted, as a series in \[Eta] with coefficients in (r, r0) *)
atFrequency[S_SeriesData, m_] := Series[Normal[S] /. wP -> omegaOrbit[m], {\[Eta]P, 0, S[[5]]/S[[6]] - 1}];

(* {R, R'} at the orbit *)
atOrbit[S_SeriesData, m_] := {atFrequency[S, m] /. rP -> r0P,
   \[Eta]P^2 Series[D[Normal[S], rP] /. {wP -> omegaOrbit[m], rP -> r0P}, {\[Eta]P, 0, S[[5]]/S[[6]] - 1}]};

eigenvalueSeries[s_, l_, m_, kg_] := Normal[Series[SpinWeightedSpheroidalEigenvalue[s, l, m, g], {g, 0, kg}]] /. g -> aP omegaMarked[m];


(* ::Section::Closed:: *)
(*Amplitudes*)


toTerms[n_Integer] := n;
toTerms[pn_String] := Round[4 ToExpression[StringReplace[pn, "PN" -> ""]]];

amplitudes[s_, l_, m_, n_, type_] := amplitudes[s, l, m, n, type] = Module[
  {coeffs, Rpn, in, up, Wpn, \[CapitalDelta], lamPN, kg, SHg, Sv, sub, top},
  coeffs = sourceCoefficients[s, type, n];
  Rpn = radialSeries[s, l, m, n];
  in = atOrbit[Rpn["In"], m]; up = atOrbit[Rpn["Up"], m];
  \[CapitalDelta] = r0P^2/\[Eta]P^4 - 2 r0P/\[Eta]P^2 + aP^2;
  Wpn = \[CapitalDelta]^(s + 1) (up[[2]] in[[1]] - in[[2]] up[[1]]);
  kg = Ceiling[n/3] + 1;
  top = Max[Cases[coeffs, HoldPattern[SeriesData[\[Eta]P, 0, _, _, nn_, d_]] :> nn/d, Infinity]] + n + 10;
  sub[e_] := Series[e, {\[Eta]P, 0, Ceiling[top]}];
  lamPN = sub[eigenvalueSeries[s, l, m, kg]];
  SHg = Normal[Series[SpinWeightedSpheroidalHarmonicS[s, l, m, g][th, 0], {g, 0, kg}]];
  Sv = sub[(# /. th -> \[Pi]/2) /. g -> aP omegaMarked[m]] & /@ {SHg, D[SHg, th], D[SHg, {th, 2}]};
  Assuming[{r0P > 0, \[Eta]P > 0, 1 > aP >= 0},
   Association @ KeyValueMap[Function[{key, cAB}, Module[{R, A, B},
     R = If[key === "\[ScriptCapitalI]", in, up];
     {A, B} = Function[row, Total[MapThread[modeSub[#1, m, lamPN] #2 &, {row, Sv}]]] /@ cAB;
     key -> (A R[[1]] + B R[[2]])/Wpn]], coeffs]]
];

fieldQ[s_, type_] := MatchQ[{type, s}, {"Lorenz", -2 | -1 | 0 | 1 | 2} | {"LorenzTrace", 0}];

Options[LorenzAmplitudesPN] = {"Type" -> "Lorenz"};

LorenzAmplitudesPN[s_Integer, l_Integer, m_Integer, a_, r0_, {\[Eta]_, n_}, OptionsPattern[]] /; l >= Max[Abs[s], Abs[m]] :=
 Module[{type = OptionValue["Type"]},
  If[!fieldQ[s, type], Message[LorenzAmplitudesPN::args, s, type]; Return[$Failed]];
  If[m == 0, Message[LorenzAmplitudesPN::static]; Return[$Failed]];
  amplitudes[s, l, m, toTerms[n], type] /. {aP -> a, r0P -> r0, \[Eta]P -> \[Eta]}
 ];


(* ::Section::Closed:: *)
(*Fields*)


directField[s_, l_, m_, n_, type_] := Module[{Z = amplitudes[s, l, m, n, type], Rpn = radialSeries[s, l, m, n]},
  <|"\[ScriptCapitalI]" -> Z["\[ScriptCapitalI]"] atFrequency[Rpn["Up"], m], "\[ScriptCapitalH]" -> Z["\[ScriptCapitalH]"] atFrequency[Rpn["In"], m]|>];

(* Chandrasekhar's D = d/dr - i K/\[CapitalDelta] in the \[Eta] bookkeeping *)
opD[m_][f_] := \[Eta]P^2 D[f, rP] - I ((rP^2/\[Eta]P^4 + aP^2) omegaMarked[m] - aP m)/(rP^2/\[Eta]P^4 - 2 rP/\[Eta]P^2 + aP^2) f;

(* Teukolsky-Starobinsky identities for the Lorenz fields (both verified on the PN series):
     D D Psi_-1 = (1/2) Sqrt[lam^2 + 4 a w (m - a w)] Psi_+1,               lam = lambda_(s = -1)
     D^4 Psi_-2 = (1/4) (Sqrt[Dsq - 144 w^2] + (-1)^(l+m) 12 I w) Psi_+2,  lam = lambda_(s = -2), Dsq = |C|^2
   (checked against the numerical Lorenz modes to 15 digits at r0 = 10, a = 1/2, (l, m) = (2,1), (2,2), (3,1), (3,2))
   The parity sign of the 12 I w term was fixed by the l + m odd modes (errors of relative order w without it). *)
tsConstant[1, l_, m_, kg_] := Module[{lamv = eigenvalueSeries[-1, l, m, kg], wv = omegaMarked[m]},
  Sqrt[lamv^2 + 4 aP wv (m - aP wv)]/2];
tsConstant[2, l_, m_, kg_] := Module[{lamv = eigenvalueSeries[-2, l, m, kg], wv = omegaMarked[m]},
  (Sqrt[((lamv + 2)^2 + 4 aP m wv - 4 aP^2 wv^2) (lamv^2 + 36 aP m wv - 36 aP^2 wv^2) +
      (2 lamv + 3) (96 aP^2 wv^2 - 48 aP m wv) + 144 wv^2 (1 - aP^2) - 144 wv^2] + (-1)^(l + m) 12 I wv)/4];

tsField[s_, l_, m_, n_] := Module[{minus = directField[-s, l, m, n, "Lorenz"], c},
  c = tsConstant[s, l, m, Ceiling[n/3] + 1];
  Assuming[{rP > 0, r0P > 0, \[Eta]P > 0, 1 > aP >= 0}, Map[Nest[opD[m], #, 2 s]/c &, minus]]];

Options[LorenzFieldPN] = {"Type" -> "Lorenz", Method -> Automatic};

LorenzFieldPN[s_Integer, l_Integer, m_Integer, a_, r0_, {\[Eta]_, n_}, OptionsPattern[]] /; l >= Max[Abs[s], Abs[m]] :=
 Module[{type = OptionValue["Type"], method = OptionValue[Method], nn = toTerms[n], res},
  If[!fieldQ[s, type], Message[LorenzAmplitudesPN::args, s, type]; Return[$Failed]];
  If[m == 0, Message[LorenzAmplitudesPN::static]; Return[$Failed]];
  If[method === Automatic, method = If[s > 0, "TeukolskyStarobinsky", "Direct"]];
  res = Switch[method,
    "Direct", directField[s, l, m, nn, type],
    "TeukolskyStarobinsky", If[s > 0, tsField[s, l, m, nn], directField[s, l, m, nn, type]],
    _, Message[LorenzFieldPN::method, method]; Return[$Failed]];
  Map[Function[f, With[{body = f /. {aP -> a, r0P -> r0, \[Eta]P -> \[Eta]}}, Function[x, Evaluate[body /. rP -> x]]]], res]
 ];


(* ::Section::Closed:: *)
(*End package*)


End[];

SetAttributes[{LorenzAmplitudesPN, LorenzFieldPN}, {Protected, ReadProtected}];

EndPackage[];
