(* ::Package:: *)

(* ::Title:: *)
(*MST series for the massive s = 0 radial equation, and particular solutions of the kappa equation*)


(* ::Text:: *)
(*The fourth-order equation  R (r^2 + a^2 gamma)^-1 R kappa = 0,  with*)
(*  R = d/dr(Delta d/dr) + K^2/Delta - lambda,*)
(*reduces to  R kappa = (r^2 + a^2 gamma) h  with  R h = 0.  Let h(r; mu2, lambda) solve the massive*)
(*Klein-Gordon radial equation  [R - mu2 r^2] h = 0  with lambda treated as a free parameter. Differentiating*)
(*gives  R d_lambda h = h  and  R d_mu2 h = r^2 h  at mu2 = 0, so*)
(*  kappa_p = (d_mu2 + a^2 gamma d_lambda) h |_(mu2 = 0)*)
(*is an exact particular solution.*)
(**)
(*The "In" solution of the massive equation is the MST horizon series*)
(*  R_in = e^(i p x) (-x)^(-i(eps+tau)/2) (1-x)^(i(eps-tau)/2) Sum_n a_n 2F1(n+nu+1-i tau, -n-nu-i tau; 1-i eps-i tau; x),*)
(*  x = (r_+ - r)/(2 kappa),  p = 2 kappa kinf,  kinf = omega Sqrt[1 - mu2/omega^2],*)
(*whose three-term recurrence reduces to Sasaki & Tagoshi Eq. (124) when mu2 = 0. Units M = 1, s = 0.*)
(*The normalisation a_0 = 1 is analytic in (mu2, lambda), so derivatives only shift kappa_p by homogeneous*)
(*solutions.*)
(**)
(*The "Up" solution is the Coulomb-type series with the same nu and a_n,*)
(*  R_up = e^(i z) z^(nu + i eps_+) (z - z_+)^(-i eps_+) Sum_n b_n (-2 i z)^n U(n+nu+1-i epsC, 2n+2nu+2, -2 i z),*)
(*  b_n = (-1)^n (nu+1-i epsC)_n/(nu+1+i epsC)_n a_n,  z = kinf (r - r_-),  z_+ = 2 kappa kinf,*)
(*  eps_+ = (eps+tau)/2,  epsC = (omega^2 + kinf^2)/kinf,*)
(*which is Sasaki & Tagoshi's R_+ with eps -> epsC in the Coulomb pieces. The derivatives in (mu2, lambda) can be*)
(*taken analytically: nu' by implicit differentiation of the continued-fraction condition, a_n' by differentiating*)
(*the ratio recursions, and the basis functions through their (nu, kinf) dependence.*)


BeginPackage["Teukolsky`MassiveMST`"];

MassiveMSTCoefficients::usage = "MassiveMSTCoefficients[m, a, \[Omega], \[Lambda], \[Mu]2, \[Nu], n] gives {\[Alpha]n, \[Beta]n, \[Gamma]n} of the massive s = 0 MST recurrence.";
MassiveRenormalizedAngularMomentum::usage = "MassiveRenormalizedAngularMomentum[m, a, \[Omega], \[Lambda], \[Mu]2, \[Nu]0] finds the renormalized angular momentum \[Nu] of the massive s = 0 equation, starting from \[Nu]0.";
MassiveMSTIn::usage = "MassiveMSTIn[l, m, a, \[Omega], \[Lambda], \[Mu]2] gives a function f with f[r] = {R_in, dR_in/dr} for the massive s = 0 radial equation (a_0 = 1 normalisation).";
KappaParticularIn::usage = "KappaParticularIn[l, m, a, \[Omega], \[Lambda], \[Gamma]] gives a function f with f[r] = {\[Kappa]p, d\[Kappa]p/dr}, where \[Kappa]p = (\!\(\*SubscriptBox[\(\[PartialD]\), \(\[Mu]2\)]\) + a^2 \[Gamma] \!\(\*SubscriptBox[\(\[PartialD]\), \(\[Lambda]\)]\)) R_in solves R \[Kappa]p = (r^2 + a^2 \[Gamma]) R_in. The matching R_in is f[\"In\"]; f[\"Components\"][r] gives {\[PartialD]_\[Mu]2 {R, R'}, \[PartialD]_\[Lambda] {R, R'}} separately. With \"Normalization\" -> \"Horizon\" the family is normalised to unit leading coefficient at the horizon.";
KappaParticular::usage = "KappaParticular[kin, {cin, cout}] gives a function f with f[r] = {\[Kappa]p, d\[Kappa]p/dr} solving R \[Kappa]p = (r^2 + a^2 \[Gamma]) h for h = cin R_in + cout R_out, where kin = KappaParticularIn[...] and R_out = Conjugate[R_in] (real \[Omega], \[Lambda]).";
KappaHomogeneousDecomposition::usage = "KappaHomogeneousDecomposition[kin, h, r0] gives {cin, cout} with h = cin R_in + cout R_out, using Wronskians at r0. h[r] must return {h, h'}.";

MassiveMSTUp::usage = "MassiveMSTUp[l, m, a, \[Omega], \[Lambda], \[Mu]2] gives a function f with f[r] = {R_up, dR_up/dr} for the massive s = 0 radial equation. \"Normalization\" -> \"MST\" (a_0 = 1) or \"Infinity\" (R_up ~ e^(i kinf r) (r/2)^(i epsC)/r).";
MassiveMSTRadialDerivatives::usage = "MassiveMSTRadialDerivatives[l, m, a, \[Omega], \[Lambda], \[Mu]2, bc] gives a function f with f[r] = {{R, R'}, {\[PartialD]_\[Mu]2 R, \[PartialD]_\[Mu]2 R'}, {\[PartialD]_\[Lambda] R, \[PartialD]_\[Lambda] R'}} for bc = \"In\" or \"Up\", with the parameter derivatives computed analytically. \"Normalization\" -> \"MST\", \"Horizon\" (In) or \"Infinity\" (Up).";
MassiveMSTParticularData::usage = "MassiveMSTParticularData[l, m, a, \[Omega], \[Lambda], \[Mu]2] computes nu, the MST coefficients and their (mu2, lambda) derivatives once, for use with MassiveMSTRadialJet.";
MassiveMSTRadialJet::usage = "MassiveMSTRadialJet[data, bc, norm] gives r -> {{R, R'}, {d_mu2 R, d_mu2 R'}, {d_lambda R, d_lambda R'}} for bc = \"In\" (norm \"MST\" or \"Horizon\") or \"Up\" (norm \"MST\" or \"Infinity\"), from data = MassiveMSTParticularData[...].";
KappaParticularAnalytic::usage = "KappaParticularAnalytic[l, m, a, \[Omega], \[Lambda], \[Gamma], bc] gives a function f with f[r] = {\[Kappa]p, d\[Kappa]p/dr}, \[Kappa]p = (\[PartialD]_\[Mu]2 + a^2 \[Gamma] \[PartialD]_\[Lambda]) R_bc at \[Mu]2 = 0, computed analytically; f[\"Radial\"] is the underlying MassiveMSTRadialDerivatives function.";

Options[MassiveRenormalizedAngularMomentum] = {"Depth" -> 300, WorkingPrecision -> 60};
Options[MassiveMSTIn] = {"Nu" -> Automatic, "Depth" -> 300, WorkingPrecision -> 60, "MaxTerms" -> 2000, "Normalization" -> "MST"};
Options[MassiveMSTUp] = {"Nu" -> Automatic, "Depth" -> 300, WorkingPrecision -> 60, "MaxTerms" -> 2000, "Normalization" -> "MST"};
Options[MassiveMSTRadialDerivatives] = {"Nu" -> Automatic, "Depth" -> 300, WorkingPrecision -> 60, "MaxTerms" -> 2000, "Normalization" -> "MST", "Derivatives" -> True, Method -> "Recurrence"};
Options[KappaParticularAnalytic] = {"Nu" -> Automatic, "Depth" -> 300, WorkingPrecision -> 60, "MaxTerms" -> 2000, "Normalization" -> Automatic};
Options[KappaParticularIn] = {"Step" -> Automatic, "Nu" -> Automatic, "Depth" -> 300, WorkingPrecision -> 60, "MaxTerms" -> 2000, "Normalization" -> "MST"};

Begin["`Private`"];


(* ::Section:: *)
(*Recurrence coefficients*)


(* N = n + nu, eps = 2 omega, tau = (eps - m a)/kappa, kinf = omega Sqrt[1 - mu2/omega^2]. *)
coeffs[m_, a_, w_, lam_, mu2_, nu_, n_] :=
 Module[{k = Sqrt[1 - a^2], eps = 2 w, tau, kinf, NN = n + nu},
  tau = (eps - m a)/k;
  kinf = w Sqrt[1 - mu2/w^2];
  {
   2 I k (NN + 1 + I tau) (NN + 1 + I eps) (kinf (NN + 1 - I kinf) - I w^2)/((NN + 1) (2 NN + 3)),
   (NN (NN + 1) (-lam + NN (NN + 1) - kinf^2 (a^2 - 2)) - 2 m a w (2 kinf^2 + NN (NN + 1))
     + (8 kinf^2 + NN (NN + 1) (6 + a^2)) w^2 - 4 m a w^3 + 8 w^4)/(NN (NN + 1)),
   2 k (NN - I eps) (NN - I tau) (kinf^2 - I kinf NN + w^2)/(NN (2 NN - 1))
  }
 ];

MassiveMSTCoefficients[m_, a_, w_, lam_, mu2_, nu_, n_] := coeffs[m, a, w, lam, mu2, nu, n];


(* ::Section:: *)
(*Renormalized angular momentum*)


(* Ratios of the minimal solution, R_n = a_n/a_{n-1} (n > 0) and L_n = a_n/a_{n+1} (n < 0), by backward recursion. *)
ratiosUp[cf_, depth_] := Module[{R = 0, res = {}},
  Do[With[{c = cf[n]}, R = -c[[3]]/(c[[2]] + c[[1]] R); PrependTo[res, R]], {n, depth, 1, -1}];
  res];
ratiosDown[cf_, depth_] := Module[{L = 0, res = {}},
  Do[With[{c = cf[n]}, L = -c[[1]]/(c[[2]] + c[[3]] L); PrependTo[res, L]], {n, -depth, -1}];
  res];

nuCondition[m_, a_, w_, lam_, mu2_, depth_][nu_?NumericQ] :=
 Module[{cf = coeffs[m, a, w, lam, mu2, nu, #] &, c0},
  c0 = cf[0];
  c0[[2]] + c0[[1]] First[ratiosUp[cf, depth]] + c0[[3]] First[ratiosDown[cf, depth]]
 ];

MassiveRenormalizedAngularMomentum[m_, a_, w_, lam_, mu2_, nu0_, OptionsPattern[]] :=
 Module[{wp = OptionValue[WorkingPrecision], depth = OptionValue["Depth"], args, nu},
  args = SetPrecision[{a, w, lam, mu2}, wp];
  nu /. FindRoot[nuCondition[m, Sequence @@ args, depth][nu], {nu, SetPrecision[nu0, wp]},
    WorkingPrecision -> wp, AccuracyGoal -> wp - 10, PrecisionGoal -> wp - 10]
 ];


(* ::Section:: *)
(*In solution*)


(* nu seed: the repo's massless nu if the Teukolsky package is loaded, else supplied via "Nu". *)
nuSeed[l_, m_, a_, w_, lam_, Automatic] := Symbol["Teukolsky`MST`RenormalizedAngularMomentum`RenormalizedAngularMomentum"][0, l, m, SetPrecision[a, 40], SetPrecision[w, 40], SetPrecision[lam, 40]];
nuSeed[l_, m_, a_, w_, lam_, nu0_] := nu0;

MassiveMSTIn[l_Integer, m_Integer, a_, w_, lam_, mu2_, opts : OptionsPattern[]] :=
 Module[{wp = OptionValue[WorkingPrecision], depth = OptionValue["Depth"], maxTerms = OptionValue["MaxTerms"],
   A, W, Lam, Mu2, k, rp, eps, tau, kinf, p, alpha, beta, cc, nu, cf, an, up, down, norm},
  {A, W, Lam, Mu2} = SetPrecision[{a, w, lam, mu2}, wp];
  k = Sqrt[1 - A^2]; rp = 1 + k; eps = 2 W; tau = (eps - m A)/k;
  kinf = W Sqrt[1 - Mu2/W^2]; p = 2 k kinf;
  alpha = -I (eps + tau)/2; beta = I (eps - tau)/2; cc = 1 - I eps - I tau;
  nu = MassiveRenormalizedAngularMomentum[m, A, W, Lam, Mu2,
    SetPrecision[nuSeed[l, m, a, w, lam, OptionValue["Nu"]], wp], "Depth" -> depth, WorkingPrecision -> wp];
  cf = coeffs[m, A, W, Lam, Mu2, nu, #] &;
  up = FoldList[Times, 1, ratiosUp[cf, depth]];     (* a_0 .. a_depth *)
  down = FoldList[Times, 1, ratiosDown[cf, depth]]; (* a_0, a_-1, .. *)
  (* "MST": a_0 = 1. "Horizon": R_in -> (-x)^(-i(eps+tau)/2) (1 + O(x)) at the horizon, i.e. divided by Sum_n a_n. *)
  norm = Switch[OptionValue["Normalization"], "Horizon", Total[up] + Total[Rest[down]], _, 1];
  an[n_] := If[n >= 0, up[[n + 1]], down[[1 - n]]]/norm;

  Function[r, Module[{x, pre, dpre, term, sum = 0, dsum = 0, n, t, dt, ab, bb},
    x = (rp - r)/(2 k);
    pre = Exp[I p x] (-x)^alpha (1 - x)^beta;
    dpre = pre (I p + alpha/x - beta/(1 - x));   (* d/dx *)
    term[n_] := (ab = n + nu + 1 - I tau; bb = -n - nu - I tau;
      an[n] {Hypergeometric2F1[ab, bb, cc, x], ab bb/cc Hypergeometric2F1[ab + 1, bb + 1, cc + 1, x]});
    Do[{t, dt} = term[n]; sum += t; dsum += dt;
      If[n > 5 && Abs[t] < 10^-wp Abs[sum] && Abs[dt] < 10^-wp Abs[dsum], Break[]], {n, 0, Min[depth, maxTerms]}];
    Do[{t, dt} = term[n]; sum += t; dsum += dt;
      If[n < -5 && Abs[t] < 10^-wp Abs[sum] && Abs[dt] < 10^-wp Abs[dsum], Break[]], {n, -1, -Min[depth, maxTerms], -1}];
    (* d/dr = -1/(2 kappa) d/dx *)
    {pre sum, -(dpre sum + pre dsum)/(2 k)}
  ]]
 ];


(* ::Section:: *)
(*Particular solutions of R kappa = (r^2 + a^2 gamma) h*)


(* Fourth-order central differences in mu2 and lambda, at mu2 = 0. *)
KappaParticularIn[l_Integer, m_Integer, a_, w_, lam_, gam_, opts : OptionsPattern[]] :=
 Module[{wp = OptionValue[WorkingPrecision], step = OptionValue["Step"], nu0, sol, h, fmu, flam, fin},
  If[step === Automatic, step = 10^(-Floor[wp/5])];
  h = SetPrecision[step, wp];
  nu0 = SetPrecision[nuSeed[l, m, a, w, lam, OptionValue["Nu"]], wp];
  sol[dmu_, dlam_] := MassiveMSTIn[l, m, a, w, SetPrecision[lam, wp] + dlam, dmu,
    "Nu" -> nu0, "Depth" -> OptionValue["Depth"], WorkingPrecision -> wp, "MaxTerms" -> OptionValue["MaxTerms"],
    "Normalization" -> OptionValue["Normalization"]];
  fmu = sol[#, 0] & /@ {-2 h, -h, h, 2 h};
  flam = sol[0, #] & /@ {-2 h, -h, h, 2 h};
  fin = sol[0, 0];
  With[{fmu = fmu, flam = flam, fin = fin, h = h, a2g = SetPrecision[a^2 gam, wp]},
   Function[r, Which[
     r === "In", fin,
     (* {d_mu2 {R, R'}, d_lambda {R, R'}} separately *)
     r === "Components", Function[rr, {{1, -8, 8, -1} . (#[rr] & /@ fmu), {1, -8, 8, -1} . (#[rr] & /@ flam)}/(12 h)],
     True, (({1, -8, 8, -1} . (#[r] & /@ fmu)) + a2g ({1, -8, 8, -1} . (#[r] & /@ flam)))/(12 h)]]]
 ];

KappaParticular[kin_, {cin_, cout_}] :=
 Function[r, cin kin[r] + cout Conjugate[kin[r]]];

KappaHomogeneousDecomposition[kin_, h_, r0_] :=
 Module[{Rin = kin["In"][r0], Rout, hh = h[r0], wr},
  Rout = Conjugate[Rin];
  wr[{f_, df_}, {g_, dg_}] := f dg - df g;
  {wr[hh, Rout], wr[Rin, hh]}/wr[Rin, Rout]
 ];


(* ::Section:: *)
(*Analytic parameter derivatives*)


(* ::Subsection:: *)
(*nu, a_n and their derivatives*)


(* Backward recursion for R_n = a_n/a_{n-1} (n > 0) together with its derivative along one direction.
   c[n] = {alpha, beta, gamma}, dc[n] = their derivatives along that direction. *)
ratiosUpDual[c_, dc_, depth_] := Module[{R = 0, dR = 0, res = {}, den, v, dv},
  Do[v = c[n]; dv = dc[n]; den = v[[2]] + v[[1]] R;
    {R, dR} = {-v[[3]]/den, -(dv[[3]] den - v[[3]] (dv[[2]] + dv[[1]] R + v[[1]] dR))/den^2};
    PrependTo[res, {R, dR}], {n, depth, 1, -1}];
  res];
(* L_n = a_n/a_{n+1} (n < 0); list ordered n = -1, -2, ... *)
ratiosDownDual[c_, dc_, depth_] := Module[{L = 0, dL = 0, res = {}, den, v, dv},
  Do[v = c[n]; dv = dc[n]; den = v[[2]] + v[[3]] L;
    {L, dL} = {-v[[1]]/den, -(dv[[1]] den - v[[1]] (dv[[2]] + dv[[3]] L + v[[3]] dL))/den^2};
    PrependTo[res, {L, dL}], {n, -depth, -1}];
  res];

(* a_n and d a_n from ratios: a_0 = 1, a_{+-(j+1)} = ratio a_{+-j} *)
productsDual[rat_] := FoldList[{#1[[1]] #2[[1]], #1[[2]] #2[[1]] + #1[[1]] #2[[2]]} &, {1, 0}, rat];

(* nu, dnu/dmu2, dnu/dlambda, and a_n with its two derivatives, n = -depth .. depth *)
mstData[m_, a_, w_, lam_, mu2_, nu0_, wp_, depth_] :=
 Module[{nuS, nS, lamS, mu2S, cS, dcS, nu, cf, dcf, G, Gd, dnu, dir, up, down, res},
  cS = coeffs[m, a, w, lamS, mu2S, nuS, nS];
  dcS = D[cS, #] & /@ {nuS, mu2S, lamS};
  nu = MassiveRenormalizedAngularMomentum[m, a, w, lam, mu2, nu0, "Depth" -> depth, WorkingPrecision -> wp];
  cf[n_] := cf[n] = cS /. {nuS -> nu, mu2S -> mu2, lamS -> lam, nS -> n};
  dcf[n_] := dcf[n] = dcS /. {nuS -> nu, mu2S -> mu2, lamS -> lam, nS -> n};
  (* derivative of G = beta_0 + alpha_0 R_1 + gamma_0 L_{-1} along direction dir = (dnu, dmu2, dlambda) *)
  Gd[d_] := Module[{dc = (d . dcf[#]) &, u, l, c0 = cf[0], dc0},
    u = First[ratiosUpDual[cf, dc, depth]]; l = First[ratiosDownDual[cf, dc, depth]]; dc0 = dc[0];
    dc0[[2]] + dc0[[1]] u[[1]] + c0[[1]] u[[2]] + dc0[[3]] l[[1]] + c0[[3]] l[[2]]];
  dnu = -{Gd[{0, 1, 0}], Gd[{0, 0, 1}]}/Gd[{1, 0, 0}];
  res = Table[
    dir = {dnu[[i]], If[i == 1, 1, 0], If[i == 2, 1, 0]};
    up = productsDual[ratiosUpDual[cf, (dir . dcf[#]) &, depth]];
    down = productsDual[ratiosDownDual[cf, (dir . dcf[#]) &, depth]];
    {up, down}, {i, 2}];
  <|"nu" -> nu, "dnu" -> dnu,
    (* a_n for n = 0..depth and n = 0, -1, .. -depth *)
    "aUp" -> res[[1, 1, All, 1]], "aDown" -> res[[1, 2, All, 1]],
    "daUp" -> {res[[1, 1, All, 2]], res[[2, 1, All, 2]]}, "daDown" -> {res[[1, 2, All, 2]], res[[2, 2, All, 2]]}|>
 ];


(* nu and a_n only; derivative entries are zero *)
mstValues[m_, a_, w_, lam_, mu2_, nu0_, wp_, depth_] :=
 Module[{nu, cf, up, down},
  nu = MassiveRenormalizedAngularMomentum[m, a, w, lam, mu2, nu0, "Depth" -> depth, WorkingPrecision -> wp];
  cf = coeffs[m, a, w, lam, mu2, nu, #] &;
  up = FoldList[Times, 1, ratiosUp[cf, depth]];
  down = FoldList[Times, 1, ratiosDown[cf, depth]];
  <|"nu" -> nu, "dnu" -> {0, 0}, "aUp" -> up, "aDown" -> down,
    "daUp" -> {0 up, 0 up}, "daDown" -> {0 down, 0 down}|>
 ];


(* ::Subsection:: *)
(*Series-term templates*)


(* Each template is a symbolic term T(n, nu, kinf, r) of the series (prefactor included), with its derivatives in
   r, nu and kinf, so that R = Sum_n a_n T_n and d_p R = Sum_n (d_p a_n T_n + a_n (nu_p T_nu + kinf_p T_k)). *)
termTemplates["In", m_, a_, w_] := termTemplates["In", m, a, w] =
 Module[{nS, nuS, kS, rS, kap, rp, eps, tau, x, T},
  kap = Sqrt[1 - a^2]; rp = 1 + kap; eps = 2 w; tau = (eps - m a)/kap;
  x = (rp - rS)/(2 kap);
  T = Exp[2 I kap kS x] (-x)^(-I (eps + tau)/2) (1 - x)^(I (eps - tau)/2) *
      Hypergeometric2F1[nS + nuS + 1 - I tau, -nS - nuS - I tau, 1 - I eps - I tau, x];
  {{nS, nuS, kS, rS}, {T, D[T, rS], D[T, nuS], D[T, rS, nuS], D[T, kS], D[T, rS, kS]}}
 ];

termTemplates["Up", m_, a_, w_] := termTemplates["Up", m, a, w] =
 Module[{nS, nuS, kS, rS, kap, rm, eps, tau, ep, z, ec, T},
  kap = Sqrt[1 - a^2]; rm = 1 - kap; eps = 2 w; tau = (eps - m a)/kap; ep = (eps + tau)/2;
  z = kS (rS - rm); ec = (w^2 + kS^2)/kS;
  T = Exp[I z] z^(nuS + I ep) (z - 2 kap kS)^(-I ep) upWeight[nS, nuS, ec] *
      (-2 I z)^nS HypergeometricU[nS + nuS + 1 - I ec, 2 nS + 2 nuS + 2, -2 I z];
  {{nS, nuS, kS, rS}, {T, D[T, rS], D[T, nuS], D[T, rS, nuS], D[T, kS], D[T, rS, kS]}}
 ];

(* b_n/a_n *)
upWeight[n_, nu_, ec_] := (-1)^n Pochhammer[nu + 1 - I ec, n]/Pochhammer[nu + 1 + I ec, n];

(* R_up ~ upNorm * (Sum_n b_n) e^(i k r) (r/2)^(i epsC)/r as r -> infinity *)
upAsymptoticTemplate[a_, w_] := upAsymptoticTemplate[a, w] =
 Module[{nS, nuS, kS, ec, P, g},
  ec = (w^2 + kS^2)/kS;
  P = Exp[-I kS (1 - Sqrt[1 - a^2])] 2^(I ec) kS^(-1 + I ec) (-2 I)^(-nuS - 1 + I ec);
  g = upWeight[nS, nuS, ec];
  {{nS, nuS, kS}, {P, D[P, nuS], D[P, kS]}, {g, D[g, nuS], D[g, kS]}}
 ];


(* ::Subsection:: *)
(*Basis families by recurrence*)


(* The series need, at each r, the basis functions for all n together with their nu (and epsC) derivatives. Only
   n = 0, 1 are evaluated with Mathematica's (slow) parameter derivatives; every other n follows from the three-term
   recurrence in n and its parameter derivatives. Coordinate derivatives come from contiguous relations.
   In:  F_n   = 2F1(n+nu+1-i tau, -n-nu-i tau; 1-i eps-i tau; x),  coordinate x
          x F_n        = Xp F_{n+1} + X0 F_n + Xm F_{n-1}
          x(1-x) F_n'  = Yp F_{n+1} + Y0 F_n + Ym F_{n-1}
   Up:  Phi_n = zeta^n U(n+nu+1-i epsC, 2n+2nu+2, zeta),  coordinate zeta = -2 i kinf (r - r_-)
          Phi_{n+1}    = (p0 + p1/zeta) Phi_n + q Phi_{n-1}
          zeta Phi_n'  = (s0 + s1 zeta) Phi_n + t1 zeta Phi_{n-1}
   (derived by matching expansions; see Tests/MassiveMSTUpAnalytic.wls for numerical checks). *)

familyCoefficients["In", tau_, eps_] := familyCoefficients["In", tau, eps] =
 Module[{nS, nuS, xS, a, b, c, Xp, X0, Xm, Yp, Y0, Ym, P, Q, der},
  a = nS + nuS + 1 - I tau; b = -nS - nuS - I tau; c = 1 - I eps - I tau;
  Xp = (a (b - c))/(a + a^2 - 2 a b + (-1 + b) b);
  X0 = ((-1 + b) c + a (-2 b + c))/(-1 + a^2 - 2 a b + b^2);
  Xm = (b (a - c))/((-1 + a - b) (a - b));
  Yp = (a b (b - c))/(a + a^2 - 2 a b + (-1 + b) b);
  Y0 = -((a b (1 + a + b - 2 c))/(-1 + a^2 - 2 a b + b^2));
  Ym = (a b (a - c))/((-1 + a - b) (a - b));
  P = (xS - X0)/Xp; Q = -Xm/Xp;
  der = {Yp, Y0, Ym}/(xS (1 - xS));   (* F_n' = der . {F_{n+1}, F_n, F_{n-1}} *)
  <|"vars" -> {nS, nuS, xS}, "params" -> {nuS},
    "PQ" -> {P, Q}, "dPQ" -> {D[{P, Q}, nuS]}, "der" -> der, "dder" -> {D[der, nuS]}|>
 ];

familyCoefficients["Up"] := familyCoefficients["Up"] =
 Module[{nS, nuS, ecS, zS, A0, B0, P, Q, s0, s1, t1, der, an, bn},
  A0 = nuS + 1 - I ecS; B0 = 2 nuS + 2;
  P = ((2 A0 - B0) (-1 + B0 + 2 nS))/((A0 + nS) (-2 + B0 + 2 nS)) + (B0^2 + 2 nS (-1 + 2 nS) + B0 (-1 + 4 nS))/(A0 + nS)/zS;
  Q = ((-1 - A0 + B0 + nS) (B0 + 2 nS))/((A0 + nS) (-2 + B0 + 2 nS));
  s0 = 1 - B0 - nS; s1 = (-1 - A0 + B0 + nS)/(-2 + B0 + 2 nS); t1 = (1 + A0 - B0 - nS)/(-2 + B0 + 2 nS);
  der = {0, (s0 + s1 zS)/zS, t1};   (* Phi_n' = der . {Phi_{n+1}, Phi_n, Phi_{n-1}} *)
  (* Phi'' from Kummer's equation for U: zeta w'' + (b - zeta) w' - a w = 0 with Phi = zeta^n w *)
  an = nS + A0; bn = 2 nS + B0;
  <|"vars" -> {nS, nuS, ecS, zS}, "params" -> {nuS, ecS},
    "PQ" -> {P, Q}, "dPQ" -> (D[{P, Q}, #] & /@ {nuS, ecS}), "der" -> der, "dder" -> (D[der, #] & /@ {nuS, ecS}),
    "der2" -> Function[{f0, f1}, Evaluate[Simplify[nS (nS - 1)/zS^2 f0 + 2 nS/zS (f1 - nS f0/zS) + ((zS - bn) (f1 - nS f0/zS) + an f0)/zS]]]|>
 ];

(* Exact evaluation at a single n: {f, d_theta f ...} for the requested parameters *)
exactBasis["In", {tau_, eps_}, nu_, x_, np_][n_] :=
 Module[{a = n + nu + 1 - I tau, b = -n - nu - I tau, c = 1 - I eps - I tau},
  Join[{Hypergeometric2F1[a, b, c, x]},
   If[np > 0, {Derivative[1, 0, 0, 0][Hypergeometric2F1][a, b, c, x] - Derivative[0, 1, 0, 0][Hypergeometric2F1][a, b, c, x]}, {}]]];

exactBasis["Up", _, {nu_, ec_}, zeta_, np_][n_] :=
 Module[{a = n + nu + 1 - I ec, b = 2 n + 2 nu + 2, Ua, Ub},
  If[np > 0,
   Ua = Derivative[1, 0, 0][HypergeometricU][a, b, zeta]; Ub = Derivative[0, 1, 0][HypergeometricU][a, b, zeta]];
  zeta^n Join[{HypergeometricU[a, b, zeta]}, Take[{Ua + 2 Ub, -I Ua}, np]]];

(* Returns fam[n] = {f, f', {d_theta f}, {d_theta f'}} for all integer n (memoised), np = number of parameters used
   (In: 0 or 1 (nu); Up: 0, 1 (nu) or 2 (nu, epsC)). *)
basisFamily[kind_, fixed_, parvals_, coord_, np_, wp_] :=
 Module[{fc, vars, rules, PQ, dPQ, der, dder, exact, val, fam, minPrec, step, reseed},
  fc = If[kind === "In", familyCoefficients["In", Sequence @@ fixed], familyCoefficients["Up"]];
  vars = fc["vars"];
  rules = Thread[Rest[vars] -> Join[Flatten[{parvals}], {coord}]];
  PQ = Function[Evaluate[First[vars]], Evaluate[fc["PQ"] /. rules]];
  dPQ = Function[Evaluate[First[vars]], Evaluate[Take[fc["dPQ"], np] /. rules]];
  der = Function[Evaluate[First[vars]], Evaluate[fc["der"] /. rules]];
  dder = Function[Evaluate[First[vars]], Evaluate[Take[fc["dder"], np] /. rules]];
  exact = exactBasis[kind, fixed, parvals, coord, np];
  val[n : (0 | 1)] := val[n] = exact[n];
  minPrec = Min[Precision /@ Flatten[{val[0], val[1]}]] - 10;
  (* value and parameter derivatives at n from the two neighbours on the side we come from *)
  step[n_, dir_] := Module[{nn = n - dir, v1, v2, pq, dpq, res},
    (* dir = +1: v_n = P_{n-1} v_{n-1} + Q_{n-1} v_{n-2};  dir = -1: v_n = (v_{n+2} - P_{n+1} v_{n+1})/Q_{n+1} *)
    If[dir == 1,
     {v1, v2} = {val[n - 1], val[n - 2]}; pq = PQ[n - 1]; dpq = dPQ[n - 1];
     res = Join[{pq[[1]] v1[[1]] + pq[[2]] v2[[1]]},
       Table[dpq[[i, 1]] v1[[1]] + pq[[1]] v1[[i + 1]] + dpq[[i, 2]] v2[[1]] + pq[[2]] v2[[i + 1]], {i, np}]],
     {v1, v2} = {val[n + 1], val[n + 2]}; pq = PQ[n + 1]; dpq = dPQ[n + 1];
     res = Join[{(v2[[1]] - pq[[1]] v1[[1]])/pq[[2]]},
       Table[With[{f0 = (v2[[1]] - pq[[1]] v1[[1]])/pq[[2]]},
         (v2[[i + 1]] - dpq[[i, 1]] v1[[1]] - pq[[1]] v1[[i + 1]] - dpq[[i, 2]] f0)/pq[[2]]], {i, np}]]];
    (* reseed from exact values if the recursion has lost precision *)
    If[Min[Precision /@ res] < minPrec,
     res = exact[n]; val[n - dir] = exact[n - dir]];
    res];
  val[n_Integer?Positive] := val[n] = step[n, 1];
  val[n_Integer?Negative] := val[n] = step[n, -1];
  fam[n_] := fam[n] = Module[{d = der[n], dd = dder[n], v = {val[n + 1], val[n], val[n - 1]}},
    {val[n][[1]], d . v[[All, 1]], Rest[val[n]],
     Table[dd[[i]] . v[[All, 1]] + d . v[[All, i + 1]], {i, np}]}];
  fam
 ];


(* ::Subsection:: *)
(*Series-term templates with an abstract basis*)


(* As termTemplates, but with the special function replaced by bas[coord, nu(, epsC)], whose derivatives are later
   replaced by numbers from basisFamily. *)
abstractTemplates["In", m_, a_, w_] := abstractTemplates["In", m, a, w] =
 Module[{nS, nuS, kS, rS, bas, kap, rp, eps, tau, x, T},
  kap = Sqrt[1 - a^2]; rp = 1 + kap; eps = 2 w; tau = (eps - m a)/kap;
  x = (rp - rS)/(2 kap);
  T = Exp[2 I kap kS x] (-x)^(-I (eps + tau)/2) (1 - x)^(I (eps - tau)/2) bas[x, nuS];
  {{nS, nuS, kS, rS}, bas, {tau, eps}, {T, D[T, rS], D[T, nuS], D[T, rS, nuS], D[T, kS], D[T, rS, kS]}}
 ];

abstractTemplates["Up", m_, a_, w_] := abstractTemplates["Up", m, a, w] =
 Module[{nS, nuS, kS, rS, bas, kap, rm, eps, tau, ep, z, ec, T},
  kap = Sqrt[1 - a^2]; rm = 1 - kap; eps = 2 w; tau = (eps - m a)/kap; ep = (eps + tau)/2;
  z = kS (rS - rm); ec = (w^2 + kS^2)/kS;
  T = Exp[I z] z^(nuS + I ep) (z - 2 kap kS)^(-I ep) upWeight[nS, nuS, ec] bas[-2 I z, nuS, ec];
  {{nS, nuS, kS, rS}, bas, {tau, eps}, {T, D[T, rS], D[T, nuS], D[T, rS, nuS], D[T, kS], D[T, rS, kS]}}
 ];

(* replacement rules for bas and its derivatives, from fam[n] = {f, f', {d_theta f}, {d_theta f'}} *)
basisRules["In", bas_, v_] := {
  bas[_, _] -> v[[1]], Derivative[1, 0][bas][_, _] -> v[[2]],
  Derivative[0, 1][bas][_, _] -> If[v[[3]] === {}, 0, v[[3, 1]]], Derivative[1, 1][bas][_, _] -> If[v[[4]] === {}, 0, v[[4, 1]]]};
basisRules["Up", bas_, v_, der2_] := With[{d3 = PadRight[v[[3]], 2], d4 = PadRight[v[[4]], 2]}, {
  bas[_, _, _] -> v[[1]], Derivative[1, 0, 0][bas][_, _, _] -> v[[2]], Derivative[2, 0, 0][bas][_, _, _] -> der2,
  Derivative[0, 1, 0][bas][_, _, _] -> d3[[1]], Derivative[1, 1, 0][bas][_, _, _] -> d4[[1]],
  Derivative[0, 0, 1][bas][_, _, _] -> d3[[2]], Derivative[1, 0, 1][bas][_, _, _] -> d4[[2]]}];


(* ::Subsection:: *)
(*Factorised evaluation*)


(* Each series term is  T_n = pre(r; nu, kinf) * g_n(nu, epsC(kinf)) * B_n(coord(r, kinf); nu, epsC),  with g_n = 1 for In.
   Rather than substituting into symbolic templates, carry "jets" {f, f_r, f_nu, f_k, f_r nu, f_r k} for each factor and
   combine them with the product rule. *)
jetTimes[f_, g_] := {f[[1]] g[[1]], f[[2]] g[[1]] + f[[1]] g[[2]], f[[3]] g[[1]] + f[[1]] g[[3]], f[[4]] g[[1]] + f[[1]] g[[4]],
   f[[5]] g[[1]] + f[[2]] g[[3]] + f[[3]] g[[2]] + f[[1]] g[[5]], f[[6]] g[[1]] + f[[2]] g[[4]] + f[[4]] g[[2]] + f[[1]] g[[6]]};

(* prefactor jets as functions of numeric (r, nu, kinf) *)
prefactorJet["In", m_, a_, w_] := prefactorJet["In", m, a, w] =
 Module[{rS, nuS, kS, kap, rp, eps, tau, x, pre},
  kap = Sqrt[1 - a^2]; rp = 1 + kap; eps = 2 w; tau = (eps - m a)/kap; x = (rp - rS)/(2 kap);
  pre = Exp[2 I kap kS x] (-x)^(-I (eps + tau)/2) (1 - x)^(I (eps - tau)/2);
  Function[Evaluate[{rS, nuS, kS}], Evaluate[{pre, D[pre, rS], D[pre, nuS], D[pre, kS], D[pre, rS, nuS], D[pre, rS, kS]}]]];

prefactorJet["Up", m_, a_, w_] := prefactorJet["Up", m, a, w] =
 Module[{rS, nuS, kS, kap, rm, eps, tau, ep, z, pre},
  kap = Sqrt[1 - a^2]; rm = 1 - kap; eps = 2 w; tau = (eps - m a)/kap; ep = (eps + tau)/2; z = kS (rS - rm);
  pre = Exp[I z] z^(nuS + I ep) (z - 2 kap kS)^(-I ep);
  Function[Evaluate[{rS, nuS, kS}], Evaluate[{pre, D[pre, rS], D[pre, nuS], D[pre, kS], D[pre, rS, nuS], D[pre, rS, kS]}]]];

(* g_n = (-1)^n (nu+1-i ec)_n/(nu+1+i ec)_n with d/dnu and d/dec, for n from 0 upwards and downwards *)
upWeightJets[nu_, ec_, nmax_] := Module[{rho, dlog, up, down},
  rho[j_] := -(j + nu + 1 - I ec)/(j + nu + 1 + I ec);                                         (* g_{j+1}/g_j *)
  dlog[j_] := {1/(j + nu + 1 - I ec) - 1/(j + nu + 1 + I ec), -I/(j + nu + 1 - I ec) - I/(j + nu + 1 + I ec)}; (* d log rho_j/d{nu, ec} *)
  up = FoldList[{#1[[1]] rho[#2], #1[[2]] + dlog[#2]} &, {1, {0, 0}}, Range[0, nmax - 1]];
  down = FoldList[{#1[[1]]/rho[#2], #1[[2]] - dlog[#2]} &, {1, {0, 0}}, Range[-1, -nmax, -1]];
  (* {g, d_nu g, d_ec g}, indexed n = 0..nmax and n = 0..-nmax *)
  {Map[{#[[1]], #[[1]] #[[2, 1]], #[[1]] #[[2, 2]]} &, up], Map[{#[[1]], #[[1]] #[[2, 1]], #[[1]] #[[2, 2]]} &, down]}];

(* nu, a_n, derivatives: depth doubled until the MST coefficients are negligible *)
mstDataAdaptive[m_, a_, w_, lam_, mu2_, nu0_, wp_, depth0_] := Module[{d = depth0, data},
  While[True,
   data = mstData[m, a, w, lam, mu2, nu0, wp, d];
   If[Abs[Last[data["aUp"]]] < 10^(-wp - 5) Max[Abs[data["aUp"]]] && Abs[Last[data["aDown"]]] < 10^(-wp - 5) Max[Abs[data["aDown"]]] || d >= 2000, Break[]];
   d *= 2];
  Append[data, "Depth" -> d]];

(* Shared data for In and Up at given (l, m, a, w, lambda, mu2) *)
MassiveMSTParticularData[l_Integer, m_Integer, a_, w_, lam_, mu2_, opts : OptionsPattern[]] :=
 Module[{wp = OptionValue[WorkingPrecision], A, W, Lam, Mu2, k, data},
  {A, W, Lam, Mu2} = SetPrecision[{a, w, lam, mu2}, wp];
  k = W Sqrt[1 - Mu2/W^2];
  data = mstDataAdaptive[m, A, W, Lam, Mu2, SetPrecision[nuSeed[l, m, a, w, lam, OptionValue["Nu"]], wp], wp, 32];
  <|"l" -> l, "m" -> m, "a" -> A, "\[Omega]" -> W, "\[Lambda]" -> Lam, "\[Mu]2" -> Mu2, "kinf" -> k, "dkinf" -> {-1/(2 k), 0},
    "WorkingPrecision" -> wp, "Data" -> data|>];
Options[MassiveMSTParticularData] = {"Nu" -> Automatic, WorkingPrecision -> 60};

(* r -> {{R, R'}, {d_mu2 R, d_mu2 R'}, {d_lambda R, d_lambda R'}} using the shared data. The number of MST coefficients is
   doubled (and everything depending on it rebuilt) whenever a series has not converged within the current depth: the
   basis functions grow with n away from each series' natural region, so a_n being small is not enough. *)
MassiveMSTRadialJet[pd_Association, bc : ("In" | "Up"), norm_] :=
 Module[{wp = pd["WorkingPrecision"], A = pd["a"], W = pd["\[Omega]"], Lam = pd["\[Lambda]"], Mu2 = pd["\[Mu]2"], m = pd["m"],
   k = pd["kinf"], dk = pd["dkinf"], kap, rm, rp, eps, tau, ec, dec, np, preF, st, build},
  kap = Sqrt[1 - A^2]; rm = 1 - kap; rp = 1 + kap; eps = 2 W; tau = (eps - m A)/kap;
  ec = (W^2 + k^2)/k; dec = 1 - W^2/k^2;   (* d epsC/d kinf *)
  np = Which[bc === "In", 1, PossibleZeroQ[dec], 1, True, 2];
  preF = prefactorJet[bc, m, A, W];
  (* st holds everything that depends on the depth *)
  build[data_] := Module[{nu, dnu, depth, an, dan, gj, N0, dN0},
    {nu, dnu, depth} = data /@ {"nu", "dnu", "Depth"};
    an[n_] := If[n >= 0, data["aUp"][[n + 1]], data["aDown"][[1 - n]]];
    dan[n_] := If[n >= 0, data["daUp"][[All, n + 1]], data["daDown"][[All, 1 - n]]];
    If[bc === "Up", gj = upWeightJets[nu, ec, depth]];
    {N0, dN0} = Switch[{bc, norm},
      {"In", "Horizon"}, {Total[data["aUp"]] + Total[Rest[data["aDown"]]], Total[#] & /@ data["daUp"] + (Total[Rest[#]] & /@ data["daDown"])},
      {"Up", "Infinity"},
       Module[{P, B, dB, gn},
        P = Module[{nuS, kS, ecS}, ecS = (W^2 + kS^2)/kS;
          With[{Pe = Exp[-I kS rm] 2^(I ecS) kS^(-1 + I ecS) (-2 I)^(-nuS - 1 + I ecS)}, {Pe, D[Pe, nuS], D[Pe, kS]} /. {nuS -> nu, kS -> k}]];
        gn[n_] := If[n >= 0, gj[[1, n + 1]], gj[[2, 1 - n]]];
        B = Sum[an[n] gn[n][[1]], {n, -depth, depth}];
        dB = Sum[dan[n] gn[n][[1]] + an[n] (gn[n][[2]] dnu + gn[n][[3]] dec dk), {n, -depth, depth}];
        {P[[1]] B, (P[[2]] dnu + P[[3]] dk) B + P[[1]] dB}],
      _, {1, {0, 0}}];
    st = <|"data" -> data, "nu" -> nu, "dnu" -> dnu, "depth" -> depth, "an" -> an, "dan" -> dan, "gj" -> gj, "N0" -> N0, "dN0" -> dN0|>];
  build[pd["Data"]];
  Function[r, Module[{rr = SetPrecision[r, wp], pre, fam, basisJet, sums, t, n, done, conv, R, dR, der2F, zeta, zr, zk, xr,
      nu, dnu, depth, an, dan, gj},
    While[True,
     {nu, dnu, depth, an, dan, gj} = st /@ {"nu", "dnu", "depth", "an", "dan", "gj"};
     pre = preF[rr, nu, k];
     If[bc === "In",
      xr = -1/(2 kap);
      fam = basisFamily["In", {tau, eps}, nu, (rp - rr)/(2 kap), 1, wp];
      basisJet[n_] := With[{v = fam[n]}, {v[[1]], v[[2]] xr, v[[3, 1]], 0, v[[4, 1]] xr, 0}],
      zeta = -2 I k (rr - rm); zr = -2 I k; zk = -2 I (rr - rm);
      fam = basisFamily["Up", Null, {nu, ec}, zeta, np, wp];
      der2F = familyCoefficients["Up"]["der2"];
      basisJet[n_] := With[{v = fam[n], g = If[n >= 0, gj[[1, n + 1]], gj[[2, 1 - n]]]},
        Module[{d3 = PadRight[v[[3]], 2], d4 = PadRight[v[[4]], 2], pzz, phi},
         pzz = der2F[v[[1]], v[[2]]] /. Thread[familyCoefficients["Up"]["vars"] -> {n, nu, ec, zeta}];
         phi = {v[[1]], v[[2]] zr, d3[[1]], v[[2]] zk + d3[[2]] dec, d4[[1]] zr, pzz zk zr + v[[2]] (-2 I) + d4[[2]] dec zr};
         jetTimes[{g[[1]], 0, g[[2]], g[[3]] dec, 0, 0}, phi]]]];
     (* {aT, aT_r, d_mu2(aT), d_mu2(aT_r), d_lam(aT), d_lam(aT_r)} *)
     t[n_] := Module[{T = jetTimes[pre, basisJet[n]], a0 = an[n], da = dan[n]},
       Flatten[{a0 T[[1]], a0 T[[2]],
         Table[{da[[i]] T[[1]] + a0 (T[[3]] dnu[[i]] + T[[4]] dk[[i]]), da[[i]] T[[2]] + a0 (T[[5]] dnu[[i]] + T[[6]] dk[[i]])}, {i, 2}]}]];
     sums = ConstantArray[0, 6];
     done[v_, s_] := Max[Abs[v]/(Abs[s] + 10^-wp)] < 10^-wp;
     conv = {False, False};
     Do[With[{v = t[n]}, sums += v; If[n > 5 && done[v, sums], conv[[1]] = True; Break[]]], {n, 0, depth}];
     Do[With[{v = t[n]}, sums += v; If[n < -5 && done[v, sums], conv[[2]] = True; Break[]]], {n, -1, -depth, -1}];
     If[And @@ conv || depth >= 4000, Break[]];
     (* not converged: double the number of MST coefficients and try again *)
     build[Append[mstData[m, A, W, Lam, Mu2, nu, wp, 2 depth], "Depth" -> 2 depth]]];
    R = sums[[1 ;; 2]]; dR = {sums[[3 ;; 4]], sums[[5 ;; 6]]};
    {R/st["N0"], dR[[1]]/st["N0"] - R st["dN0"][[1]]/st["N0"]^2, dR[[2]]/st["N0"] - R st["dN0"][[2]]/st["N0"]^2}
  ]]
 ];


(* ::Subsection:: *)
(*Radial functions with analytic derivatives*)


MassiveMSTRadialDerivatives[l_Integer, m_Integer, a_, w_, lam_, mu2_, bc : ("In" | "Up"), opts : OptionsPattern[]] :=
 Module[{wp = OptionValue[WorkingPrecision], depth = OptionValue["Depth"], maxTerms = OptionValue["MaxTerms"],
   norm = OptionValue["Normalization"], derivs, A, W, Lam, Mu2, k, dk, data, nu, dnu, an, dan, vars, tmpl, N0, dN0, basisAt, np},
  {A, W, Lam, Mu2} = SetPrecision[{a, w, lam, mu2}, wp];
  k = W Sqrt[1 - Mu2/W^2]; dk = {-1/(2 k), 0};   (* d kinf/d(mu2, lambda) *)
  derivs = OptionValue["Derivatives"];
  data = If[derivs,
    mstData[m, A, W, Lam, Mu2, SetPrecision[nuSeed[l, m, a, w, lam, OptionValue["Nu"]], wp], wp, depth],
    mstValues[m, A, W, Lam, Mu2, SetPrecision[nuSeed[l, m, a, w, lam, OptionValue["Nu"]], wp], wp, depth]];
  {nu, dnu} = data /@ {"nu", "dnu"};
  an[n_] := If[n >= 0, data["aUp"][[n + 1]], data["aDown"][[1 - n]]];
  dan[n_] := If[n >= 0, data["daUp"][[All, n + 1]], data["daDown"][[All, 1 - n]]];

  (* normalisation constant N and its (mu2, lambda) derivatives *)
  {N0, dN0} = Switch[{bc, norm},
    {"In", "Horizon"}, {Total[data["aUp"]] + Total[Rest[data["aDown"]]], Total[#] & /@ data["daUp"] + (Total[Rest[#]] & /@ data["daDown"])},
    {"Up", "Infinity"},
     Module[{vv, P, g, B, dB, rule},
      {vv, P, g} = upAsymptoticTemplate[A, W];
      rule[n_] := {vv[[1]] -> n, vv[[2]] -> nu, vv[[3]] -> k};
      P = P /. rule[0];
      B = Sum[an[n] (g[[1]] /. rule[n]), {n, -depth, depth}];
      dB = Sum[dan[n] (g[[1]] /. rule[n]) + an[n] ((g[[2]] /. rule[n]) dnu + (g[[3]] /. rule[n]) dk), {n, -depth, depth}];
      {P[[1]] B, (P[[2]] dnu + P[[3]] dk) B + P[[1]] dB}],
    _, {1, {0, 0}}];

  If[OptionValue[Method] === "Templates",
   {vars, tmpl} = termTemplates[bc, m, A, W]; basisAt = (Null &),
   Module[{bas, fixed, tm},
    {vars, bas, fixed, tm} = abstractTemplates[bc, m, A, W];
    tmpl = tm;
    (* number of basis parameters needed: nu if derivatives are wanted, epsC too if d epsC/d mu2 != 0 *)
    np = Which[!derivs, 0, bc === "In", 1, PossibleZeroQ[W^2 - k^2], 1, True, 2];
    basisAt[rr_] := Module[{fam, zeta = -2 I k (rr - (1 - Sqrt[1 - A^2])), x = (1 + Sqrt[1 - A^2] - rr)/(2 Sqrt[1 - A^2])},
      If[bc === "In",
       fam = basisFamily["In", fixed, nu, x, np, wp];
       Function[n, basisRules["In", bas, fam[n]]],
       fam = basisFamily["Up", Null, {nu, (W^2 + k^2)/k}, zeta, np, wp];
       Function[n, With[{v = fam[n]}, basisRules["Up", bas, v,
          familyCoefficients["Up"]["der2"][v[[1]], v[[2]]] /. Thread[familyCoefficients["Up"]["vars"] -> {n, nu, (W^2 + k^2)/k, zeta}]]]]]]]];
  Function[r, Module[{rr = SetPrecision[r, wp], term, subst, sum, t, n, done, R, dR, br},
    br = basisAt[rr];
    (* term[n] = {a T, a T_r, d_mu2(a T), d_mu2(a T_r), d_lam(a T), d_lam(a T_r)} *)
    term[n_] := If[derivs,
      Module[{v = subst[n], a0 = an[n], da = dan[n]},
       Flatten[{a0 v[[1]], a0 v[[2]],
         Table[{da[[i]] v[[1]] + a0 (v[[3]] dnu[[i]] + v[[5]] dk[[i]]), da[[i]] v[[2]] + a0 (v[[4]] dnu[[i]] + v[[6]] dk[[i]])}, {i, 2}]}]],
      (* values only: just T and T_r *)
      Join[an[n] subst[n][[1 ;; 2]], {0, 0, 0, 0}]];
    (* the six template entries at n: basis numbers first (recurrence method), then n, nu, kinf, r *)
    subst[n_] := If[br === Null, tmpl, tmpl /. br[n]] /. Thread[vars -> {n, nu, k, rr}];
    sum = ConstantArray[0, 6];
    done[t_, s_] := Max[Abs[t]/(Abs[s] + 10^-wp)] < 10^-wp;
    Do[t = term[n]; sum += t; If[n > 5 && done[t, sum], Break[]], {n, 0, Min[depth, maxTerms]}];
    Do[t = term[n]; sum += t; If[n < -5 && done[t, sum], Break[]], {n, -1, -Min[depth, maxTerms], -1}];
    R = sum[[1 ;; 2]]; dR = {sum[[3 ;; 4]], sum[[5 ;; 6]]};
    (* divide by N: d(R/N) = dR/N - R dN/N^2 *)
    {R/N0, dR[[1]]/N0 - R dN0[[1]]/N0^2, dR[[2]]/N0 - R dN0[[2]]/N0^2}
  ]]
 ];

MassiveMSTUp[l_Integer, m_Integer, a_, w_, lam_, mu2_, opts : OptionsPattern[]] :=
 With[{f = MassiveMSTRadialDerivatives[l, m, a, w, lam, mu2, "Up", "Derivatives" -> False, Sequence @@ FilterRules[{opts}, Options[MassiveMSTRadialDerivatives]]]},
  Function[r, First[f[r]]]];

KappaParticularAnalytic[l_Integer, m_Integer, a_, w_, lam_, gam_, bc : ("In" | "Up"), opts : OptionsPattern[]] :=
 Module[{norm = OptionValue["Normalization"], f, a2g},
  If[norm === Automatic, norm = bc /. {"In" -> "Horizon", "Up" -> "Infinity"}];
  f = MassiveMSTRadialDerivatives[l, m, a, w, lam, 0, bc, "Normalization" -> norm,
    Sequence @@ FilterRules[{opts}, Except["Normalization", Options[MassiveMSTRadialDerivatives]]]];
  a2g = SetPrecision[a^2 gam, OptionValue[WorkingPrecision]];
  Function[r, If[r === "Radial", f, With[{v = f[r]}, v[[2]] + a2g v[[3]]]]]
 ];


End[];
EndPackage[];
