(* ::Package:: *)

(* [Claude-generated] MetricPN.wl

   PN expansion of the Lorenz-gauge metric reconstruction of Wardell, Kavanagh & Dolan (arXiv:2406.12510,
   Eq. (62)) for a (l, m) mode of a circular equatorial orbit, outside the orbit (r > r0):

     L_T h^L_ab = h^(s=2)_ab[psi0, psi4] + h^(s=1)_ab[phi0^T, phi2^T] + h^(s=0)_ab[h^L, chi],
     chi = chi^{DKW,T} + chi^T - kappa.

   The operators are those of pybhpt-Lorenz (tools/lorenz_metric_codegen.wls), extracted verbatim by
   MetricPN_operators.wls into MetricPN_operators.m: the ten projections of L_T h onto the unnormalised
   Kinnersley tetrad of DDKW (arXiv:2306.16459),
     l+ = ((r^2+a^2)/Delta, 1, 0, a/Delta), l- = (-(r^2+a^2)/Delta, 1, 0, -a/Delta),
     m+ = (i a sin, 0, 1, i csc),            m- = (-i a sin, 0, 1, -i csc),
   in the order [l+l+, l-l-, m+m+, m-m-, l+m+, l+m-, l-m+, l-m-, l+l-, m+m-], as bilinear forms in the radial
   functions R, R' (and chi'') and the angular functions S, S' of each field.

   PN bookkeeping (as in Teukolsky`PN`): r -> r/\[Eta]^2, \[Omega] -> \[Eta]^3 \[Omega], d/dr -> \[Eta]^2 d/dr, a ~ 1,
   so the symbols r and \[Omega] below are the PN-scaled ones and \[Eta] -> 1 gives the physical value.
   The spheroidal harmonics and eigenvalues are expanded in \[Gamma] = a \[Omega] = O(\[Eta]^3) exactly
   (spin-weighted spherical harmonics), as in LorenzPN_circular_prototype.wl.

   Inputs: the radial fields as SeriesData in \[Eta] whose coefficients are functions of r (and \[Omega], a, ...),
   e.g. Z^Up * TeukolskyRadialPN[s, l, m, a, \[Omega], {\[Eta], n}]["Up"][r] with Z^Up a PN amplitude, in the
   normalisation of the Mathematica / pybhpt LorenzMode fields:
     "Psi+2", "Psi-2" : (L_T)^-1 psi0, (L_T)^-1 zeta^4 psi4   (Teukolsky amplitude / (-I omega))
     "Psi+1", "Psi-1" : the s = +-1 "Lorenz" fields (phi^T_{0,2} = -(1/Sqrt[2]) L_T Psi_{+-1})
     "chi"            : the s = 0 "Lorenz" field (DDKW's kappa; WKD chi = 2 I omega Psi_0)
     "hL"             : the trace h^L ("LorenzTrace", 4 x the s = 0 Teukolsky field)
     "kappa"          : optional list {{j, kappa_lj(r)}, ...} of the trace-sourced scalar, Box kappa = L_T h^L,
                        with angular dependence S_{0 j m} (pybhpt.lorenz_kappa normalisation, enters chi as -kappa)
   Missing keys are treated as zero.  The conversion is the one of pybhpt.lorenz_metric.LorenzMetricMode.

   Output: Association of the ten tetrad projections of the mode function h_ab (not L_T h_ab), as SeriesData in
   \[Eta] whose truncation is inherited from the inputs (SeriesData arithmetic; the exact operator coefficients
   are expanded explicitly to the needed relative order first).  The physical mode is
   h_ab(r, theta) e^{i(m phi - omega t)}, summed over m as in pybhpt.
*)

$MetricPNDir = DirectoryName[$InputFileName];
$MetricPNOperators := $MetricPNOperators = Get[FileNameJoin[{$MetricPNDir, "MetricPN_operators.m"}]];

$MetricPNComponents = {"lplp", "lmlm", "mpmp", "mmmm", "lpmp", "lpmm", "lmmp", "lmmm", "lplm", "mpmm"};

(* field -> {sector, spin, radial symbols {R, R', (R'')}, angular symbols {S, S'}, eigenvalue symbol} *)
$MetricPNFields = <|
  "Psi+2" -> {"s2", 2, {Rp2v0, Rp2v1}, {Sp2v0, Sp2v1}, lamp2},
  "Psi-2" -> {"s2", -2, {Rm2v0, Rm2v1}, {Sm2v0, Sm2v1}, lamm2},
  "Psi+1" -> {"s1", 1, {Rp1v0, Rp1v1}, {Sp1v0, Sp1v1}, lamp1},
  "Psi-1" -> {"s1", -1, {Rm1v0, Rm1v1}, {Sm1v0, Sm1v1}, lamm1},
  "hL" -> {"s0", 0, {Rhv0, Rhv1}, {Shv0, Shv1}, lamh},
  "chi" -> {"s0", 0, {Rcv0, Rcv1, Rcv2}, {Scv0, Scv1}, lamc}|>;

(* normalisation of the LorenzMode fields relative to the WKD scalars (pybhpt.lorenz_metric), with
   L_T = -I omega; kappa enters chi with a minus sign *)
metricPNScale[field_, \[Eta]_] := With[{LT = -I \[Eta]^3 \[Omega]},
  Switch[field, "Psi+2" | "Psi-2", LT, "Psi+1" | "Psi-1", -LT/Sqrt[2], "chi", 2 I \[Eta]^3 \[Omega], "hL", 1, "kappa", -1]];

(* ---------------------------------------------------------------------------------------------- *)
(* operator coefficients *)

(* coefficient of R^(i) S^(j) in component k of the field's sector, exact in r, cth, sth, a, \[Omega], mAz and the
   eigenvalue symbol; left as a sum of terms (the s = 2 operators are large, ~10^5 leaves per component) *)
metricPNExactCoefficients[field_] := metricPNExactCoefficients[field] = Module[
  {sec, s, Rs, Ss, lam, comps, others, poly},
  {sec, s, Rs, Ss, lam} = $MetricPNFields[field];
  comps = $MetricPNOperators[sec];
  (* the other field of the same sector is set to zero *)
  others = Complement[Flatten[Values[$MetricPNFields][[All, 3 ;; 4]]], Join[Rs, Ss]];
  Table[
    poly = Expand[comps[[k]] /. Thread[others -> 0], Alternatives @@ Join[Rs, Ss]];
    Table[
      Module[{c = D[poly, Rs[[i]], Ss[[j]]]},
        If[!FreeQ[c, Alternatives @@ Join[Rs, Ss]], Print["MetricPN: component not bilinear in ", field]; Abort[]];
        If[!FreeQ[c, Alternatives @@ DeleteCases[Values[$MetricPNFields][[All, 5]], lam]],
          Print["MetricPN: foreign eigenvalue in a coefficient of ", field]; Abort[]];
        c],
      {i, Length[Rs]}, {j, 2}],
    {k, 10}]
];

(* numerical zero test of an expansion coefficient (rational in its symbols; cth, sth on the unit circle) *)
metricPNZeroQ[x_] := Module[{y, vars, vals},
  If[x === 0, Return[True]];
  y = x /. sth -> Sqrt[1 - cth^2];
  vars = Union[Cases[y, s_Symbol /; !NumericQ[s] && Context[s] =!= "System`", {0, Infinity}, Heads -> False]];
  And @@ Table[
    vals = Thread[vars -> RandomReal[{1/5, 4/5}, Length[vars], WorkingPrecision -> 60]];
    Abs[N[y /. vals, 50]] < 10^-30, {2}]];

(* the same, with the PN scaling, expanded in \[Eta] to relative order n beyond its true leading term
   (re-expanding further when leading terms vanish identically, e.g. through cth^2 + sth^2 = 1).
   m (azimuthal number), the eigenvalue and cth, sth stay symbolic unless theta = Pi/2 ("pi2"), where cth = 0,
   sth = 1 are used from the start (much faster).  Returns {series, depth of the cancellation}. *)
metricPNSeriesCoefficient[c_, \[Eta]_, n_, thKey_] := Module[{y, num, nmin, extra = 0, s, k, lead},
  If[c === 0, Return[{0, 0}]];
  y = c /. {r -> r/\[Eta]^2, \[Omega] -> \[Eta]^3 \[Omega]};
  If[thKey === "pi2", y = y /. {cth -> 0, sth -> 1}];
  If[FreeQ[y, \[Eta]], Return[{y, 0}]];
  (* leading power estimated numerically (Series[y, \[Eta] -> 0] never returns for coefficients that vanish
     identically, which happens); identically vanishing coefficients are dropped *)
  num = metricPNNumericLead[y, \[Eta]];
  If[num === Infinity, Return[{0, 0}]];
  nmin = num;
  While[True,
    s = Series[y, {\[Eta], 0, nmin + n + extra}];
    If[Head[s] =!= SeriesData, Return[{s, extra}]];
    k = 1; While[k <= Length[s[[3]]] && metricPNZeroQ[s[[3, k]]], k++];
    If[k > Length[s[[3]]], Break[]];
    lead = (s[[4]] + k - 1)/s[[6]];
    If[lead - nmin <= extra, Break[]];
    extra = lead - nmin];
  {metricPNTogether[s], extra}
];

(* bring the coefficients of a series to a single fraction: keeps the products and re-expansions small *)
metricPNTogether[s_SeriesData] := MapAt[Map[Together, #] &, s, 3];
metricPNTogether[x_] := Together[x];

(* leading power of \[Eta] from the scaling of |y| between two tiny values of \[Eta] at a random parameter point *)
metricPNNumericLead[y_, \[Eta]_] := Module[{yy = y /. sth -> Sqrt[1 - cth^2], vars, vals, v0, v1, v2, e1 = 10^-10, e2 = 10^-20},
  vars = Union[Cases[yy, s_Symbol /; !NumericQ[s] && Context[s] =!= "System`" && s =!= \[Eta], {0, Infinity}, Heads -> False]];
  vals = Thread[vars -> RandomReal[{1/5, 4/5}, Length[vars], WorkingPrecision -> 400]];
  v0 = Abs[N[yy /. vals /. \[Eta] -> 1/3, 300]];
  If[v0 < 10^-200, Return[Infinity]];
  v1 = Abs[N[yy /. vals /. \[Eta] -> e1, 300]]; v2 = Abs[N[yy /. vals /. \[Eta] -> e2, 300]];
  Round[Log[v2/v1]/Log[e2/e1]]
];

(* cached in memory and on disk (Prototypes/MetricPN_cache): the s = 2 coefficients take ~10 s each *)
$MetricPNCacheDir = FileNameJoin[{$MetricPNDir, "MetricPN_cache"}];
metricPNCoefficients[field_, \[Eta]_, n_, thKey_] := metricPNCoefficients[field, \[Eta], n, thKey] = Module[
  {file = FileNameJoin[{$MetricPNCacheDir, StringReplace[field, {"+" -> "p", "-" -> "m"}] <> "_n" <> ToString[n] <> "_" <> thKey <> ".mx"}], res},
  If[FileExistsQ[file], Return[Import[file, "MX"] /. HoldPattern[Global`\[Eta]] -> \[Eta]]];
  res = Assuming[{r > 0, \[Eta] > 0, \[Omega] > 0, 1 > a >= 0},
    Map[metricPNSeriesCoefficient[#, \[Eta], n, thKey] &, metricPNExactCoefficients[field], {3}]];
  Quiet[CreateDirectory[$MetricPNCacheDir]];
  Export[file, res /. \[Eta] -> Global`\[Eta], "MX"];
  res
];

(* ---------------------------------------------------------------------------------------------- *)
(* angular functions and eigenvalues, expanded in \[Gamma] = a \[Omega] = a \[Eta]^3 \[Omega] *)

metricPNAngular[s_, l_, m_, \[Eta]_, kg_, th_] := Module[{g, S, x},
  S = Normal[Series[SpinWeightedSpheroidalHarmonicS[s, l, m, g][x, 0], {g, 0, kg}]];
  S = {S, D[S, x]} /. g -> a \[Eta]^3 \[Omega];
  S = If[th === Automatic, S /. x -> \[Theta], S /. x -> th];
  Series[#, {\[Eta], 0, 3 kg + 2}] & /@ S
];
metricPNEigenvalue[s_, l_, m_, \[Eta]_, kg_] := Module[{g},
  Series[Normal[Series[SpinWeightedSpheroidalEigenvalue[s, l, m, g], {g, 0, kg}]] /. g -> a \[Eta]^3 \[Omega], {\[Eta], 0, 3 kg + 2}]];

(* ---------------------------------------------------------------------------------------------- *)

seriesRelOrder[x_SeriesData] := (x[[5]] - x[[4]])/x[[6]];
seriesRelOrder[_] := 0;

(* "KappaNormalization": "WKD" (pybhpt.lorenz_kappa, Box kappa = L_T h^L) or "DDKW" (Prototypes/KappaPN_circular.wl,
   O kappa = (1/2)(r^2 + a^2 gamma) h^L, i.e. kappa_WKD = -2 I omega kappa_DDKW).  The symbol lr (Log[r] in
   KappaPN_circular.wl) is replaced by Log[r] in all inputs.
   "Frequency" -> w substitutes the PN-scaled frequency symbol \[Omega] by w at the end (and re-expands), e.g.
   m/(r0^(3/2) + a \[Eta]^3) for fields from LorenzFieldPN, which are already written in terms of r0 *)
Options[MetricPN] = {"Theta" -> Automatic, "RelativeOrder" -> Automatic, "Sectors" -> {"s2", "s1", "s0"},
  "Frequency" -> Automatic, "KappaNormalization" -> "WKD"};

MetricPN[fields_Association, l_Integer, m_Integer, {\[Eta]_Symbol, nIn_ : Automatic}, OptionsPattern[]] := Module[
  {th, n, kg, inputs, sectors, total, thSym},
  th = OptionValue["Theta"];
  thSym = If[th === Automatic, \[Theta], th];
  sectors = OptionValue["Sectors"];
  (* single-fraction coefficients: fields from the Teukolsky-Starobinsky identity are otherwise ~10^5 leaves *)
  inputs = metricPNTogether /@ (KeyDrop[fields, "kappa"] /. Global`lr -> Log[r]);
  (* relative order of the expansions of the coefficients, angular functions and eigenvalues: by default one
     more than the largest relative order carried by the inputs *)
  n = Which[IntegerQ[nIn], nIn, IntegerQ[OptionValue["RelativeOrder"]], OptionValue["RelativeOrder"],
    True, Max[seriesRelOrder /@ Join[Values[inputs], Lookup[fields, "kappa", {}][[All, 2]]]] + 1];
  kg = Ceiling[(n + 1)/3];
  total = ConstantArray[0, 10];
  Do[
    If[KeyExistsQ[inputs, field] && MemberQ[sectors, $MetricPNFields[field][[1]]],
      total += metricPNScale[field, \[Eta]] contribBody[field, inputs[field], l, m, n, kg, thSym, th, \[Eta]]],
    {field, Keys[$MetricPNFields]}];
  If[KeyExistsQ[fields, "kappa"] && MemberQ[sectors, "s0"],
    Do[total += metricPNScale["kappa", \[Eta]] If[OptionValue["KappaNormalization"] === "DDKW", -2 I \[Eta]^3 \[Omega], 1] *
        contribBody["chi", metricPNTogether[kj[[2]] /. Global`lr -> Log[r]], kj[[1]], m, n, kg, thSym, th, \[Eta]],
      {kj, fields["kappa"]}]];
  (* L_T h -> h *)
  total = metricPNTogether /@ (total/(-I \[Eta]^3 \[Omega]));
  If[OptionValue["Frequency"] =!= Automatic,
    total = Map[If[Head[#] === SeriesData,
        metricPNTogether[Series[Normal[#] /. \[Omega] -> OptionValue["Frequency"], {\[Eta], 0, #[[5]]/#[[6]] - 1}]],
        # /. \[Omega] -> OptionValue["Frequency"]] &, total]];
  AssociationThread[$MetricPNComponents, total]
];

(* sum over (i, j) of C_ij R^(i) S^(j) for one field; the eigenvalue in the coefficients is the one of the
   angular function (for kappa: of S_{0 j m}), substituted with its \[Gamma]-series after the \[Eta]-expansion *)
contribBody[field_, Rser_, j_, m_, n_, kg_, thSym_, th_, \[Eta]_] := Module[
  {sec, s, Rs, Ss, lam, C, Rd, Sd, lamN, fix, thRules},
  {sec, s, Rs, Ss, lam} = $MetricPNFields[field];
  C = metricPNCoefficients[field, \[Eta], n, If[th === Pi/2, "pi2", "sym"]];
  (* enough terms in the eigenvalue for any cancellation depth seen in the coefficients *)
  lamN = metricPNEigenvalue[s, j, m, \[Eta], Ceiling[(n + Max[C[[All, All, All, 2]]] + 2)/3]];
  (* m, eigenvalue and theta (cth, sth) into the coefficient series.  Each coefficient is a polynomial in the
     eigenvalue over a denominator free of it, so the eigenvalue series enters through its powers (SeriesData
     arithmetic), which is much faster than re-expanding the substituted expression. *)
  thRules = If[th === Automatic, {cth -> Cos[\[Theta]], sth -> Sin[\[Theta]]}, {cth -> Cos[th], sth -> Sin[th]}];
  fix[{x_SeriesData, _}] := Module[{xs = metricPNTogether[x /. Join[{mAz -> m}, thRules]], cl, lp},
    lp[p_] := lp[p] = If[p == 0, 1, lamN^p];
    metricPNTogether[Sum[
       cl = xs[[3, q]];
       If[cl === 0, 0,
         If[!FreeQ[Denominator[cl], lam], Print["MetricPN: eigenvalue in a denominator"]; Abort[]];
         \[Eta]^((xs[[4]] + q - 1)/xs[[6]]) Sum[#[[p]] lp[p - 1], {p, Length[#]}] &[CoefficientList[Numerator[cl], lam]/Denominator[cl]]],
       {q, Length[xs[[3]]]}] + SeriesData[\[Eta], 0, {}, xs[[5]], xs[[5]], xs[[6]]]]];
  fix[{x_, _}] := x /. Join[{mAz -> m, lam -> Normal[lamN]}, thRules];
  Rd = Table[metricPNTogether[\[Eta]^(2 (i - 1)) D[Rser, {r, i - 1}]], {i, Length[Rs]}];
  Sd = metricPNAngular[s, j, m, \[Eta], kg, th];
  Table[metricPNTogether[Sum[metricPNTogether[metricPNTogether[Rd[[i]] Sd[[jj]]] fix[C[[k, i, jj]]]], {i, Length[Rs]}, {jj, 2}]], {k, 10}]
];
