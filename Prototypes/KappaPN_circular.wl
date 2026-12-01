(* ::Package:: *)

(* This whole file was written by Claude. *)
(* Purpose: post-Newtonian expansion of the Lorenz-gauge kappa field (diagonal modes kappa_ll and the coupled modes
   kappa_lj, j = l +- 2) for a point particle on a circular equatorial orbit in Kerr, with the spin a kept general. *)

(* Method (see LorenzKappa.wl and MassiveMST.wl for the numerical version):
     O kappa = (1/2)(r^2 + a^2 gamma) h,   O = d/dr(Delta d/dr) + K^2/Delta - lambda,   O h = 0,
   has the exact particular solution kappa_p = (1/2)(d_mu2 + a^2 gamma d_lambda) h at mu2 = 0, with h a solution of the
   massive s = 0 radial equation and lambda treated as a free parameter.

   "Up":  the massive MST Coulomb series (MassiveMST.wl)
            R_up = e^(i z) z^(nu + i eps+) (z - z+)^(-i eps+) Sum_n a_n g_n zeta^n U(n+nu+1-i epsC, 2n+2nu+2, zeta)
          is expanded in the near zone (zeta = -2 i z small) and differentiated term by term in (mu2, lambda): nu and
          a_n through the linearised three-term recurrence, the Kummer functions through their nu and z dependence.
          The derivative carries the piece of kappa_up proportional to the "In" solution, which enters at relative
          order eta^(2l-1) and cannot be found from a near-zone expansion of the differential equation alone.
   "In":  below relative order eta^(4l+2) the "In" solution and its (mu2, lambda) derivative contain no piece
          proportional to the "Up" solution, and both follow from solving the equation order by order (kpnSolveODE).
          The same solver checks the "Up" series (the residual of the MST derivative vanishes). Beyond that order the
          massive MST horizon series is expanded and differentiated in the same way (kpnInSeries).
          For P < 2 l - 1 the "Up" side follows from the order-by-order solution as well.

   Bookkeeping as in Teukolsky`PN`: r -> r/eta^2, omega -> omega eta^3, a ~ 1; eta -> 1 gives physical values.
   lr stands for Log[r]; logarithms do not carry eta.

   Load:  PacletDirectoryLoad[<repository>]; << Teukolsky`; Get[<this file>]
   Use:   KappaPNDiagonal[l, m, a, P] with a a symbol or an exact number and P the highest relative order in eta
          (P = 5 is 2.5PN). Needs 1 <= |m| <= l (static m = 0 modes are not covered). *)


(* ::Section:: *)
(*Series helpers*)


(* canonical form of series coefficients, so that vanishing coefficients are recognised (Sqrt[1 - a^2] is reduced) *)
kpnSimp[x_] := Module[{kS0, t},
  If[FreeQ[x, _Symbol?(! NumericQ[#] &)], Return[Together[x]]];
  t = Together[x /. Power[1 - aa_^2, p_] :> kS0^(2 p)];
  If[FreeQ[t, kS0], t,
   With[{aa = First[Cases[x, Power[1 - s_^2, _Rational] :> s, {0, Infinity}]]},
    (PolynomialRemainder[Numerator[t], kS0^2 - 1 + aa^2, kS0]/PolynomialRemainder[Denominator[t], kS0^2 - 1 + aa^2, kS0]) /. kS0 -> Sqrt[1 - aa^2]]]];

kpnNrm[s_SeriesData] := Module[{c = kpnSimp /@ s[[3]], i},
  i = LengthWhile[c, # === 0 &];
  If[i == Length[c], SeriesData[s[[1]], s[[2]], {}, s[[5]], s[[5]], s[[6]]],
   SeriesData[s[[1]], s[[2]], Drop[c, i], s[[4]] + i, s[[5]], s[[6]]]]];
kpnNrm[x_] := kpnSimp[x];

kpnS[x_, eta_, nmax_] := Series[x, {eta, 0, nmax}];

(* keep the terms up to and including order n. (s + O[eta]^(n + 1) is wrong for n + 1 <= 0: O[eta]^0 is 1.) *)
kpnTrunc[s_SeriesData, n_] := Module[{c = s[[3]], keep},
  keep = Min[Length[c], Max[n - s[[4]] + 1, 0]];
  If[keep == 0, SeriesData[s[[1]], s[[2]], {}, Min[s[[5]], n + 1], Min[s[[5]], n + 1], 1],
   SeriesData[s[[1]], s[[2]], Take[c, keep], s[[4]], Min[s[[5]], n + 1], 1]]];
(* a Laurent polynomial in eta as a series with error term O(eta^n1) *)
kpnPolySeries[p_, eta_, n1_] := Module[{lo = Exponent[p, eta, Min]}, If[p === 0 || lo >= n1, SeriesData[eta, 0, {}, n1, n1, 1], eta^lo Series[Expand[p eta^-lo], {eta, 0, n1 - 1 - lo}]]];

kpnExpSeries[x_SeriesData, eta_, Nm_] := Module[{x0 = SeriesCoefficient[x, 0], y},
  If[x[[4]] < 0, Print["kpnExpSeries: negative order"]];
  y = x - x0;
  Exp[x0] Sum[y^j/j!, {j, 0, Ceiling[Nm/Max[1, y[[4]]]] + 1}]];

(* a series in e (omega -> e omega) rewritten in eta, e = eta^3 *)
kpnToEta[s_SeriesData, eta_] := Module[{c = s[[3]]},
  If[c === {}, SeriesData[eta, 0, {}, 3 s[[5]], 3 s[[5]], 1],
   SeriesData[eta, 0, Most[Flatten[{#, 0, 0} & /@ c]], 3 s[[4]], 3 s[[5]], 1] + O[eta]^(3 s[[5]])]];
kpnToEta[x_, eta_] := x;


(* ::Section:: *)
(*MST coefficients and their (mu2, lambda) derivatives*)


(* alpha_n, beta_n, gamma_n of the massive s = 0 recurrence (MassiveMST.wl), each multiplied by N (N + 1), N = n + nu,
   and their derivatives in nu, lambda and kinf *)
kpnCoeffSym[m_, a_] := kpnCoeffSym[m, a] = Module[{kap = Sqrt[1 - a^2], eps, tau, NN, c},
  eps = 2 wS; tau = (eps - m a)/kap; NN = nS + nuS;
  c = {2 I kap NN (NN + 1 + I tau) (NN + 1 + I eps) (kS (NN + 1 - I kS) - I wS^2)/(2 NN + 3),
    NN (NN + 1) (-lamS + NN (NN + 1) - kS^2 (a^2 - 2)) - 2 m a wS (2 kS^2 + NN (NN + 1)) + (8 kS^2 + NN (NN + 1) (6 + a^2)) wS^2 - 4 m a wS^3 + 8 wS^4,
    2 kap (NN + 1) (NN - I eps) (NN - I tau) (kS^2 - I kS NN + wS^2)/(2 NN - 1)};
  {c, D[c, nuS], D[c, lamS], D[c, kS]}];

(* nuSer, lamSer: series in e with omega -> e omega. Returns nu, d nu/d(mu2, lambda), a_n and d a_n/d(mu2, lambda)
   (a_0 = 1) as series in e. "G" is the residual of the continued-fraction condition for nuSer. *)
kpnMSTData[l_, m_, a_, nuSer_, lamSer_, e_, w_, depth_] := Module[{sym, cf, G, dG, c0, dnuL, dnuK, an, dan, res, v, dv, den, dden, r, dr, up, down},
  sym = kpnCoeffSym[m, a];
  cf[n_] := cf[n] = Map[kpnNrm, sym /. {nS -> n, nuS -> nuSer, lamS -> lamSer, kS -> e w, wS -> e w}, {2}];
  (* ratios a_n/a_(n-1) (n > 0) and a_n/a_(n+1) (n < 0) with their derivatives along the pure directions (nu, lambda, kinf) *)
  r = 0; dr = {0, 0, 0}; up = {};
  Do[v = cf[n][[1]]; dv = cf[n][[2 ;; 4]]; den = v[[2]] + v[[1]] r;
   dden = Table[dv[[i, 2]] + dv[[i, 1]] r + v[[1]] dr[[i]], {i, 3}];
   dr = kpnNrm /@ Table[-(dv[[i, 3]] den - v[[3]] dden[[i]])/den^2, {i, 3}]; r = kpnNrm[-v[[3]]/den];
   PrependTo[up, {r, dr}], {n, depth, 1, -1}];
  r = 0; dr = {0, 0, 0}; down = {};
  Do[v = cf[n][[1]]; dv = cf[n][[2 ;; 4]]; den = v[[2]] + v[[3]] r;
   dden = Table[dv[[i, 2]] + dv[[i, 3]] r + v[[3]] dr[[i]], {i, 3}];
   dr = kpnNrm /@ Table[-(dv[[i, 1]] den - v[[1]] dden[[i]])/den^2, {i, 3}]; r = kpnNrm[-v[[1]]/den];
   PrependTo[down, {r, dr}], {n, -depth, -1}];
  c0 = cf[0];
  G = kpnNrm[c0[[1, 2]] + c0[[1, 1]] up[[1, 1]] + c0[[1, 3]] down[[1, 1]]];
  dG = kpnNrm /@ Table[c0[[i + 1, 2]] + c0[[i + 1, 1]] up[[1, 1]] + c0[[1, 1]] up[[1, 2, i]] + c0[[i + 1, 3]] down[[1, 1]] + c0[[1, 3]] down[[1, 2, i]], {i, 3}];
  dnuL = kpnNrm[-dG[[2]]/dG[[1]]]; dnuK = kpnNrm[-dG[[3]]/dG[[1]]];
  (* d/d mu2 = -(1/(2 kinf)) d/d kinf at mu2 = 0 *)
  res = <|"G" -> G, "nu" -> nuSer, "dnu" -> {kpnNrm[-dnuK/(2 e w)], dnuL}|>;
  an[0] = 1; dan[0] = {0, 0, 0};
  Do[an[n] = kpnNrm[an[n - 1] up[[n, 1]]]; dan[n] = kpnNrm /@ (dan[n - 1] up[[n, 1]] + an[n - 1] up[[n, 2]]), {n, 1, depth}];
  Do[an[-n] = kpnNrm[an[-n + 1] down[[n, 1]]]; dan[-n] = kpnNrm /@ (dan[-n + 1] down[[n, 1]] + an[-n + 1] down[[n, 2]]), {n, 1, depth}];
  res["a"] = Association[Table[n -> an[n], {n, -depth, depth}]];
  res["da"] = Association[Table[n -> {kpnNrm[-(dan[n][[3]] + dnuK dan[n][[1]])/(2 e w)], kpnNrm[dan[n][[2]] + dnuL dan[n][[1]]]}, {n, -depth, depth}]];
  res];


(* ::Section:: *)
(*Near-zone expansion of the "Up" series*)


(* Coefficient of zeta^k in Gamma(A + d) U(A + d, 2 A0 + 2 d, zeta), A = A0 + x, for integer A0, expanded jointly in
   d = dS (nu - l ~ eta^6, weight 2) and x = xS (-i epsC ~ eta^3, weight 1) up to total weight W. LS = Log[zeta].
   From U(a,b,z) = Pi/Sin[Pi b] (M(a,b,z)/(Gamma(1+a-b) Gamma(b)) - z^(1-b) M(1+a-b,2-b,z)/(Gamma(a) Gamma(2-b))),
   whose two pieces are singular separately at integer b. Results depend on (A0, k, W) only and are cached
   (kpnUBLoad/kpnUBSave keep them on disk). *)
If[!AssociationQ[kpnUBCache], kpnUBCache = <||>];
kpnUB[A0_, k_, W_] := Lookup[kpnUBCache, Key[{A0, k, W}], kpnUBCache[{A0, k, W}] = kpnUBCompute[A0, k, W]];
kpnUBCompute[A0_, k_, W_] := Module[{B = 2 A0, A, PB, t1, t2, br, d = yS^2 dS},
  A = A0 + yS xS;
  PB[x_] := If[B >= 1, Pochhammer[x - B + 1, B - 1], 1/Pochhammer[x, 1 - B]];   (* Gamma(x)/Gamma(x - B + 1) *)
  t1 = If[k >= 0, Pochhammer[A + d, k] PB[A - d]/(Gamma[B + 2 d + k] k!) Gamma[A + d]/Gamma[A - d], 0];
  t2 = If[k + B - 1 >= 0, Pochhammer[A - B + 1 - d, k + B - 1]/(Gamma[1 + k - 2 d] (k + B - 1)!), 0];
  br = Series[Pi/Sin[2 Pi d] (t1 - Exp[-2 d LS] t2), {yS, 0, W}];
  Expand[Normal[br] /. yS -> 1]];
kpnUBLoad[file_] := If[FileExistsQ[file], kpnUBCache = Join[kpnUBCache, Get[file]]];
kpnUBSave[file_] := Put[kpnUBCache, file];

(* data: kpnMSTData output in eta. Returns R_up (MST normalisation a_0 = 1) and its mu2 and lambda derivatives as
   series in eta with r -> r/eta^2, omega -> omega eta^3. lz stands for Log[omega r]. P is the highest relative order
   wanted in R; the derivatives are complete to the same absolute order, eta^(-l-1+P). *)
kpnUpSeries[l_, m_, a_, data_, eta_, w_, r_, P_, opts___] := Module[{kap = Sqrt[1 - a^2], rm, NA, d0, dnu, ec, ep, kp, lnz1, L, lnz, pref, dpref, Xsum, dXsum,
   margK, margN, nlo, nhi, an, dan, tAbs, ordA, A0, gsym, g, dg, iG, diG, kmin, kmax, ub, zf, Xn, dXdn, dXzn, rules, tot, W, terms = {}, x,
   dpow, Lpow, cr, imax, jmax, sub},
  {margK, margN} = {"MarginK", "MarginN"} /. {opts} /. {"MarginK" -> 6, "MarginN" -> 6};
  rm = 1 - kap; tAbs = -l - 1 + P; NA = P + margK + 6;
  d0 = data["nu"] - l; dnu = data["dnu"];
  ec = 2 w eta^3; ep = (2 w eta^3 (1 + 1/kap) - m a/kap)/2; x = -I ec;
  kp = {-1/(2 w^2 eta^6), 0};   (* (d kinf/d p)/kinf for p = mu2, lambda *)
  zf = 1 - eta^2 rm/r;          (* z = eta w r zf *)
  lnz1 = kpnS[Log[zf], eta, NA];
  lnz = lz + lnz1; L = lz + Log[2] - I Pi/2 + lnz1;
  (* prefactor e^(i z) z^(l + d) (1 - z+/z)^(-i eps+), z^d = Exp[d Log z]; its derivative uses that z and z+ scale with kinf *)
  pref = kpnS[Exp[I eta w r zf] (eta w r zf)^l (1 - 2 kap eta^2/(r zf))^(-I ep), eta, l + NA] kpnExpSeries[d0 lnz, eta, NA];
  dpref = Table[pref (dnu[[i]] lnz + kp[[i]] (I eta w r zf + l + d0)), {i, 2}];
  dpow[0] = 1; dpow[i_] := dpow[i] = dpow[i - 1] d0; Lpow[0] = 1; Lpow[j_] := Lpow[j] = Lpow[j - 1] L;
  Xsum = 0; dXsum = {0, 0};
  nhi = Ceiling[(P + margN)/2]; nlo = -Ceiling[(P + margN)/2] - l - 1;
  Do[
   an = data["a"][n]; dan = data["da"][n];
   ordA = If[n == 0, 0, Min[an[[4]], dan[[1]][[4]] + 6, dan[[2]][[4]]]];
   kmin = Min[0, -2 n - 2 l - 1]; kmax = tAbs + margK - ordA - n - l;
   If[kmax >= kmin,
    A0 = n + l + 1;
    gsym = (-1)^n Pochhammer[l + dS + 1 - I ec, n]/Pochhammer[l + dS + 1 + I ec, n];   (* b_n/a_n *)
    rules = {dS -> Normal[d0]};
    g = kpnS[gsym /. rules, eta, NA]; dg = kpnS[D[gsym, dS] /. rules, eta, NA];
    iG = kpnS[1/Gamma[A0 + x + Normal[d0]], eta, NA + 3]; diG = kpnS[-PolyGamma[0, A0 + x + Normal[d0]]/Gamma[A0 + x + Normal[d0]], eta, NA + 3];
    Xn = 0; dXdn = 0; dXzn = 0;
    Do[
     W = Ceiling[(tAbs + margK - (ordA + n + k + l))/3] + 2;
     ub = kpnUB[A0, k, W];
     tot = (-2 I eta w r)^(n + k) kpnS[zf^(n + k), eta, NA];
     (* ub = Sum c_ij(x) dS^i LS^j: value, d/dS and d/dLS with the series for dS and LS *)
     cr = CoefficientRules[ub, {dS, LS}] /. (ex_ -> c_) :> (ex -> kpnS[c /. xS -> x, eta, NA]);
     With[{u0 = Total[cr /. ({i_, j_} -> c_) :> c dpow[i] Lpow[j]],
       ud = Total[cr /. ({i_, j_} -> c_) :> If[i == 0, 0, i c dpow[i - 1] Lpow[j]]],
       uL = Total[cr /. ({i_, j_} -> c_) :> If[j == 0, 0, j c dpow[i] Lpow[j - 1]]]},
      Xn += u0 tot; dXdn += ud tot; dXzn += ((n + k) u0 + uL) tot];
     , {k, kmin, kmax}];
    (* X_n = g_n/Gamma(A + d) Sum_k ub zeta^(n + k) *)
    Xsum += an g iG Xn;
    dXsum += Table[dan[[i]] g iG Xn + an (dnu[[i]] ((dg iG + g diG) Xn + g iG dXdn) + kp[[i]] g iG dXzn), {i, 2}];
    AppendTo[terms, n -> {kmin, kmax}]]
   , {n, nlo, nhi}];
  <|"R" -> pref Xsum, "dR" -> Table[dpref[[i]] Xsum + pref dXsum[[i]], {i, 2}], "Terms" -> terms|>];


(* ::Section:: *)
(*Near-zone expansion of the "In" series*)


(* The massive MST horizon series (MassiveMST.wl), with X = (r - r+)/(2 kappa), T = -i tau, E = -i eps:
     R_in = e^(-i kinf (r - r+)) X^(-T) (1 + 1/X)^((T - E)/2) Sum_n a_n 2F1(n+nu+1+T, -n-nu+T; 1+E+T; -X).
   For large X each 2F1 is a growing series X^(n+nu-T-j) and a decaying one X^(-n-nu-1-T-j), singular separately at
   integer nu. With N1 = n + l, M = q - N1 and d = nu - l, the coefficient of X^(N1 - q - T) is, up to the factor
   Gamma(1+E+T) Gamma(T)/(Gamma(n+nu+1+T) Gamma(-n-nu+T)),
     (-1)^(q+N1)/Sin[2 Pi d] ( (T)_M G(T+M+d)/G(T+M) Gamma(M+d-E) Sin[Pi (d-E)] X^(-d)/(Gamma(q+1+2d) (q-2N1-1)!)
                             + (T)_M G(T+M-d)/G(T+M) Gamma(M-d-E) Sin[Pi (d+E)] X^(d)/(Gamma(q-2N1-2d) q!) ),
   (G = Gamma) expanded jointly in d (weight 2) and E (weight 1). LS = Log[X], TS = T, pT[i] = PolyGamma[i, T + M].
   Only kinf in the exponential prefactor depends on mu2 besides nu and a_n. *)
kpnIB[N1_, q_, W_] := Lookup[kpnUBCache, Key[{"In", N1, q, W}], kpnUBCache[{"In", N1, q, W}] = kpnIBCompute[N1, q, W]];
kpnIBCompute[N1_, q_, W_] := Module[{M = q - N1, d = yS^2 dS, EE = yS xS, gam, tA, tB, br, imax = Ceiling[W/2] + 1},
  gam[sg_] := Pochhammer[TS, M] Exp[Sum[(sg d)^i pT[i - 1]/i!, {i, 1, imax}]];
  tB = If[q - 2 N1 - 1 >= 0, gam[1] Gamma[M + d - EE] Sin[Pi (d - EE)] Exp[-d LS]/(Gamma[q + 1 + 2 d] (q - 2 N1 - 1)!), 0];
  tA = If[q >= 0, gam[-1] Gamma[M - d - EE] Sin[Pi (d + EE)] Exp[d LS]/(Gamma[q - 2 N1 - 2 d] q!), 0];
  br = Series[(-1)^(q + N1)/Sin[2 Pi d] (tB + tA), {yS, 0, W}];
  Expand[Normal[br] /. yS -> 1]];

(* As kpnUpSeries, for R_in (a_0 = 1, up to a constant factor) and its mu2 and lambda derivatives. lX stands for
   Log[r/(2 kappa)]. P is the highest relative order wanted. Needs m a != 0. *)
kpnInSeries[l_, m_, a_, data_, eta_, w_, r_, P_, opts___] := Module[{kap = Sqrt[1 - a^2], rp, NA, d0, dnu, x, T, kp, zf, L, pref, dpref, Xsum, dXsum,
   marg, nlo, nhi, an, dan, tAbs, ordA, N1, iGG, diGG, qmin, qmax, ub, Xn, dXdn, tot, W, terms = {}, dpow, Lpow, cr, M, psub, kmaxT, G0, dG0, psiTM, rn},
  marg = "Margin" /. {opts} /. {"Margin" -> 6};
  rp = 1 + kap; NA = P + marg + 6;
  d0 = data["nu"] - l; dnu = data["dnu"];
  x = -2 I w eta^3; T = (x + I m a)/kap;
  kp = {-1/(2 w^2 eta^6), 0};
  zf = 1 - eta^2 rp/r;            (* X = r zf/(2 kap eta^2) *)
  L = lX + kpnS[Log[zf], eta, NA];
  pref = kpnS[Exp[-I w eta r zf] (1 + 2 kap eta^2/(r zf))^((T - x)/2), eta, NA];
  dpref = Table[pref kp[[i]] (-I w eta r zf), {i, 2}];
  dpow[0] = 1; dpow[i_] := dpow[i] = dpow[i - 1] d0; Lpow[0] = 1; Lpow[j_] := Lpow[j] = Lpow[j - 1] L;
  (* All Gamma and PolyGamma functions of T = T0 + x/kap are expanded about T0 = i m a/kap, with pT0[i] standing for
     PolyGamma[i, T0]; the constant Gamma(T0)^-2 is dropped. u = T - T0 +- d. *)
  kmaxT = Ceiling[(NA + 3)/3] + 1;
  With[{up = x/kap + d0, um = x/kap - d0},
   G0 = kpnExpSeries[-Sum[pT0[i - 1] (up^i + um^i)/i!, {i, 1, kmaxT}], eta, NA + 3];
   dG0 = G0 (-Sum[pT0[i] (up^i - um^i)/i!, {i, 0, kmaxT}])];
  (* PolyGamma[i, T + M] = PolyGamma[i, T] + (-1)^i i! Sum 1/(T + j)^(i + 1) *)
  psiTM[i_, M_] := psiTM[i, M] = kpnS[Sum[pT0[i + k] (x/kap)^k/k!, {k, 0, kmaxT}] +
      (-1)^i i! If[M >= 0, Sum[1/(T + j)^(i + 1), {j, 0, M - 1}], -Sum[1/(T + j)^(i + 1), {j, M, -1}]], eta, NA];
  Xsum = 0; dXsum = {0, 0};
  nhi = P + marg; nlo = -Ceiling[(P + marg)/2] - l - 1;
  Do[
   an = data["a"][n]; dan = data["da"][n];
   If[Head[an] === SeriesData && an[[3]] === {}, Continue[]];
   ordA = If[n == 0, 0, Min[an[[4]], dan[[1]][[4]] + 6, dan[[2]][[4]]]];
   N1 = n + l;
   (* relative order of the term (n, q): ordA - 2 n + 2 q *)
   qmin = Min[0, 2 N1 + 1]; qmax = Floor[(P + marg - ordA + 2 n)/2];
   If[qmax >= qmin,
    (* 1/(Gamma(n+nu+1+T) Gamma(-n-nu+T)) = G0 rn, rn rational *)
    rn = 1/(Pochhammer[T + dS, N1 + 1] Pochhammer[T - dS, -N1]);
    With[{r0n = kpnS[rn /. dS -> Normal[d0], eta, NA + 3], r1n = kpnS[D[rn, dS] /. dS -> Normal[d0], eta, NA + 3]},
     iGG = G0 r0n; diGG = dG0 r0n + G0 r1n];
    Xn = 0; dXdn = 0;
    Do[
     W = Ceiling[(P + marg - (ordA - 2 n + 2 q))/3] + 2; M = q - N1;
     ub = kpnIB[N1, q, W];
     tot = (r/(2 kap eta^2))^(N1 - q) kpnS[zf^(N1 - q), eta, NA];
     psub[c_] := kpnS[c /. {xS -> x, TS -> T}, eta, NA] /. pT[i_] :> psiTM[i, M];
     cr = CoefficientRules[ub, {dS, LS}] /. (ex_ -> c_) :> (ex -> psub[c]);
     With[{u0 = Total[cr /. ({i_, j_} -> c_) :> c dpow[i] Lpow[j]],
       ud = Total[cr /. ({i_, j_} -> c_) :> If[i == 0, 0, i c dpow[i - 1] Lpow[j]]]},
      Xn += u0 tot; dXdn += ud tot];
     , {q, qmin, qmax}];
    Xsum += an iGG Xn;
    dXsum += Table[dan[[i]] iGG Xn + an dnu[[i]] (diGG Xn + iGG dXdn), {i, 2}];
    AppendTo[terms, n -> {qmin, qmax}]]
   , {n, nlo, nhi}];
  <|"R" -> pref Xsum, "dR" -> Table[dpref[[i]] Xsum + pref dXsum[[i]], {i, 2}], "Terms" -> terms|>];

(* subtract the multiple c(eta) h of the homogeneous solution h that removes the monomial r^pw (no logarithm) from k,
   order by order; h must contain it at leading order *)
kpnRemoveHom[k_SeriesData, h_SeriesData, r_, pw_] := Module[{kk = k, mc, h0, c},
  mc[e_] := kpnSimp[Coefficient[Expand[e], r, pw] /. lr -> 0];
  h0 = mc[SeriesCoefficient[h, h[[4]]]];
  If[h0 === 0, Return[k]];
  Do[c = mc[SeriesCoefficient[kk, j]]/h0;
   If[c =!= 0, kk = kpnNrm[kk - c h[[1]]^(j - h[[4]]) h]], {j, k[[4]], k[[5]] - 1}];
  kk];


(* ::Section:: *)
(*Order-by-order solution of the radial equation*)


(* L0 = d/dr(r^2 d/dr) - l(l+1) inverted on sums of r^p lr^q. The homogeneous pieces at the resonant powers r^l and
   r^(-l-1) are set to zero. *)
kpnInvL0[l_, r_][expr_] := Module[{ex = Expand[expr], inv},
  inv[p_, q_] /; q < 0 := 0;
  inv[p_, q_] := inv[p, q] = With[{Lam = p (p + 1) - l (l + 1)},
     If[Lam =!= 0, (r^p lr^q - q (2 p + 1) inv[p, q - 1] - q (q - 1) inv[p, q - 2])/Lam,
      (r^p lr^(q + 1) - (q + 1) q inv[p, q - 1])/((q + 1) (2 p + 1))]];
  If[ex === 0, 0, Total[Function[t, With[{p = Exponent[t, r], q = Exponent[t, lr]}, Expand[(t/(r^p lr^q)) inv[p, q]]]] /@ If[Head[ex] === Plus, List @@ ex, {ex}]]]];

kpnDr[f_, r_] := D[f, r] + D[f, lr]/r;
(* the operator O with r -> r/eta^2, omega -> omega eta^3, exact in eta *)
kpnOp[f_, l_, m_, a_, lam_, eta_, w_, r_] := kpnDr[(r^2 - 2 eta^2 r + a^2 eta^4) kpnDr[f, r], r] + ((r^2 w eta + a^2 w eta^5 - a m eta^2)^2/(r^2 - 2 eta^2 r + a^2 eta^4) - lam) f;

(* Solves O kappa = src for src a series in eta (or src = 0 with seed = r^l for the homogeneous "In" solution to nOrd
   orders). lam is the eigenvalue as a polynomial in eta. *)
kpnSolveODE[src_, l_, m_, a_, lam_, eta_, w_, r_, seed_ : 0, nOrd_ : 0] := Module[{n0, n1, kap = seed, res, c, opk, srcc},
  {n0, n1} = If[Head[src] === SeriesData, {src[[4]], src[[5]]}, {1, nOrd}];
  srcc[j_] := If[Head[src] === SeriesData, SeriesCoefficient[src, j], 0];
  Do[
   res = srcc[j] - If[kap === 0, 0, SeriesCoefficient[Series[kpnOp[kap, l, m, a, lam, eta, w, r], {eta, 0, j}], j]];
   c = kpnInvL0[l, r][kpnSimp /@ Expand[res]];
   kap += Collect[c, {r, lr}, kpnSimp] eta^j, {j, n0, n1 - 1}];
  kpnPolySeries[kap, eta, n1]];


(* ::Section:: *)
(*Angular quantities and assembly*)


(* gamma_lj = Int S_l S_j cos^2(theta) dOmega, the eigenvalue and S_l(pi/2), expanded in the spheroidicity a omega *)
kpnAngular[l_, j_, m_, a_, eta_, w_, kg_] := Module[{Sl, Sj, th, g, gam, lam, S0},
  Sl = Normal[Series[SpinWeightedSpheroidalHarmonicS[0, l, m, g][th, 0], {g, 0, kg}]];
  Sj = If[j == l, Sl, Normal[Series[SpinWeightedSpheroidalHarmonicS[0, j, m, g][th, 0], {g, 0, kg}]]];
  gam = Series[2 Pi Integrate[Expand[Sl Sj Cos[th]^2 Sin[th]], {th, 0, Pi}], {g, 0, kg}];
  lam = Series[SpinWeightedSpheroidalEigenvalue[0, l, m, g], {g, 0, kg}];
  S0 = Series[Sl /. th -> Pi/2, {g, 0, kg}];
  (Normal[#] /. g -> a w eta^3) & /@ <|"gamma" -> gam, "lambda" -> lam, "S0" -> S0|>];

(* value and physical r-derivative at the orbit, with omega = m Omega(r0). Internally r0 = yS^2, which keeps the
   coefficients rational. *)
kpnAtOrbit[S_SeriesData, m_, a_, eta_, w_, r_] := Module[{top = S[[5]], sub},
  sub[e_] := Series[e /. lr -> 2 Log[yS] /. w -> m/(yS^3 + a eta^3) /. r -> yS^2, {eta, 0, top - 1}];
  {sub[Normal[S]], eta^2 sub[D[Normal[S] /. lr -> Log[r], r]]}];
kpnOnShell[S_SeriesData, m_, a_, eta_, w_] := Series[Normal[S] /. w -> m/(yS^3 + a eta^3), {eta, 0, S[[5]] - 1}];

(* hin, hup: homogeneous solutions; kin, kup: particular solutions of O kappa = (1/2)(r^2 + a^2 gamma) h for each.
   The trace field is h = ZI hup (r > r0), ZH hin (r < r0); kappa = ZI kup + ZkI hup (r > r0), ZH kin + ZkH hin (r < r0),
   as in KappaPointParticleMode. The result does not depend on the normalisation of hin, hup. *)
kpnAssemble[hin_, hup_, kin_, kup_, S0_, m_, a_, eta_, w_, r_, nOrd_ : 12] := Module[{hi, hu, ki, ku, Dl, W, C0, ups, c, ZI, ZH, ZkI, ZkH, s0, back},
  {hi, hu, ki, ku} = kpnAtOrbit[#, m, a, eta, w, r] & /@ {hin, hup, kin, kup};
  Dl = yS^4/eta^4 - 2 yS^2/eta^2 + a^2;
  W = Dl (hi[[1]] hu[[2]] - hu[[1]] hi[[2]]);
  C0 = Dl (hi[[1]] ku[[2]] - hi[[2]] ku[[1]] - hu[[1]] ki[[2]] + hu[[2]] ki[[1]]);
  (* Upsilon_t = r0^2 u^t of the circular orbit *)
  ups = Series[(yS^4/eta^4) (1 + a eta^3/yS^3)/Sqrt[1 - 3 eta^2/yS^2 + 2 a eta^3/yS^3], {eta, 0, nOrd}];
  s0 = Series[S0 /. w -> m/(yS^3 + a eta^3), {eta, 0, nOrd}];
  c = 4 (-4 Pi (yS^4/eta^4) s0)/ups;
  ZI = c hi[[1]]/W; ZH = c hu[[1]]/W;
  ZkI = c ki[[1]]/W - C0/W ZI; ZkH = c ku[[1]]/W - C0/W ZH;
  back[s_] := MapAt[Map[Collect[kpnSimp[#] /. Log[yS] -> Log[r0]/2 /. yS -> Sqrt[r0], {r, lr, Log[r0]}, Simplify] &, #] &, kpnNrm[s], 3];
  back /@ <|"ZI" -> ZI, "ZH" -> ZH, "ZkI" -> ZkI, "ZkH" -> ZkH, "W" -> W, "C0" -> C0,
    "Up" -> ZI kpnOnShell[kup, m, a, eta, w] + ZkI kpnOnShell[hup, m, a, eta, w],
    "In" -> ZH kpnOnShell[kin, m, a, eta, w] + ZkH kpnOnShell[hin, m, a, eta, w],
    (* the trace field h^L itself, for the coupled modes *)
    "TraceUp" -> ZI kpnOnShell[hup, m, a, eta, w], "TraceIn" -> ZH kpnOnShell[hin, m, a, eta, w]|>];


(* ::Section:: *)
(*Driver*)


kpnTidy[s_SeriesData, top_, w_] := kpnNrm[MapAt[Map[Expand[# /. lz -> lr + Log[w]] &, #] &, kpnTrunc[s, top], 3]];

(* "Method": "MST" uses the MST derivative for the "Up" side; "ODE" solves both sides order by order, which is exact
   when P < 2 l - 1 (the "In" piece of kappa_up enters at relative order eta^(2l-1)). Automatic picks "ODE" when allowed. *)
(* "InMethod": "ODE" (order by order, exact for P <= 4 l + 1) or "MST" (derivative of the horizon series, needed beyond
   that, where the "Up" piece of the "In" solution enters). Automatic picks "ODE" when allowed. *)
Options[KappaPNDiagonal] = {"UBCacheFile" -> None, "Verbose" -> False, "Method" -> Automatic, "InMethod" -> Automatic};

(* Returns <|"Up", "In" -> kappa_ll(r) outside/inside the orbit as series in eta (functions of r, r0, a; lr = Log[r]),
   amplitudes, and the ingredients|>. For l + m odd the mode vanishes (S_l(pi/2) = 0) and "Up", "In" are 0. *)
KappaPNDiagonal[l_Integer, m_Integer, a_, P_Integer, OptionsPattern[]] /; 1 <= Abs[m] <= l && OddQ[l + m] := <|"Up" -> 0, "In" -> 0, "l" -> l, "m" -> m, "a" -> a|>;
KappaPNDiagonal[l_Integer, m_Integer, a_, P_Integer, OptionsPattern[]] /; 1 <= Abs[m] <= l :=
 Module[{eta = Global`\[Eta], w = Global`\[Omega], r = Global`r, meth, inMeth, in, mstData, e, K, c, nuSer, lamE, d, dE, ang, lam, up, hup, kup, hin, kin, res, t, vb = OptionValue["Verbose"], cache = OptionValue["UBCacheFile"]},
  meth = OptionValue["Method"] /. Automatic :> If[P < 2 l - 1, "ODE", "MST"];
  t = AbsoluteTime[];
  ang = kpnAngular[l, l, m, a, eta, w, Ceiling[(P + 4)/3] + 1];
  lam = ang["lambda"];
  inMeth = OptionValue["InMethod"] /. Automatic :> If[P > 4 l + 1, "MST", "ODE"];
  mstData[] := mstData[] = (
    K = Ceiling[(P + 12)/3] + 4;
    c = Teukolsky`PN`MSTCoefficientsPN[0, l, m, a, w, {eta, K}];
    nuSer = First[Values[c]] /. eta -> e;
    lamE = Series[Normal[Series[SpinWeightedSpheroidalEigenvalue[0, l, m, Global`g], {Global`g, 0, K}]] /. Global`g -> a e w, {e, 0, K}];
    d = kpnMSTData[l, m, a, nuSer, lamE, e, w, K + 2];
    If[d["G"][[3]] =!= {}, Print["KappaPNDiagonal: nu does not satisfy the massive MST recurrence"]; Abort[]];
    <|"nu" -> kpnToEta[d["nu"], eta], "dnu" -> (kpnToEta[#, eta] & /@ d["dnu"]),
      "a" -> (kpnToEta[#, eta] & /@ d["a"]), "da" -> (Function[x, kpnToEta[#, eta] & /@ x] /@ d["da"])|>);
  If[StringQ[cache], kpnUBLoad[cache]];
  If[meth === "ODE",
   hup = eta^(-l - 1) kpnSolveODE[0, l, m, a, lam, eta, w, r, r^(-l - 1), P + 1];
   kup = kpnSolveODE[(r^2/eta^4 + a^2 ang["gamma"]) hup/2, l, m, a, lam, eta, w, r];
   up = None,
   dE = mstData[];
   If[vb, Print["MST data: ", AbsoluteTime[] - t]]; t = AbsoluteTime[];
   up = kpnUpSeries[l, m, a, dE, eta, w, r, P];
   If[StringQ[cache], kpnUBSave[cache]];
   hup = kpnTidy[up["R"], -l - 1 + P, w];
   (* the mu2 derivative carries (l + 1)/(2 omega^2) R_up from the kinf scaling of the leading (kinf r)^(-l-1), two orders
      above the rest; it is a multiple of the homogeneous solution and is dropped, so that no orders are lost in the assembly *)
   kup = kpnTidy[(up["dR"][[1]] - (l + 1)/(2 w^2 eta^6) up["R"] + a^2 ang["gamma"] up["dR"][[2]])/2, -l - 5 + P, w]];
  If[vb, Print["Up series (", meth, "): ", AbsoluteTime[] - t]]; t = AbsoluteTime[];
  If[inMeth === "ODE",
   hin = eta^l kpnSolveODE[0, l, m, a, lam, eta, w, r, r^l, P + 1];
   kin = kpnSolveODE[(r^2/eta^4 + a^2 ang["gamma"]) hin/2, l, m, a, lam, eta, w, r],
   dE = mstData[];
   in = kpnInSeries[l, m, a, dE, eta, w, r, P];
   If[StringQ[cache], kpnUBSave[cache]];
   With[{tidy = Function[{s, top}, kpnNrm[MapAt[Map[Expand[# /. lX -> lr - Log[2 Sqrt[1 - a^2]]] &, #] &, kpnTrunc[s, top], 3]]]},
    (* pT0[i] = PolyGamma[i, i m a/Sqrt[1 - a^2]] stays symbolic in the result; see "pT0" *)
    hin = tidy[in["R"], -2 l + P];
    (* multiples of the homogeneous solution are removed, so that no orders are lost in the assembly *)
    kin = kpnRemoveHom[tidy[(in["dR"][[1]] + a^2 ang["gamma"] in["dR"][[2]])/2, -2 l - 4 + P], hin, r, l]]];
  If[vb, Print["In series: ", AbsoluteTime[] - t]]; t = AbsoluteTime[];
  res = kpnAssemble[hin, hup, kin, kup, ang["S0"], m, a, eta, w, r, P + 4];
  If[vb, Print["Assembly: ", AbsoluteTime[] - t]];
  Join[res, <|"l" -> l, "m" -> m, "a" -> a, "hIn" -> hin, "hUp" -> hup, "kappaIn" -> kin, "kappaUp" -> kup,
    "gamma" -> ang["gamma"], "lambda" -> lam, "S0" -> ang["S0"], "Method" -> meth, "InMethod" -> inMeth,
    "pT0" -> "pT0[i] = PolyGamma[i, I m a/Sqrt[1 - a^2]]",
    "UpRaw" -> up,
    "UpResidual" -> kpnNrm[kpnPolySeries[kpnOp[Normal[kup], l, m, a, lam, eta, w, r], eta, kup[[5]]] - (r^2/eta^4 + a^2 ang["gamma"]) hup/2]|>]];


(* ::Section:: *)
(*Coupled modes kappa_lj, j = l +- 2*)


(* The trace mode (l, m), h_l S_l, also sources the S_j component of kappa through cos^2(theta):
     O_j kappa_lj = (1/2) a^2 gamma_lj h_l,   O_j h_l = (lambda_l - lambda_j) h_l,
   so that q_lj h_l, q_lj = a^2 gamma_lj/(2 (lambda_l - lambda_j)), is a particular solution on each side of the orbit.
   Its derivative jumps at r0; adding the homogeneous solutions of O_j that make kappa_lj and its derivative continuous
   (the Wronskian terms) gives
     kappa_lj(r) = q_lj (h_l(r) - S_l(pi/2)/S_j(pi/2) h_j(r)),
   with h_l, h_j the trace fields of the modes l and j. gamma_lj is of order one for j = l +- 2, so kappa_lj is of
   relative order eta^4 (2PN) compared with kappa_ll; for j = l +- 4 it is of relative order eta^10. Modes with l + m odd
   vanish for an equatorial orbit. *)

(* Trace field h_l = ZI hup (r > r0), ZH hin (r < r0) to relative order Pj <= 2 l, from the order-by-order solutions *)
kpnTraceField[l_, m_, a_, Pj_] := Module[{eta = Global`\[Eta], w = Global`\[Omega], r = Global`r, ang, lam, hin, hup, hi, hu, Dl, W, ups, s0, c, back},
  ang = kpnAngular[l, l, m, a, eta, w, Ceiling[(Pj + 4)/3] + 1]; lam = ang["lambda"];
  hin = eta^l kpnSolveODE[0, l, m, a, lam, eta, w, r, r^l, Pj + 1];
  hup = eta^(-l - 1) kpnSolveODE[0, l, m, a, lam, eta, w, r, r^(-l - 1), Pj + 1];
  {hi, hu} = kpnAtOrbit[#, m, a, eta, w, r] & /@ {hin, hup};
  Dl = yS^4/eta^4 - 2 yS^2/eta^2 + a^2;
  W = Dl (hi[[1]] hu[[2]] - hu[[1]] hi[[2]]);
  ups = Series[(yS^4/eta^4) (1 + a eta^3/yS^3)/Sqrt[1 - 3 eta^2/yS^2 + 2 a eta^3/yS^3], {eta, 0, Pj + 4}];
  s0 = Series[ang["S0"] /. w -> m/(yS^3 + a eta^3), {eta, 0, Pj + 4}];
  c = 4 (-4 Pi (yS^4/eta^4) s0)/ups;
  back[s_] := MapAt[Map[Collect[kpnSimp[#] /. Log[yS] -> Log[r0]/2 /. yS -> Sqrt[r0], {r, lr, Log[r0]}, Simplify] &, #] &, kpnNrm[s], 3];
  <|"Up" -> back[c hi[[1]]/W kpnOnShell[hup, m, a, eta, w]], "In" -> back[c hu[[1]]/W kpnOnShell[hin, m, a, eta, w]], "S0" -> ang["S0"], "lambda" -> lam|>];

(* kappa_lj for j = l +- 2 (j >= |m|, l + m even), to relative order Pj of its own leading term.
   "Traces" -> {fl, fj}: trace fields <|"Up" -> .., "In" -> ..|> of the modes l and j, e.g. the "TraceUp", "TraceIn" entries
   of KappaPNDiagonal results; Automatic uses the order-by-order solutions, which are exact for Pj <= 2 Min[l, j]. *)
Options[KappaPNOffDiagonal] = {"Traces" -> Automatic};
KappaPNOffDiagonal[l_Integer, j_Integer, m_Integer, a_, Pj_Integer, OptionsPattern[]] /; Abs[l - j] == 2 && 1 <= Abs[m] <= Min[l, j] && EvenQ[l + m] :=
 Module[{eta = Global`\[Eta], w = Global`\[Omega], fl, fj, ang, angl, angj, kg = Ceiling[(Pj + 4)/3] + 1, q, ratio, on, tr = OptionValue["Traces"], cut},
  If[tr === Automatic,
   If[Pj > 2 Min[l, j], Print["KappaPNOffDiagonal: the order-by-order trace fields are not exact at this order; pass \"Traces\""]; Return[$Failed]];
   fl = kpnTraceField[l, m, a, Pj]; fj = kpnTraceField[j, m, a, Pj],
   {fl, fj} = tr];
  ang = kpnAngular[l, j, m, a, eta, w, kg]; angl = kpnAngular[l, l, m, a, eta, w, kg]; angj = kpnAngular[j, j, m, a, eta, w, kg];
  on[x_] := Series[x /. w -> m/(r0^(3/2) + a eta^3), {eta, 0, Pj + 2}];
  q = on[a^2 ang["gamma"]/(2 (angl["lambda"] - angj["lambda"]))];
  ratio = on[angl["S0"]/angj["S0"]];
  cut[s_] := kpnTrunc[s, s[[4]] + Pj];
  <|"Up" -> q (cut[fl["Up"]] - ratio cut[fj["Up"]]), "In" -> q (cut[fl["In"]] - ratio cut[fj["In"]]), "q" -> q, "S0Ratio" -> ratio, "gamma" -> ang["gamma"]|>];

(* trace fields of a KappaPNDiagonal result, for "Traces" (rebuilt from the amplitudes if the result has no "TraceUp") *)
kpnTraceFromResult[res_] := Module[{eta = Global`\[Eta], w = Global`\[Omega], on},
  If[KeyExistsQ[res, "TraceUp"], Return[<|"Up" -> res["TraceUp"], "In" -> res["TraceIn"]|>]];
  on[s_] := Series[Normal[s] /. w -> res["m"]/(r0^(3/2) + res["a"] eta^3), {eta, 0, s[[5]] - 1}];
  <|"Up" -> res["ZI"] on[res["hUp"]], "In" -> res["ZH"] on[res["hIn"]]|>];
