#!/usr/bin/env wolframscript
(* [Claude-generated] Truncation test of MetricPN with closed-form dummy fields.

   Each field is a closed-form function of the PN-scaled radius r and \[Eta]; MetricPN gets its \[Eta]-series
   (to a few relative orders), and the exact operators are evaluated numerically with the closed-form fields,
   the exact spheroidal harmonics and eigenvalues at \[Gamma] = a \[Eta]^3 \[Omega], at a sequence of \[Eta].
   The difference must fall like \[Eta]^(truncation order of the MetricPN series) for every component. *)

PacletDirectoryLoad[ParentDirectory[DirectoryName[$InputFileName]]];
Needs["SpinWeightedSpheroidalHarmonics`"];
Get[FileNameJoin[{DirectoryName[$InputFileName], "MetricPN.wl"}]];

{l, m, jk} = {2, 2, 4};
nrel = ToExpression[If[Length[Rest[$ScriptCommandLine]] >= 1, Rest[$ScriptCommandLine][[1]], "4"]];
(* dummy fields: leading powers roughly as for the Up solutions, with a nontrivial \[Eta] dependence *)
dummy[p_, k_, c_] := \[Eta]^p r^k Exp[I c \[Eta] \[Omega] r]/(1 + \[Eta]^2 c/r);
exact = <|"Psi+2" -> dummy[-1, -3, 1/3], "Psi-2" -> dummy[1, 3, 1/2], "Psi+1" -> dummy[0, -2, 2/3],
  "Psi-1" -> dummy[0, 2, 1/5], "hL" -> dummy[2, -1, 3/4], "chi" -> dummy[-1, -1, 1/7]|>;
kappaExact = {{jk, dummy[1, -1, 2/5]}};
ser[e_] := Series[e, {\[Eta], 0, Exponent[e /. {Exp[_] -> 1}, \[Eta], Min] + nrel}] /. {} -> 0;
serLead[e_] := Module[{l0 = Series[e, \[Eta] -> 0]}, Series[e, {\[Eta], 0, l0[[4]]/l0[[6]] + nrel}]];
fields = Join[serLead /@ exact, <|"kappa" -> ({#[[1]], serLead[#[[2]]]} & /@ kappaExact)|>];

th0 = If[Length[Rest[$ScriptCommandLine]] >= 2, ToExpression[Rest[$ScriptCommandLine][[2]]], 1];  (* theta *)
t0 = AbsoluteTime[];
pn = MetricPN[fields, l, m, {\[Eta]}, "Theta" -> th0];
Print["MetricPN: ", Round[AbsoluteTime[] - t0, 0.1], " s; truncation orders = ", (#[[5]]/#[[6]]) & /@ Values[pn],
  "; leading orders = ", (#[[4]]/#[[6]]) & /@ Values[pn]];

pars = {a -> 6/10, r -> 13/10, \[Omega] -> 7/10};
prec = 40;
(* exact operators (unscaled), with L_T = -I omega *)
exactH[eta_] := Module[{rr, w, g, base, tot = ConstantArray[0, 10], valsFor},
  rr = (r /. pars)/eta^2; w = eta^3 (\[Omega] /. pars); g = (a /. pars) w;
  base = {r -> rr, \[Omega] -> w, a -> (a /. pars), mAz -> m, cth -> Cos[th0], sth -> Sin[th0]};
  valsFor[field_, Rf_, j_] := Module[{sec, s, Rs, Ss, lam, Rv, Sf, Sv},
    {sec, s, Rs, Ss, lam} = $MetricPNFields[field];
    Rv = Table[eta^(2 (i - 1)) D[Rf, {r, i - 1}] /. Join[pars, {\[Eta] -> eta}], {i, Length[Rs]}];
    Sf = SpinWeightedSpheroidalHarmonicS[s, j, m, SetPrecision[g, prec]];
    Sv = {Sf[SetPrecision[th0, prec], 0], Derivative[1, 0][Sf][SetPrecision[th0, prec], 0]};
    Join[Thread[Rs -> Rv], Thread[Ss -> Sv], {lam -> SpinWeightedSpheroidalEigenvalue[s, j, m, SetPrecision[g, prec]]}]];
  KeyValueMap[Function[{field, Rf},
    Module[{sec = $MetricPNFields[field][[1]], zero},
      zero = Thread[Complement[Flatten[Values[$MetricPNFields][[All, 3 ;; 4]]], Join @@ $MetricPNFields[field][[3 ;; 4]]] -> 0];
      tot += N[(metricPNScale[field, eta] /. \[Omega] -> (\[Omega] /. pars)) ($MetricPNOperators[sec] /. zero /. valsFor[field, Rf, l] /. base), prec]]], exact];
  Do[tot += N[(metricPNScale["kappa", eta]) ($MetricPNOperators["s0"] /. Thread[{Rhv0, Rhv1, Shv0, Shv1} -> 0] /. valsFor["chi", kj[[2]], kj[[1]]] /. base), prec], {kj, kappaExact}];
  tot/(-I w)];

pnN = Normal /@ Values[pn] /. pars;
etas = {1/10, 1/20, 1/40, 1/80};
errs = Table[Abs[N[(pnN /. \[Eta] -> e), prec] - exactH[e]], {e, etas}];
mags = Table[Abs[exactH[e]], {e, etas[[{1}]]}];
slopes = Table[Log[errs[[i]]/errs[[i + 1]]]/Log[2], {i, Length[etas] - 1}];
Print["component: truncation order | measured slopes of |PN - exact| vs eta"];
Do[Print[$MetricPNComponents[[k]], ": ", (Values[pn][[k]][[5]]/Values[pn][[k]][[6]]), " | ", N[slopes[[All, k]], 3],
  "  (|err| at eta=1/80: ", ScientificForm[N[errs[[-1, k]], 3]], ")"], {k, 10}];
ok = And @@ Table[slopes[[-1, k]] > (Values[pn][[k]][[5]]/Values[pn][[k]][[6]]) - 0.3, {k, 10}];
Print[If[ok, "PASS", "FAIL"]];
