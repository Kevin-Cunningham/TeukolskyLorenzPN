#!/usr/bin/env wolframscript
(* Compare the MST particular solution (Kernel/MassiveMST.wl) with the particular piece of the development LorenzKappa
   integrator (Kernel/LorenzKappa_dev.wl): asymptotic-series boundary data (KappaInBC / KappaUpBC) + NDSolve of its (P, Q) system.
   Run with  wolframscript -file Tests/MassiveMSTvsKappaIntegrator.wls  *)
repo = DirectoryName[$InputFileName, 2];
PacletDirectoryLoad[repo];
Needs["Teukolsky`"]; Needs["SpinWeightedSpheroidalHarmonics`"];
Get["Teukolsky`MassiveMST`"];

(* The integrator's ODE systems, read verbatim from LorenzKappa.wl *)
src = ReadString[FileNameJoin[{repo, "Kernel", "LorenzKappa_dev.wl"}]];   (* the ODE systems as in the development version *)
src = StringDrop[src, First[First[StringPosition[src, "(*Integration (NEW)*)"]]]];
grab[tag_] := ToExpression[First[StringCases[src,
    tag ~~ " =" ~~ Whitespace ~~ "SetPrecision[" ~~ Whitespace ~~ body : Shortest[__] ~~ "," ~~ Whitespace ~~ "Precision[p]];" :> body]]];
odeH = grab["ODESystem\\[ScriptCapitalH]"];
odeI = grab["ODESystem\\[ScriptCapitalI]"];
rs = Teukolsky`LorenzKappa`Private`rs; \[Phi]Reg = Teukolsky`LorenzKappa`Private`\[Phi]Reg;

pr = 40;
{l, m} = {2, 2}; a = N[7/10, pr]; \[Omega] = N[3/10, pr]; \[Gamma] = N[3/10, pr];
\[Lambda] = SpinWeightedSpheroidalEigenvalue[0, l, m, a \[Omega]];
rp = 1 + Sqrt[1 - a^2];
rel[x_, y_] := Abs[x - y]/Abs[y];
show[l_List] := show /@ l;
show[x_] := If[x == 0, "<1e-" <> ToString[Floor[Accuracy[x]]], ScientificForm[N[x, 3]]];
(* kappa = r^-1 e^{-/+ i w r* + i m phiReg} P, and its r-derivative, as in the integrator *)
fromP[sg_][P_, dP_, r_] := With[{ph = E^(sg I \[Omega] rs[r, a] + I m \[Phi]Reg[r, a])},
  {ph P/r, ph ((I a m r + a^2 (-1 + sg I r \[Omega]) + r (2 - r + sg I r^2 \[Omega])) P + r (a^2 + (-2 + r) r) dP)/(r^2 (a^2 + (-2 + r) r))}];

kin = KappaParticularIn[l, m, a, \[Omega], \[Lambda], \[Gamma], "Normalization" -> "Horizon"];
comp = kin["Components"];
Rh = kin["In"];

Print["Integrator ODE:  R kappa = C (r^2 + a^2 gamma) h,  C = 1/2 on both sides (derived from the P-equation)."];
Print["So kappa2 <-> (1/2) d_mu2 h,  kappa0 <-> (1/2) d_lambda h,  kappa = kappa2 + a^2 gamma kappa0.\n"];

(* ---------------- In side ---------------- *)
bcH = Teukolsky`LorenzKappa`Private`KappaInBC[l, m, a, \[Omega], \[Lambda]];
rH = bcH["r\[ScriptCapitalH]"];
Print["IN: boundary at r_H = r_+ + ", N[rH - rp, 3], " (", bcH["n\[ScriptCapitalH]"], " terms)"];
c = bcH["h\[ScriptCapitalH]"]/Rh[rH][[1]];
Print["  h_repo = c Rhat,  c = ", N[c, 10], ";  dh check: ", show[rel[c Rh[rH][[2]], bcH["dh\[ScriptCapitalH]"]]]];
With[{rp0 = 1 + Sqrt[1 - a^2], rm0 = 1 - Sqrt[1 - a^2], k = Sqrt[1 - a^2]},
 Module[{\[CapitalOmega]p = \[Omega] - a m/(2 rp0), A},
  A = -I (2 \[Omega] + (2 \[Omega] - m a)/k)/2;
  Print["  c vs analytic (rp-rm)^(2 i rm Op/(rp-rm)) 2^(2 i Op) e^(-i Op rp) (2 kappa)^A: ",
   show[rel[c, (rp0 - rm0)^((2 I rm0 \[CapitalOmega]p)/(rp0 - rm0)) 2^(2 I \[CapitalOmega]p) E^(-I \[CapitalOmega]p rp0) (2 k)^A]]]]];
cmpH = comp[rH];
Print["  kappa2_H, dkappa2_H vs (c/2) d_mu2 Rhat:     ", show[{rel[c/2 cmpH[[1, 1]], bcH["\[Kappa]2\[ScriptCapitalH]"]], rel[c/2 cmpH[[1, 2]], bcH["d\[Kappa]2\[ScriptCapitalH]"]]}]];
Print["  kappa0_H, dkappa0_H vs (c/2) d_lambda Rhat:  ", show[{rel[c/2 cmpH[[2, 1]], bcH["\[Kappa]0\[ScriptCapitalH]"]], rel[c/2 cmpH[[2, 2]], bcH["d\[Kappa]0\[ScriptCapitalH]"]]}]];

rules = Join[
  {r\[ScriptCapitalH] -> rH, h\[ScriptCapitalH] -> bcH["h\[ScriptCapitalH]"], dh\[ScriptCapitalH] -> bcH["dh\[ScriptCapitalH]"],
   \[Kappa]2\[ScriptCapitalH] -> bcH["\[Kappa]2\[ScriptCapitalH]"], d\[Kappa]2\[ScriptCapitalH] -> bcH["d\[Kappa]2\[ScriptCapitalH]"],
   \[Kappa]0\[ScriptCapitalH] -> bcH["\[Kappa]0\[ScriptCapitalH]"], d\[Kappa]0\[ScriptCapitalH] -> bcH["d\[Kappa]0\[ScriptCapitalH]"]}];
radiiIn = SetPrecision[{3, 6, 10}, pr];
{PIn, QIn} = {P, Q} /. First[NDSolve[SetPrecision[odeH /. rules, pr], {P, Q}, {r, rH, 11},
    AccuracyGoal -> .7 pr, PrecisionGoal -> .7 pr, WorkingPrecision -> pr, MaxSteps -> Infinity,
    Method -> "StiffnessSwitching", InterpolationOrder -> All, StartingStepSize -> 0.1, MaxStepSize -> 0.1]];
Print["  after NDSolve, r = ", N[radiiIn, 3], ":"];
Print["    h_repo vs c Rhat:                        ", show[Table[rel[fromP[-1][QIn[r], QIn'[r], r][[1]], c Rh[r][[1]]], {r, radiiIn}]]];
Print["    kappa_repo vs (c/2)(d_mu2 + a^2 g d_lam) Rhat: ", show[Table[rel[fromP[-1][PIn[r], PIn'[r], r][[1]], c/2 kin[r][[1]]], {r, radiiIn}]]];
Print["    same, derivative:                        ", show[Table[rel[fromP[-1][PIn[r], PIn'[r], r][[2]], c/2 kin[r][[2]]], {r, radiiIn}]]];

(* ---------------- Up side ---------------- *)
bcI = Teukolsky`LorenzKappa`Private`KappaUpBC[l, m, a, \[Omega], \[Lambda]];
rI = bcI["r\[ScriptCapitalI]"];
Print["\nUP: boundary at r_inf = ", N[rI, 5], " (", bcI["n\[ScriptCapitalI]"], " terms)"];
rules = {r\[ScriptCapitalI] -> rI, h\[ScriptCapitalI] -> bcI["h\[ScriptCapitalI]"], dh\[ScriptCapitalI] -> bcI["dh\[ScriptCapitalI]"],
   \[Kappa]2\[ScriptCapitalI] -> bcI["\[Kappa]2\[ScriptCapitalI]"], d\[Kappa]2\[ScriptCapitalI] -> bcI["d\[Kappa]2\[ScriptCapitalI]"],
   \[Kappa]0\[ScriptCapitalI] -> bcI["\[Kappa]0\[ScriptCapitalI]"], d\[Kappa]0\[ScriptCapitalI] -> bcI["d\[Kappa]0\[ScriptCapitalI]"]};
{PUp, QUp} = {P, Q} /. First[NDSolve[SetPrecision[odeI /. rules, pr], {P, Q}, {r, 3, rI},
    AccuracyGoal -> .7 pr, PrecisionGoal -> .7 pr, WorkingPrecision -> pr, MaxSteps -> Infinity,
    Method -> "StiffnessSwitching", InterpolationOrder -> All, StartingStepSize -> 0.1, MaxStepSize -> 0.1]];
kUpRepo[r_] := fromP[+1][PUp[r], PUp'[r], r];
hUpRepo[r_] := fromP[+1][QUp[r], QUp'[r], r];
(* The horizon MST series loses precision at r ~ r_inf, so decompose h_up and fit the homogeneous offset
   at an interior radius r0, then test at other radii. *)
r0 = SetPrecision[10, pr];
cs = KappaHomogeneousDecomposition[kin, hUpRepo, r0];
kup = KappaParticular[kin, cs/2];   (* (1/2) D-hat applied to h_up = cin Rhat + cout Rhat^* *)
(* the two particular solutions may differ by alpha Rhat + beta Rhat^* *)
diff[r_] := kUpRepo[r] - kup[r];
{al, be} = With[{d = diff[r0], R = Rh[r0]}, LinearSolve[Transpose[{R, Conjugate[R]}], d]];
radiiUp = SetPrecision[{3, 6, 15, 20}, pr];
Print["  h_repo(r) vs cin Rhat + cout Rhat^*:      ", show[Table[rel[fromP[+1][QUp[r], QUp'[r], r][[1]], cs . {Rh[r][[1]], Conjugate[Rh[r][[1]]]}], {r, radiiUp}]]];
Print["  kappa_repo - (1/2) D-hat h - (alpha Rhat + beta Rhat^*), relative to |kappa_repo|, at r = ", N[radiiUp, 3], ":"];
Print["    ", show[Table[Abs[kUpRepo[r][[1]] - kup[r][[1]] - (al Rh[r][[1]] + be Conjugate[Rh[r][[1]]])]/Abs[kUpRepo[r][[1]]], {r, radiiUp}]]];
Print["  homogeneous offset (convention difference at infinity):  alpha = ", N[al, 8], ",  beta = ", N[be, 8],
  ";  |offset|/|kappa| at r0 = ", show[Abs[al Rh[r0][[1]] + be Conjugate[Rh[r0][[1]]]]/Abs[kUpRepo[r0][[1]]]]];
