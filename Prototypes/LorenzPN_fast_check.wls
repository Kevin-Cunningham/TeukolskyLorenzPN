(* [Claude-authored] Check LorenzAmplitudesPNFast against the prototype LorenzAmplitudesPN mode by mode.
   Environment: ORD (terms of TeukolskyRadialPN), CASES (Mathematica list of {s, type}), MODES (list of {l, m}) *)
PacletDirectoryLoad["/Users/koc1e25/TeukolskyLorenzPN"];
<<Teukolsky`;
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/LorenzPN_circular_prototype.wl"];
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/LorenzPN_fast_circular.wl"];
ord = ToExpression[Environment["ORD"]];
cases = ToExpression[Environment["CASES"]];
modes = ToExpression[Environment["MODES"]];
ordOf[z_SeriesData] := {z[[4]], z[[5]]}/z[[6]];
Do[
  Module[{s = c[[1]], type = c[[2]], tc},
    tc = First@AbsoluteTiming[lorenzCoeffsSymbolic[s, type, ord]];
    Print[type, " s=", s, " ord=", ord, ": symbolic coefficients ", Round[tc, 0.1], "s"];
    Do[Module[{l = lm[[1]], m = lm[[2]], tp, tf, Zp, Zf},
      If[l < Abs[s], Continue[]];
      tp = First@AbsoluteTiming[Zp = LorenzAmplitudesPN[s, l, m, ord, "Type" -> type]];
      tf = First@AbsoluteTiming[Zf = LorenzAmplitudesPNFast[s, l, m, ord, "Type" -> type]];
      Do[Module[{zp = Zp[k], zf = Zf[k], top, d},
        top = Min[ordOf[zp][[2]], ordOf[zf][[2]]];
        d = Simplify[Normal[Series[Normal[zp] - Normal[zf], {\[Eta], 0, top - 1}]], r0 > 0];
        Print["  l=", l, " m=", m, " ", k, "  proto ", Round[tp, 0.1], "s fast ", Round[tf, 0.1], "s  orders proto ",
          ordOf[zp], " fast ", ordOf[zf], "  diff==0: ", d === 0]], {k, {"\[ScriptCapitalI]", "\[ScriptCapitalH]"}}]],
     {lm, modes}]],
  {c, cases}];
