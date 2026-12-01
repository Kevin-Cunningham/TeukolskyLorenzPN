(* Compare the PN field Z^I R_up(r) at r = 3 r0/2 with the numerical Lorenz modes.
   Environment: SS (spin weight), TYPE (Lorenz|LorenzTrace), ORD (terms of TeukolskyRadialPN), L, M *)
PacletDirectoryLoad["/Users/koc1e25/TeukolskyLorenzPN"];
<<Teukolsky`;
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/LorenzPN_circular_prototype.wl"];
s = ToExpression[Environment["SS"]]; type = Environment["TYPE"]; ord = ToExpression[Environment["ORD"]];
l = ToExpression[Environment["L"]]; m = ToExpression[Environment["M"]];
t = First@AbsoluteTiming[Z = LorenzAmplitudesPN[s, l, m, ord, "Type" -> type]];
Rpn = TeukolskyRadialPN[s, l, m, a, \[Omega], {\[Eta], ord}];
Print[type, " s=", s, " l=", l, " m=", m, " ord=", ord, "  time=", Round[t, 0.1], "s  ZI orders: ", {Z["\[ScriptCapitalI]"][[4]], Z["\[ScriptCapitalI]"][[5]]}/Z["\[ScriptCapitalI]"][[6]]];
Do[
 Module[{av = 1/2, rf, orbit, mode, \[Omega]v, num, pn},
  rf = 3 rv/2;
  orbit = KerrGeoOrbit[N[av, 40], N[rv, 40], 0, 1];
  mode = TeukolskyPointParticleMode[s, l, m, orbit, "SourceType" -> type];
  \[Omega]v = m/(rv^(3/2) + av);
  num = mode["ExtendedHomogeneous" -> "\[ScriptCapitalI]"][N[rf, 40]];
  pn = (Normal[Z["\[ScriptCapitalI]"]] /. {r0 -> rv}) (Normal[Rpn["Up"][rf]] /. \[Omega] -> \[Omega]v) /. {a -> av, \[Eta] -> 1};
  Print["  r0=", rv, "  rel err=", N[Abs[pn/num - 1], 3]]],
 {rv, {100, 1000, 10000}}];
