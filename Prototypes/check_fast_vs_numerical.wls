(* [Claude-authored] Compare the PN field Z^I R_up(r) at r = 3 r0/2 and Z^H R_in(r) at r = r0/2 with the numerical
   Lorenz modes, using LorenzAmplitudesPNFast. Environment: ORD, CASES (list of {s, type}), MODES (list of {l, m}) *)
PacletDirectoryLoad["/Users/koc1e25/TeukolskyLorenzPN"];
<<Teukolsky`;
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/LorenzPN_circular_prototype.wl"];
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/LorenzPN_fast_circular.wl"];
ord = ToExpression[Environment["ORD"]]; cases = ToExpression[Environment["CASES"]]; modes = ToExpression[Environment["MODES"]];
rng[z_SeriesData] := {z[[4]], z[[5]]}/z[[6]]; rng[z_] := z;
Do[Module[{s = c[[1]], type = c[[2]], l = lm[[1]], m = lm[[2]], Z, Rpn, t},
   If[l < Abs[s], Continue[]];
   t = First@AbsoluteTiming[Z = LorenzAmplitudesPNFast[s, l, m, ord, "Type" -> type]];
   Rpn = radialPNSeries[s, l, m, ord];
   Print[type, " s=", s, " l=", l, " m=", m, " ord=", ord, " time=", Round[t, 0.1], "s  Z^I ", rng[Z["\[ScriptCapitalI]"]], "  Z^H ", rng[Z["\[ScriptCapitalH]"]]];
   If[Z["\[ScriptCapitalI]"] === 0, Continue[]];
   Do[Module[{av = 1/2, orbit, mode, wv, errI, errH, ev},
     orbit = KerrGeoOrbit[N[av, 40], N[rv, 40], 0, 1];
     mode = TeukolskyPointParticleMode[s, l, m, orbit, "SourceType" -> type];
     wv = m/(rv^(3/2) + av);
     ev[key_, side_, rf_] := Abs[((Normal[Z[key]] /. r0 -> rv) (Normal[Rpn[side]] /. {r -> rf, \[Omega] -> wv}) /. {a -> av, \[Eta] -> 1})/
         mode["ExtendedHomogeneous" -> key][N[rf, 40]] - 1];
     errI = ev["\[ScriptCapitalI]", "Up", 3 rv/2]; errH = ev["\[ScriptCapitalH]", "In", rv/2];
     Print["   r0=", rv, "  rel err I=", ScientificForm[N[errI], 3], "  H=", ScientificForm[N[errH], 3]]],
    {rv, {100, 1000, 10000}}]],
  {c, cases}, {lm, modes}];
