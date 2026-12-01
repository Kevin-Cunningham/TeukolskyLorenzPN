(* [Claude-generated] Measures the order loss of each field contribution to h_ab relative to the absolute target of
   MetricModePN.wl ($MetricModePNLeading): fields at an absolute PN cutoff, one at a time; prints target - reached.
   These numbers are $MetricModePNExtraOrders. *)
PacletDirectoryLoad["/Users/koc1e25/TeukolskyLorenzPN"]; << Teukolsky`;
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/KappaPN_circular.wl"];
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/MetricModePN.wl"];
pnS = "2PN"; R = 4;
T = $MetricModePNLeading + R + 1;
Do[Module[{l = lm[[1]], m = lm[[2]], spec, out},
  spec = {{"Psi+2", 2, "Lorenz", "s2"}, {"Psi-2", -2, "Lorenz", "s2"}, {"Psi+1", 1, "Lorenz", "s1"}, {"Psi-1", -1, "Lorenz", "s1"},
    {"chi", 0, "Lorenz", "s0"}, {"hL", 0, "LorenzTrace", "s0"}};
  Do[Module[{F = LorenzFieldPN[f[[2]], l, m, a, r0, {\[Eta], pnS}, "Type" -> f[[3]]]["\[ScriptCapitalI]"][r], h},
     If[F === 0, Print[lm, " ", f[[1]], ": zero"]; Continue[]];
     h = MetricPN[<|f[[1]] -> F|>, l, m, {\[Eta]}, "Theta" -> Pi/2, "Sectors" -> {f[[4]]}, "Frequency" -> m/(r0^(3/2) + a \[Eta]^3)];
     Print[lm, " ", f[[1]], " field orders ", {F[[4]], F[[5]]}/F[[6]], " loss (target - reached) ", T - (achieved /@ Values[h])]],
   {f, spec}];
  If[EvenQ[l + m], Do[Module[{k = metricModeKappa[l, m, a, P], h},
     h = MetricPN[<|"kappa" -> k|>, l, m, {\[Eta]}, "Theta" -> Pi/2, "Sectors" -> {"s0"}, "KappaNormalization" -> "DDKW", "Frequency" -> m/(r0^(3/2) + a \[Eta]^3)];
     Print[lm, " kappa P=", P, " orders ", ({#[[4]], #[[5]]}/#[[6]]) & /@ k[[All, 2]], " loss ", T - (achieved /@ Values[h])]], {P, {5, 7}}]]],
 {lm, {{2, 2}, {2, 1}, {3, 3}}}];
