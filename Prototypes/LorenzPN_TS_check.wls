(* [Claude-authored] Teukolsky-Starobinsky check: build the s>0 PN field from the s<0 one and compare with the direct result.
   Fields outside the orbit, Psi_s(r) = Z_s^I R_s^Up(r), as series in \[Eta] with coefficients in (r, r0). *)
PacletDirectoryLoad["/Users/koc1e25/TeukolskyLorenzPN"];
<<Teukolsky`;
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/LorenzPN_circular_prototype.wl"];
Get["/Users/koc1e25/TeukolskyLorenzPN/Prototypes/LorenzPN_fast_circular.wl"];
{l, m, ord} = {2, 2, 10};
wM = m \[Eta]^3/(r0^(3/2) + a \[Eta]^3);
field[s_, key_, side_] := Module[{Z = LorenzAmplitudesPNFast[s, l, m, ord][key], S = radialPNSeries[s, l, m, ord][side], top},
  top = S[[5]]/S[[6]];
  Z Series[Normal[S] /. \[Omega] -> m/(r0^(3/2) + a \[Eta]^3), {\[Eta], 0, top - 1}]];
(* D = d/dr - i K/Delta in the \[Eta] bookkeeping (coefficients in physical r, d/dr carries \[Eta]^2) *)
KoD = ((r^2/\[Eta]^4 + a^2) wM - a m)/(r^2/\[Eta]^4 - 2 r/\[Eta]^2 + a^2);
DD[f_] := \[Eta]^2 D[f, r] - I KoD f;
lamS[s_] := Normal[Series[SpinWeightedSpheroidalEigenvalue[s, l, m, g], {g, 0, 6}]] /. g -> a wM;
rng[z_SeriesData] := {z[[4]], z[[5]]}/z[[6]];
show[x_] := Assuming[{r > 0, r0 > 0}, Simplify[x]];
Do[
 Module[{p1, m1, ratio, lam = lamS[-1], C1},
  p1 = field[1, key, side]; m1 = field[-1, key, side];
  ratio = DD[DD[m1]]/p1;
  C1 = Sqrt[lam^2 + 4 a wM (m - a wM)];
  Print["s=1 ", key, " ranges ", rng[m1], rng[p1], "  DD Psi_-1/Psi_+1 - C/2 = ", InputForm[show[ratio - C1/2]]]];
 Module[{p2, m2, ratio, lam = lamS[-2], Dsq, w = wM},
  p2 = field[2, key, side]; m2 = field[-2, key, side];
  ratio = Nest[DD, m2, 4]/p2;
  Dsq = ((lam + 2)^2 + 4 a m w - 4 a^2 w^2) (lam^2 + 36 a m w - 36 a^2 w^2) + (2 lam + 3) (96 a^2 w^2 - 48 a m w) + 144 w^2 (1 - a^2);
  Print["s=2 ", key, " ranges ", rng[m2], rng[p2], "  D^4 Psi_-2/Psi_+2 = ", InputForm[show[ratio]]];
  Print["      candidates: (Sqrt[Dsq] + 12 I w) = ", InputForm[show[Series[Sqrt[Dsq] + 12 I w, {\[Eta], 0, 6}]]]]],
 {key, {"\[ScriptCapitalI]", "\[ScriptCapitalH]"}}, {side, {If[key === "\[ScriptCapitalI]", "Up", "In"]}}];
