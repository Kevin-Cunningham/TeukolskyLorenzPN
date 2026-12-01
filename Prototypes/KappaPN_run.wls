(* This whole file was written by Claude. *)
(* Purpose: compute one diagonal kappa mode in PN (Prototypes/KappaPN_circular.wl) and save it; made for batch runs
   (one mode per job, e.g. a Slurm array).
   Environment:
     L, M    mode (1 <= M <= L, L + M even; other modes vanish or are not covered)
     P       highest relative order in eta (10 is 5PN); default 10
     A       spin: "sym" (default) for symbolic a, or an exact number such as 3/5
     OUT     output directory; default Prototypes/KappaPN_results
     CHECK   "1" to compare with the numerical KappaPointParticleMode at a = 3/5, r0 = 100, 1000, 10000
   Output: OUT/kappa_<L><M>_<A>_P<P>.m, an association (Get it). "Up"/"In" are kappa_ll(r) outside/inside the orbit as
   series in eta; "TraceUp"/"TraceIn" the trace field, for KappaPNOffDiagonal.
   Each job works on its own copy of the cache of Kummer-function expansions (KappaPN_results/KappaPN_UBcache.m), so that
   parallel jobs do not write to one file. Without the cache a 5PN run of l <= 5 takes hours longer.
   Rough cost at P = 10 with the cache (one core, ~1 GB): l >= 6: ~10 s; l = 3..5: 3 - 35 min; l = 1, 2: more than 2 h
   (both sides need the MST series). *)
dir = DirectoryName[$InputFileName];
PacletDirectoryLoad[ParentDirectory[dir]];
<<Teukolsky`;
Get[FileNameJoin[{dir, "KappaPN_circular.wl"}]];
env[k_, def_] := With[{v = Environment[k]}, If[StringQ[v] && v =!= "", v, def]];
l = ToExpression[env["L", "2"]]; m = ToExpression[env["M", "2"]]; P = ToExpression[env["P", "10"]];
aStr = env["A", "sym"]; aa = If[aStr === "sym", a, ToExpression[aStr]];
out = env["OUT", FileNameJoin[{dir, "KappaPN_results"}]];
tag = "kappa_" <> ToString[l] <> ToString[m] <> "_" <> StringReplace[aStr, "/" -> "o"] <> "_P" <> ToString[P];
cache = FileNameJoin[{$TemporaryDirectory, "KappaPN_UBcache_" <> tag <> "_" <> ToString[$ProcessID] <> ".m"}];
With[{c0 = FileNameJoin[{dir, "KappaPN_results", "KappaPN_UBcache.m"}]}, If[FileExistsQ[c0], CopyFile[c0, cache]]];
Print[tag, "  total time ", AbsoluteTiming[res = KappaPNDiagonal[l, m, aa, P, "UBCacheFile" -> cache, "Verbose" -> True];][[1]]];
Put[KeyDrop[res, "UpRaw"], FileNameJoin[{out, tag <> ".m"}]];
Print["orders Up, In: ", {#[[4]], #[[5]]} & /@ (res /@ {"Up", "In"}), "  methods: ", res /@ {"Method", "InMethod"}];
If[env["CHECK", "0"] === "1",
 av = If[aa === a, 3/5, aa];
 Do[
  orbit = KerrGeoOrbit[N[av, 34], N[r0v, 34], 0, 1];
  mode = Quiet[Teukolsky`LorenzKappa`KappaPointParticleMode[l, m, orbit]];
  ev[s_, rv_, P1_] := N[Normal[kpnTrunc[s, s[[4]] + P1 - 1]] /. lr -> Log[r] /. pT0[i_] :> PolyGamma[i, I m av/Sqrt[1 - av^2]] /. {\[Eta] -> 1, r0 -> r0v, r -> rv, a -> av}, 30];
  Print["r0=", r0v];
  Do[Print["   orders kept ", P1, ": rel err Up(3r0/2), Up(r0), In(r0), In(r0/2): ",
    N[Abs[{ev[res["Up"], 3 r0v/2, P1]/mode["Up"][N[3 r0v/2, 34]] - 1, ev[res["Up"], r0v, P1]/mode["Up"][N[r0v, 34]] - 1,
       ev[res["In"], r0v, P1]/mode["In"][N[r0v, 34]] - 1, ev[res["In"], r0v/2, P1]/mode["In"][N[r0v/2, 34]] - 1}], 3]], {P1, Range[Max[1, P - 2], P + 1]}],
  {r0v, {100, 1000, 10000}}]];
