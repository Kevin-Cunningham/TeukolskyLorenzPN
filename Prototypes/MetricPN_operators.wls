#!/usr/bin/env wolframscript
(* ::Package:: *)

(* [Claude-generated] MetricPN_operators.wls

   Extracts the Lorenz-gauge metric reconstruction operators (WKD arXiv:2406.12510 Eq. (62)) from
   ~/pybhpt-Lorenz/tools/lorenz_metric_codegen.wls, which is the single source of truth: the derivation part
   of that script (everything before the numpy emission, including all of its consistency checks) is run
   verbatim, and the reduced tetrad projections are written to MetricPN_operators.m next to this file.

   Output: an Association with keys "s2", "s1", "s0", each a list of the ten projections
     [l+l+, l-l-, m+m+, m-m-, l+m+, l+m-, l-m+, l-m-, l+l-, m+m-]
   of L_T h^(s) = -i omega h^(s) onto the unnormalised Kinnersley tetrad of DDKW, as polynomials in
     Rp2v0, Rp2v1, Rm2v0, Rm2v1, Sp2v0, ..., Rcv2   (field values / first derivatives, as in pybhpt)
   with coefficients rational in r, cth, sth, a, \[Omega], mAz and the eigenvalues lamp2, ..., lamc.
   Fields are the WKD scalars (psi0, zeta^4 psi4, phi0^T, zeta^2 phi2^T, h^L, chi), not the pybhpt/Mathematica
   LorenzMode normalisation: see MetricPN.wl for the conversion.

   Usage: wolframscript -file Prototypes/MetricPN_operators.wls [path to lorenz_metric_codegen.wls]
*)

src = If[Length[Rest[$ScriptCommandLine]] >= 1, Rest[$ScriptCommandLine][[1]],
  FileNameJoin[{$HomeDirectory, "pybhpt-Lorenz", "tools", "lorenz_metric_codegen.wls"}]];
outFile = FileNameJoin[{DirectoryName[$InputFileName], "MetricPN_operators.m"}];

text = ReadString[src];
cut = StringPosition[text, "If[stage < 3, Exit[]];"];
If[Length[cut] != 1, Print["cannot find the end of the derivation in ", src]; Exit[1]];
text = StringTake[text, cut[[1, 1]] - 1];
(* the script locates pyemit.wl relative to itself and reads its command line *)
text = StringReplace[text, {"DirectoryName[$InputFileName]" -> ToString[DirectoryName[src], InputForm],
   "args = Rest[$ScriptCommandLine];" -> "args = {};"}];
tmp = FileNameJoin[{$TemporaryDirectory, "MetricPN_derivation_" <> ToString[$ProcessID] <> ".wl"}];
WriteString[tmp, text]; Close[tmp];
Get[tmp];
DeleteFile[tmp];

(* the generator also requires that chi enters only through Rcv0, Rcv1, Rcv2 *)
If[!FreeQ[h0c, undefinedChiDerivative], Print["ERROR: derivatives of chi beyond the second in h^(s=0)"]; Exit[1]];

ops = <|"s2" -> h2c, "s1" -> h1c, "s0" -> h0c,
  "components" -> componentNames,
  "source" -> src, "date" -> DateString[]|>;
Put[ops, outFile];
report["wrote " <> outFile <> "; LeafCounts s2/s1/s0 = " <> ToString[LeafCount /@ {h2c, h1c, h0c}]];
