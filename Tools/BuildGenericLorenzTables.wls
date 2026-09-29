#!/usr/bin/env wolframscript
(* Builds the coefficient tables for Method -> "Separated" of the generic-orbit Lorenz source integrals
   (Kernel/LorenzSources/GenericSeparated_s<s>.wxf) from the integrands in Kernel/ConvolveLorenzSource.m.
   Rerun whenever those integrands change: the tables carry a hash of them, and stale tables are not used.
   Run with  wolframscript -file Tools/BuildGenericLorenzTables.wls [spins]   e.g. "-1,0,1" (default: all).
   Takes ~70 s for s = -1 and s = +1 and ~15 s for s = 0. *)
repo = DirectoryName[$InputFileName, 2];
PacletDirectoryLoad[repo];
Needs["Teukolsky`"];

spins = If[Length[$ScriptCommandLine] > 1, ToExpression["{" <> $ScriptCommandLine[[2]] <> "}"], {-1, 0, 1}];
Do[Module[{t, tab, file = Teukolsky`ConvolveLorenzSource`Private`genericTableFile[s]},
   {t, tab} = AbsoluteTiming[Teukolsky`ConvolveLorenzSource`Private`genericBuildTable[s]];
   If[!AssociationQ[tab], Print["s = ", s, ": build failed"]; Exit[1]];
   BinaryWrite[file, BinarySerialize[tab, PerformanceGoal -> "Size"]]; Close[file];
   Print["s = ", s, ": ", Length[First[tab["Coefficients"]]], " coefficients, ", Length[tab["Kernels"]], " kernels, ",
    Length[tab["RLabels"]], " r functions, ", Length[tab["TLabels"]], " theta functions; ", Round[t], " s; ",
    FileNameTake[file], " (", Round[FileByteCount[file]/10.^6, 0.1], " MB)"]],
 {s, spins}];
