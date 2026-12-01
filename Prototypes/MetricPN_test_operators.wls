#!/usr/bin/env wolframscript
(* [Claude-generated] Checks the extracted operators (MetricPN_operators.m) against the reference evaluations
   that pybhpt-Lorenz ships with its generated numpy module (tests/data/lorenz_metric.json). *)

dir = DirectoryName[$InputFileName];
ops = Get[FileNameJoin[{dir, "MetricPN_operators.m"}]];
ref = Import[FileNameJoin[{$HomeDirectory, "pybhpt-Lorenz", "tests", "data", "lorenz_metric.json"}], "RawJSON"];
num[v_List] := v[[1]] + I v[[2]];
num[v_] := v;
sym = <|"theta" -> \[Theta], "omega" -> \[Omega]|>;
worst = 0;
KeyValueMap[Function[{case, data},
  Module[{rules, err},
    rules = KeyValueMap[(Lookup[sym, #1, ToExpression[#1]] -> num[#2]) &, data["inputs"]];
    rules = Join[rules, {cth -> Cos[\[Theta] /. rules], sth -> Sin[\[Theta] /. rules]}];
    Do[
      err = Max[Abs[(ops[sec] /. rules) - (num /@ data["components"][sec])]]/Max[Abs[num /@ data["components"][sec]]];
      worst = Max[worst, err];
      Print[case, " ", sec, ": max rel. difference = ", ScientificForm[err, 3]],
      {sec, {"s2", "s1", "s0"}}]]], ref];
Print[If[worst < 10^-10, "PASS", "FAIL"], " (worst ", ScientificForm[worst, 3], ")"];
