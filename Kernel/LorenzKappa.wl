(* ::Package:: *)

(* ::Title:: *)
(*Lorenz-gauge kappa: particular solutions for point-particle sources*)


(* ::Text:: *)
(*Revised version of the development code, now kept as LorenzKappa_dev.wl. It declares the same context,*)
(*Teukolsky`LorenzKappa`, and replaces any previously loaded version, so legacy code keeps working. Main changes:*)
(*  - \[Kappa]ParticularSolution is now KappaPointParticleMode (the old name still works and calls it);*)
(*  - "BoundaryCondition" -> "MST" (default) takes boundary data from the MST particular solutions (Teukolsky`MassiveMST`)*)
(*    at the edges of the region of interest; "Series" reproduces the previous asymptotic-series boundary data;*)
(*  - without "Domain", the returned radial functions are evaluated with MST directly (eccentric and generic orbits use an*)
(*    internal numerical solution over the orbit's radial range for the source integrals); with "Domain" they are*)
(*    interpolating functions over that domain, as before;*)
(*  - orbits are classified by e and the inclination, as in TeukolskyPointParticleMode;*)
(*  - superseded code (old integrator, unused boundary-condition variants, the unfinished (l, j) kappa modes and the*)
(*    unreachable Schwarzschild solver) is removed.*)


(* ::Section:: *)
(*Begin package*)


(* replace a previously loaded version of this package, e.g. LorenzKappa_dev.wl *)
If[MemberQ[$Packages, "Teukolsky`LorenzKappa`"],
  Unprotect["Teukolsky`LorenzKappa`*"]; ClearAll["Teukolsky`LorenzKappa`*"];
  Quiet[Remove["Teukolsky`LorenzKappa`Private`*"]]];

BeginPackage["Teukolsky`LorenzKappa`",
	{"Teukolsky`",
	 "Teukolsky`TeukolskyMode`",
	"Teukolsky`TeukolskyRadial`",
	 "Teukolsky`ConvolveSource`",
	 "Teukolsky`ConvolveLorenzSource`",
	 "Teukolsky`MassiveMST`",
	 "KerrGeodesics`",
	 "KerrGeodesics`KerrGeoOrbit`",
     "KerrGeodesics`OrbitalFrequencies`",
	 "SpinWeightedSpheroidalHarmonics`"}
];

(* the symbols are protected at the end of this file; on a reload they are unprotected first, so that the usage
   messages and definitions below can be set again *)
ClearAttributes[{KappaPointParticleMode, \[Kappa]ParticularSolution, KappaParticularMode, GammaCoupling}, {Protected, ReadProtected}];

KappaPointParticleMode::usage = "KappaPointParticleMode[l, m, orbit] (circular), KappaPointParticleMode[l, m, n, orbit] (eccentric), "<>
  "KappaPointParticleMode[l, m, k, orbit] (spherical) or KappaPointParticleMode[l, m, n, k, orbit] gives the particular solution of "<>
  "the Lorenz-gauge kappa equation sourced by a point particle, as a KappaParticularMode. Options: \"BoundaryCondition\" -> \"MST\" "<>
  "or \"Series\", \"Domain\" -> Automatic or {r1, r2}.";
\[Kappa]ParticularSolution::usage = "\[Kappa]ParticularSolution[...] is the former name of KappaPointParticleMode and calls it.";
KappaParticularMode::usage = "KappaParticularMode[assoc] is the output of KappaPointParticleMode.";
GammaCoupling::usage = "GammaCoupling[Sl, Sj] gives the cos^2(theta) coupling between two spin-weight-0 spheroidal harmonics.";


Begin["`Private`"];


(* ::Section:: *)
(*Helper functions*)


rs[r_,a_]:=r+2/(rp[a]-rm[a]) (rp[a] Log[(r-rp[a])/2]-rm[a] Log[(r-rm[a])/2]);
\[Phi]Reg[r_,a_]:=a /(rp[a]-rm[a]) Log[(r-rp[a])/(r-rm[a])];
rp[a_] := 1+Sqrt[1-a^2];
rm[a_] := 1-Sqrt[1-a^2];

circularOrbitQ[orbit_KerrGeoOrbitFunction] := orbit["e"] == 0 && Abs[orbit["Inclination"]] == 1;
sphericalOrbitQ[orbit_KerrGeoOrbitFunction] := orbit["e"] == 0;
eccentricOrbitQ[orbit_KerrGeoOrbitFunction] := Abs[orbit["Inclination"]] == 1;


(* ::Section:: *)
(*Coupling*)


SphericalCoupling[l_,j_,m_]:=Quiet[(*1/(2\[Pi])*) (1/3 KroneckerDelta[l,j]+2/3 Sqrt[(2l+1)/(2j+1)]ClebschGordan[{l,m},{2,0},{j,m}]ClebschGordan[{l,0},{2,0},{j,0}]),{ClebschGordan::tri,ClebschGordan::phy}];


GammaCoupling[Sl_SpinWeightedSpheroidalHarmonicSFunction,Sj_SpinWeightedSpheroidalHarmonicSFunction]/;(Sl["m"]==Sj["m"]&&Sl["\[Gamma]"]==Sj["\[Gamma]"]):=
Module[{bl,bj,m,l,j},
bl = Sl["ExpansionCoefficients"];
bj = Sj["ExpansionCoefficients"];
m = Sl["m"];
l = Sl["l"];
j = Sj["l"];

If[EvenQ[l+j],
(*2\[Pi]*) Sum[bl[i]bj[k]SphericalCoupling[i,k,m],{i,Keys[bl]},{k,Keys[bj]}],
0]
]


(* ::Section:: *)
(*Series boundary data*)


(* ::Text:: *)
(*Asymptotic series for h, kappa2 and kappa0 near the horizon (KappaInBC) and at large r (KappaUpBC). The expansion point*)
(*is moved (outwards for Up, towards the horizon for In) until all three series converge. They solve R kappa = (1/2)(r^2 h) and*)
(*R kappa0 = (1/2) h, with h normalised as dh[0] = 1 (In) and ch[0] = 1 (Up).*)
(*The horizon series starts an eighth of the way to its radius of convergence r+ - r- (it used to start at r+ + 10^-6, which*)
(*cost the integration 2 - 3 times as many steps and the stiff branch of StiffnessSwitching near the horizon). The series*)
(*are summed at the fixed working precision of the input (the largest precision of a, omega and lambda, which is that of a*)
(*unless a is an exact 0; omega can carry a few digits less, e.g. 27.7 of 32 for an eccentric orbit):*)
(*with significance arithmetic the tracked precision of the kappa coefficients of the horizon series falls by ~1.5 digits*)
(*per term in Kerr, although their values stay correct, so that beyond ~20 terms the sums were wrong.*)


KappaUpBC[l_,m_,a_,\[Omega]_,\[Lambda]_]:=KappaUpBC[l,m,a,\[Omega],\[Lambda],(l+1/2)/Abs[\[Omega]]];
KappaInBC[l_,m_,a_,\[Omega]_,\[Lambda]_]:=KappaInBC[l,m,a,\[Omega],\[Lambda],Sqrt[1-a^2]/4];
KappaUpBC[l_,m_,a_,\[Omega]_,\[Lambda]_,firstguess_]:=With[{wp = seriesPrecision[a, \[Omega], \[Lambda]]}, fixedPrecision[kappaUpSeries[l,m,a,\[Omega],\[Lambda],firstguess,wp], wp]];
KappaInBC[l_,m_,a_,\[Omega]_,\[Lambda]_,firstguess_]:=With[{wp = seriesPrecision[a, \[Omega], \[Lambda]]}, fixedPrecision[kappaInSeries[l,m,a,\[Omega],\[Lambda],firstguess,wp], wp]];

seriesPrecision[x__] := If[MemberQ[Precision /@ {x}, MachinePrecision], MachinePrecision, Max[DeleteCases[Precision /@ {x}, Infinity]]];
SetAttributes[fixedPrecision, HoldFirst];
fixedPrecision[expr_, MachinePrecision] := expr;
fixedPrecision[expr_, wp_] := Block[{$MinPrecision = wp, $MaxPrecision = wp}, expr];


kappaUpSeries[l_,m_,a_,\[Omega]_,\[Lambda]_,firstguess_,wp_]:=Module[{ch,c\[Kappa]2,c\[Kappa]0,\[Beta]up,d\[Beta]up,h\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],dh\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],r\[ScriptCapitalI],rInit,nInit,n,tol,Num\[ScriptCapitalI]Terms,hSumOld,
hSumNew,\[Kappa]2SumOld,\[Kappa]2SumNew,\[Kappa]0SumOld,\[Kappa]0SumNew},
rInit =firstguess;
nInit=10;
  (*Recursion relations: Infinity*)
  (*h*)
ch[0]=1;
ch[i_]/;i<0=0;
	ch[i_]/;i>0:=ch[i]=(-(1/(2 i \[Omega]))(a^4 (-4+i-2 I \[Omega]) (I (-3+i)+2 \[Omega]) ch[-5+i]+2 a^2 (-3+i-2 I \[Omega]) (5 I-2 I i+(-4+a^2) \[Omega]) ch[-4+i]+16 I ch[-3+i]+8 I a^2 ch[-3+i]-16 I i ch[-3+i]-8 I a^2 i ch[-3+i]+4 I i^2 ch[-3+i]+2 I a^2 i^2 ch[-3+i]+I a^2 m^2 ch[-3+i]-I a^2 \[Lambda] ch[-3+i]-32 \[Omega] ch[-3+i]+2 a^2 \[Omega] ch[-3+i]+16 i \[Omega] ch[-3+i]-2 I a^3 m \[Omega] ch[-3+i]-16 I \[Omega]^2 ch[-3+i]+8 I a^2 \[Omega]^2 ch[-3+i]-6 I ch[-2+i]+10 I i ch[-2+i]-4 I i^2 ch[-2+i]+2 I \[Lambda] ch[-2+i]+8 \[Omega] ch[-2+i]-6 a^2 \[Omega] ch[-2+i]-8 i \[Omega] ch[-2+i]+4 a^2 i \[Omega] ch[-2+i]-4 I a^2 \[Omega]^2 ch[-2+i]-I (i-i^2+\[Lambda]-4 I i \[Omega]+2 (2 I+a m-4 \[Omega]) \[Omega]) ch[-1+i]));
  (*\[Kappa]^(2)*)
	c\[Kappa]2[i_]/;i<0=0;
	c\[Kappa]2[1]=0;
	c\[Kappa]2[i_]/;i>-1:= c\[Kappa]2[i]=1/(2 (-1+i) \[Omega]) (-2 (-9 a^4 \[Omega] c\[Kappa]2[-5+i]+2 a^4 i \[Omega] c\[Kappa]2[-5+i]+30 a^2 \[Omega] c\[Kappa]2[-4+i]-4 a^4 \[Omega] c\[Kappa]2[-4+i]-8 a^2 i \[Omega] c\[Kappa]2[-4+i]+a^4 i \[Omega] c\[Kappa]2[-4+i]-24 \[Omega] c\[Kappa]2[-3+i]+a^2 \[Omega] c\[Kappa]2[-3+i]+8 i \[Omega] c\[Kappa]2[-3+i]+8 \[Omega] c\[Kappa]2[-2+i]-5 a^2 \[Omega] c\[Kappa]2[-2+i]-4 i \[Omega] c\[Kappa]2[-2+i]+2 a^2 i \[Omega] c\[Kappa]2[-2+i]+4 \[Omega] c\[Kappa]2[-1+i]-2 i \[Omega] c\[Kappa]2[-1+i])+1/2 I (a^2 ch[-2+i]-2 ch[-1+i]+ch[i]-40 a^4 c\[Kappa]2[-5+i]+18 a^4 i c\[Kappa]2[-5+i]-2 a^4 i^2 c\[Kappa]2[-5+i]+8 a^4 \[Omega]^2 c\[Kappa]2[-5+i]+112 a^2 c\[Kappa]2[-4+i]-60 a^2 i c\[Kappa]2[-4+i]+8 a^2 i^2 c\[Kappa]2[-4+i]-32 a^2 \[Omega]^2 c\[Kappa]2[-4+i]+8 a^4 \[Omega]^2 c\[Kappa]2[-4+i]-72 c\[Kappa]2[-3+i]-36 a^2 c\[Kappa]2[-3+i]+48 i c\[Kappa]2[-3+i]+24 a^2 i c\[Kappa]2[-3+i]-8 i^2 c\[Kappa]2[-3+i]-4 a^2 i^2 c\[Kappa]2[-3+i]-2 a^2 m^2 c\[Kappa]2[-3+i]+2 a^2 \[Lambda] c\[Kappa]2[-3+i]+4 a^3 m \[Omega] c\[Kappa]2[-3+i]+32 \[Omega]^2 c\[Kappa]2[-3+i]-16 a^2 \[Omega]^2 c\[Kappa]2[-3+i]+40 c\[Kappa]2[-2+i]-36 i c\[Kappa]2[-2+i]+8 i^2 c\[Kappa]2[-2+i]-4 \[Lambda] c\[Kappa]2[-2+i]+8 a^2 \[Omega]^2 c\[Kappa]2[-2+i]-4 c\[Kappa]2[-1+i]+6 i c\[Kappa]2[-1+i]-2 i^2 c\[Kappa]2[-1+i]+2 \[Lambda] c\[Kappa]2[-1+i]+4 a m \[Omega] c\[Kappa]2[-1+i]-16 \[Omega]^2 c\[Kappa]2[-1+i]));
  (*\[Kappa]^(0)*)
	c\[Kappa]0[i_]/;i<0=0;
	c\[Kappa]0[i_]/;i>-1:= c\[Kappa]0[i]=1/(4 (1+i) \[Omega]) (-4 (-5 a^4 \[Omega] c\[Kappa]0[-5+i]+2 a^4 i \[Omega] c\[Kappa]0[-5+i]+14 a^2 \[Omega] c\[Kappa]0[-4+i]-2 a^4 \[Omega] c\[Kappa]0[-4+i]-8 a^2 i \[Omega] c\[Kappa]0[-4+i]+a^4 i \[Omega] c\[Kappa]0[-4+i]-8 \[Omega] c\[Kappa]0[-3+i]+a^2 \[Omega] c\[Kappa]0[-3+i]+8 i \[Omega] c\[Kappa]0[-3+i]-a^2 \[Omega] c\[Kappa]0[-2+i]-4 i \[Omega] c\[Kappa]0[-2+i]+2 a^2 i \[Omega] c\[Kappa]0[-2+i]-2 i \[Omega] c\[Kappa]0[-1+i])+I (a^2 ch[-2+i]-2 ch[-1+i]+ch[i]-12 a^4 c\[Kappa]0[-5+i]+10 a^4 i c\[Kappa]0[-5+i]-2 a^4 i^2 c\[Kappa]0[-5+i]+8 a^4 \[Omega]^2 c\[Kappa]0[-5+i]+24 a^2 c\[Kappa]0[-4+i]-28 a^2 i c\[Kappa]0[-4+i]+8 a^2 i^2 c\[Kappa]0[-4+i]-32 a^2 \[Omega]^2 c\[Kappa]0[-4+i]+8 a^4 \[Omega]^2 c\[Kappa]0[-4+i]-8 c\[Kappa]0[-3+i]-4 a^2 c\[Kappa]0[-3+i]+16 i c\[Kappa]0[-3+i]+8 a^2 i c\[Kappa]0[-3+i]-8 i^2 c\[Kappa]0[-3+i]-4 a^2 i^2 c\[Kappa]0[-3+i]-2 a^2 m^2 c\[Kappa]0[-3+i]+2 a^2 \[Lambda] c\[Kappa]0[-3+i]+4 a^3 m \[Omega] c\[Kappa]0[-3+i]+32 \[Omega]^2 c\[Kappa]0[-3+i]-16 a^2 \[Omega]^2 c\[Kappa]0[-3+i]-4 i c\[Kappa]0[-2+i]+8 i^2 c\[Kappa]0[-2+i]-4 \[Lambda] c\[Kappa]0[-2+i]+8 a^2 \[Omega]^2 c\[Kappa]0[-2+i]-2 i c\[Kappa]0[-1+i]-2 i^2 c\[Kappa]0[-1+i]+2 \[Lambda] c\[Kappa]0[-1+i]+4 a m \[Omega] c\[Kappa]0[-1+i]-16 \[Omega]^2 c\[Kappa]0[-1+i]));

(*Evaluate BCs numerically*)
n=nInit;
r\[ScriptCapitalI] = rInit;
tol = 10^(-(wp - 2));
hSumOld = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n-1}];
hSumNew = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n}];
\[Kappa]2SumOld = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n-1}];
\[Kappa]2SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n-1}];
\[Kappa]0SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n}];
While[Abs[1-hSumNew/hSumOld]>tol ||Abs[1-\[Kappa]2SumNew/\[Kappa]2SumOld]>tol||Abs[1-\[Kappa]0SumNew/\[Kappa]0SumOld]>tol,
n+=1;
hSumOld = hSumNew;
hSumNew = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n}];
\[Kappa]2SumOld = \[Kappa]2SumNew;
\[Kappa]2SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = \[Kappa]0SumNew;
\[Kappa]0SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n}];

If[Abs[ch[n]/r\[ScriptCapitalI]^n]>Abs[ch[n-1]/r\[ScriptCapitalI]^(n-1)] || Abs[c\[Kappa]2[n]/r\[ScriptCapitalI]^n]>Abs[c\[Kappa]2[n-1]/r\[ScriptCapitalI]^(n-1)] ||Abs[c\[Kappa]0[n]/r\[ScriptCapitalI]^n]>Abs[c\[Kappa]0[n-1]/r\[ScriptCapitalI]^(n-1)] ,
r\[ScriptCapitalI] = (11/10) r\[ScriptCapitalI];
n = nInit;
hSumOld = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n-1}];
hSumNew = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n}];
\[Kappa]2SumOld = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n-1}];
\[Kappa]2SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n-1}];
\[Kappa]0SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n}];
];

];
   Num\[ScriptCapitalI]Terms=n;
  (*Define Asymptotic Phases*)
 \[Beta]up = E^(I \[Omega] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega]);
 d\[Beta]up = I 2^(1-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(-1+2 I \[Omega]) \[Omega]+I 2^(-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(2 I \[Omega]) \[Omega];
  
  (*Put together asymptotic series*)
  \[Kappa]2\[ScriptCapitalI] =\[Beta]up Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]2\[ScriptCapitalI] =  Sum[c\[Kappa]2[i](\[Beta]up (-i)r\[ScriptCapitalI]^(-i-1)+ d\[Beta]up r\[ScriptCapitalI]^-i),{i,0,Num\[ScriptCapitalI]Terms}];
  \[Kappa]0\[ScriptCapitalI] = \[Beta]up r\[ScriptCapitalI]^-2 Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]0\[ScriptCapitalI] =  Sum[c\[Kappa]0[i](\[Beta]up (-2-i)r\[ScriptCapitalI]^(-i-3)+ d\[Beta]up r\[ScriptCapitalI]^(-i-2)),{i,0,Num\[ScriptCapitalI]Terms}];
  h\[ScriptCapitalI] = 1/r\[ScriptCapitalI] \[Beta]up Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,Num\[ScriptCapitalI]Terms}];
  dh\[ScriptCapitalI]= Sum[(r\[ScriptCapitalI]^(-i-1) d\[Beta]up - (i+1)r\[ScriptCapitalI]^(-i-2) \[Beta]up) ch[i],{i,0,Num\[ScriptCapitalI]Terms}];
   
  <|"h\[ScriptCapitalI]"->h\[ScriptCapitalI],"\[Kappa]2\[ScriptCapitalI]"->\[Kappa]2\[ScriptCapitalI],"\[Kappa]0\[ScriptCapitalI]"->\[Kappa]0\[ScriptCapitalI],"dh\[ScriptCapitalI]"->dh\[ScriptCapitalI],"d\[Kappa]2\[ScriptCapitalI]"->d\[Kappa]2\[ScriptCapitalI],"d\[Kappa]0\[ScriptCapitalI]"->d\[Kappa]0\[ScriptCapitalI] ,"n\[ScriptCapitalI]"->n,"r\[ScriptCapitalI]"->r\[ScriptCapitalI],
   "Coefficients"->{Table[ch[i],{i,0,n}],Table[c\[Kappa]2[i],{i,0,n}],Table[c\[Kappa]0[i],{i,0,n}]}|>
];



kappaInSeries[l_,m_,a_,\[Omega]_,\[Lambda]_,firstguess_,wp_]:=Module[{Num\[ScriptCapitalH]Terms,rp,rm,\[CapitalOmega]p, dh,d\[Kappa]2,d\[Kappa]0,\[Beta]in,d\[Beta]in,h\[ScriptCapitalH],\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],dh\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Delta]Init,r\[ScriptCapitalH],nInit,n,\[Delta],tol,hSumOld,hSumNew,\[Kappa]2SumOld,\[Kappa]2SumNew,\[Kappa]0SumOld,\[Kappa]0SumNew},
	rp = 1+Sqrt[1-a^2];
	rm = 1-Sqrt[1-a^2];
	\[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
	
\[Delta]Init =SetPrecision[firstguess,wp];
nInit=10;
	(*Recursion relations: Horizon*)
  (*h*)
	dh[i_]/;i<0=0;
	dh[0]=1;
	dh[i_]/;i>0:=dh[i]=-((I (-4 (-1+a^2) \[Omega]^2 dh[-4+i]-16 (-1+a^2) (1+Sqrt[1-a^2]) \[Omega]^2 dh[-3+i]-((a m-2 (1+Sqrt[1-a^2]) \[Omega])^2+2 I Sqrt[1-a^2] (-3+2 i) (-a m+2 (1+Sqrt[1-a^2]) \[Omega])-4 (1-a^2) (2+(-3+i) i-\[Lambda]-2 a m \[Omega]+4 (3-a^2+3 Sqrt[1-a^2]) \[Omega]^2)) dh[-2+i]-4 I Sqrt[1-a^2] (2 I+4 I i^2+a Sqrt[1-a^2] (3-4 i) m-2 I \[Lambda]-6 \[Omega]-6 Sqrt[1-a^2] \[Omega]+4 I a^3 m \[Omega]+8 I \[Omega]^2+8 I Sqrt[1-a^2] \[Omega]^2+i (-6 I+8 (1+Sqrt[1-a^2]) \[Omega])+a^2 (-2 I-4 I i^2-I m^2+2 I \[Lambda]+i (6 I-8 \[Omega])+6 \[Omega]-12 I \[Omega]^2-8 I Sqrt[1-a^2] \[Omega]^2)) dh[-1+i]))/(8 (1-a^2)^(3/2) i (2 I Sqrt[1-a^2] i-2 a m+4 (1+Sqrt[1-a^2]) \[Omega])));
  (*\[Kappa]^(2)*)
	d\[Kappa]2[i_]/;i<0=0;
	d\[Kappa]2[i_]/;i>-1:= d\[Kappa]2[i]=-((2 (-1+a^2) dh[-3+i]+4 (-1+a^2) (1+2 Sqrt[1-a^2]) dh[-2+i]-12 dh[-1+i]+22 a^2 dh[-1+i]-10 a^4 dh[-1+i]-12 Sqrt[1-a^2] dh[-1+i]+12 a^2 Sqrt[1-a^2] dh[-1+i]-8 dh[i]+16 a^2 dh[i]-8 a^4 dh[i]-8 Sqrt[1-a^2] dh[i]+12 a^2 Sqrt[1-a^2] dh[i]-4 a^4 Sqrt[1-a^2] dh[i]+4 \[Omega]^2 d\[Kappa]2[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]2[-4+i]+16 \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]2[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-4 i d\[Kappa]2[-2+i]+4 a^2 i d\[Kappa]2[-2+i]+4 i^2 d\[Kappa]2[-2+i]-4 a^2 i^2 d\[Kappa]2[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]2[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]2[-2+i]-a^2 m^2 d\[Kappa]2[-2+i]-4 \[Lambda] d\[Kappa]2[-2+i]+4 a^2 \[Lambda] d\[Kappa]2[-2+i]+4 I \[Omega] d\[Kappa]2[-2+i]-4 I a^2 \[Omega] d\[Kappa]2[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-2+i]-8 I i \[Omega] d\[Kappa]2[-2+i]+8 I a^2 i \[Omega] d\[Kappa]2[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-2+i]-4 a m \[Omega] d\[Kappa]2[-2+i]+8 a^3 m \[Omega] d\[Kappa]2[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-2+i]+40 \[Omega]^2 d\[Kappa]2[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]2[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]2[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]2[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]2[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]+4 I a m d\[Kappa]2[-1+i]-4 I a^3 m d\[Kappa]2[-1+i]+16 I a i m d\[Kappa]2[-1+i]-16 I a^3 i m d\[Kappa]2[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]2[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]-8 I \[Omega] d\[Kappa]2[-1+i]+8 I a^2 \[Omega] d\[Kappa]2[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]-32 I i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 i \[Omega] d\[Kappa]2[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-1+i]+32 \[Omega]^2 d\[Kappa]2[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]2[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]2[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*\[Kappa]^(0)*)
	d\[Kappa]0[i_]/;i<0=0;
	d\[Kappa]0[i_]/;i>-1:=d\[Kappa]0[i]= -((2 (-1+a^2) dh[-1+i]-4 (1-a^2)^(3/2) dh[i]+4 \[Omega]^2 d\[Kappa]0[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]0[-4+i]+16 \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]0[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-4 i d\[Kappa]0[-2+i]+4 a^2 i d\[Kappa]0[-2+i]+4 i^2 d\[Kappa]0[-2+i]-4 a^2 i^2 d\[Kappa]0[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]0[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]0[-2+i]-a^2 m^2 d\[Kappa]0[-2+i]-4 \[Lambda] d\[Kappa]0[-2+i]+4 a^2 \[Lambda] d\[Kappa]0[-2+i]+4 I \[Omega] d\[Kappa]0[-2+i]-4 I a^2 \[Omega] d\[Kappa]0[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-2+i]-8 I i \[Omega] d\[Kappa]0[-2+i]+8 I a^2 i \[Omega] d\[Kappa]0[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-2+i]-4 a m \[Omega] d\[Kappa]0[-2+i]+8 a^3 m \[Omega] d\[Kappa]0[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-2+i]+40 \[Omega]^2 d\[Kappa]0[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]0[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]0[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]0[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]0[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]+4 I a m d\[Kappa]0[-1+i]-4 I a^3 m d\[Kappa]0[-1+i]+16 I a i m d\[Kappa]0[-1+i]-16 I a^3 i m d\[Kappa]0[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]0[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]-8 I \[Omega] d\[Kappa]0[-1+i]+8 I a^2 \[Omega] d\[Kappa]0[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]-32 I i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 i \[Omega] d\[Kappa]0[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-1+i]+32 \[Omega]^2 d\[Kappa]0[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]0[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]0[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  
n=nInit;
\[Delta] = \[Delta]Init;
tol = 10^(-(wp - 2));
hSumOld = Sum[\[Delta]^i dh[i],{i,0,n-1}];
hSumNew = Sum[\[Delta]^i dh[i],{i,0,n}];
\[Kappa]2SumOld = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n-1}];
\[Kappa]2SumNew = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n-1}];
\[Kappa]0SumNew = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n}];
While[Abs[1-hSumNew/hSumOld]>tol ||Abs[1-\[Kappa]2SumNew/\[Kappa]2SumOld]>tol||Abs[1-\[Kappa]0SumNew/\[Kappa]0SumOld]>tol,
(*Print[{n,\[Delta]}];*)
n+=1;
hSumOld = hSumNew;
hSumNew =Sum[\[Delta]^i dh[i],{i,0,n}];
\[Kappa]2SumOld = \[Kappa]2SumNew;
\[Kappa]2SumNew = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = \[Kappa]0SumNew;
\[Kappa]0SumNew = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n}];

If[Abs[dh[n]\[Delta]/(dh[n-1])]>1 || Abs[d\[Kappa]2[n]\[Delta]/(d\[Kappa]2[n-1])]>1  ||Abs[d\[Kappa]0[n]\[Delta]/(d\[Kappa]0[n-1])]>1  ,
\[Delta] = (9/10) \[Delta];
n = nInit;
hSumOld = Sum[\[Delta]^i dh[i],{i,0,n-1}];
hSumNew = Sum[\[Delta]^i dh[i],{i,0,n}];
\[Kappa]2SumOld = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n-1}];
\[Kappa]2SumNew = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n-1}];
\[Kappa]0SumNew = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n}];
];

];
   Num\[ScriptCapitalH]Terms=n;
  (*Define Asymptotic Phases*)
  
  \[Beta]in = \[Delta]^(-((2I rp \[CapitalOmega]p)/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p)/(rp-rm)) 2^(2 I \[CapitalOmega]p) E^(- I \[CapitalOmega]p rp);
  d\[Beta]in = -I 2^(1+2 I \[CapitalOmega]p) E^(-I rp \[CapitalOmega]p) \[Delta]^(-1-(2 I rp \[CapitalOmega]p)/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p)/(-rm+rp)) \[CapitalOmega]p;
  
  \[Kappa]2\[ScriptCapitalH] = \[Beta]in Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]2\[ScriptCapitalH] =  Sum[d\[Kappa]2[i](\[Beta]in (i+1) \[Delta]^i+d\[Beta]in \[Delta]^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  \[Kappa]0\[ScriptCapitalH] = \[Beta]in Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]0\[ScriptCapitalH] = Sum[d\[Kappa]0[i](\[Beta]in (i+1)\[Delta]^i+d\[Beta]in \[Delta]^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  h\[ScriptCapitalH] = \[Beta]in Sum[\[Delta]^i dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  dh\[ScriptCapitalH] = Sum[(\[Delta]^i d\[Beta]in + \[Beta]in i \[Delta]^(i-1)) dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  
  <|"h\[ScriptCapitalH]"->h\[ScriptCapitalH],"\[Kappa]2\[ScriptCapitalH]"->\[Kappa]2\[ScriptCapitalH],"\[Kappa]0\[ScriptCapitalH]"->\[Kappa]0\[ScriptCapitalH],"dh\[ScriptCapitalH]"->dh\[ScriptCapitalH],"d\[Kappa]2\[ScriptCapitalH]"->d\[Kappa]2\[ScriptCapitalH],"d\[Kappa]0\[ScriptCapitalH]"->d\[Kappa]0\[ScriptCapitalH] ,"r\[ScriptCapitalH]"->rp+\[Delta],"n\[ScriptCapitalH]"->Num\[ScriptCapitalH]Terms|>
];


(* ::Section:: *)
(*Source convolution*)


(* Invariant Wronskian: W = \[CapitalDelta]^(s+1)(Rup'[r] Rin[r] - Rin'[r] Rup[r]) *) 
wronskian[RIn_] := Module[{W, l, m, a, \[Omega]},  
  {l, m, a, \[Omega]} = RIn/@{"l", "m", "a", "\[Omega]"};
  If[RIn["Method"] === {"Static"},
    If[a m == 0,
      W = -(2l+1) RIn["Amplitudes"]["\[ScriptCapitalI]"];,
      W = -(2l+1) RIn["Amplitudes"]["\[ScriptCapitalI]+"];
    ],
    W = 2 I \[Omega] RIn["Amplitudes"]["Incidence"];
  ];
  
  W
];


ConvolveKappaSource[s_Integer, l_Integer, m_Integer, n_Integer, k_Integer, R_, S_, orbit_] :=
 Module[{e, x},
  {e, x} = {orbit["e"], orbit["Inclination"]};

  Which[
  {e, Abs[x]} == {0, 1},
    Return[ConvolveKappaSourcePointParticleCircular[s, R, S, orbit]],
  e == 0,
    Return[ConvolveKappaSourcePointParticleSpherical[s, k, R, S, orbit]],
  Abs[x] == 1,
    Return[ConvolveKappaSourcePointParticleEccentric[s, n, R, S, orbit]];,
  True,
    Return[ConvolveKappaSourcePointParticleGeneric[s, n, k, R, S, orbit]];
  ];
]


(* ::Subsection:: *)
(*circular orbit*)


ConvolveKappaSourcePointParticleCircular[0, R_, SH_, orbit_] :=
 Module[{a, p, r0, \[Theta]0, \[Omega], m, \[CapitalUpsilon]t, RIn, RUp, S, W, \[Alpha], ZIn, ZUp},
  a  = orbit["a"];
  p = orbit["p"];

  \[CapitalUpsilon]t = orbit["Frequencies"]["\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)"];

  r0 = p;
  \[Theta]0 = \[Pi]/2;

  \[Omega] = R["In"]["\[Omega]"];
  m = R["In"]["m"];

  W = wronskian[R["In"]];

  RIn = R["In"][r0];
  RUp = R["Up"][r0];
  S = SH[\[Pi]/2,0];

  \[Alpha] = -4 \[Pi] r0^2  S;
	
  ZIn = 4 \[Alpha] RUp/W/\[CapitalUpsilon]t;
  ZUp = 4 \[Alpha] RIn/W/\[CapitalUpsilon]t;

  Clear[a, p, \[Theta]0, \[Omega], m,  \[Alpha]];

  <| "\[ScriptCapitalI]" -> ZUp, "\[ScriptCapitalH]" -> ZIn ,"I1Up"->-16 \[Pi] r0^2 RIn/W/\[CapitalUpsilon]t,"I1In"->-16 \[Pi] r0^2 RUp/W/\[CapitalUpsilon]t,"I2"->S,"I3Up"->0,"I3In"->0,"I4"->0|>
]


(* ::Subsection::Closed:: *)
(*spherical orbit*)


ConvolveKappaSourcePointParticleSpherical[0, k_Integer, R_, SH_, orbit_] :=
 Module[{a, p, r0, \[Theta]pi, \[Theta]q, qt0, qr0, q\[Theta]0, q\[Phi]0, \[Xi], W, RIn, RUp, \[Alpha]1In, \[Alpha]1Up, \[Alpha]2, \[Alpha]3In, \[Alpha]3Up, \[Alpha]4, l, m, \[Omega], \[CapitalUpsilon]t, \[CapitalUpsilon]\[Theta], \[CapitalDelta]t\[Theta], \[CapitalDelta]\[Phi]\[Theta], II1In, II1Up, II2, II3In, II3Up, II4, wp12, wp34, ZIn, ZUp},
  a  = orbit["a"];
  p = orbit["p"];
  \[Theta]pi = orbit["Trajectory"][[3]];

  {\[CapitalUpsilon]t, \[CapitalUpsilon]\[Theta]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)", "\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)"} /. orbit["Frequencies"];
  {\[CapitalDelta]t\[Theta], \[CapitalDelta]\[Phi]\[Theta]} = {"\[CapitalDelta]t\[Theta]", "\[CapitalDelta]\[Phi]\[Theta]"} /. orbit["TrajectoryDeltas"];
  {qt0, qr0, q\[Theta]0, q\[Phi]0} = orbit["InitialPhases"];
 
  r0 = p;
  \[Theta]q[q\[Theta]_]:=\[Theta]pi[(q\[Theta]-q\[Theta]0)/\[CapitalUpsilon]\[Theta]];

  \[Omega] = R["In"]["\[Omega]"];
  l = R["In"]["l"];
  m = R["In"]["m"];

  If[a!=0,
    If[MatchQ[l+m+k,_?OddQ], Return[<| "\[ScriptCapitalI]" -> 0, "\[ScriptCapitalH]" -> 0 |>]],
    If[MatchQ[l+m+k,_?OddQ]||(Abs[m+k]>l), Return[<| "\[ScriptCapitalI]" -> 0, "\[ScriptCapitalH]" -> 0 |>]];
  ];

  W = wronskian[R["In"]];

  RIn = R["In"][r0];
  RUp = R["Up"][r0];

  II2[q\[Theta]_] := -8 Pi SH[\[Theta]q[q\[Theta]], 0] Cos[(\[Omega] \[CapitalDelta]t\[Theta][q\[Theta]] - m \[CapitalDelta]\[Phi]\[Theta][q\[Theta]] + k q\[Theta])];
  wp12 = Precision[II2[0]];
  \[Alpha]1In = r0^2 RIn;
  \[Alpha]1Up = r0^2 RUp;
  \[Alpha]2 = 1/(2\[Pi]) Quiet[NIntegrate[II2[q\[Theta]], {q\[Theta],0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wp12], NIntegrate::precw];

  If[a == 0,
    \[Alpha]3In = \[Alpha]3Up = \[Alpha]4 = 0;,
    II4[q\[Theta]_] := -8 Pi a^2 Cos[\[Theta]q[q\[Theta]]]^2 SH[\[Theta]q[q\[Theta]], 0] Cos[(\[Omega] \[CapitalDelta]t\[Theta][q\[Theta]] - m \[CapitalDelta]\[Phi]\[Theta][q\[Theta]] + k q\[Theta])];
    wp34 = Precision[{II3In[0], II3Up[0], II4[0]}];
    \[Alpha]3In = RIn;
    \[Alpha]3Up = RUp;
    \[Alpha]4 = 1/(2\[Pi]) Quiet[NIntegrate[II4[q\[Theta]], {q\[Theta],0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wp34], NIntegrate::precw];
  ];

  \[Xi] = m(\[CapitalDelta]\[Phi]\[Theta][q\[Theta]0]-q\[Phi]0) - \[Omega](\[CapitalDelta]t\[Theta][q\[Theta]0]-qt0) - k q\[Theta]0 ;

  ZIn = 4(\[Alpha]1Up*\[Alpha]2 + \[Alpha]3Up*\[Alpha]4)/W/\[CapitalUpsilon]t Exp[I \[Xi]];
  ZUp = 4(\[Alpha]1In*\[Alpha]2 + \[Alpha]3In*\[Alpha]4)/W/\[CapitalUpsilon]t Exp[I \[Xi]];

  Clear[a, p, r0, \[Theta]pi, \[Theta]q, qt0, qr0, q\[Theta]0, q\[Phi]0, RIn, RUp, l, m, \[Omega],  \[CapitalUpsilon]\[Theta], \[CapitalDelta]t\[Theta], \[CapitalDelta]\[Phi]\[Theta], wp12, wp34];
  Remove[II1In, II1Up, II2, II3In, II3Up, II4];
  <| "\[ScriptCapitalI]" -> ZUp, "\[ScriptCapitalH]" -> ZIn ,"I1Up"->4 \[Alpha]1In/W/\[CapitalUpsilon]t Exp[I \[Xi]],"I1In"->4 \[Alpha]1Up/W/\[CapitalUpsilon]t Exp[I \[Xi]],"I2"->\[Alpha]2,"I3Up"->4 \[Alpha]3In/W/\[CapitalUpsilon]t Exp[I \[Xi]],"I3In"->4 \[Alpha]3Up/W/\[CapitalUpsilon]t Exp[I \[Xi]],"I4"->\[Alpha]4 |>
]


(* ::Subsection::Closed:: *)
(*eccentric orbit*)


ConvolveKappaSourcePointParticleEccentric[0, n_Integer, R_, S_, orbit_] :=
 Module[{a, p, rpi, rq, \[Theta]0, qt0, qr0, q\[Theta]0, q\[Phi]0, \[Xi], W, \[Alpha]1In, \[Alpha]1Up, S0, m, \[Omega], \[CapitalUpsilon]t, \[CapitalUpsilon]r, \[CapitalDelta]tr, \[CapitalDelta]\[Phi]r, II1In, II1Up, wpIn, wpUp, ZIn, ZUp},
  a = orbit["a"];
  p = orbit["p"];
  rpi = orbit["Trajectory"][[2]];

  {\[CapitalUpsilon]t, \[CapitalUpsilon]r} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)"} /. orbit["Frequencies"];
  {\[CapitalDelta]tr, \[CapitalDelta]\[Phi]r} = {"\[CapitalDelta]tr", "\[CapitalDelta]\[Phi]r"} /. orbit["TrajectoryDeltas"];
  {qt0, qr0, q\[Theta]0, q\[Phi]0} = orbit["InitialPhases"];

  rq[qr_]:=rpi[(qr-qr0)/\[CapitalUpsilon]r];
  \[Theta]0 = Pi/2;

  \[Omega] = R["In"]["\[Omega]"];
  m = R["In"]["m"];

  W = wronskian[R["In"]];

  S0 = S[\[Theta]0, 0];
  
  II1In[qr_] := -8 Pi(rq[qr]^2+a^2 Cos[\[Theta]0]^2) R["In"][rq[qr]] Cos[(\[Omega] \[CapitalDelta]tr[qr] - m \[CapitalDelta]\[Phi]r[qr] + n qr)];
  II1Up[qr_] := -8 Pi(rq[qr]^2+a^2 Cos[\[Theta]0]^2) R["Up"][rq[qr]] Cos[(\[Omega] \[CapitalDelta]tr[qr] - m \[CapitalDelta]\[Phi]r[qr] + n qr)];

  wpIn = Precision[II1In[0]];
  wpUp = Precision[II1Up[0]];
	
  \[Alpha]1In = 1/(2\[Pi]) Quiet[NIntegrate[II1In[qr], {qr,0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wpIn,MaxRecursion->15], NIntegrate::precw];
  \[Alpha]1Up = 1/(2\[Pi]) Quiet[NIntegrate[II1Up[qr], {qr,0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wpUp,MaxRecursion->15], NIntegrate::precw];

  \[Xi] = m(\[CapitalDelta]\[Phi]r[qr0]-q\[Phi]0) - \[Omega](\[CapitalDelta]tr[qr0]-qt0) - n qr0;

  ZIn = 4 \[Alpha]1Up S0/W/\[CapitalUpsilon]t Exp[I \[Xi]];
  ZUp = 4 \[Alpha]1In S0/W/\[CapitalUpsilon]t Exp[I \[Xi]];

  Clear[a, p, rpi, rq, \[Theta]0, qt0, qr0, q\[Theta]0, q\[Phi]0,  m, \[Omega], \[CapitalUpsilon]r, \[CapitalDelta]tr, \[CapitalDelta]\[Phi]r, II1In, II1Up, wpIn, wpUp];
  <| "\[ScriptCapitalI]" -> ZUp, "\[ScriptCapitalH]" -> ZIn ,"I1Up"-> 4 \[Alpha]1In/W/\[CapitalUpsilon]t Exp[I \[Xi]],"I1In"->4 \[Alpha]1Up/W/\[CapitalUpsilon]t Exp[I \[Xi]],"I2"->S0,"I3Up"->0,"I3In"->0,"I4"->0|>
]


(* ::Subsection::Closed:: *)
(*generic orbit*)


ConvolveKappaSourcePointParticleGeneric[0, n_Integer, k_Integer, R_, SH_, orbit_] :=
Module[{a, p, rpi, \[Theta]pi, rq, \[Theta]q, qt0, qr0, q\[Theta]0, q\[Phi]0, \[Xi], W, \[Alpha]1In, \[Alpha]1Up, \[Alpha]2, \[Alpha]3In, \[Alpha]3Up, \[Alpha]4, m, \[Omega], \[CapitalUpsilon]t, \[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalDelta]tr, \[CapitalDelta]t\[Theta], \[CapitalDelta]\[Phi]r, \[CapitalDelta]\[Phi]\[Theta], II1In, II1Up, II2, II3In, II3Up, II4, wp12, wp34, ZIn, ZUp},
  a = orbit["a"];
  p = orbit["p"];
  {rpi, \[Theta]pi} = orbit["Trajectory"][[2;;3]];

  {\[CapitalUpsilon]t, \[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)"} /. orbit["Frequencies"];
  {\[CapitalDelta]tr, \[CapitalDelta]t\[Theta], \[CapitalDelta]\[Phi]r, \[CapitalDelta]\[Phi]\[Theta]} = {"\[CapitalDelta]tr", "\[CapitalDelta]t\[Theta]", "\[CapitalDelta]\[Phi]r", "\[CapitalDelta]\[Phi]\[Theta]"} /. orbit["TrajectoryDeltas"];
  {qt0, qr0, q\[Theta]0, q\[Phi]0} = orbit["InitialPhases"];

  rq[qr_]:=rpi[(qr-qr0)/\[CapitalUpsilon]r];
  \[Theta]q[q\[Theta]_]:=\[Theta]pi[(q\[Theta]-q\[Theta]0)/\[CapitalUpsilon]\[Theta]];

  \[Omega] = R["In"]["\[Omega]"];
  m = R["In"]["m"];

  W = wronskian[R["In"]];

  II1In[qr_] := 2 rq[qr]^2 R["In"][rq[qr]] Cos[(\[Omega] \[CapitalDelta]tr[qr] - m \[CapitalDelta]\[Phi]r[qr] + n qr)];
  II1Up[qr_] := 2 rq[qr]^2 R["Up"][rq[qr]] Cos[(\[Omega] \[CapitalDelta]tr[qr] - m \[CapitalDelta]\[Phi]r[qr] + n qr)];
  II2[q\[Theta]_] := -8 Pi SH[\[Theta]q[q\[Theta]], 0] Cos[(\[Omega] \[CapitalDelta]t\[Theta][q\[Theta]] - m \[CapitalDelta]\[Phi]\[Theta][q\[Theta]] + k q\[Theta])];
  wp12 = Precision[{II1In[0], II1Up[0], II2[0]}];
  \[Alpha]1In = 1/(2\[Pi]) Quiet[NIntegrate[II1In[qr], {qr,0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wp12], NIntegrate::precw];
  \[Alpha]1Up = 1/(2\[Pi]) Quiet[NIntegrate[II1Up[qr], {qr,0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wp12], NIntegrate::precw];
  \[Alpha]2 = 1/(2\[Pi]) Quiet[NIntegrate[II2[q\[Theta]], {q\[Theta],0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wp12], NIntegrate::precw];

  If[a == 0,
    \[Alpha]3In = \[Alpha]3Up = \[Alpha]4 = 0;,
    II3In[qr_] := 2 R["In"][rq[qr]] Cos[(\[Omega] \[CapitalDelta]tr[qr] - m \[CapitalDelta]\[Phi]r[qr] + n qr)];
    II3Up[qr_] := 2 R["Up"][rq[qr]] Cos[(\[Omega] \[CapitalDelta]tr[qr] - m \[CapitalDelta]\[Phi]r[qr] + n qr)];
    II4[q\[Theta]_] := -8 Pi a^2 Cos[\[Theta]q[q\[Theta]]]^2 SH[\[Theta]q[q\[Theta]], 0] Cos[(\[Omega] \[CapitalDelta]t\[Theta][q\[Theta]] - m \[CapitalDelta]\[Phi]\[Theta][q\[Theta]] + k q\[Theta])];
    wp34 = Precision[{II3In[0], II3Up[0], II4[0]}];
    \[Alpha]3In = 1/(2\[Pi]) Quiet[NIntegrate[II3In[qr], {qr,0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wp34], NIntegrate::precw];
    \[Alpha]3Up = 1/(2\[Pi]) Quiet[NIntegrate[II3Up[qr], {qr,0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wp34], NIntegrate::precw];
    \[Alpha]4 = 1/(2\[Pi]) Quiet[NIntegrate[II4[q\[Theta]], {q\[Theta],0,\[Pi]}, Method -> {"Trapezoidal", "SymbolicProcessing"->0}, WorkingPrecision -> wp34], NIntegrate::precw];
  ];

  \[Xi] = m(\[CapitalDelta]\[Phi]r[qr0]+\[CapitalDelta]\[Phi]\[Theta][q\[Theta]0]-q\[Phi]0) - \[Omega](\[CapitalDelta]tr[qr0]+\[CapitalDelta]t\[Theta][q\[Theta]0]-qt0) - k q\[Theta]0 - n qr0;

  ZIn = 4(\[Alpha]1Up*\[Alpha]2 + \[Alpha]3Up*\[Alpha]4)/W/\[CapitalUpsilon]t Exp[I \[Xi]];
  ZUp = 4(\[Alpha]1In*\[Alpha]2 + \[Alpha]3In*\[Alpha]4)/W/\[CapitalUpsilon]t Exp[I \[Xi]];

  Clear[a, p, rpi, \[Theta]pi, rq, \[Theta]q, qt0, qr0, q\[Theta]0, q\[Phi]0, m, \[Omega], \[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalDelta]tr, \[CapitalDelta]t\[Theta], \[CapitalDelta]\[Phi]r, \[CapitalDelta]\[Phi]\[Theta], II1In, II1Up, II2, II3In, II3Up, II4, wp12, wp34];
  Remove[II1In, II1Up, II2, II3In, II3Up, II4];
  <| "\[ScriptCapitalI]" -> ZUp, "\[ScriptCapitalH]" -> ZIn, "I1Up"-> 4 \[Alpha]1In/W/\[CapitalUpsilon]t Exp[I \[Xi]],"I1In"-> 4 \[Alpha]1Up/W/\[CapitalUpsilon]t Exp[I \[Xi]], "I2"->\[Alpha]2, "I3Up"-> 4 \[Alpha]3In/W/\[CapitalUpsilon]t Exp[I \[Xi]],"I3In"-> 4 \[Alpha]3Up/W/\[CapitalUpsilon]t Exp[I \[Xi]], "I4"->\[Alpha]4 |>
]

(* ::Section:: *)
(*MST boundary data*)


(* ::Text:: *)
(*kappa_p = (d_mu2 + a^2 gamma d_lambda) h at mu2 = 0 solves R kappa_p = (r^2 + a^2 gamma) h (see MassiveMST.wl). The*)
(*normalisations below reproduce those of the series boundary data exactly:*)
(*  In:  h = c Rhat_in,  kappa = (c/2)(d_mu2 + a^2 gamma d_lambda) Rhat_in, with Rhat_in of unit leading coefficient at the*)
(*       horizon and c the constant that turns this into dh[0] = 1 times beta_in;*)
(*  Up:  h = Rhat_up (unit coefficient of e^{i w r}(r/2)^{2 i w}/r, i.e. ch[0] = 1),*)
(*       kappa = (1/2)(d_mu2 + a^2 gamma d_lambda) Rhat_up + i d1/(4 w) Rhat_up; the last term reproduces cKappa2[1] = 0,*)
(*       with d1 the first 1/r coefficient of h.*)
(*Returns functions r -> {{h, h'}, {kappa, kappa'}}, memoised in r.*)


kappaMSTFunctions[l_, m_, a_, \[Omega]_, \[Lambda]_, \[Gamma]_, wp_] :=
 Module[{pd, jIn, jUp, cIn, d1, fIn, fUp, Op},
  pd = MassiveMSTParticularData[l, m, a, \[Omega], \[Lambda], 0, WorkingPrecision -> wp];
  jIn = MassiveMSTRadialJet[pd, "In", "Horizon"];
  jUp = MassiveMSTRadialJet[pd, "Up", "Infinity"];
  Op = \[Omega] - (a m)/(2 rp[a]);
  cIn = (rp[a]-rm[a])^((2 I rm[a] Op)/(rp[a]-rm[a])) 2^(2 I Op) E^(-I Op rp[a]) (2 Sqrt[1-a^2])^(-I (2\[Omega] + (2\[Omega]-m a)/Sqrt[1-a^2])/2);
  d1 = I/(2 \[Omega]) (\[Lambda] + 2 (a m - 4 \[Omega]) \[Omega]);
  fIn[r_?NumericQ] := fIn[r] = With[{j = jIn[r]}, {cIn j[[1]], cIn/2 (j[[2]] + a^2 \[Gamma] j[[3]])}];
  fUp[r_?NumericQ] := fUp[r] = With[{j = jUp[r]}, {j[[1]], (j[[2]] + a^2 \[Gamma] j[[3]])/2 + I d1/(4 \[Omega]) j[[1]]}];
  <|"In" -> fIn, "Up" -> fUp|>
 ];

(* component {i, j} of the MST functions as a function of r (or a list of r) *)
mstComponent[f_, i_, j_] := Function[r, If[ListQ[r], f[#][[i, j]] & /@ r, f[r][[i, j]]]];

(* {{h, h'}, {kappa, kappa'}} from MST at r0, or $Failed if the evaluation fails or carries fewer than thr digits: the
   goal of the numerical integration, two digits below the precision of the input, where that is the smallest of prec
   and the precisions of omega, lambda and gamma (the MST data cannot carry more digits than these, e.g. 26.4 for gamma
   of an eccentric orbit at 32 digits) *)
mstBoundaryData[f_, r0_, thr_] := Module[{v = Quiet[Check[f[r0], $Failed]]},
  If[v === $Failed || !AllTrue[Flatten[v], NumericQ] || Min[Precision /@ Flatten[v]] < thr, $Failed, v]];

(* {{h, h'}, {kappa, kappa'}} at r from the large-r series with the coefficients of a KappaUpBC result, for r beyond
   the radius where that series converged (its terms only get smaller there) *)
kappaUpSeriesValues[{ch_, c2_, c0_}, a_, \[Gamma]_, \[Omega]_, r_] := Module[{i = Range[0, Length[ch] - 1], \[Beta], d\[Beta], pw},
  \[Beta] = E^(I \[Omega] r) (r/2)^(2 I \[Omega]); d\[Beta] = \[Beta] (I \[Omega] + 2 I \[Omega]/r); pw = r^-i;
  {{\[Beta]/r ch . pw, ch . (pw (d\[Beta]/r - (i + 1) \[Beta]/r^2))},
   {\[Beta] c2 . pw + a^2 \[Gamma] \[Beta]/r^2 c0 . pw, c2 . (pw (d\[Beta] - i \[Beta]/r)) + a^2 \[Gamma] c0 . (pw (d\[Beta]/r^2 - (i + 2) \[Beta]/r^3))}}];

(* {r0, {h, h'}, {kappa, kappa'}} from the asymptotic series (near the horizon for "In", at large r for "Up") *)
seriesBoundaryData["In", l_, m_, a_, \[Omega]_, \[Lambda]_, \[Gamma]_] := With[{bc = KappaInBC[l, m, a, \[Omega], \[Lambda]]},
  {bc["r\[ScriptCapitalH]"], {bc["h\[ScriptCapitalH]"], bc["dh\[ScriptCapitalH]"]},
   {bc["\[Kappa]2\[ScriptCapitalH]"] + a^2 \[Gamma] bc["\[Kappa]0\[ScriptCapitalH]"], bc["d\[Kappa]2\[ScriptCapitalH]"] + a^2 \[Gamma] bc["d\[Kappa]0\[ScriptCapitalH]"]}}];
seriesBoundaryData["Up", l_, m_, a_, \[Omega]_, \[Lambda]_, \[Gamma]_] := With[{bc = KappaUpBC[l, m, a, \[Omega], \[Lambda]]},
  {bc["r\[ScriptCapitalI]"], {bc["h\[ScriptCapitalI]"], bc["dh\[ScriptCapitalI]"]},
   {bc["\[Kappa]2\[ScriptCapitalI]"] + a^2 \[Gamma] bc["\[Kappa]0\[ScriptCapitalI]"], bc["d\[Kappa]2\[ScriptCapitalI]"] + a^2 \[Gamma] bc["d\[Kappa]0\[ScriptCapitalI]"]}}];


(* ::Section:: *)
(*Numerical integration*)


(* ::Text:: *)
(*kappa = e^{-/+ i w r* + i m phiReg} P and h = r^-1 e^{-/+ i w r* + i m phiReg} Q (upper sign In, lower sign Up). P and Q*)
(*satisfy the systems below (R kappa = (1/2)(r^2 + a^2 gamma) h, R h = 0). Without the r^-1 on kappa (the P equations are*)
(*those of r P in the earlier version, where kappa carried r^-1 like h) the integration is ~10% faster.*)


odeSystem["In"][P_, Q_, r_, a_, m_, \[Omega]_, \[Lambda]_, \[Gamma]_] := {2 r (a^2+(-2+r) r) Derivative[2][P][r]+4 r (-1+I a m+r-I a^2 \[Omega]-I r^2 \[Omega]) Derivative[1][P][r]-2 r (\[Lambda]+2 I r \[Omega]) P[r]-(r^2+a^2 \[Gamma]) Q[r]==0,1/r^6 Q[r] ((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (I a^3+I a (-2+r) r) \[Omega])+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0};
odeSystem["Up"][P_, Q_, r_, a_, m_, \[Omega]_, \[Lambda]_, \[Gamma]_] := {2 r (a^2+(-2+r) r)^2 Derivative[2][P][r]+4 r (a^2+(-2+r) r) (-1+I a m+r+I a^2 \[Omega]+I r^2 \[Omega]) Derivative[1][P][r]-2 r (4 a^3 m \[Omega]+4 a m r^2 \[Omega]+(a^2+(-2+r) r) (\[Lambda]-2 I r \[Omega])) P[r]-(a^2+(-2+r) r) (r^2+a^2 \[Gamma]) Q[r]==0,1/r^6 (((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (-I a^3-2 a^2 m r-I a (-2+r) r-2 m r^3) \[Omega]) Q[r]+2 I r (a^2+(-2+r) r) (a m r+a^2 (I+r \[Omega])+r (-I+r^2 \[Omega])) Derivative[1][Q][r]+r^2 (a^2+(-2+r) r)^2 Derivative[2][Q][r])==0};

(* {f, f'} -> {F, F'} with F = r^k e^{sg i w r* - i m phiReg} f, sg = +1 (In) or -1 (Up), k = 1 (h) or 0 (kappa), and back *)
toPQ[sg_, k_, {f_, df_}, r_, a_, m_, \[Omega]_] := With[{F = r^k E^(sg I \[Omega] rs[r, a] - I m \[Phi]Reg[r, a]),
    g = k/r + (sg I \[Omega] (r^2 + a^2) - I m a)/(r^2 - 2 r + a^2)}, {F f, F (df + g f)}];
fromPQ[sg_, k_, {F_, dF_}, r_, a_, m_, \[Omega]_] := With[{iF = r^-k E^(-sg I \[Omega] rs[r, a] + I m \[Phi]Reg[r, a]),
    g = k/r + (sg I \[Omega] (r^2 + a^2) - I m a)/(r^2 - 2 r + a^2)}, {iF F, iF (dF - g F)}];

(* Integrate from boundary data {r0, {h, h'}, {kappa, kappa'}} over range, for bc = "In" or "Up".
   Returns r -> {{h, h'}, {kappa, kappa'}} built from the interpolating functions, and the interpolating P.
   The steps are not capped (MaxStepSize -> 0.1 made the "Up" integration from r ~ 25/omega - 40/omega take thousands of
   steps); they stay below about 1/omega anyway, the stability limit of the oscillating solution of the system. The goals
   are those of the homogeneous solutions of TeukolskyRadial: PrecisionGoal two digits below the working precision and no
   absolute goal. (Between the steps the interpolating functions are about a digit less accurate than at the steps.) *)
integrateKappa[bc_, {r0_, hd_, kd_}, range_, {a_, m_, \[Omega]_, \[Lambda]_, \[Gamma]_}, prec_] :=
 Module[{sg = If[bc === "In", 1, -1], P, Q, r, Pd, Qd, sol, Pf, Qf},
  Pd = toPQ[sg, 0, kd, r0, a, m, \[Omega]]; Qd = toPQ[sg, 1, hd, r0, a, m, \[Omega]];
  sol = NDSolve[SetPrecision[Join[odeSystem[bc][P, Q, r, a, m, \[Omega], \[Lambda], \[Gamma]],
      {P[r0] == Pd[[1]], P'[r0] == Pd[[2]], Q[r0] == Qd[[1]], Q'[r0] == Qd[[2]]}], prec],
    {P, Q}, Flatten[{r, range}],
    AccuracyGoal -> Infinity, PrecisionGoal -> prec - 2, WorkingPrecision -> prec, MaxSteps -> Infinity,
    Method -> "StiffnessSwitching", InterpolationOrder -> All, StartingStepSize -> 0.1];
  {Pf, Qf} = {P, Q} /. First[sol];
  {Function[\[Rho], If[ListQ[\[Rho]], Function[x, {fromPQ[sg, 1, {Qf[x], Qf'[x]}, x, a, m, \[Omega]], fromPQ[sg, 0, {Pf[x], Pf'[x]}, x, a, m, \[Omega]]}] /@ \[Rho],
     {fromPQ[sg, 1, {Qf[\[Rho]], Qf'[\[Rho]]}, \[Rho], a, m, \[Omega]], fromPQ[sg, 0, {Pf[\[Rho]], Pf'[\[Rho]]}, \[Rho], a, m, \[Omega]]}]], Pf}
 ];

(* component {i, j} of a r -> {{h, h'}, {kappa, kappa'}} function *)
component[f_, i_, j_] := Function[r, If[ListQ[r], (#[[i, j]] &) /@ f[r], f[r][[i, j]]]];


(* ::Section:: *)
(*KappaPointParticleMode*)


Options[KappaPointParticleMode] = {"BoundaryCondition" -> "MST", "Domain" -> Automatic, "SphericalTerms" -> Automatic,
  "Chi" -> False, "Debug" -> False, "MSTWorkingPrecision" -> Automatic};

SyntaxInformation[KappaPointParticleMode] = {"ArgumentsPattern" -> {_, _, _, _., _., OptionsPattern[]}};

KappaPointParticleMode::bc = "\"BoundaryCondition\" must be \"MST\" or \"Series\", not `1`.";
KappaPointParticleMode::domain = "\"Domain\" must be Automatic or a list of two numbers, not `1`.";
KappaPointParticleMode::mode = "Mode (n, k) = (`1`, `2`) is not valid for a `3` orbit.";
KappaPointParticleMode::mino = "The orbit must be parametrized by Mino time, not `1`.";
KappaPointParticleMode::mstbc = "The MST boundary data for the \"`1`\" solution at r = `2` carry fewer than the `3` digits the numerical integration aims for; using the series boundary data for that solution instead. A larger \"MSTWorkingPrecision\" may avoid this.";


KappaPointParticleMode[l_Integer, m_Integer, n_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /;
  AllTrue[orbit["Frequencies"], InexactNumberQ] :=
 Module[{bc = OptionValue["BoundaryCondition"], domain = OptionValue["Domain"], debug = OptionValue["Debug"], domainQ,
   a, p, e, x, prec, \[CapitalUpsilon]t, \[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi], \[Omega], rMin, rMax, S, \[Lambda], \[Gamma], pars,
   bcData, range, bcLoc, bcSource, dom, internal, output, grid, mst, inFns, upFns, W, C0, ampsIn, TRIn, TRUp, \[Kappa]TRIn, \[Kappa]TRUp,
   TraceIntegral, ZI, ZH, Z\[Kappa]I, Z\[Kappa]H, Z\[Chi]I, Z\[Chi]H, radial},
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};

  If[orbit["Parametrization"] =!= "Mino", Message[KappaPointParticleMode::mino, orbit["Parametrization"]]; Return[$Failed]];
  If[e == 0 && Abs[x] == 1 && (n != 0 || k != 0), Message[KappaPointParticleMode::mode, n, k, "circular"]; Return[$Failed]];
  If[e == 0 && n != 0, Message[KappaPointParticleMode::mode, n, k, "spherical"]; Return[$Failed]];
  If[Abs[x] == 1 && k != 0, Message[KappaPointParticleMode::mode, n, k, "eccentric"]; Return[$Failed]];
  If[!MemberQ[{"MST", "Series"}, bc], Message[KappaPointParticleMode::bc, bc]; Return[$Failed]];
  domainQ = MatchQ[domain, {_?NumericQ, _?NumericQ}];
  If[!domainQ && domain =!= Automatic, Message[KappaPointParticleMode::domain, domain]; Return[$Failed]];

  prec = Precision[p];
  {\[CapitalUpsilon]t, \[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)", "\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)",
    "\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)", "\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Phi]\)]\)"} /. orbit["Frequencies"];
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = {\[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi]}/\[CapitalUpsilon]t;
  \[Omega] = m \[CapitalOmega]\[Phi] + n \[CapitalOmega]r + k \[CapitalOmega]\[Theta];
  {rMin, rMax} = {p/(1+e), p/(1-e)};

  S = SpinWeightedSpheroidalHarmonicS[0, l, m, a \[Omega], Method -> {"SphericalExpansion",
      "NumTerms" -> If[IntegerQ[OptionValue["SphericalTerms"]], OptionValue["SphericalTerms"], Automatic]}];
  \[Lambda] = S["Eigenvalue"];
  \[Gamma] = If[a == 0, SphericalCoupling[l, l, m], GammaCoupling[S, S]];
  pars = {a, m, \[Omega], \[Lambda], \[Gamma]};

  (* internal: r -> {{h, h'}, {kappa, kappa'}} for "In" and "Up", used for the source integrals; output: returned functions *)
  Switch[bc,
   "Series",
    Module[{hI, dhI, k2I, dk2I, k0I, dk0I, rI, hH, dhH, k2H, dk2H, k0H, dk0H, rH, inSol, upSol, PIn, PUp, upBC},
     upBC = KappaUpBC[l, m, a, \[Omega], \[Lambda]];
     {k2I, dk2I, k0I, dk0I, hI, dhI, rI} = {"\[Kappa]2\[ScriptCapitalI]", "d\[Kappa]2\[ScriptCapitalI]", "\[Kappa]0\[ScriptCapitalI]", "d\[Kappa]0\[ScriptCapitalI]", "h\[ScriptCapitalI]", "dh\[ScriptCapitalI]", "r\[ScriptCapitalI]"} /. upBC;
     {k2H, dk2H, k0H, dk0H, hH, dhH, rH} = {"\[Kappa]2\[ScriptCapitalH]", "d\[Kappa]2\[ScriptCapitalH]", "\[Kappa]0\[ScriptCapitalH]", "d\[Kappa]0\[ScriptCapitalH]", "h\[ScriptCapitalH]", "dh\[ScriptCapitalH]", "r\[ScriptCapitalH]"} /. KappaInBC[l, m, a, \[Omega], \[Lambda]];
     If[debug, Print["Up boundary: ", rI, ", In boundary: ", rH]];
     dom = If[domainQ, SetPrecision[domain, prec], {rH, Infinity}];
     {inSol, PIn} = integrateKappa["In", {rH, {hH, dhH}, {k2H + a^2 \[Gamma] k0H, dk2H + a^2 \[Gamma] dk0H}}, {dom[[1]], (11/10) rMax}, pars, prec];
     {upSol, PUp} = integrateKappa["Up", {rI, {hI, dhI}, {k2I + a^2 \[Gamma] k0I, dk2I + a^2 \[Gamma] dk0I}}, {(9/10) rMin, If[domainQ, dom[[2]], rI]}, pars, prec];
     (* without a domain, the "Up" solution beyond rI is the large-r series itself, as for the homogeneous solutions of
        TeukolskyRadial with series boundary data *)
     If[!domainQ, upSol = With[{f = upSol, r0 = rI, cf = upBC["Coefficients"]},
        Function[\[Rho], If[ListQ[\[Rho]], If[# >= r0, kappaUpSeriesValues[cf, a, \[Gamma], \[Omega], #], f[#]] & /@ \[Rho],
          If[\[Rho] >= r0, kappaUpSeriesValues[cf, a, \[Gamma], \[Omega], \[Rho]], f[\[Rho]]]]]]];
     internal = output = <|"In" -> inSol, "Up" -> upSol|>;
     bcLoc = <|"In" -> rH, "Up" -> rI|>;
     grid = <|"In" -> PIn["Grid"], "Up" -> PUp["Grid"]|>;
     bcSource = <|"In" -> "Series", "Up" -> "Series"|>],
   "MST",
    Module[{wpM, range, bcR, info, needNumeric, sol, P, mstThreshold},
     mstThreshold = Min[prec, Precision[\[Omega]], Precision[\[Lambda]], Precision[\[Gamma]]] - 2;
     wpM = If[NumericQ[OptionValue["MSTWorkingPrecision"]], OptionValue["MSTWorkingPrecision"], Max[prec + 20, 40]];
     mst = kappaMSTFunctions[l, m, a, \[Omega], \[Lambda], \[Gamma], wpM];
     (* where each solution's boundary data are taken, and the range the numerical solutions must cover:
        - with "Domain": its edges;
        - fixed radius (e = 0): r = p, where MST is used directly (the range is only needed for a fallback);
        - eccentric/generic: the edges of the radial libration region, for the source integrals *)
     Which[
      domainQ,
       dom = range = SetPrecision[domain, prec]; bcR = <|"In" -> range[[1]], "Up" -> range[[2]]|>,
      e == 0,
       dom = All; range = SetPrecision[{(9/10) p, (11/10) p}, prec]; bcR = <|"In" -> p, "Up" -> p|>,
      True,
       dom = All; range = SetPrecision[{(1 - 2/10^Floor[prec]) rMin, (1 + 2/10^Floor[prec]) rMax}, prec];
       bcR = <|"In" -> range[[1]], "Up" -> range[[2]]|>];
     (* MST boundary data, or the series data for a solution whose MST data are not accurate enough there
        (e.g. "In" far from the horizon, where the MST series loses ~0.9 digits per unit of omega (r - r+)) *)
     Do[
      info[bcn] = With[{v = mstBoundaryData[mst[bcn], bcR[bcn], mstThreshold]},
        If[v === $Failed,
         Message[KappaPointParticleMode::mstbc, bcn, N[bcR[bcn], 6], N[mstThreshold, 3]];
         <|"Source" -> "Series", "Data" -> seriesBoundaryData[bcn, l, m, a, \[Omega], \[Lambda], \[Gamma]]|>,
         <|"Source" -> "MST", "Data" -> Prepend[v, bcR[bcn]]|>]],
      {bcn, {"In", "Up"}}];
     internal = output = bcLoc = grid = <||>;
     Do[
      needNumeric = domainQ || e != 0 || info[bcn]["Source"] === "Series";
      If[needNumeric,
       With[{r0 = info[bcn]["Data"][[1]]},
        {sol, P} = integrateKappa[bcn, info[bcn]["Data"], {Min[r0, range[[1]]], Max[r0, range[[2]]]}, pars, prec];
        internal[bcn] = sol;
        (* returned functions: numerical with a domain or after a fallback, otherwise MST *)
        output[bcn] = If[domainQ || info[bcn]["Source"] === "Series", sol, mst[bcn]];
        bcLoc[bcn] = r0; grid[bcn] = P["Grid"]],
       internal[bcn] = output[bcn] = mst[bcn]; bcLoc[bcn] = None; grid[bcn] = None],
      {bcn, {"In", "Up"}}];
     (* without a domain, a solution that fell back to the series is only available over the integration range *)
     If[!domainQ && MemberQ[{info["In"]["Source"], info["Up"]["Source"]}, "Series"], dom = range];
     If[AllTrue[Values[grid], # === None &], grid = None];
     bcSource = <|"In" -> info["In"]["Source"], "Up" -> info["Up"]["Source"]|>]];

  radial[f_, bcn_] := <|"h" -> component[f[bcn], 1, 1], "dh" -> component[f[bcn], 1, 2], "\[Kappa]" -> component[f[bcn], 2, 1], "d\[Kappa]" -> component[f[bcn], 2, 2]|>;
  {inFns, upFns} = {radial[internal, "In"], radial[internal, "Up"]};

  (* Wronskian of the h's and the kappa correction at r = p *)
  W = (p^2-2p+a^2)(inFns["h"][p] upFns["dh"][p] - upFns["h"][p] inFns["dh"][p]);
  C0 = (p^2-2p+a^2)(inFns["h"][p] upFns["d\[Kappa]"][p] - inFns["dh"][p] upFns["\[Kappa]"][p] - upFns["h"][p] inFns["d\[Kappa]"][p] + upFns["dh"][p] inFns["\[Kappa]"][p]);
  (* the source integrals take the Wronskian from the In amplitudes: with MST use the Wronskian of the h's themselves *)
  ampsIn = If[bc === "Series", TeukolskyRadial[0, l, m, a, \[Omega]]["In"]["Amplitudes"], <|"Incidence" -> W/(2 I \[Omega])|>];

  {TRIn, TRUp, \[Kappa]TRIn, \[Kappa]TRUp} = Table[
    TeukolskyRadialFunction[0, l, m, a, \[Omega],
     Association["s" -> 0, "l" -> l, "m" -> m, "a" -> a, "\[Omega]" -> \[Omega], "Eigenvalue" -> \[Lambda],
      "BoundaryConditions" -> spec[[1]], "Domain" -> If[dom === All, {rMin, rMax}, dom], If[spec[[1]] === "In", "Amplitudes" -> ampsIn, Nothing],
      "RadialFunction" -> spec[[2]]]],
    {spec, {{"In", inFns["h"]}, {"Up", upFns["h"]}, {"In", inFns["\[Kappa]"]}, {"Up", upFns["\[Kappa]"]}}}];

  If[debug, Print["Source integrals"]];
  TraceIntegral = ConvolveKappaSource[0, l, m, n, k, <|"In" -> TRIn, "Up" -> TRUp|>, S, orbit];
  {ZI, ZH} = {"\[ScriptCapitalI]", "\[ScriptCapitalH]"} /. TraceIntegral;
  {Z\[Kappa]I, Z\[Kappa]H} = ({"\[ScriptCapitalI]", "\[ScriptCapitalH]"} /. ConvolveKappaSource[0, l, m, n, k, <|"In" -> \[Kappa]TRIn, "Up" -> \[Kappa]TRUp|>, S, orbit]) - C0/W {ZI, ZH};
  {Z\[Chi]I, Z\[Chi]H} = If[OptionValue["Chi"],
    {"\[ScriptCapitalI]", "\[ScriptCapitalH]"} /. Teukolsky`ConvolveLorenzSource`Private`ConvolveLorenzSource[0, l, m, n, k, <|"In" -> TRIn, "Up" -> TRUp|>, S, orbit],
    {0, 0}];

  With[{oIn = radial[output, "In"], oUp = radial[output, "Up"]},
   KappaParticularMode[<|
    "Orbit" -> orbit, "s" -> 0, "l" -> l, "j" -> l, "m" -> m, "n" -> n, "k" -> k, "a" -> a, "\[Omega]" -> \[Omega], "Eigenvalue" -> \[Lambda],
    "Type" -> {"LorenzGaugeReconstructionEccentric", "field" -> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e, "Inclination" -> x},
    "BoundaryCondition" -> bc,
    "rmin" -> rMin, "rmax" -> rMax, "Domain" -> dom,
    "RadialFunctions" -> <|"Up" -> (ZI oUp["\[Kappa]"][#] + Z\[Kappa]I oUp["h"][#] &), "In" -> (ZH oIn["\[Kappa]"][#] + Z\[Kappa]H oIn["h"][#] &)|>,
    "RadialFunctionDerivatives" -> <|"Up" -> (ZI oUp["d\[Kappa]"][#] + Z\[Kappa]I oUp["dh"][#] &), "In" -> (ZH oIn["d\[Kappa]"][#] + Z\[Kappa]H oIn["dh"][#] &)|>,
    "AngularFunction" -> S,
    "HomogeneousRadialFunctions" -> <|"Up" -> oUp["h"], "In" -> oIn["h"]|>,
    "HomogeneousRadialFunctionDerivatives" -> <|"Up" -> oUp["dh"], "In" -> oIn["dh"]|>,
    "\[Gamma]" -> \[Gamma],
    "Amplitudes" -> <|"\[ScriptCapitalI]" -> ZI, "\[ScriptCapitalH]" -> ZH, "\[Chi]" -> <|"\[ScriptCapitalI]" -> Z\[Chi]I, "\[ScriptCapitalH]" -> Z\[Chi]H|>, "\[Kappa]" -> <|"\[ScriptCapitalI]" -> Z\[Kappa]I, "\[ScriptCapitalH]" -> Z\[Kappa]H|>|>,
    "Grid" -> grid,
    "BoundaryLocations" -> bcLoc,
    "BoundaryDataSource" -> bcSource,
    "NewAmps" -> {Z\[Kappa]I, Z\[Kappa]H},
    "OffDiagonal" -> TraceIntegral
   |>]]
 ];


(* ::Subsection:: *)
(*Special cases and the former name*)


KappaPointParticleMode[l_Integer, m_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; circularOrbitQ[orbit] :=
  KappaPointParticleMode[l, m, 0, 0, orbit, opts];

KappaPointParticleMode[l_Integer, m_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; sphericalOrbitQ[orbit] && !circularOrbitQ[orbit] :=
  KappaPointParticleMode[l, m, 0, k, orbit, opts];

KappaPointParticleMode[l_Integer, m_Integer, n_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; eccentricOrbitQ[orbit] && !circularOrbitQ[orbit] :=
  KappaPointParticleMode[l, m, n, 0, orbit, opts];

\[Kappa]ParticularSolution[args___] := KappaPointParticleMode[args];


(* ::Section:: *)
(*KappaParticularMode*)


(* ::Subsection:: *)
(*Output format*)


KappaParticularMode /:
 MakeBoxes[tm:KappaParticularMode[assoc_], form:(StandardForm|TraditionalForm)] :=
 Module[{summary, extended},
  summary = {Row[{BoxForm`SummaryItem[{"s: ", assoc["s"]}], "  ",
                  BoxForm`SummaryItem[{"l: ", assoc["l"]}], "  ",
                  BoxForm`SummaryItem[{"j: ", assoc["j"]}], "  ",
                  BoxForm`SummaryItem[{"m: ", assoc["m"]}], "  ",
                  BoxForm`SummaryItem[{"a: ", assoc["a"]}], "  ",
                  BoxForm`SummaryItem[{"\[Omega]: ", assoc["\[Omega]"]}]}],
             BoxForm`SummaryItem[{"Type: ", First[assoc["Type"]]}]};
  extended = {BoxForm`SummaryItem[{"n: ", assoc["n"]}],
              BoxForm`SummaryItem[{"k: ", assoc["k"]}],
              BoxForm`SummaryItem[{"Eigenvalue: ", assoc["Eigenvalue"]}],
              BoxForm`SummaryItem[{"Type details: ", Column[Rest[assoc["Type"]]]}]};
  BoxForm`ArrangeSummaryBox[
    KappaParticularMode,
    tm,
    None,
    summary,
    extended,
    form
  ]
];


(* ::Subsection:: *)
(*Accessing attributes and numerical evaluation*)


KappaParticularMode[assoc_Association][key_String]/;KeyExistsQ[assoc, key]:= assoc[key];

Keys[m_KappaParticularMode] ^:= Keys[m[[1]]];


(* ::Subsection::Closed:: *)
(*Numerical Evaluation*)


KappaParticularMode[assoc_Association]["Up"][r:(_?NumericQ|{_?NumericQ..})] := assoc["RadialFunctions"]["Up"][r];
KappaParticularMode[assoc_Association]["In"][r:(_?NumericQ|{_?NumericQ..})] := assoc["RadialFunctions"]["In"][r];

Derivative[n_][KappaParticularMode[assoc_Association]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n==1 := assoc["RadialFunctionDerivatives"]["Up"][r];
Derivative[n_][KappaParticularMode[assoc_Association]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n==1 := assoc["RadialFunctionDerivatives"]["In"][r];

Derivative[n_][KappaParticularMode[assoc_Association]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n>=2 := 
Module[{a = assoc["a"],\[Omega] = assoc["\[Omega]"],m = assoc["m"], l = assoc["l"], j = assoc["j"],\[Gamma] = assoc["\[Gamma]"],\[Lambda] = assoc["Eigenvalue"],\[Kappa]r =assoc["RadialFunctions"]["Up"][r],d\[Kappa]r =assoc["RadialFunctionDerivatives"]["Up"][r],hr =assoc["HomogeneousRadialFunctions"]["Up"][r],dhr =assoc["HomogeneousRadialFunctionDerivatives"]["Up"][r],\[Kappa],\[Kappa]n,h,r0,Z = assoc["Amplitudes"]["\[ScriptCapitalI]"]},

\[Kappa]n = Derivative[n][\[Kappa]][r0]//.{Derivative[i_][\[Kappa]][r0]/;i>=2 :> D[(KroneckerDelta[l,j]r0^2+a^2 \[Gamma])/(2 (r0^2-2 r0 +a^2)) h[r0]-(2(r0-1))/(r0^2-2 r0 +a^2) \[Kappa]'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])\[Kappa][r0],{r0,i-2}],Derivative[i_][h][r0]/;i>=2 :> D[-((2(r0-1))/(r0^2-2 r0 +a^2))h'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])h[r0],{r0,i-2}]} ;
\[Kappa]n/.{\[Kappa][r0]->\[Kappa]r,\[Kappa]'[r0]->d\[Kappa]r,h[r0]->Z hr,h'[r0]->Z dhr,r0->r}
];
Derivative[n_][KappaParticularMode[assoc_Association]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n>=2 :=
Module[{a = assoc["a"],\[Omega] = assoc["\[Omega]"],m = assoc["m"], l = assoc["l"], j = assoc["j"],\[Gamma] = assoc["\[Gamma]"],\[Lambda] = assoc["Eigenvalue"],\[Kappa]r =assoc["RadialFunctions"]["In"][r],d\[Kappa]r =assoc["RadialFunctionDerivatives"]["In"][r],hr =assoc["HomogeneousRadialFunctions"]["In"][r],dhr =assoc["HomogeneousRadialFunctionDerivatives"]["In"][r],\[Kappa],\[Kappa]n,h,r0,Z = assoc["Amplitudes"]["\[ScriptCapitalH]"]},

\[Kappa]n = Derivative[n][\[Kappa]][r0]//.{Derivative[i_][\[Kappa]][r0]/;i>=2 :> D[(KroneckerDelta[l,j]r0^2+a^2 \[Gamma])/(2 (r0^2-2 r0 +a^2)) h[r0]-(2(r0-1))/(r0^2-2 r0 +a^2) \[Kappa]'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])\[Kappa][r0],{r0,i-2}],Derivative[i_][h][r0]/;i>=2 :> D[-((2(r0-1))/(r0^2-2 r0 +a^2))h'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])h[r0],{r0,i-2}]} ;
\[Kappa]n/.{\[Kappa][r0]->\[Kappa]r,\[Kappa]'[r0]->d\[Kappa]r,h[r0]->Z hr,h'[r0]->Z dhr,r0->r}
];


(*Source rules*)
KappaParticularMode[assoc_Association]["h"]["Up"][r:(_?NumericQ|{_?NumericQ..})] := assoc["Amplitudes"]["\[ScriptCapitalI]"]assoc["HomogeneousRadialFunctions"]["Up"][r];
KappaParticularMode[assoc_Association]["h"]["In"][r:(_?NumericQ|{_?NumericQ..})] := assoc["Amplitudes"]["\[ScriptCapitalH]"]assoc["HomogeneousRadialFunctions"]["In"][r];

Derivative[n_][KappaParticularMode[assoc_Association]["h"]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n==1 := assoc["Amplitudes"]["\[ScriptCapitalI]"]assoc["HomogeneousRadialFunctionDerivatives"]["Up"][r];
Derivative[n_][KappaParticularMode[assoc_Association]["h"]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n==1 := assoc["Amplitudes"]["\[ScriptCapitalH]"]assoc["HomogeneousRadialFunctionDerivatives"]["In"][r];

Derivative[n_][KappaParticularMode[assoc_Association]["h"]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n>=2 :=
Module[{a = assoc["a"],\[Omega] = assoc["\[Omega]"],m = assoc["m"], l = assoc["l"], j = assoc["j"],\[Gamma] = assoc["\[Gamma]"],\[Lambda] = assoc["Eigenvalue"],hr =assoc["HomogeneousRadialFunctions"]["Up"][r],dhr =assoc["HomogeneousRadialFunctionDerivatives"]["Up"][r],hn,h,r0,Z = assoc["Amplitudes"]["\[ScriptCapitalI]"]},

hn = Derivative[n][h][r0]//.{Derivative[i_][h][r0]/;i>=2 :> D[-((2(r0-1))/(r0^2-2 r0 +a^2))h'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])h[r0],{r0,i-2}]} ;
Z hn/.{h[r0]->hr,h'[r0]->dhr,r0->r}
];
Derivative[n_][KappaParticularMode[assoc_Association]["h"]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n>=2 :=
Module[{a = assoc["a"],\[Omega] = assoc["\[Omega]"],m = assoc["m"], l = assoc["l"], j = assoc["j"],\[Gamma] = assoc["\[Gamma]"],\[Lambda] = assoc["Eigenvalue"],hr =assoc["HomogeneousRadialFunctions"]["In"][r],dhr =assoc["HomogeneousRadialFunctionDerivatives"]["In"][r],hn,h,r0,Z=assoc["Amplitudes"]["\[ScriptCapitalH]"]},

hn = Derivative[n][h][r0]//.{Derivative[i_][h][r0]/;i>=2 :> D[-((2(r0-1))/(r0^2-2 r0 +a^2))h'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])h[r0],{r0,i-2}]} ;
Z hn/.{h[r0]->hr,h'[r0]->dhr,r0->r}
];


(*chi rules*)
KappaParticularMode[assoc_Association]["\[Chi]"]["Up"][r:(_?NumericQ|{_?NumericQ..})] := assoc["Amplitudes"]["\[Chi]"]["\[ScriptCapitalI]"]assoc["HomogeneousRadialFunctions"]["Up"][r];
KappaParticularMode[assoc_Association]["\[Chi]"]["In"][r:(_?NumericQ|{_?NumericQ..})] := assoc["Amplitudes"]["\[Chi]"]["\[ScriptCapitalH]"]assoc["HomogeneousRadialFunctions"]["In"][r];

Derivative[n_][KappaParticularMode[assoc_Association]["\[Chi]"]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n==1 := assoc["Amplitudes"]["\[Chi]"]["\[ScriptCapitalI]"]assoc["HomogeneousRadialFunctionDerivatives"]["Up"][r];
Derivative[n_][KappaParticularMode[assoc_Association]["\[Chi]"]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n==1 := assoc["Amplitudes"]["\[Chi]"]["\[ScriptCapitalH]"]assoc["HomogeneousRadialFunctionDerivatives"]["In"][r];

Derivative[n_][KappaParticularMode[assoc_Association]["\[Chi]"]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n>=2 :=
Module[{a = assoc["a"],\[Omega] = assoc["\[Omega]"],m = assoc["m"], l = assoc["l"], j = assoc["j"],\[Gamma] = assoc["\[Gamma]"],\[Lambda] = assoc["Eigenvalue"],hr =assoc["HomogeneousRadialFunctions"]["Up"][r],dhr =assoc["HomogeneousRadialFunctionDerivatives"]["Up"][r],hn,h,r0,Z=assoc["Amplitudes"]["\[Chi]"]["\[ScriptCapitalI]"]},

hn = Derivative[n][h][r0]//.{Derivative[i_][h][r0]/;i>=2 :> D[-((2(r0-1))/(r0^2-2 r0 +a^2))h'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])h[r0],{r0,i-2}]} ;
Z hn/.{h[r0]->hr,h'[r0]->dhr,r0->r}
];
Derivative[n_][KappaParticularMode[assoc_Association]["\[Chi]"]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n>=2 :=
Module[{a = assoc["a"],\[Omega] = assoc["\[Omega]"],m = assoc["m"], l = assoc["l"], j = assoc["j"],\[Gamma] = assoc["\[Gamma]"],\[Lambda] = assoc["Eigenvalue"],hr =assoc["HomogeneousRadialFunctions"]["In"][r],dhr =assoc["HomogeneousRadialFunctionDerivatives"]["In"][r],hn,h,r0,Z=assoc["Amplitudes"]["\[Chi]"]["\[ScriptCapitalH]"]},

hn = Derivative[n][h][r0]//.{Derivative[i_][h][r0]/;i>=2 :> D[-((2(r0-1))/(r0^2-2 r0 +a^2))h'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])h[r0],{r0,i-2}]} ;
Z hn/.{h[r0]->hr,h'[r0]->dhr,r0->r}
];


(* ::Section:: *)
(*End package*)


SetAttributes[{KappaPointParticleMode, \[Kappa]ParticularSolution, KappaParticularMode, GammaCoupling}, {Protected, ReadProtected}];

End[];
EndPackage[];
