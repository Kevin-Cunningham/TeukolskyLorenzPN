(* ::Package:: *)

(* ::Section:: *)
(* Begin Package*)


BeginPackage["Teukolsky`TeukolskyMode`",
	{"Teukolsky`TeukolskyRadial`",
	 "Teukolsky`ConvolveSource`",
	 "Teukolsky`ConvolveLorenzSource`",
	 "KerrGeodesics`",
	 "KerrGeodesics`KerrGeoOrbit`",
     "KerrGeodesics`OrbitalFrequencies`",
	 "SpinWeightedSpheroidalHarmonics`"}
];


(* ::Subsection:: *)
(*Unprotect symbols*)


ClearAttributes[{\[Kappa]PointParticleMode}, {Protected}];


(* ::Subsection::Closed:: *)
(*Begin Private Session*)


Begin["`Private`"];


(* ::Section:: *)
(*\[Kappa]PointParticleMode*)


(* ::Subsection::Closed:: *)
(*Coupling*)


\[ScriptC]2lj[l_,j_,m_]:=Quiet[1/(2\[Pi]) (1/3 KroneckerDelta[l,j]+2/3 Sqrt[(2l+1)/(2j+1)]ClebschGordan[{l,m},{2,0},{j,m}]ClebschGordan[{l,0},{2,0},{j,0}]),ClebschGordan::tri];
(*ExpansionCoeffs[l_,m_,0]:=KroneckerDelta[l,#]&;
ExpansionCoeffs[l_,m_,a\[Omega]_]:=Chop/@ SpinWeightedSpheroidalHarmonicS[0,l,m,a\[Omega],"Method"->{"SphericalExpansion","NumTerms"->20}]["ExpansionCoefficients"];

\[Gamma][\[ScriptL]_,j_,m_,a\[Omega]_]:=With[{lmax = m+10},Sum[ExpansionCoeffs[\[ScriptL],m,a\[Omega]][\[ScriptL]p]ExpansionCoeffs[j,m,a\[Omega]][jp]\[ScriptC]2lj[\[ScriptL]p,jp,m],{\[ScriptL]p,m,lmax},{jp,m,lmax}]]*)


(* ::Subsection::Closed:: *)
(*Special cases*)


\[Kappa]PointParticleMode[l_Integer, j_Integer, m_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; circularOrbitQ[orbit] :=
  \[Kappa]PointParticleMode[ l, j, m, 0, 0, orbit, opts]


\[Kappa]PointParticleMode[ l_Integer, j_Integer, m_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; sphericalOrbitQ[orbit] :=
	\[Kappa]PointParticleMode[l, j, m, 0, k, orbit, opts]


\[Kappa]PointParticleMode[ l_Integer, j_Integer, m_Integer, n_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; eccentricOrbitQ[orbit] :=
    \[Kappa]PointParticleMode[l, j, m, n, 0, orbit, opts]


(* ::Subsection:: *)
(*Solver*)


SyntaxInformation[\[Kappa]PointParticleMode] =
 {"ArgumentsPattern" -> { _, _, _., _., _, OptionsPattern[]}};


Options[\[Kappa]PointParticleMode] = {"Domain" -> Automatic,"hMode"->Automatic, "hMode2"->Automatic,"Debug"->False,"BoundaryLocations"->Automatic};


(* ::Subsubsection:: *)
(*l != j*)


\[Kappa]PointParticleMode[l_Integer, j_Integer, m_Integer, n_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; AllTrue[orbit["Frequencies"], InexactNumberQ]/;l!=j :=
 Module[{source, assoc, domain, Ruser, R, S, \[Omega], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], Z, Sl,Sj,bl,bj,\[Lambda]l,\[Lambda]j, rmin, rmax, a, p, e, x,s=0,\[Gamma],hMode, hModej,Amplitudes,\[Alpha],\[Beta]},
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};  
  
  If[orbit["Parametrization"] =!= "Mino",
    Message[\[Kappa]PointParticleMode::mino, orbit["Parametrization"]];
    Return[$Failed]];
  If[!MatchQ[orbit["Type"], {"Bound", ___} | {"Unbound" | "MarginallyBound", "Circular", __}],
    Message[\[Kappa]PointParticleMode::type, orbit["Type"]];
    Return[$Failed]];
  If[{e, Abs[x]} == {0, 1} && (n != 0 || k != 0),
    Message[\[Kappa]PointParticleMode::mode, n, k, "circular"];
    Return[$Failed]];
  If[e == 0 && n != 0,
    Message[\[Kappa]PointParticleMode::mode, n, k, "spherical"];
    Return[$Failed]];
  If[Abs[x] == 1 && k != 0,
    Message[\[Kappa]PointParticleMode::mode, n, k, "eccentric"];
    Return[$Failed]];
  (*If[!MemberQ[{-2,-1,0,1,2},s], 
    Message[\[Kappa]PointParticleMode::params,s];
    Return[$Failed];
    ];*)

  (*{\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = orbit["Frequencies"];*) (*This gives Mino frequencies, need BL frequencies*)
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(\[Phi]\)]\)"}/.KerrGeoFrequencies[orbit["a"], orbit["p"], orbit["e"], orbit["Inclination"]];
  \[Omega] = m \[CapitalOmega]\[Phi] + n \[CapitalOmega]r + k \[CapitalOmega]\[Theta];

hMode = OptionValue["hMode"];
hModej = OptionValue["hMode2"];

If[MatchQ[hMode, TeukolskyMode[_]],

R = Ruser = hMode["RadialFunctions"];
Amplitudes = hMode["Amplitudes"];
If[e != 0,
    rmin = p/(1+e);
    rmax = p/(1-e);
  ,
    rmin = rmax = p;
  ];
,

  source = Teukolsky`TeukolskySource`Private`TeukolskyPointParticleSource[s, orbit];

  domain = OptionValue["Domain"];
  If[MatchQ[domain, {_?NumericQ, _?NumericQ}],
    R = Ruser = TeukolskyRadial[s, j, m, a, \[Omega], Method ->
      {"NumericalIntegration", "Domain"-> {"In" -> domain, "Up" -> domain}}];
  ,
    R = Ruser = TeukolskyRadial[s, j, m, a, \[Omega]];
  ];

  If[e != 0,
    rmin = p/(1+e);
    rmax = p/(1-e);
    Module[{eps=2/10^Precision[{p,e}]}, rmin = (1-eps)rmin; rmax = (1+eps)rmax];
    R = TeukolskyRadial[s, j, m, a, \[Omega], Method->{"NumericalIntegration","Domain"-> {"In"->{rmin,rmax}, "Up"->{rmin,rmax}}},
        "Amplitudes" -> <|"In"-> R["In"]["UnscaledAmplitudes"], "Up"-> R["Up"]["UnscaledAmplitudes"]|>,
        "RenormalizedAngularMomentum"-> R["In"]["RenormalizedAngularMomentum"], "Eigenvalue" -> R["In"]["Eigenvalue"]];
  ,
    rmin = rmax = p;
  ];
  
  Amplitudes = Teukolsky`ConvolveSource`Private`ConvolveSource[l, m, n, k, R, S, source];
  ];
  
  If[a==0||OddQ[l+j],
  S = SpinWeightedSpheroidalHarmonicS[s, j, m, a \[Omega]];
  Z = <| "\[ScriptCapitalI]" -> 0, "\[ScriptCapitalH]" -> 0 |>;
  \[Alpha]=0;
  \[Gamma]=0;
  \[Beta]=0;
  ,
  Sl = SpinWeightedSpheroidalHarmonicS[s, l, m, a \[Omega],"Method"->{"SphericalExpansion","NumTerms"->20}];
  Sj = SpinWeightedSpheroidalHarmonicS[s, j, m, a \[Omega],"Method"->{"SphericalExpansion","NumTerms"->20}];
  
  bl = Sl["ExpansionCoefficients"];
  bj = Sj["ExpansionCoefficients"];
  \[Lambda]l = Sl["Eigenvalue"];
  \[Lambda]j = Sj["Eigenvalue"];
  
  (*There is some even/odd rule I can use to speed up gamma*)
  \[Gamma] = 2\[Pi] If[a \[Omega] == 0, \[ScriptC]2lj[l,j,m],Sum[bl[\[ScriptL]p]bj[jp]\[ScriptC]2lj[\[ScriptL]p,jp,m],{\[ScriptL]p,bl//Keys},{jp,bj//Keys}]];
  
  S = SpinWeightedSpheroidalHarmonicS[s, j, m, a \[Omega]];
  \[Alpha] = ((a^2 \[Gamma])/((\[Lambda]l-\[Lambda]j)));
  \[Beta] = If[OddQ[j+m],0,(-\[Alpha](hMode["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[p]-hMode["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[p]) )/(hModej["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[p]-hModej["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[p] )];
  Z = (*\[Alpha] Amplitudes*)<|"\[ScriptCapitalI]"->1,"\[ScriptCapitalH]"->1|>;
  
  Ruser = <|"Up"-> Function[{\[Rho]},\[Alpha] hMode["ExtendedHomogeneous"->"\[ScriptCapitalI]"][\[Rho]]+\[Beta] hModej["ExtendedHomogeneous"->"\[ScriptCapitalI]"][\[Rho]]],"In"-> Function[{\[Rho]},\[Alpha] hMode["ExtendedHomogeneous"->"\[ScriptCapitalH]"][\[Rho]]+\[Beta] hModej["ExtendedHomogeneous"->"\[ScriptCapitalH]"][\[Rho]]]|>
];
  assoc = <| "s" -> s, 
		     "l" -> l,
		     "j" -> j,
		     "m" -> m,
		     "n" -> n,
		     "k" -> k,
		     "a" -> a,
  		   "\[Omega]" -> \[Omega],
		     "Eigenvalue" -> S["Eigenvalue"],
 		    "Type" ->
               Which[
               {e, Abs[x]} == {0, 1}, {"LorenzGaugeReconstructionCircular","field"-> "\[Kappa]","Radius" -> p},
               e == 0, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Radius" -> p, "Inclination" -> x},
               Abs[x] == 1, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e},
               True, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e , "Inclination" -> x}],
 		    "rmin" -> rmin,
 		    "rmax" -> rmax,
 		    "Domain" -> domain,
		     "RadialFunctions" -> Ruser,
		     "AngularFunction" -> S,
		     "Amplitudes" -> Z,
		     "\[Alpha]"->\[Alpha], "\[Beta]"->\[Beta],
		     "\[Gamma]"->\[Gamma]
		    |>;

  TeukolskyMode[assoc]
]


(* ::Subsubsection:: *)
(*l = j*)


\[Kappa]PointParticleMode[ l_Integer, j_Integer, m_Integer, n_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; AllTrue[orbit["Frequencies"], InexactNumberQ]/;l==j:=
 Module[{source, assoc, domain, Ruser, R, S, Z, \[Omega], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda], Sl, bl, rmin, rmax,r0, a, p, e, x,s=0,\[Gamma],hSource,rp,rm,\[CapitalOmega]p,iMax = 10,jMax = 5,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,
 c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up, \[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,\[Kappa]0Up,\[Kappa]Up,\[Kappa]In,\[Alpha]In,\[Alpha]Up, \[Alpha]2In, \[Alpha]2Up, \[Alpha]0In,\[Alpha]0Up,debug,h,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp,
 ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,dRuser,BLs,DomainMax,DomainMin,numterms},
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};  
	debug = OptionValue["Debug"];
  If[orbit["Parametrization"] =!= "Mino",
    Message[\[Kappa]PointParticleMode::mino, orbit["Parametrization"]];
    Return[$Failed]];
  If[!MatchQ[orbit["Type"], {"Bound", ___} | {"Unbound" | "MarginallyBound", "Circular", __}],
    Message[\[Kappa]PointParticleMode::type, orbit["Type"]];
    Return[$Failed]];
  If[{e, Abs[x]} == {0, 1} && (n != 0 || k != 0),
    Message[\[Kappa]PointParticleMode::mode, n, k, "circular"];
    Return[$Failed]];
  If[e == 0 && n != 0,
    Message[\[Kappa]PointParticleMode::mode, n, k, "spherical"];
    Return[$Failed]];
  If[Abs[x] == 1 && k != 0,
    Message[\[Kappa]PointParticleMode::mode, n, k, "eccentric"];
    Return[$Failed]];
  (*If[!MemberQ[{-2,-1,0,1,2},s], 
    Message[\[Kappa]PointParticleMode::params,s];
    Return[$Failed];
    ];*)
If[debug,Print["Starting"]];
  (*{\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = orbit["Frequencies"];*) (*This gives Mino frequencies, need BL frequencies*)
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(\[Phi]\)]\)"}/.KerrGeoFrequencies[orbit["a"], orbit["p"], orbit["e"], orbit["Inclination"]];
  \[Omega] = m \[CapitalOmega]\[Phi] + n \[CapitalOmega]r + k \[CapitalOmega]\[Theta];
  
    rp = 1+Sqrt[1-a^2];
	rm = 1-Sqrt[1-a^2];
	\[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
	
	domain = OptionValue["Domain"];
	BLs = OptionValue["BoundaryLocations"];
	
	(*{r\[ScriptCapitalH],r\[ScriptCapitalI]} = If[MatchQ[domain,{_?NumericQ,_?NumericQ}],domain,{1+Sqrt[1-a^2]+10^(-6),4000}];*)
	{r\[ScriptCapitalH],r\[ScriptCapitalI]} = SetPrecision[If[MatchQ[BLs,{_?NumericQ,_?NumericQ}],BLs,{1+Sqrt[1-a^2]+10^(-6),4000}],Precision[p]];
	{DomainMin,DomainMax} = SetPrecision[If[MatchQ[domain,{_?NumericQ,_?NumericQ}],domain,{r\[ScriptCapitalH],r\[ScriptCapitalI]}],Precision[p]];
	
		If[debug,Print["Getting source"]];
	hSource = 
	If[MatchQ[OptionValue["hMode"], TeukolskyMode[_]],
	 OptionValue["hMode"],
	 TracePointParticleMode[l,m,n,k,orbit,"Domain"->domain]
	];
	
	If[e==0,
	rmin = rmax = r0 =p;
	,
	rmin = p/(1+e);
    rmax = p/(1-e);
	r0 = r/.FindRoot[Re[hSource["ExtendedHomogeneous"->"\[ScriptCapitalI]"][r]-hSource["ExtendedHomogeneous"->"\[ScriptCapitalH]"][r]],{r,p}]
	];
	
	\[Lambda] =hSource["Eigenvalue"];
	If[debug,Print["Computing First set of recursion relations"]];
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
	
	d\[Kappa]2[iMax];
	c\[Kappa]2[iMax];
    
    dh[iMax];
    ch[iMax];    
 
  
	\[Beta]in = (r\[ScriptCapitalH]-rp)^(-((2I rp \[CapitalOmega]p)/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p)/(rp-rm)) 2^(2 I \[CapitalOmega]p) E^(- I \[CapitalOmega]p rp);
	\[Beta]up = E^(I \[Omega] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega]);
	
	d\[Beta]in = -I 2^(1+2 I \[CapitalOmega]p) E^(-I rp \[CapitalOmega]p) (r\[ScriptCapitalH]-rp)^(-1-(2 I rp \[CapitalOmega]p)/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p)/(-rm+rp)) \[CapitalOmega]p;
	d\[Beta]up = I 2^(1-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(-1+2 I \[Omega]) \[Omega]+I 2^(-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(2 I \[Omega]) \[Omega];
  
	\[Kappa]2\[ScriptCapitalI] =\[Beta]up Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,iMax}];
	d\[Kappa]2\[ScriptCapitalI] =  Sum[c\[Kappa]2[i](\[Beta]up (-i)r\[ScriptCapitalI]^(-i-1)+ d\[Beta]up r\[ScriptCapitalI]^-i),{i,0,iMax}];
	
	\[Kappa]2\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]2[i],{i,0,jMax}];
	d\[Kappa]2\[ScriptCapitalH] =  Sum[d\[Kappa]2[i](\[Beta]in (i+1) (r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,jMax}];
	
	h\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^i dh[i],{i,0,jMax}];
	dh\[ScriptCapitalH] = Sum[((r\[ScriptCapitalH]-rp)^i d\[Beta]in + \[Beta]in i (r\[ScriptCapitalH]-rp)^(i-1)) dh[i],{i,0,jMax}];
	
	h\[ScriptCapitalI] = 1/r\[ScriptCapitalI] \[Beta]up Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,iMax}];
	dh\[ScriptCapitalI] = Sum[(r\[ScriptCapitalI]^(-i-1) d\[Beta]up - (i+1)r\[ScriptCapitalI]^(-i-2) \[Beta]up) ch[i],{i,0,iMax}];

  
  If[debug,Print["Check if a=0"]];
  If[a!=0,
  If[debug,Print["Calculating the rest of the recursion relations"]];
  d\[Kappa]0[iMax];
  c\[Kappa]0[iMax];
  \[Kappa]0\[ScriptCapitalI] = \[Beta]up r\[ScriptCapitalI]^-2 Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,iMax}];
  d\[Kappa]0\[ScriptCapitalI] =  Sum[c\[Kappa]0[i](\[Beta]up (-2-i)r\[ScriptCapitalI]^(-i-3)+ d\[Beta]up r\[ScriptCapitalI]^(-i-2)),{i,0,iMax}];
  
  \[Kappa]0\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]0[i],{i,0,jMax}];
  d\[Kappa]0\[ScriptCapitalH] = Sum[d\[Kappa]0[i](\[Beta]in (i+1)(r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,jMax}];
  
 (*There is some even/odd rule I can use to speed up gamma*)
  If[debug,Print["Calculating \[Gamma]"]];
  Sl = SpinWeightedSpheroidalHarmonicS[s, l, m, a \[Omega],"Method"->{"SphericalExpansion","NumTerms"->20}];
  bl = Sl["ExpansionCoefficients"]; 
 
  \[Gamma] = 2\[Pi] If[a \[Omega] == 0, \[ScriptC]2lj[l,j,m], Sum[bl[\[ScriptL]p]bl[jp]\[ScriptC]2lj[\[ScriptL]p,jp,m],{\[ScriptL]p,Keys[bl]},{jp,Keys[bl]}]];
  
  ,
  \[Kappa]0\[ScriptCapitalI] = 0;
  d\[Kappa]0\[ScriptCapitalI] = 0;
  \[Kappa]0\[ScriptCapitalH] =0 ;
  d\[Kappa]0\[ScriptCapitalH] = 0;
  \[Gamma] = 0;
  
  ];
  If[debug,Print["Solving ODEs"]];
	
	ODESystem\[ScriptCapitalH] = SetPrecision[{((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h[r],((-2+2 r) h'[r]+ (a^2-2 r+r^2)h''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h[r])==0,\[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],\[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH],h[r\[ScriptCapitalH]] == h\[ScriptCapitalH],h'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH]},Precision[p]];
	ODESystem\[ScriptCapitalI] = SetPrecision[{((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h[r],((-2+2 r) h'[r]+ (a^2-2 r+r^2)h''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h[r])==0,\[Kappa][r\[ScriptCapitalI]]==\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],\[Kappa]'[r\[ScriptCapitalI]]==d\[Kappa]2\[ScriptCapitalI] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI],h[r\[ScriptCapitalI]] == h\[ScriptCapitalI],h'[r\[ScriptCapitalI]]== dh\[ScriptCapitalI]},Precision[p]];
	
	
  {\[Kappa]In[0],\[Kappa]In[1],hIn[0],hIn[1]} = {\[Kappa],\[Kappa]',h,h'}/. NDSolve[
  ODESystem\[ScriptCapitalH],(*{((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(r^2+a^2 \[Gamma]) h[r],((-2+2 r) h'[r]+ (a^2-2 r+r^2)h''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h[r])==0,\[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],\[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH],h[r\[ScriptCapitalH]] == h\[ScriptCapitalH],h'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH]},*)
  {\[Kappa],\[Kappa]',h,h'},{r,DomainMin,r0},
  AccuracyGoal->.7 Precision[p],PrecisionGoal-> .7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  
  
  {\[Kappa]Up[0],\[Kappa]Up[1],hUp[0],hUp[1]} = {\[Kappa],\[Kappa]',h,h'}/. NDSolve[
  ODESystem\[ScriptCapitalI],(*{((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(r^2+a^2 \[Gamma]) h[r],((-2+2 r) h'[r]+ (a^2-2 r+r^2)h''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h[r])==0,\[Kappa][r\[ScriptCapitalI]]==\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],\[Kappa]'[r\[ScriptCapitalI]]==d\[Kappa]2\[ScriptCapitalI] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI],h[r\[ScriptCapitalI]] == h\[ScriptCapitalI],h'[r\[ScriptCapitalI]]== dh\[ScriptCapitalI]},*)
  {\[Kappa],\[Kappa]',h,h'},{r,r0,DomainMax},
  AccuracyGoal->.7 Precision[p],PrecisionGoal-> .7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  
  If[debug,Print["ODEs finished"]];
  {\[Alpha]In,\[Alpha]Up} = If[EvenQ[l+m], 
  {(hSource["Amplitudes"]["\[ScriptCapitalH]"] hUp[1][r0] \[Kappa]In[0][r0]-hSource["Amplitudes"]["\[ScriptCapitalH]"] hUp[0][r0] \[Kappa]In[1][r0]-hSource["Amplitudes"]["\[ScriptCapitalI]"] hUp[1][r0] \[Kappa]Up[0][r0]+hSource["Amplitudes"]["\[ScriptCapitalI]"] hUp[0][r0] \[Kappa]Up[1][r0])/(hSource["Amplitudes"]["\[ScriptCapitalH]"] (hIn[1][r0] hUp[0][r0]-hIn[0][r0] hUp[1][r0])),-((-hIn[1][r0] hSource["Amplitudes"]["\[ScriptCapitalH]"] \[Kappa]In[0][r0]+hIn[0][r0] hSource["Amplitudes"]["\[ScriptCapitalH]"] \[Kappa]In[1][r0]+hIn[1][r0] hSource["Amplitudes"]["\[ScriptCapitalI]"] \[Kappa]Up[0][r0]-hIn[0][r0] hSource["Amplitudes"]["\[ScriptCapitalI]"] \[Kappa]Up[1][r0])/(hSource["Amplitudes"]["\[ScriptCapitalI]"] (hIn[1][r0] hUp[0][r0]-hIn[0][r0] hUp[1][r0])))}
  ,{0,0}];

  Ruser = <|"In"->Function[{\[Rho]},2hSource["Amplitudes"]["\[ScriptCapitalH]"](\[Kappa]In[0][\[Rho]]+\[Alpha]In hIn[0][\[Rho]])],"Up"->Function[{\[Rho]},2hSource["Amplitudes"]["\[ScriptCapitalI]"](\[Kappa]Up[0][\[Rho]]+\[Alpha]Up hUp[0][\[Rho]])]|>;
  dRuser = <|"In"->Function[{\[Rho]},2hSource["Amplitudes"]["\[ScriptCapitalH]"](\[Kappa]In[1][\[Rho]]+\[Alpha]In hIn[1][\[Rho]])],"Up"->Function[{\[Rho]},2hSource["Amplitudes"]["\[ScriptCapitalI]"](\[Kappa]Up[1][\[Rho]]+\[Alpha]Up hUp[1][\[Rho]])]|>;
  
	
	S = SpinWeightedSpheroidalHarmonicS[s, l, m, a \[Omega]];
	Z = <|"\[ScriptCapitalI]"->1,"\[ScriptCapitalH]"->1|>(*hSource["Amplitudes"]*);
   assoc = <| "s" -> s, 
		     "l" -> l,
		     "j" -> j,
		     "m" -> m,
		     "n" -> n,
		     "k" -> k,
		     "a" -> a,
  		   "\[Omega]" -> \[Omega],
		     "Eigenvalue" -> hSource["Eigenvalue"],
 		    "Type" ->
               Which[
               {e, Abs[x]} == {0, 1}, {"LorenzGaugeReconstructionCircular","field"-> "\[Kappa]","Radius" -> p},
               e == 0, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Radius" -> p, "Inclination" -> x},
               Abs[x] == 1, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e},
               True, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e , "Inclination" -> x}],
 		    "rmin" -> rmin,
 		    "rmax" -> rmax,
 		    "Domain" -> domain,
		     "RadialFunctions" -> Ruser,
		     "DerivRadialFunctions" -> dRuser,
		     "AngularFunction" -> S,
		     "Amplitudes" -> Z,
		     "MatchingRadius"->r0,
		     "hMode" -> hSource,
		     "BCs"-><|"\[ScriptCapitalI]"->{\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI]},"\[ScriptCapitalH]"->{\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH]}|>,
		     "MatchingCoeff"-><|"\[ScriptCapitalI]"->\[Alpha]Up,"\[ScriptCapitalH]"->\[Alpha]In|>,
		     "PureRadial"-><|"\[ScriptCapitalI]"->Function[{\[Rho]},hSource["Amplitudes"]["\[ScriptCapitalI]"] \[Kappa]Up[0][\[Rho]]],"\[ScriptCapitalH]"->Function[{\[Rho]}, hSource["Amplitudes"]["\[ScriptCapitalH]"] \[Kappa]In[0][\[Rho]]]|>,
		     "PureRadialDeriv"-><|"\[ScriptCapitalI]"->Function[{\[Rho]},hSource["Amplitudes"]["\[ScriptCapitalI]"] \[Kappa]Up[1][\[Rho]]],"\[ScriptCapitalH]"->Function[{\[Rho]}, hSource["Amplitudes"]["\[ScriptCapitalH]"] \[Kappa]In[1][\[Rho]]]|>,
		     "\[Gamma]"->\[Gamma],
		     "hNum"-><|"\[ScriptCapitalI]"->Function[{\[Rho]}, hSource["Amplitudes"]["\[ScriptCapitalI]"] hUp[0][\[Rho]]],"\[ScriptCapitalH]"->Function[{\[Rho]}, hSource["Amplitudes"]["\[ScriptCapitalH]"] hIn[0][\[Rho]]]|>
		  
		     
		
		    |>;

  TeukolskyMode[assoc]
]


(* ::Subsection:: *)
(*Circular kappa*)


\[Kappa]Circular[m_Integer,lMax_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; AllTrue[orbit["Frequencies"], InexactNumberQ]:=
Module[{source, assoc, domain, Ruser, R, S, Z, \[Omega], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda], Sl, bl, rmin, rmax,r0, a, p, e, x,s=0,\[Gamma],hSource,rp,rm,\[CapitalOmega]p,iMax = 10,jMax = 5,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,
\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,\[Kappa]0Up,\[Kappa]Up,\[Kappa]In,\[Alpha]In,\[Alpha]Up, \[Alpha]2In, \[Alpha]2Up, \[Alpha]0In,\[Alpha]0Up,debug,h,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp,ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],
r,dRuser,BLs,DomainMax,DomainMin},
 
{a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};  
debug = OptionValue["Debug"];
If[orbit["Parametrization"] =!= "Mino",
Message[\[Kappa]PointParticleMode::mino, orbit["Parametrization"]];
Return[$Failed]];
If[!MatchQ[orbit["Type"], {"Bound", ___} | {"Unbound" | "MarginallyBound", "Circular", __}],
Message[\[Kappa]PointParticleMode::type, orbit["Type"]];
Return[$Failed]];
  
If[debug,Print["Starting"]];
\[CapitalOmega]\[Phi] ="\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Phi]\)]\)"/"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)"/. orbit["Frequencies"]; 
\[Omega] = m \[CapitalOmega]\[Phi];
  
rp = 1+Sqrt[1-a^2];
rm = 1-Sqrt[1-a^2];
\[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
	
domain = OptionValue["Domain"];
BLs = OptionValue["BoundaryLocations"];
	
{r\[ScriptCapitalH],r\[ScriptCapitalI]} = SetPrecision[If[MatchQ[BLs,{_?NumericQ,_?NumericQ}],BLs,{1+Sqrt[1-a^2]+10^(-6),4000}],Precision[p]];
{DomainMin,DomainMax} = SetPrecision[If[MatchQ[domain,{_?NumericQ,_?NumericQ}],domain,{r\[ScriptCapitalH],r\[ScriptCapitalI]}],Precision[p]];
	
	

If[debug,Print["Getting source"]];
hSource = 
If[MatchQ[OptionValue["hMode"], TeukolskyMode[_]],
OptionValue["hMode"],
TracePointParticleMode[l,m,0,0,orbit,"Domain"->domain]
];
	
\[Lambda] =hSource["Eigenvalue"];
If[debug,Print["Computing First set of recursion relations"]];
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
	
d\[Kappa]2[iMax];
c\[Kappa]2[iMax];

d\[Kappa]0[iMax];
c\[Kappa]0[iMax]; 
   
dh[iMax];
ch[iMax];    
 
  
\[Beta]in = (r\[ScriptCapitalH]-rp)^(-((2I rp \[CapitalOmega]p)/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p)/(rp-rm)) 2^(2 I \[CapitalOmega]p) E^(- I \[CapitalOmega]p rp);
\[Beta]up = E^(I \[Omega] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega]);
	
d\[Beta]in = -I 2^(1+2 I \[CapitalOmega]p) E^(-I rp \[CapitalOmega]p) (r\[ScriptCapitalH]-rp)^(-1-(2 I rp \[CapitalOmega]p)/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p)/(-rm+rp)) \[CapitalOmega]p;
d\[Beta]up = I 2^(1-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(-1+2 I \[Omega]) \[Omega]+I 2^(-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(2 I \[Omega]) \[Omega];
 
\[Kappa]2\[ScriptCapitalI] =\[Beta]up Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,iMax}];
d\[Kappa]2\[ScriptCapitalI] =  Sum[c\[Kappa]2[i](\[Beta]up (-i)r\[ScriptCapitalI]^(-i-1)+ d\[Beta]up r\[ScriptCapitalI]^-i),{i,0,iMax}];
		
\[Kappa]2\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]2[i],{i,0,jMax}];
d\[Kappa]2\[ScriptCapitalH] =  Sum[d\[Kappa]2[i](\[Beta]in (i+1) (r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,jMax}];
	
\[Kappa]0\[ScriptCapitalI] = \[Beta]up r\[ScriptCapitalI]^-2 Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,iMax}];
d\[Kappa]0\[ScriptCapitalI] =  Sum[c\[Kappa]0[i](\[Beta]up (-2-i)r\[ScriptCapitalI]^(-i-3)+ d\[Beta]up r\[ScriptCapitalI]^(-i-2)),{i,0,iMax}];
  
\[Kappa]0\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]0[i],{i,0,jMax}];
d\[Kappa]0\[ScriptCapitalH] = Sum[d\[Kappa]0[i](\[Beta]in (i+1)(r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,jMax}];

h\[ScriptCapitalI] = 1/r\[ScriptCapitalI] \[Beta]up Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,iMax}];
dh\[ScriptCapitalI] = Sum[(r\[ScriptCapitalI]^(-i-1) d\[Beta]up - (i+1)r\[ScriptCapitalI]^(-i-2) \[Beta]up) ch[i],{i,0,iMax}];
			
h\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^i dh[i],{i,0,jMax}];
dh\[ScriptCapitalH] = Sum[((r\[ScriptCapitalH]-rp)^i d\[Beta]in + \[Beta]in i (r\[ScriptCapitalH]-rp)^(i-1)) dh[i],{i,0,jMax}];
	


    

  If[debug,Print["Check if a=0"]];
  If[a!=0,
  If[debug,Print["Calculating the rest of the recursion relations"]];
  
  
 (*There is some even/odd rule I can use to speed up gamma*)
  If[debug,Print["Calculating \[Gamma]"]];
  Sl = SpinWeightedSpheroidalHarmonicS[s, l, m, a \[Omega],"Method"->{"SphericalExpansion","NumTerms"->20}];
  bl = Sl["ExpansionCoefficients"];
  \[Gamma] = 2\[Pi] If[a \[Omega] == 0, \[ScriptC]2lj[l,j,m], With[{lmax = m+10},Sum[bl[\[ScriptL]p]bl[jp]\[ScriptC]2lj[\[ScriptL]p,jp,m],{\[ScriptL]p,m,lmax},{jp,m,lmax}]]];
  
  ,
  \[Kappa]0\[ScriptCapitalI] = 0;
  d\[Kappa]0\[ScriptCapitalI] = 0;
  \[Kappa]0\[ScriptCapitalH] =0 ;
  d\[Kappa]0\[ScriptCapitalH] = 0;
  \[Gamma] = 0;
  
  ];
  If[debug,Print["Solving ODEs"]];
	
	ODESystem\[ScriptCapitalH] = SetPrecision[{((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h[r],((-2+2 r) h'[r]+ (a^2-2 r+r^2)h''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h[r])==0,\[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],\[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH],h[r\[ScriptCapitalH]] == h\[ScriptCapitalH],h'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH]},Precision[p]];
	ODESystem\[ScriptCapitalI] = SetPrecision[{((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h[r],((-2+2 r) h'[r]+ (a^2-2 r+r^2)h''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h[r])==0,\[Kappa][r\[ScriptCapitalI]]==\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],\[Kappa]'[r\[ScriptCapitalI]]==d\[Kappa]2\[ScriptCapitalI] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI],h[r\[ScriptCapitalI]] == h\[ScriptCapitalI],h'[r\[ScriptCapitalI]]== dh\[ScriptCapitalI]},Precision[p]];
	
	
  {\[Kappa]In[0],\[Kappa]In[1],hIn[0],hIn[1]} = {\[Kappa],\[Kappa]',h,h'}/. NDSolve[
  ODESystem\[ScriptCapitalH],(*{((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(r^2+a^2 \[Gamma]) h[r],((-2+2 r) h'[r]+ (a^2-2 r+r^2)h''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h[r])==0,\[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],\[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH],h[r\[ScriptCapitalH]] == h\[ScriptCapitalH],h'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH]},*)
  {\[Kappa],\[Kappa]',h,h'},{r,DomainMin,r0},
  AccuracyGoal->.7 Precision[p],PrecisionGoal-> .7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  
  
  {\[Kappa]Up[0],\[Kappa]Up[1],hUp[0],hUp[1]} = {\[Kappa],\[Kappa]',h,h'}/. NDSolve[
  ODESystem\[ScriptCapitalI],(*{((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(r^2+a^2 \[Gamma]) h[r],((-2+2 r) h'[r]+ (a^2-2 r+r^2)h''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h[r])==0,\[Kappa][r\[ScriptCapitalI]]==\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],\[Kappa]'[r\[ScriptCapitalI]]==d\[Kappa]2\[ScriptCapitalI] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI],h[r\[ScriptCapitalI]] == h\[ScriptCapitalI],h'[r\[ScriptCapitalI]]== dh\[ScriptCapitalI]},*)
  {\[Kappa],\[Kappa]',h,h'},{r,r0,DomainMax},
  AccuracyGoal->.7 Precision[p],PrecisionGoal-> .7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  
  If[debug,Print["ODEs finished"]];
  {\[Alpha]In,\[Alpha]Up} = If[EvenQ[l+m], 
  {(hSource["Amplitudes"]["\[ScriptCapitalH]"] hUp[1][r0] \[Kappa]In[0][r0]-hSource["Amplitudes"]["\[ScriptCapitalH]"] hUp[0][r0] \[Kappa]In[1][r0]-hSource["Amplitudes"]["\[ScriptCapitalI]"] hUp[1][r0] \[Kappa]Up[0][r0]+hSource["Amplitudes"]["\[ScriptCapitalI]"] hUp[0][r0] \[Kappa]Up[1][r0])/(hSource["Amplitudes"]["\[ScriptCapitalH]"] (hIn[1][r0] hUp[0][r0]-hIn[0][r0] hUp[1][r0])),-((-hIn[1][r0] hSource["Amplitudes"]["\[ScriptCapitalH]"] \[Kappa]In[0][r0]+hIn[0][r0] hSource["Amplitudes"]["\[ScriptCapitalH]"] \[Kappa]In[1][r0]+hIn[1][r0] hSource["Amplitudes"]["\[ScriptCapitalI]"] \[Kappa]Up[0][r0]-hIn[0][r0] hSource["Amplitudes"]["\[ScriptCapitalI]"] \[Kappa]Up[1][r0])/(hSource["Amplitudes"]["\[ScriptCapitalI]"] (hIn[1][r0] hUp[0][r0]-hIn[0][r0] hUp[1][r0])))}
  ,{0,0}];

  Ruser = <|"In"->Function[{\[Rho]},2hSource["Amplitudes"]["\[ScriptCapitalH]"](\[Kappa]In[0][\[Rho]]+\[Alpha]In hIn[0][\[Rho]])],"Up"->Function[{\[Rho]},2hSource["Amplitudes"]["\[ScriptCapitalI]"](\[Kappa]Up[0][\[Rho]]+\[Alpha]Up hUp[0][\[Rho]])]|>;
  dRuser = <|"In"->Function[{\[Rho]},2hSource["Amplitudes"]["\[ScriptCapitalH]"](\[Kappa]In[1][\[Rho]]+\[Alpha]In hIn[1][\[Rho]])],"Up"->Function[{\[Rho]},2hSource["Amplitudes"]["\[ScriptCapitalI]"](\[Kappa]Up[1][\[Rho]]+\[Alpha]Up hUp[1][\[Rho]])]|>;
  
	
	S = SpinWeightedSpheroidalHarmonicS[s, l, m, a \[Omega]];
	Z = <|"\[ScriptCapitalI]"->1,"\[ScriptCapitalH]"->1|>(*hSource["Amplitudes"]*);
   assoc = <| "s" -> s, 
		     "l" -> l,
		     "j" -> j,
		     "m" -> m,
		     "n" -> n,
		     "k" -> k,
		     "a" -> a,
  		   "\[Omega]" -> \[Omega],
		     "Eigenvalue" -> hSource["Eigenvalue"],
 		    "Type" ->
               Which[
               {e, Abs[x]} == {0, 1}, {"LorenzGaugeReconstructionCircular","field"-> "\[Kappa]","Radius" -> p},
               e == 0, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Radius" -> p, "Inclination" -> x},
               Abs[x] == 1, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e},
               True, {"LorenzGaugeReconstructionSpherical","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e , "Inclination" -> x}],
 		    "rmin" -> rmin,
 		    "rmax" -> rmax,
 		    "Domain" -> domain,
		     "RadialFunctions" -> Ruser,
		     "DerivRadialFunctions" -> dRuser,
		     "AngularFunction" -> S,
		     "Amplitudes" -> Z,
		     "MatchingRadius"->r0,
		     "hMode" -> hSource,
		     "BCs"-><|"\[ScriptCapitalI]"->{\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI]},"\[ScriptCapitalH]"->{\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH]}|>,
		     "MatchingCoeff"-><|"\[ScriptCapitalI]"->\[Alpha]Up,"\[ScriptCapitalH]"->\[Alpha]In|>,
		     "PureRadial"-><|"\[ScriptCapitalI]"->Function[{\[Rho]},hSource["Amplitudes"]["\[ScriptCapitalI]"] \[Kappa]Up[0][\[Rho]]],"\[ScriptCapitalH]"->Function[{\[Rho]}, hSource["Amplitudes"]["\[ScriptCapitalH]"] \[Kappa]In[0][\[Rho]]]|>,
		     "PureRadialDeriv"-><|"\[ScriptCapitalI]"->Function[{\[Rho]},hSource["Amplitudes"]["\[ScriptCapitalI]"] \[Kappa]Up[1][\[Rho]]],"\[ScriptCapitalH]"->Function[{\[Rho]}, hSource["Amplitudes"]["\[ScriptCapitalH]"] \[Kappa]In[1][\[Rho]]]|>,
		     "\[Gamma]"->\[Gamma],
		     "hNum"-><|"\[ScriptCapitalI]"->Function[{\[Rho]}, hSource["Amplitudes"]["\[ScriptCapitalI]"] hUp[0][\[Rho]]],"\[ScriptCapitalH]"->Function[{\[Rho]}, hSource["Amplitudes"]["\[ScriptCapitalH]"] hIn[0][\[Rho]]]|>
		  
		     
		
		    |>;

  TeukolskyMode[assoc]
]


(* ::Section::Closed:: *)
(*End Package*)


End[];
EndPackage[];
