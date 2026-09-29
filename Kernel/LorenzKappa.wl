(* ::Package:: *)

(* ::Section:: *)
(* Begin Package*)


BeginPackage["Teukolsky`LorenzKappa`",
	{"Teukolsky`",
	 "Teukolsky`TeukolskyMode`",
	"Teukolsky`TeukolskyRadial`",
	 "Teukolsky`ConvolveSource`",
	 "Teukolsky`ConvolveLorenzSource`",
	 "KerrGeodesics`",
	 "KerrGeodesics`KerrGeoOrbit`",
     "KerrGeodesics`OrbitalFrequencies`",
	 "SpinWeightedSpheroidalHarmonics`"}
];


(* ::Subsection:: *)
(*Unprotect symbols*)


ClearAttributes[{KappaMode,\[Kappa]PointParticleMode,\[Kappa]ParticularSolution,KappaSchwarzschildSolution,KappaParticularMode,GammaCoupling}, {Protected}];


(* ::Subsection::Closed:: *)
(*Begin Private Session*)


Begin["`Private`"];


(* ::Subsection::Closed:: *)
(*Error messages*)


\[Kappa]PointParticleMode::hModes = "You must supply an association of n-modes of h`1` for the eccentric calculation";
\[Kappa]PointParticleMode::hModes = "You must supply a TeukolskyMode for h`1` for the circular calculation";
\[Kappa]PointParticleMode::BeyondDomain = "Trying to evaluate \[Kappa] outside the domain it is calculated in"


(* ::Section::Closed:: *)
(*Helper functions*)


rp[a_,M_] := M+Sqrt[M^2-a^2];
rm[a_,M_] := M-Sqrt[M^2-a^2];

f[r_] := 1-2/r;
rs[r_,a_]:=r+2/(rp[a,1]-rm[a,1]) (rp[a,1] Log[(r-rp[a,1])/2]-rm[a,1] Log[(r-rm[a,1])/2]);
\[CapitalDelta][r_,a_]:=r^2+a^2-2r;
K0[r_,a_,\[Omega]_,m_]:=(r^2+a^2)\[Omega] - m a;
\[Phi]Reg[r_,a_]:=a /(rp[a,1]-rm[a,1]) Log[(r-rp[a,1])/(r-rm[a,1])];


(* ::Subsection::Closed:: *)
(*Coupling*)


SphericalCoupling[l_,j_,m_]:=Quiet[(*1/(2\[Pi])*) (1/3 KroneckerDelta[l,j]+2/3 Sqrt[(2l+1)/(2j+1)]ClebschGordan[{l,m},{2,0},{j,m}]ClebschGordan[{l,0},{2,0},{j,0}]),{ClebschGordan::tri,ClebschGordan::phy}];
(*ExpansionCoeffs[l_,m_,0]:=KroneckerDelta[l,#]&;
ExpansionCoeffs[l_,m_,a\[Omega]_]:=Chop/@ SpinWeightedSpheroidalHarmonicS[0,l,m,a\[Omega],"Method"->{"SphericalExpansion","NumTerms"->20}]["ExpansionCoefficients"];

\[Gamma][\[ScriptL]_,j_,m_,a\[Omega]_]:=With[{lmax = m+10},Sum[ExpansionCoeffs[\[ScriptL],m,a\[Omega]][\[ScriptL]p]ExpansionCoeffs[j,m,a\[Omega]][jp]\[ScriptC]2lj[\[ScriptL]p,jp,m],{\[ScriptL]p,m,lmax},{jp,m,lmax}]]*)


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


\[Kappa]PointParticleMode[l_Integer, j_Integer, m_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; circularOrbitQ[orbit] :=
  \[Kappa]PointParticleMode[ l, j, m, 0, 0, orbit, opts]
  
\[Kappa]PointParticleMode[ l_Integer, j_Integer, m_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; sphericalOrbitQ[orbit] :=
	\[Kappa]PointParticleMode[l, j, m, 0, k, orbit, opts]
	
\[Kappa]PointParticleMode[ l_Integer, j_Integer, m_Integer, n_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; eccentricOrbitQ[orbit] :=
    \[Kappa]PointParticleMode[l, j, m, n, 0, orbit, opts]


(* ::Section:: *)
(*Boundary conditions*)


(* ::Subsubsection::Closed:: *)
(*From TPPMode (Means calculating the trace piece first, which isn't ideal)*)


KappaBCs[hMode_,{r\[ScriptCapitalH]_,r\[ScriptCapitalI]_}]:=Module[{a= hMode["a"],m = hMode["m"],\[Omega] = hMode["\[Omega]"],
\[Lambda] = hMode["AngularFunction"]["Eigenvalue"], Num\[ScriptCapitalI]Terms = 50,Num\[ScriptCapitalH]Terms = 10,
Zup = hMode["Amplitudes"]["\[ScriptCapitalI]"],Zin = hMode["Amplitudes"]["\[ScriptCapitalH]"],rp,rm,\[CapitalOmega]p, dh,
d\[Kappa]2,d\[Kappa]0 ,ch,c\[Kappa]2,c\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,h\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],dh\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalH],\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],
dh\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH]},
	rp = 1+Sqrt[1-a^2];
	rm = 1-Sqrt[1-a^2];
	\[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
	
	(*Recursion relations: Horizon*)
  (*h*)
	dh[i_]/;i<0=0;
	dh[0]=Zin;
	dh[i_]/;i>0:=dh[i]=-((I (-4 (-1+a^2) \[Omega]^2 dh[-4+i]-16 (-1+a^2) (1+Sqrt[1-a^2]) \[Omega]^2 dh[-3+i]-((a m-2 (1+Sqrt[1-a^2]) \[Omega])^2+2 I Sqrt[1-a^2] (-3+2 i) (-a m+2 (1+Sqrt[1-a^2]) \[Omega])-4 (1-a^2) (2+(-3+i) i-\[Lambda]-2 a m \[Omega]+4 (3-a^2+3 Sqrt[1-a^2]) \[Omega]^2)) dh[-2+i]-4 I Sqrt[1-a^2] (2 I+4 I i^2+a Sqrt[1-a^2] (3-4 i) m-2 I \[Lambda]-6 \[Omega]-6 Sqrt[1-a^2] \[Omega]+4 I a^3 m \[Omega]+8 I \[Omega]^2+8 I Sqrt[1-a^2] \[Omega]^2+i (-6 I+8 (1+Sqrt[1-a^2]) \[Omega])+a^2 (-2 I-4 I i^2-I m^2+2 I \[Lambda]+i (6 I-8 \[Omega])+6 \[Omega]-12 I \[Omega]^2-8 I Sqrt[1-a^2] \[Omega]^2)) dh[-1+i]))/(8 (1-a^2)^(3/2) i (2 I Sqrt[1-a^2] i-2 a m+4 (1+Sqrt[1-a^2]) \[Omega])));
  (*\[Kappa]^(2)*)
	d\[Kappa]2[i_]/;i<0=0;
	d\[Kappa]2[i_]/;i>-1:= d\[Kappa]2[i]=-((2 (-1+a^2) dh[-3+i]+4 (-1+a^2) (1+2 Sqrt[1-a^2]) dh[-2+i]-12 dh[-1+i]+22 a^2 dh[-1+i]-10 a^4 dh[-1+i]-12 Sqrt[1-a^2] dh[-1+i]+12 a^2 Sqrt[1-a^2] dh[-1+i]-8 dh[i]+16 a^2 dh[i]-8 a^4 dh[i]-8 Sqrt[1-a^2] dh[i]+12 a^2 Sqrt[1-a^2] dh[i]-4 a^4 Sqrt[1-a^2] dh[i]+4 \[Omega]^2 d\[Kappa]2[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]2[-4+i]+16 \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]2[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-4 i d\[Kappa]2[-2+i]+4 a^2 i d\[Kappa]2[-2+i]+4 i^2 d\[Kappa]2[-2+i]-4 a^2 i^2 d\[Kappa]2[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]2[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]2[-2+i]-a^2 m^2 d\[Kappa]2[-2+i]-4 \[Lambda] d\[Kappa]2[-2+i]+4 a^2 \[Lambda] d\[Kappa]2[-2+i]+4 I \[Omega] d\[Kappa]2[-2+i]-4 I a^2 \[Omega] d\[Kappa]2[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-2+i]-8 I i \[Omega] d\[Kappa]2[-2+i]+8 I a^2 i \[Omega] d\[Kappa]2[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-2+i]-4 a m \[Omega] d\[Kappa]2[-2+i]+8 a^3 m \[Omega] d\[Kappa]2[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-2+i]+40 \[Omega]^2 d\[Kappa]2[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]2[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]2[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]2[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]2[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]+4 I a m d\[Kappa]2[-1+i]-4 I a^3 m d\[Kappa]2[-1+i]+16 I a i m d\[Kappa]2[-1+i]-16 I a^3 i m d\[Kappa]2[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]2[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]-8 I \[Omega] d\[Kappa]2[-1+i]+8 I a^2 \[Omega] d\[Kappa]2[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]-32 I i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 i \[Omega] d\[Kappa]2[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-1+i]+32 \[Omega]^2 d\[Kappa]2[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]2[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]2[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*\[Kappa]^(0)*)
	d\[Kappa]0[i_]/;i<0=0;
	d\[Kappa]0[i_]/;i>-1:=d\[Kappa]0[i]= -((2 (-1+a^2) dh[-1+i]-4 (1-a^2)^(3/2) dh[i]+4 \[Omega]^2 d\[Kappa]0[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]0[-4+i]+16 \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]0[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-4 i d\[Kappa]0[-2+i]+4 a^2 i d\[Kappa]0[-2+i]+4 i^2 d\[Kappa]0[-2+i]-4 a^2 i^2 d\[Kappa]0[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]0[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]0[-2+i]-a^2 m^2 d\[Kappa]0[-2+i]-4 \[Lambda] d\[Kappa]0[-2+i]+4 a^2 \[Lambda] d\[Kappa]0[-2+i]+4 I \[Omega] d\[Kappa]0[-2+i]-4 I a^2 \[Omega] d\[Kappa]0[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-2+i]-8 I i \[Omega] d\[Kappa]0[-2+i]+8 I a^2 i \[Omega] d\[Kappa]0[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-2+i]-4 a m \[Omega] d\[Kappa]0[-2+i]+8 a^3 m \[Omega] d\[Kappa]0[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-2+i]+40 \[Omega]^2 d\[Kappa]0[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]0[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]0[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]0[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]0[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]+4 I a m d\[Kappa]0[-1+i]-4 I a^3 m d\[Kappa]0[-1+i]+16 I a i m d\[Kappa]0[-1+i]-16 I a^3 i m d\[Kappa]0[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]0[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]-8 I \[Omega] d\[Kappa]0[-1+i]+8 I a^2 \[Omega] d\[Kappa]0[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]-32 I i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 i \[Omega] d\[Kappa]0[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-1+i]+32 \[Omega]^2 d\[Kappa]0[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]0[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]0[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*Recursion relations: Infinity*)
  (*h*)
	ch[0]=Zup;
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
    dh[Num\[ScriptCapitalH]Terms];d\[Kappa]2[Num\[ScriptCapitalH]Terms];d\[Kappa]0[Num\[ScriptCapitalH]Terms];
    ch[Num\[ScriptCapitalI]Terms];c\[Kappa]2[Num\[ScriptCapitalI]Terms];c\[Kappa]0[Num\[ScriptCapitalI]Terms];
  (*Define Asymptotic Phases*)
  
  \[Beta]in = (r\[ScriptCapitalH]-rp)^(-((2I rp \[CapitalOmega]p)/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p)/(rp-rm)) 2^(2 I \[CapitalOmega]p) E^(- I \[CapitalOmega]p rp);
  \[Beta]up = E^(I \[Omega] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega]);
  d\[Beta]in = -I 2^(1+2 I \[CapitalOmega]p) E^(-I rp \[CapitalOmega]p) (r\[ScriptCapitalH]-rp)^(-1-(2 I rp \[CapitalOmega]p)/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p)/(-rm+rp)) \[CapitalOmega]p;
  d\[Beta]up = I 2^(1-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(-1+2 I \[Omega]) \[Omega]+I 2^(-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(2 I \[Omega]) \[Omega];
  
  (*Put together asymptotic series*)
  \[Kappa]2\[ScriptCapitalI] =\[Beta]up Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]2\[ScriptCapitalI] =  Sum[c\[Kappa]2[i](\[Beta]up (-i)r\[ScriptCapitalI]^(-i-1)+ d\[Beta]up r\[ScriptCapitalI]^-i),{i,0,Num\[ScriptCapitalI]Terms}];
  \[Kappa]0\[ScriptCapitalI] = \[Beta]up r\[ScriptCapitalI]^-2 Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]0\[ScriptCapitalI] =  Sum[c\[Kappa]0[i](\[Beta]up (-2-i)r\[ScriptCapitalI]^(-i-3)+ d\[Beta]up r\[ScriptCapitalI]^(-i-2)),{i,0,Num\[ScriptCapitalI]Terms}];
  h\[ScriptCapitalI] = 1/r\[ScriptCapitalI] \[Beta]up Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,Num\[ScriptCapitalI]Terms}];
  dh\[ScriptCapitalI]= Sum[(r\[ScriptCapitalI]^(-i-1) d\[Beta]up - (i+1)r\[ScriptCapitalI]^(-i-2) \[Beta]up) ch[i],{i,0,Num\[ScriptCapitalI]Terms}];
  
  \[Kappa]2\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]2[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]2\[ScriptCapitalH] =  Sum[d\[Kappa]2[i](\[Beta]in (i+1) (r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  \[Kappa]0\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]0[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]0\[ScriptCapitalH] = Sum[d\[Kappa]0[i](\[Beta]in (i+1)(r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  h\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^i dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  dh\[ScriptCapitalH] = Sum[((r\[ScriptCapitalH]-rp)^i d\[Beta]in + \[Beta]in i (r\[ScriptCapitalH]-rp)^(i-1)) dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  
  <|"h\[ScriptCapitalI]"->h\[ScriptCapitalI],"\[Kappa]2\[ScriptCapitalI]"->\[Kappa]2\[ScriptCapitalI],"\[Kappa]0\[ScriptCapitalI]"->\[Kappa]0\[ScriptCapitalI],"dh\[ScriptCapitalI]"->dh\[ScriptCapitalI],"d\[Kappa]2\[ScriptCapitalI]"->d\[Kappa]2\[ScriptCapitalI],"d\[Kappa]0\[ScriptCapitalI]"->d\[Kappa]0\[ScriptCapitalI],"h\[ScriptCapitalH]"->h\[ScriptCapitalH],"\[Kappa]2\[ScriptCapitalH]"->\[Kappa]2\[ScriptCapitalH],"\[Kappa]0\[ScriptCapitalH]"->\[Kappa]0\[ScriptCapitalH],"dh\[ScriptCapitalH]"->dh\[ScriptCapitalH],"d\[Kappa]2\[ScriptCapitalH]"->d\[Kappa]2\[ScriptCapitalH],"d\[Kappa]0\[ScriptCapitalH]"->d\[Kappa]0\[ScriptCapitalH] |>
]


(* ::Subsubsection::Closed:: *)
(*with variables*)


KappaBCs[m_,a_,\[Omega]_,\[Lambda]_,Amplitudes_,{r\[ScriptCapitalH]_,r\[ScriptCapitalI]_}]:=Module[{Num\[ScriptCapitalI]Terms = 50,Num\[ScriptCapitalH]Terms = 10,
Zup = Amplitudes["\[ScriptCapitalI]"],Zin = Amplitudes["\[ScriptCapitalH]"],rp,rm,\[CapitalOmega]p, dh,
d\[Kappa]2,d\[Kappa]0 ,ch,c\[Kappa]2,c\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,h\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],dh\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalH],\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],
dh\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH]},
	rp = 1+Sqrt[1-a^2];
	rm = 1-Sqrt[1-a^2];
	\[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
	
	(*Recursion relations: Horizon*)
  (*h*)
	dh[i_]/;i<0=0;
	dh[0]=Zin;
	dh[i_]/;i>0:=dh[i]=-((I (-4 (-1+a^2) \[Omega]^2 dh[-4+i]-16 (-1+a^2) (1+Sqrt[1-a^2]) \[Omega]^2 dh[-3+i]-((a m-2 (1+Sqrt[1-a^2]) \[Omega])^2+2 I Sqrt[1-a^2] (-3+2 i) (-a m+2 (1+Sqrt[1-a^2]) \[Omega])-4 (1-a^2) (2+(-3+i) i-\[Lambda]-2 a m \[Omega]+4 (3-a^2+3 Sqrt[1-a^2]) \[Omega]^2)) dh[-2+i]-4 I Sqrt[1-a^2] (2 I+4 I i^2+a Sqrt[1-a^2] (3-4 i) m-2 I \[Lambda]-6 \[Omega]-6 Sqrt[1-a^2] \[Omega]+4 I a^3 m \[Omega]+8 I \[Omega]^2+8 I Sqrt[1-a^2] \[Omega]^2+i (-6 I+8 (1+Sqrt[1-a^2]) \[Omega])+a^2 (-2 I-4 I i^2-I m^2+2 I \[Lambda]+i (6 I-8 \[Omega])+6 \[Omega]-12 I \[Omega]^2-8 I Sqrt[1-a^2] \[Omega]^2)) dh[-1+i]))/(8 (1-a^2)^(3/2) i (2 I Sqrt[1-a^2] i-2 a m+4 (1+Sqrt[1-a^2]) \[Omega])));
  (*\[Kappa]^(2)*)
	d\[Kappa]2[i_]/;i<0=0;
	d\[Kappa]2[i_]/;i>-1:= d\[Kappa]2[i]=-((2 (-1+a^2) dh[-3+i]+4 (-1+a^2) (1+2 Sqrt[1-a^2]) dh[-2+i]-12 dh[-1+i]+22 a^2 dh[-1+i]-10 a^4 dh[-1+i]-12 Sqrt[1-a^2] dh[-1+i]+12 a^2 Sqrt[1-a^2] dh[-1+i]-8 dh[i]+16 a^2 dh[i]-8 a^4 dh[i]-8 Sqrt[1-a^2] dh[i]+12 a^2 Sqrt[1-a^2] dh[i]-4 a^4 Sqrt[1-a^2] dh[i]+4 \[Omega]^2 d\[Kappa]2[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]2[-4+i]+16 \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]2[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-4 i d\[Kappa]2[-2+i]+4 a^2 i d\[Kappa]2[-2+i]+4 i^2 d\[Kappa]2[-2+i]-4 a^2 i^2 d\[Kappa]2[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]2[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]2[-2+i]-a^2 m^2 d\[Kappa]2[-2+i]-4 \[Lambda] d\[Kappa]2[-2+i]+4 a^2 \[Lambda] d\[Kappa]2[-2+i]+4 I \[Omega] d\[Kappa]2[-2+i]-4 I a^2 \[Omega] d\[Kappa]2[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-2+i]-8 I i \[Omega] d\[Kappa]2[-2+i]+8 I a^2 i \[Omega] d\[Kappa]2[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-2+i]-4 a m \[Omega] d\[Kappa]2[-2+i]+8 a^3 m \[Omega] d\[Kappa]2[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-2+i]+40 \[Omega]^2 d\[Kappa]2[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]2[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]2[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]2[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]2[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]+4 I a m d\[Kappa]2[-1+i]-4 I a^3 m d\[Kappa]2[-1+i]+16 I a i m d\[Kappa]2[-1+i]-16 I a^3 i m d\[Kappa]2[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]2[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]-8 I \[Omega] d\[Kappa]2[-1+i]+8 I a^2 \[Omega] d\[Kappa]2[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]-32 I i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 i \[Omega] d\[Kappa]2[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-1+i]+32 \[Omega]^2 d\[Kappa]2[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]2[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]2[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*\[Kappa]^(0)*)
	d\[Kappa]0[i_]/;i<0=0;
	d\[Kappa]0[i_]/;i>-1:=d\[Kappa]0[i]= -((2 (-1+a^2) dh[-1+i]-4 (1-a^2)^(3/2) dh[i]+4 \[Omega]^2 d\[Kappa]0[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]0[-4+i]+16 \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]0[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-4 i d\[Kappa]0[-2+i]+4 a^2 i d\[Kappa]0[-2+i]+4 i^2 d\[Kappa]0[-2+i]-4 a^2 i^2 d\[Kappa]0[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]0[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]0[-2+i]-a^2 m^2 d\[Kappa]0[-2+i]-4 \[Lambda] d\[Kappa]0[-2+i]+4 a^2 \[Lambda] d\[Kappa]0[-2+i]+4 I \[Omega] d\[Kappa]0[-2+i]-4 I a^2 \[Omega] d\[Kappa]0[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-2+i]-8 I i \[Omega] d\[Kappa]0[-2+i]+8 I a^2 i \[Omega] d\[Kappa]0[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-2+i]-4 a m \[Omega] d\[Kappa]0[-2+i]+8 a^3 m \[Omega] d\[Kappa]0[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-2+i]+40 \[Omega]^2 d\[Kappa]0[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]0[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]0[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]0[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]0[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]+4 I a m d\[Kappa]0[-1+i]-4 I a^3 m d\[Kappa]0[-1+i]+16 I a i m d\[Kappa]0[-1+i]-16 I a^3 i m d\[Kappa]0[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]0[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]-8 I \[Omega] d\[Kappa]0[-1+i]+8 I a^2 \[Omega] d\[Kappa]0[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]-32 I i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 i \[Omega] d\[Kappa]0[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-1+i]+32 \[Omega]^2 d\[Kappa]0[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]0[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]0[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*Recursion relations: Infinity*)
  (*h*)
	ch[0]=Zup;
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
    dh[Num\[ScriptCapitalH]Terms];d\[Kappa]2[Num\[ScriptCapitalH]Terms];d\[Kappa]0[Num\[ScriptCapitalH]Terms];
    ch[Num\[ScriptCapitalI]Terms];c\[Kappa]2[Num\[ScriptCapitalI]Terms];c\[Kappa]0[Num\[ScriptCapitalI]Terms];
  (*Define Asymptotic Phases*)
  
  \[Beta]in = (r\[ScriptCapitalH]-rp)^(-((2I rp \[CapitalOmega]p)/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p)/(rp-rm)) 2^(2 I \[CapitalOmega]p) E^(- I \[CapitalOmega]p rp);
  \[Beta]up = E^(I \[Omega] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega]);
  d\[Beta]in = -I 2^(1+2 I \[CapitalOmega]p) E^(-I rp \[CapitalOmega]p) (r\[ScriptCapitalH]-rp)^(-1-(2 I rp \[CapitalOmega]p)/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p)/(-rm+rp)) \[CapitalOmega]p;
  d\[Beta]up = I 2^(1-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(-1+2 I \[Omega]) \[Omega]+I 2^(-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(2 I \[Omega]) \[Omega];
  
  (*Put together asymptotic series*)
  \[Kappa]2\[ScriptCapitalI] =\[Beta]up Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]2\[ScriptCapitalI] =  Sum[c\[Kappa]2[i](\[Beta]up (-i)r\[ScriptCapitalI]^(-i-1)+ d\[Beta]up r\[ScriptCapitalI]^-i),{i,0,Num\[ScriptCapitalI]Terms}];
  \[Kappa]0\[ScriptCapitalI] = \[Beta]up r\[ScriptCapitalI]^-2 Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]0\[ScriptCapitalI] =  Sum[c\[Kappa]0[i](\[Beta]up (-2-i)r\[ScriptCapitalI]^(-i-3)+ d\[Beta]up r\[ScriptCapitalI]^(-i-2)),{i,0,Num\[ScriptCapitalI]Terms}];
  h\[ScriptCapitalI] = 1/r\[ScriptCapitalI] \[Beta]up Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,Num\[ScriptCapitalI]Terms}];
  dh\[ScriptCapitalI]= Sum[(r\[ScriptCapitalI]^(-i-1) d\[Beta]up - (i+1)r\[ScriptCapitalI]^(-i-2) \[Beta]up) ch[i],{i,0,Num\[ScriptCapitalI]Terms}];
  
  \[Kappa]2\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]2[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]2\[ScriptCapitalH] =  Sum[d\[Kappa]2[i](\[Beta]in (i+1) (r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  \[Kappa]0\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]0[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]0\[ScriptCapitalH] = Sum[d\[Kappa]0[i](\[Beta]in (i+1)(r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  h\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^i dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  dh\[ScriptCapitalH] = Sum[((r\[ScriptCapitalH]-rp)^i d\[Beta]in + \[Beta]in i (r\[ScriptCapitalH]-rp)^(i-1)) dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  
  <|"h\[ScriptCapitalI]"->h\[ScriptCapitalI],"\[Kappa]2\[ScriptCapitalI]"->\[Kappa]2\[ScriptCapitalI],"\[Kappa]0\[ScriptCapitalI]"->\[Kappa]0\[ScriptCapitalI],"dh\[ScriptCapitalI]"->dh\[ScriptCapitalI],"d\[Kappa]2\[ScriptCapitalI]"->d\[Kappa]2\[ScriptCapitalI],"d\[Kappa]0\[ScriptCapitalI]"->d\[Kappa]0\[ScriptCapitalI],"h\[ScriptCapitalH]"->h\[ScriptCapitalH],"\[Kappa]2\[ScriptCapitalH]"->\[Kappa]2\[ScriptCapitalH],"\[Kappa]0\[ScriptCapitalH]"->\[Kappa]0\[ScriptCapitalH],"dh\[ScriptCapitalH]"->dh\[ScriptCapitalH],"d\[Kappa]2\[ScriptCapitalH]"->d\[Kappa]2\[ScriptCapitalH],"d\[Kappa]0\[ScriptCapitalH]"->d\[Kappa]0\[ScriptCapitalH] |>
]


(* ::Subsubsection::Closed:: *)
(*pade approximant  (Unreliable)*)


KappaBCsPade[m_,a_,\[Omega]_,\[Lambda]_,Amplitudes_,{r\[ScriptCapitalH]_,r\[ScriptCapitalI]_}]:=Module[{n1=20,n2=20, Num\[ScriptCapitalI]Terms,Num\[ScriptCapitalH]Terms = 20,
Zup = Amplitudes["\[ScriptCapitalI]"],Zin = Amplitudes["\[ScriptCapitalH]"],rp,rm,\[CapitalOmega]p, dh,
d\[Kappa]2,d\[Kappa]0 ,ch,c\[Kappa]2,c\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,h\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],dh\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalH],\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],
dh\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],P,Q,x,Set0,Set1,Set2,Qs,Ps,htemp,\[Kappa]2temp,\[Kappa]0temp},
	Num\[ScriptCapitalI]Terms = n1+n2+1;
	rp = 1+Sqrt[1-a^2];
	rm = 1-Sqrt[1-a^2];
	\[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
	
	(*Recursion relations: Horizon*)
  (*h*)
	dh[i_]/;i<0=0;
	dh[0]=Zin;
	dh[i_]/;i>0:=dh[i]=-((I (-4 (-1+a^2) \[Omega]^2 dh[-4+i]-16 (-1+a^2) (1+Sqrt[1-a^2]) \[Omega]^2 dh[-3+i]-((a m-2 (1+Sqrt[1-a^2]) \[Omega])^2+2 I Sqrt[1-a^2] (-3+2 i) (-a m+2 (1+Sqrt[1-a^2]) \[Omega])-4 (1-a^2) (2+(-3+i) i-\[Lambda]-2 a m \[Omega]+4 (3-a^2+3 Sqrt[1-a^2]) \[Omega]^2)) dh[-2+i]-4 I Sqrt[1-a^2] (2 I+4 I i^2+a Sqrt[1-a^2] (3-4 i) m-2 I \[Lambda]-6 \[Omega]-6 Sqrt[1-a^2] \[Omega]+4 I a^3 m \[Omega]+8 I \[Omega]^2+8 I Sqrt[1-a^2] \[Omega]^2+i (-6 I+8 (1+Sqrt[1-a^2]) \[Omega])+a^2 (-2 I-4 I i^2-I m^2+2 I \[Lambda]+i (6 I-8 \[Omega])+6 \[Omega]-12 I \[Omega]^2-8 I Sqrt[1-a^2] \[Omega]^2)) dh[-1+i]))/(8 (1-a^2)^(3/2) i (2 I Sqrt[1-a^2] i-2 a m+4 (1+Sqrt[1-a^2]) \[Omega])));
  (*\[Kappa]^(2)*)
	d\[Kappa]2[i_]/;i<0=0;
	d\[Kappa]2[i_]/;i>-1:= d\[Kappa]2[i]=-((2 (-1+a^2) dh[-3+i]+4 (-1+a^2) (1+2 Sqrt[1-a^2]) dh[-2+i]-12 dh[-1+i]+22 a^2 dh[-1+i]-10 a^4 dh[-1+i]-12 Sqrt[1-a^2] dh[-1+i]+12 a^2 Sqrt[1-a^2] dh[-1+i]-8 dh[i]+16 a^2 dh[i]-8 a^4 dh[i]-8 Sqrt[1-a^2] dh[i]+12 a^2 Sqrt[1-a^2] dh[i]-4 a^4 Sqrt[1-a^2] dh[i]+4 \[Omega]^2 d\[Kappa]2[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]2[-4+i]+16 \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]2[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-4 i d\[Kappa]2[-2+i]+4 a^2 i d\[Kappa]2[-2+i]+4 i^2 d\[Kappa]2[-2+i]-4 a^2 i^2 d\[Kappa]2[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]2[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]2[-2+i]-a^2 m^2 d\[Kappa]2[-2+i]-4 \[Lambda] d\[Kappa]2[-2+i]+4 a^2 \[Lambda] d\[Kappa]2[-2+i]+4 I \[Omega] d\[Kappa]2[-2+i]-4 I a^2 \[Omega] d\[Kappa]2[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-2+i]-8 I i \[Omega] d\[Kappa]2[-2+i]+8 I a^2 i \[Omega] d\[Kappa]2[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-2+i]-4 a m \[Omega] d\[Kappa]2[-2+i]+8 a^3 m \[Omega] d\[Kappa]2[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-2+i]+40 \[Omega]^2 d\[Kappa]2[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]2[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]2[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]2[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]2[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]+4 I a m d\[Kappa]2[-1+i]-4 I a^3 m d\[Kappa]2[-1+i]+16 I a i m d\[Kappa]2[-1+i]-16 I a^3 i m d\[Kappa]2[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]2[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]-8 I \[Omega] d\[Kappa]2[-1+i]+8 I a^2 \[Omega] d\[Kappa]2[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]-32 I i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 i \[Omega] d\[Kappa]2[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-1+i]+32 \[Omega]^2 d\[Kappa]2[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]2[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]2[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*\[Kappa]^(0)*)
	d\[Kappa]0[i_]/;i<0=0;
	d\[Kappa]0[i_]/;i>-1:=d\[Kappa]0[i]= -((2 (-1+a^2) dh[-1+i]-4 (1-a^2)^(3/2) dh[i]+4 \[Omega]^2 d\[Kappa]0[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]0[-4+i]+16 \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]0[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-4 i d\[Kappa]0[-2+i]+4 a^2 i d\[Kappa]0[-2+i]+4 i^2 d\[Kappa]0[-2+i]-4 a^2 i^2 d\[Kappa]0[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]0[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]0[-2+i]-a^2 m^2 d\[Kappa]0[-2+i]-4 \[Lambda] d\[Kappa]0[-2+i]+4 a^2 \[Lambda] d\[Kappa]0[-2+i]+4 I \[Omega] d\[Kappa]0[-2+i]-4 I a^2 \[Omega] d\[Kappa]0[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-2+i]-8 I i \[Omega] d\[Kappa]0[-2+i]+8 I a^2 i \[Omega] d\[Kappa]0[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-2+i]-4 a m \[Omega] d\[Kappa]0[-2+i]+8 a^3 m \[Omega] d\[Kappa]0[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-2+i]+40 \[Omega]^2 d\[Kappa]0[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]0[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]0[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]0[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]0[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]+4 I a m d\[Kappa]0[-1+i]-4 I a^3 m d\[Kappa]0[-1+i]+16 I a i m d\[Kappa]0[-1+i]-16 I a^3 i m d\[Kappa]0[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]0[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]-8 I \[Omega] d\[Kappa]0[-1+i]+8 I a^2 \[Omega] d\[Kappa]0[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]-32 I i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 i \[Omega] d\[Kappa]0[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-1+i]+32 \[Omega]^2 d\[Kappa]0[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]0[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]0[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*Recursion relations: Infinity*)
  (*h*)
	ch[0]=Zup;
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
    dh[Num\[ScriptCapitalH]Terms];d\[Kappa]2[Num\[ScriptCapitalH]Terms];d\[Kappa]0[Num\[ScriptCapitalH]Terms];
    ch[Num\[ScriptCapitalI]Terms];c\[Kappa]2[Num\[ScriptCapitalI]Terms];c\[Kappa]0[Num\[ScriptCapitalI]Terms];
  (*Define Asymptotic Phases*)
  
  \[Beta]in = (r\[ScriptCapitalH]-rp)^(-((2I rp \[CapitalOmega]p)/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p)/(rp-rm)) 2^(2 I \[CapitalOmega]p) E^(- I \[CapitalOmega]p rp);
  \[Beta]up = E^(I \[Omega] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega]);
  d\[Beta]in = -I 2^(1+2 I \[CapitalOmega]p) E^(-I rp \[CapitalOmega]p) (r\[ScriptCapitalH]-rp)^(-1-(2 I rp \[CapitalOmega]p)/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p)/(-rm+rp)) \[CapitalOmega]p;
  d\[Beta]up = I 2^(1-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(-1+2 I \[Omega]) \[Omega]+I 2^(-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(2 I \[Omega]) \[Omega];
  
  (*Put together asymptotic series*)
(*h~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
Set0 = Thread[CoefficientList[Expand[(1+ Sum[Q[i]x^i,{i,1,n2}])Sum[ch[i]x^i,{i,0,n1+n2+1}]-Sum[P[i]x^i,{i,0,n1}]]
,x]==0];


Set1 = Set0[[;;n1+1]];
Set2 = Set0[[n1+2;;n1+n2+1]];
Qs =Solve[Set2,Table[Q[i],{i,1,n2}]][[1]];
Ps = Solve[Set1,Table[P[i],{i,0,n1}]][[1]]/.Qs//Simplify;

htemp =1/r\[ScriptCapitalI] Sum[(r\[ScriptCapitalI]^-i) P[i],{i,0,n1}]/(1+Sum[(r\[ScriptCapitalI]^-i) Q[i],{i,1,n2}])/.Ps/.Qs;
  h\[ScriptCapitalI] =  \[Beta]up htemp;
(*\[Kappa]2~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
Set0 = Thread[CoefficientList[Expand[(1+ Sum[Q[i]x^i,{i,1,n2}])Sum[c\[Kappa]2[i]x^i,{i,0,n1+n2+1}]-Sum[P[i]x^i,{i,0,n1}]]
,x]==0];


Set1 = Set0[[;;n1+1]];
Set2 = Set0[[n1+2;;n1+n2+1]];
Qs =Solve[Set2,Table[Q[i],{i,1,n2}]][[1]];
Ps = Solve[Set1,Table[P[i],{i,0,n1}]][[1]]/.Qs//Simplify;

\[Kappa]2temp =   Sum[(r\[ScriptCapitalI]^-i) P[i],{i,0,n1}]/(1+Sum[(r\[ScriptCapitalI]^-i) Q[i],{i,1,n2}])/.Ps/.Qs;
  \[Kappa]2\[ScriptCapitalI] = \[Beta]up \[Kappa]2temp/.Ps/.Qs;
(*\[Kappa]0~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
Set0 = Thread[CoefficientList[Expand[(1+ Sum[Q[i]x^i,{i,1,n2}])Sum[c\[Kappa]0[i]x^i,{i,0,n1+n2+1}]-Sum[P[i]x^i,{i,0,n1}]]
,x]==0];


Set1 = Set0[[;;n1+1]];
Set2 = Set0[[n1+2;;n1+n2+1]];
Qs =Solve[Set2,Table[Q[i],{i,1,n2}]][[1]];
Ps = Solve[Set1,Table[P[i],{i,0,n1}]][[1]]/.Qs//Simplify;

\[Kappa]0temp = r\[ScriptCapitalI]^-2 Sum[(r\[ScriptCapitalI]^-i) P[i],{i,0,n1}]/(1+Sum[(r\[ScriptCapitalI]^-i) Q[i],{i,1,n2}])/.Ps/.Qs;
  \[Kappa]0\[ScriptCapitalI] = \[Beta]up \[Kappa]0temp;
(*dh~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
 Set0 = Thread[CoefficientList[Expand[(1+ Sum[Q[i]x^i,{i,1,n2}])Sum[(i+1)ch[i]x^i,{i,0,n1+n2+1}]-Sum[P[i]x^i,{i,0,n1}]],x]==0];
Set1 = Set0[[;;n1+1]];
Set2 = Set0[[n1+2;;n1+n2+1]];
Qs =Solve[Set2,Table[Q[i],{i,1,n2}]][[1]];
Ps = Solve[Set1,Table[P[i],{i,0,n1}]][[1]]/.Qs//Simplify;

  dh\[ScriptCapitalI] = d\[Beta]up htemp- r\[ScriptCapitalI]^-2 \[Beta]up Sum[(r\[ScriptCapitalI]^-i) P[i],{i,0,n1}]/(1+Sum[(r\[ScriptCapitalI]^-i) Q[i],{i,1,n2}])/.Ps/.Qs;

(*d\[Kappa]2~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)

Set0 = Thread[CoefficientList[Expand[(1+ Sum[Q[i]x^i,{i,1,n2}])Sum[i c\[Kappa]2[i]x^i,{i,0,n1+n2+1}]-Sum[P[i]x^i,{i,0,n1}]],x]==0];
Set1 = Set0[[;;n1+1]];
Set2 = Set0[[n1+2;;n1+n2+1]];
Qs =Solve[Set2,Table[Q[i],{i,1,n2}]][[1]];
Ps = Solve[Set1,Table[P[i],{i,0,n1}]][[1]]/.Qs//Simplify;

 d\[Kappa]2\[ScriptCapitalI] =  d\[Beta]up \[Kappa]2temp - \[Beta]up r\[ScriptCapitalI]^-1  Sum[(r\[ScriptCapitalI]^-i) P[i],{i,0,n1}]/(1+Sum[(r\[ScriptCapitalI]^-i) Q[i],{i,1,n2}])/.Ps/.Qs;

(*d\[Kappa]0~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
Set0 = Thread[CoefficientList[Expand[(1+ Sum[Q[i]x^i,{i,1,n2}])Sum[(2+i) c\[Kappa]0[i]x^i,{i,0,n1+n2+1}]-Sum[P[i]x^i,{i,0,n1}]],x]==0];
Set1 = Set0[[;;n1+1]];
Set2 = Set0[[n1+2;;n1+n2+1]];
Qs =Solve[Set2,Table[Q[i],{i,1,n2}]][[1]];
Ps = Solve[Set1,Table[P[i],{i,0,n1}]][[1]]/.Qs//Simplify;

 d\[Kappa]0\[ScriptCapitalI] = d\[Beta]up \[Kappa]0temp -  \[Beta]up r\[ScriptCapitalI]^-3 Sum[(r\[ScriptCapitalI]^-i) P[i],{i,0,n1}]/(1+Sum[(r\[ScriptCapitalI]^-i) Q[i],{i,1,n2}])/.Ps/.Qs;
(*Horizon stuff*)
\[Kappa]2\[ScriptCapitalH]   = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]2[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]2\[ScriptCapitalH] =  Sum[d\[Kappa]2[i](\[Beta]in (i+1) (r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  \[Kappa]0\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]0[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]0\[ScriptCapitalH] = Sum[d\[Kappa]0[i](\[Beta]in (i+1)(r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  h\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^i dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  dh\[ScriptCapitalH] = Sum[((r\[ScriptCapitalH]-rp)^i d\[Beta]in + \[Beta]in i (r\[ScriptCapitalH]-rp)^(i-1)) dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  
  <|"h\[ScriptCapitalI]"->h\[ScriptCapitalI],"\[Kappa]2\[ScriptCapitalI]"->\[Kappa]2\[ScriptCapitalI],"\[Kappa]0\[ScriptCapitalI]"->\[Kappa]0\[ScriptCapitalI],"dh\[ScriptCapitalI]"->dh\[ScriptCapitalI],"d\[Kappa]2\[ScriptCapitalI]"->d\[Kappa]2\[ScriptCapitalI],"d\[Kappa]0\[ScriptCapitalI]"->d\[Kappa]0\[ScriptCapitalI],"h\[ScriptCapitalH]"->h\[ScriptCapitalH],"\[Kappa]2\[ScriptCapitalH]"->\[Kappa]2\[ScriptCapitalH],"\[Kappa]0\[ScriptCapitalH]"->\[Kappa]0\[ScriptCapitalH],"dh\[ScriptCapitalH]"->dh\[ScriptCapitalH],"d\[Kappa]2\[ScriptCapitalH]"->d\[Kappa]2\[ScriptCapitalH],"d\[Kappa]0\[ScriptCapitalH]"->d\[Kappa]0\[ScriptCapitalH] |>
];


(* ::Subsubsection::Closed:: *)
(*With convergence checks*)


KappaUpBC[l_,m_,a_,\[Omega]_,\[Lambda]_]:=Module[{ch,c\[Kappa]2,c\[Kappa]0,\[Beta]up,d\[Beta]up,h\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],dh\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],r\[ScriptCapitalI],rInit,nInit,n,tol,Num\[ScriptCapitalI]Terms,hSumOld,
hSumNew,\[Kappa]2SumOld,\[Kappa]2SumNew,\[Kappa]0SumOld,\[Kappa]0SumNew},
rInit =(l+1/2)/Abs[\[Omega]];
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
tol = 10^(-(7/10)Precision[a]); (* Slightly arbitrary but fine for now *)
hSumOld = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n-1}];
hSumNew = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n}];
\[Kappa]2SumOld = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n-1}];
\[Kappa]2SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n-1}];
\[Kappa]0SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n}];
While[Abs[1-hSumNew/hSumOld]>tol &&Abs[1-\[Kappa]2SumNew/\[Kappa]2SumOld]>tol&&Abs[1-\[Kappa]0SumNew/\[Kappa]0SumOld]>tol,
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
   
  <|"h\[ScriptCapitalI]"->h\[ScriptCapitalI],"\[Kappa]2\[ScriptCapitalI]"->\[Kappa]2\[ScriptCapitalI],"\[Kappa]0\[ScriptCapitalI]"->\[Kappa]0\[ScriptCapitalI],"dh\[ScriptCapitalI]"->dh\[ScriptCapitalI],"d\[Kappa]2\[ScriptCapitalI]"->d\[Kappa]2\[ScriptCapitalI],"d\[Kappa]0\[ScriptCapitalI]"->d\[Kappa]0\[ScriptCapitalI] ,"n\[ScriptCapitalI]"->n,"r\[ScriptCapitalI]"->r\[ScriptCapitalI]|>
];



KappaInBC[l_,m_,a_,\[Omega]_,\[Lambda]_]:=Module[{Num\[ScriptCapitalH]Terms,rp,rm,\[CapitalOmega]p, dh,d\[Kappa]2,d\[Kappa]0,\[Beta]in,d\[Beta]in,h\[ScriptCapitalH],\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],dh\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Delta]Init,r\[ScriptCapitalH],nInit,n,\[Delta],tol,hSumOld,hSumNew,\[Kappa]2SumOld,\[Kappa]2SumNew,\[Kappa]0SumOld,\[Kappa]0SumNew},
	rp = 1+Sqrt[1-a^2];
	rm = 1-Sqrt[1-a^2];
	\[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
	
\[Delta]Init =SetPrecision[10^-6,Precision[a]];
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
tol = 10^(-(7/10)Precision[a]);
hSumOld = Sum[\[Delta]^i dh[i],{i,0,n-1}];
hSumNew = Sum[\[Delta]^i dh[i],{i,0,n}];
\[Kappa]2SumOld = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n-1}];
\[Kappa]2SumNew = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n-1}];
\[Kappa]0SumNew = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n}];
While[Abs[1-hSumNew/hSumOld]>tol &&Abs[1-\[Kappa]2SumNew/\[Kappa]2SumOld]>tol&&Abs[1-\[Kappa]0SumNew/\[Kappa]0SumOld]>tol,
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


KappaUpBC[l_,m_,a_,\[Omega]_,\[Lambda]_,firstguess_]:=Module[{ch,c\[Kappa]2,c\[Kappa]0,\[Beta]up,d\[Beta]up,h\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],dh\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],r\[ScriptCapitalI],rInit,nInit,n,tol,Num\[ScriptCapitalI]Terms,hSumOld,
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
tol = 10^(-(7/10)Precision[a]); (* Slightly arbitrary but fine for now *)
hSumOld = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n-1}];
hSumNew = Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,n}];
\[Kappa]2SumOld = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n-1}];
\[Kappa]2SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n-1}];
\[Kappa]0SumNew = Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,n}];
While[Abs[1-hSumNew/hSumOld]>tol &&Abs[1-\[Kappa]2SumNew/\[Kappa]2SumOld]>tol&&Abs[1-\[Kappa]0SumNew/\[Kappa]0SumOld]>tol,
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
   
  <|"h\[ScriptCapitalI]"->h\[ScriptCapitalI],"\[Kappa]2\[ScriptCapitalI]"->\[Kappa]2\[ScriptCapitalI],"\[Kappa]0\[ScriptCapitalI]"->\[Kappa]0\[ScriptCapitalI],"dh\[ScriptCapitalI]"->dh\[ScriptCapitalI],"d\[Kappa]2\[ScriptCapitalI]"->d\[Kappa]2\[ScriptCapitalI],"d\[Kappa]0\[ScriptCapitalI]"->d\[Kappa]0\[ScriptCapitalI] ,"n\[ScriptCapitalI]"->n,"r\[ScriptCapitalI]"->r\[ScriptCapitalI]|>
];



KappaInBC[l_,m_,a_,\[Omega]_,\[Lambda]_,firstguess_]:=Module[{Num\[ScriptCapitalH]Terms,rp,rm,\[CapitalOmega]p, dh,d\[Kappa]2,d\[Kappa]0,\[Beta]in,d\[Beta]in,h\[ScriptCapitalH],\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],dh\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Delta]Init,r\[ScriptCapitalH],nInit,n,\[Delta],tol,hSumOld,hSumNew,\[Kappa]2SumOld,\[Kappa]2SumNew,\[Kappa]0SumOld,\[Kappa]0SumNew},
	rp = 1+Sqrt[1-a^2];
	rm = 1-Sqrt[1-a^2];
	\[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
	
\[Delta]Init =SetPrecision[firstguess,Precision[a]];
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
tol = 10^(-(7/10)Precision[a]);
hSumOld = Sum[\[Delta]^i dh[i],{i,0,n-1}];
hSumNew = Sum[\[Delta]^i dh[i],{i,0,n}];
\[Kappa]2SumOld = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n-1}];
\[Kappa]2SumNew = Sum[\[Delta]^(i+1) d\[Kappa]2[i],{i,0,n}];
\[Kappa]0SumOld = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n-1}];
\[Kappa]0SumNew = Sum[\[Delta]^(i+1) d\[Kappa]0[i],{i,0,n}];
While[Abs[1-hSumNew/hSumOld]>tol &&Abs[1-\[Kappa]2SumNew/\[Kappa]2SumOld]>tol&&Abs[1-\[Kappa]0SumNew/\[Kappa]0SumOld]>tol,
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


(* ::Subsection::Closed:: *)
(*Redundant Circular BC code*)


(*(*Recursion relations: Horizon*)
  (*h*)
	dh[i_]/;i<0=0;
	dh[0]=hl["Amplitudes"]["\[ScriptCapitalH]"];
	dh[i_]/;i>0:=dh[i]=-((I (-4 (-1+a^2) \[Omega]^2 dh[-4+i]-16 (-1+a^2) (1+Sqrt[1-a^2]) \[Omega]^2 dh[-3+i]-((a m-2 (1+Sqrt[1-a^2]) \[Omega])^2+2 I Sqrt[1-a^2] (-3+2 i) (-a m+2 (1+Sqrt[1-a^2]) \[Omega])-4 (1-a^2) (2+(-3+i) i-\[Lambda]-2 a m \[Omega]+4 (3-a^2+3 Sqrt[1-a^2]) \[Omega]^2)) dh[-2+i]-4 I Sqrt[1-a^2] (2 I+4 I i^2+a Sqrt[1-a^2] (3-4 i) m-2 I \[Lambda]-6 \[Omega]-6 Sqrt[1-a^2] \[Omega]+4 I a^3 m \[Omega]+8 I \[Omega]^2+8 I Sqrt[1-a^2] \[Omega]^2+i (-6 I+8 (1+Sqrt[1-a^2]) \[Omega])+a^2 (-2 I-4 I i^2-I m^2+2 I \[Lambda]+i (6 I-8 \[Omega])+6 \[Omega]-12 I \[Omega]^2-8 I Sqrt[1-a^2] \[Omega]^2)) dh[-1+i]))/(8 (1-a^2)^(3/2) i (2 I Sqrt[1-a^2] i-2 a m+4 (1+Sqrt[1-a^2]) \[Omega])));
  (*\[Kappa]^(2)*)
	d\[Kappa]2[i_]/;i<0=0;
	d\[Kappa]2[i_]/;i>-1:= d\[Kappa]2[i]=-((2 (-1+a^2) dh[-3+i]+4 (-1+a^2) (1+2 Sqrt[1-a^2]) dh[-2+i]-12 dh[-1+i]+22 a^2 dh[-1+i]-10 a^4 dh[-1+i]-12 Sqrt[1-a^2] dh[-1+i]+12 a^2 Sqrt[1-a^2] dh[-1+i]-8 dh[i]+16 a^2 dh[i]-8 a^4 dh[i]-8 Sqrt[1-a^2] dh[i]+12 a^2 Sqrt[1-a^2] dh[i]-4 a^4 Sqrt[1-a^2] dh[i]+4 \[Omega]^2 d\[Kappa]2[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]2[-4+i]+16 \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]2[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-3+i]-4 i d\[Kappa]2[-2+i]+4 a^2 i d\[Kappa]2[-2+i]+4 i^2 d\[Kappa]2[-2+i]-4 a^2 i^2 d\[Kappa]2[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]2[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]2[-2+i]-a^2 m^2 d\[Kappa]2[-2+i]-4 \[Lambda] d\[Kappa]2[-2+i]+4 a^2 \[Lambda] d\[Kappa]2[-2+i]+4 I \[Omega] d\[Kappa]2[-2+i]-4 I a^2 \[Omega] d\[Kappa]2[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-2+i]-8 I i \[Omega] d\[Kappa]2[-2+i]+8 I a^2 i \[Omega] d\[Kappa]2[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-2+i]-4 a m \[Omega] d\[Kappa]2[-2+i]+8 a^3 m \[Omega] d\[Kappa]2[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-2+i]+40 \[Omega]^2 d\[Kappa]2[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]2[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]2[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]2[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]2[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]2[-1+i]+4 I a m d\[Kappa]2[-1+i]-4 I a^3 m d\[Kappa]2[-1+i]+16 I a i m d\[Kappa]2[-1+i]-16 I a^3 i m d\[Kappa]2[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]2[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]2[-1+i]-8 I \[Omega] d\[Kappa]2[-1+i]+8 I a^2 \[Omega] d\[Kappa]2[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]2[-1+i]-32 I i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 i \[Omega] d\[Kappa]2[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]2[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]2[-1+i]+32 \[Omega]^2 d\[Kappa]2[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]2[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]2[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]2[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*\[Kappa]^(0)*)
	d\[Kappa]0[i_]/;i<0=0;
	d\[Kappa]0[i_]/;i>-1:=d\[Kappa]0[i]= -((2 (-1+a^2) dh[-1+i]-4 (1-a^2)^(3/2) dh[i]+4 \[Omega]^2 d\[Kappa]0[-4+i]-4 a^2 \[Omega]^2 d\[Kappa]0[-4+i]+16 \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 \[Omega]^2 d\[Kappa]0[-3+i]+16 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-16 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-3+i]-4 i d\[Kappa]0[-2+i]+4 a^2 i d\[Kappa]0[-2+i]+4 i^2 d\[Kappa]0[-2+i]-4 a^2 i^2 d\[Kappa]0[-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]0[-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]0[-2+i]-a^2 m^2 d\[Kappa]0[-2+i]-4 \[Lambda] d\[Kappa]0[-2+i]+4 a^2 \[Lambda] d\[Kappa]0[-2+i]+4 I \[Omega] d\[Kappa]0[-2+i]-4 I a^2 \[Omega] d\[Kappa]0[-2+i]+4 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-2+i]-8 I i \[Omega] d\[Kappa]0[-2+i]+8 I a^2 i \[Omega] d\[Kappa]0[-2+i]-8 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-2+i]-4 a m \[Omega] d\[Kappa]0[-2+i]+8 a^3 m \[Omega] d\[Kappa]0[-2+i]+4 a Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-2+i]+40 \[Omega]^2 d\[Kappa]0[-2+i]-60 a^2 \[Omega]^2 d\[Kappa]0[-2+i]+16 a^4 \[Omega]^2 d\[Kappa]0[-2+i]+40 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-2+i]+8 Sqrt[1-a^2] i d\[Kappa]0[-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]0[-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]0[-1+i]+4 I a m d\[Kappa]0[-1+i]-4 I a^3 m d\[Kappa]0[-1+i]+16 I a i m d\[Kappa]0[-1+i]-16 I a^3 i m d\[Kappa]0[-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]0[-1+i]-8 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda] d\[Kappa]0[-1+i]-8 I \[Omega] d\[Kappa]0[-1+i]+8 I a^2 \[Omega] d\[Kappa]0[-1+i]-8 I Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega] d\[Kappa]0[-1+i]-32 I i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 i \[Omega] d\[Kappa]0[-1+i]-32 I Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega] d\[Kappa]0[-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega] d\[Kappa]0[-1+i]+32 \[Omega]^2 d\[Kappa]0[-1+i]-64 a^2 \[Omega]^2 d\[Kappa]0[-1+i]+32 a^4 \[Omega]^2 d\[Kappa]0[-1+i]+32 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i]-48 a^2 Sqrt[1-a^2] \[Omega]^2 d\[Kappa]0[-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega]-2 I Sqrt[1-a^2] \[Omega])));
  (*Recursion relations: Infinity*)
  (*h*)
	ch[0]=hl["Amplitudes"]["\[ScriptCapitalI]"];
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
  
  dh[Num\[ScriptCapitalH]Terms];d\[Kappa]2[Num\[ScriptCapitalH]Terms];d\[Kappa]0[Num\[ScriptCapitalH]Terms];
  
  ch[Num\[ScriptCapitalI]Terms];c\[Kappa]2[Num\[ScriptCapitalI]Terms];c\[Kappa]0[Num\[ScriptCapitalI]Terms];
  (*Define Asymptotic Phases*)
  
  \[Beta]in = (r\[ScriptCapitalH]-rp)^(-((2I rp \[CapitalOmega]p)/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p)/(rp-rm)) 2^(2 I \[CapitalOmega]p) E^(- I \[CapitalOmega]p rp);
  \[Beta]up = E^(I \[Omega] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega]);
  d\[Beta]in = -I 2^(1+2 I \[CapitalOmega]p) E^(-I rp \[CapitalOmega]p) (r\[ScriptCapitalH]-rp)^(-1-(2 I rp \[CapitalOmega]p)/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p)/(-rm+rp)) \[CapitalOmega]p;
  d\[Beta]up = I 2^(1-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(-1+2 I \[Omega]) \[Omega]+I 2^(-2 I \[Omega]) E^(I r\[ScriptCapitalI] \[Omega]) r\[ScriptCapitalI]^(2 I \[Omega]) \[Omega];
  
  (*Put together asymptotic series*)
  \[Kappa]2\[ScriptCapitalI] =\[Beta]up Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]2\[ScriptCapitalI] =  Sum[c\[Kappa]2[i](\[Beta]up (-i)r\[ScriptCapitalI]^(-i-1)+ d\[Beta]up r\[ScriptCapitalI]^-i),{i,0,Num\[ScriptCapitalI]Terms}];
  \[Kappa]0\[ScriptCapitalI] = \[Beta]up r\[ScriptCapitalI]^-2 Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]0\[ScriptCapitalI] =  Sum[c\[Kappa]0[i](\[Beta]up (-2-i)r\[ScriptCapitalI]^(-i-3)+ d\[Beta]up r\[ScriptCapitalI]^(-i-2)),{i,0,Num\[ScriptCapitalI]Terms}];
  h\[ScriptCapitalI] = 1/r\[ScriptCapitalI] \[Beta]up Sum[r\[ScriptCapitalI]^-i ch[i],{i,0,Num\[ScriptCapitalI]Terms}];
  dh\[ScriptCapitalI]= Sum[(r\[ScriptCapitalI]^(-i-1) d\[Beta]up - (i+1)r\[ScriptCapitalI]^(-i-2) \[Beta]up) ch[i],{i,0,Num\[ScriptCapitalI]Terms}];
  
  \[Kappa]2\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]2[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]2\[ScriptCapitalH] =  Sum[d\[Kappa]2[i](\[Beta]in (i+1) (r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  \[Kappa]0\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]0[i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]0\[ScriptCapitalH] = Sum[d\[Kappa]0[i](\[Beta]in (i+1)(r\[ScriptCapitalH]-rp)^i+d\[Beta]in (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  h\[ScriptCapitalH] = \[Beta]in Sum[(r\[ScriptCapitalH]-rp)^i dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  dh\[ScriptCapitalH] = Sum[((r\[ScriptCapitalH]-rp)^i d\[Beta]in + \[Beta]in i (r\[ScriptCapitalH]-rp)^(i-1)) dh[i],{i,0,Num\[ScriptCapitalH]Terms}];
  
  
  Print[\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalI],dh\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],h\[ScriptCapitalH],dh\[ScriptCapitalH]];
  Print[{"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]"}/.KappaBCs[ If[l==j,hl,hj],{r\[ScriptCapitalH],r\[ScriptCapitalI]}]];*)
  


(* ::Subsection::Closed:: *)
(*Redundant Eccentric BC code*)


(*(*Horizon Boundary Conditions*)
  (*h*)
  dh[n_,i_]/;i<0=0;
  dh[n_,0]:=dh[n,0]=hl[n]["Amplitudes"]["\[ScriptCapitalH]"];
  dh[n_,i_]/;i>0:=dh[n,i]=-((I (-4 (-1+a^2) \[Omega][n]^2 dh[n,-4+i]-16 (-1+a^2) (1+Sqrt[1-a^2]) \[Omega][n]^2 dh[n,-3+i]-((a m-2 (1+Sqrt[1-a^2]) \[Omega][n])^2+2 I Sqrt[1-a^2] (-3+2 i) (-a m+2 (1+Sqrt[1-a^2]) \[Omega][n])-4 (1-a^2) (2+(-3+i) i-\[Lambda][n]-2 a m \[Omega][n]+4 (3-a^2+3 Sqrt[1-a^2]) \[Omega][n]^2)) dh[n,-2+i]-4 I Sqrt[1-a^2] (2 I+4 I i^2+a Sqrt[1-a^2] (3-4 i) m-2 I \[Lambda][n]-6 \[Omega][n]-6 Sqrt[1-a^2] \[Omega][n]+4 I a^3 m \[Omega][n]+8 I \[Omega][n]^2+8 I Sqrt[1-a^2] \[Omega][n]^2+i (-6 I+8 (1+Sqrt[1-a^2]) \[Omega][n])+a^2 (-2 I-4 I i^2-I m^2+2 I \[Lambda][n]+i (6 I-8 \[Omega][n])+6 \[Omega][n]-12 I \[Omega][n]^2-8 I Sqrt[1-a^2] \[Omega][n]^2)) dh[n,-1+i]))/(8 (1-a^2)^(3/2) i (2 I Sqrt[1-a^2] i-2 a m+4 (1+Sqrt[1-a^2]) \[Omega][n])));
  (*\[Kappa]^(2)*)
  d\[Kappa]2[n_,i_]/;i<0=0;
  d\[Kappa]2[n_,i_]/;i>-1:= d\[Kappa]2[n,i]=-((2 (-1+a^2) dh[n,-3+i]+4 (-1+a^2) (1+2 Sqrt[1-a^2]) dh[n,-2+i]-12 dh[n,-1+i]+22 a^2 dh[n,-1+i]-10 a^4 dh[n,-1+i]-12 Sqrt[1-a^2] dh[n,-1+i]+12 a^2 Sqrt[1-a^2] dh[n,-1+i]-8 dh[n,i]+16 a^2 dh[n,i]-8 a^4 dh[n,i]-8 Sqrt[1-a^2] dh[n,i]+12 a^2 Sqrt[1-a^2] dh[n,i]-4 a^4 Sqrt[1-a^2] dh[n,i]+4 \[Omega][n]^2 d\[Kappa]2[n,-4+i]-4 a^2 \[Omega][n]^2 d\[Kappa]2[n,-4+i]+16 \[Omega][n]^2 d\[Kappa]2[n,-3+i]-16 a^2 \[Omega][n]^2 d\[Kappa]2[n,-3+i]+16 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-3+i]-16 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-3+i]-4 i d\[Kappa]2[n,-2+i]+4 a^2 i d\[Kappa]2[n,-2+i]+4 i^2 d\[Kappa]2[n,-2+i]-4 a^2 i^2 d\[Kappa]2[n,-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]2[n,-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]2[n,-2+i]-a^2 m^2 d\[Kappa]2[n,-2+i]-4 \[Lambda][n] d\[Kappa]2[n,-2+i]+4 a^2 \[Lambda][n] d\[Kappa]2[n,-2+i]+4 I \[Omega][n] d\[Kappa]2[n,-2+i]-4 I a^2 \[Omega][n] d\[Kappa]2[n,-2+i]+4 I Sqrt[1-a^2] \[Omega][n] d\[Kappa]2[n,-2+i]-8 I i \[Omega][n] d\[Kappa]2[n,-2+i]+8 I a^2 i \[Omega][n] d\[Kappa]2[n,-2+i]-8 I Sqrt[1-a^2] i \[Omega][n] d\[Kappa]2[n,-2+i]-4 a m \[Omega][n] d\[Kappa]2[n,-2+i]+8 a^3 m \[Omega][n] d\[Kappa]2[n,-2+i]+4 a Sqrt[1-a^2] m \[Omega][n] d\[Kappa]2[n,-2+i]+40 \[Omega][n]^2 d\[Kappa]2[n,-2+i]-60 a^2 \[Omega][n]^2 d\[Kappa]2[n,-2+i]+16 a^4 \[Omega][n]^2 d\[Kappa]2[n,-2+i]+40 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-2+i]-48 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-2+i]+8 Sqrt[1-a^2] i d\[Kappa]2[n,-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]2[n,-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]2[n,-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]2[n,-1+i]+4 I a m d\[Kappa]2[n,-1+i]-4 I a^3 m d\[Kappa]2[n,-1+i]+16 I a i m d\[Kappa]2[n,-1+i]-16 I a^3 i m d\[Kappa]2[n,-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]2[n,-1+i]-8 Sqrt[1-a^2] \[Lambda][n] d\[Kappa]2[n,-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda][n] d\[Kappa]2[n,-1+i]-8 I \[Omega][n] d\[Kappa]2[n,-1+i]+8 I a^2 \[Omega][n] d\[Kappa]2[n,-1+i]-8 I Sqrt[1-a^2] \[Omega][n] d\[Kappa]2[n,-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega][n] d\[Kappa]2[n,-1+i]-32 I i \[Omega][n] d\[Kappa]2[n,-1+i]+32 I a^2 i \[Omega][n] d\[Kappa]2[n,-1+i]-32 I Sqrt[1-a^2] i \[Omega][n] d\[Kappa]2[n,-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega][n] d\[Kappa]2[n,-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega][n] d\[Kappa]2[n,-1+i]+32 \[Omega][n]^2 d\[Kappa]2[n,-1+i]-64 a^2 \[Omega][n]^2 d\[Kappa]2[n,-1+i]+32 a^4 \[Omega][n]^2 d\[Kappa]2[n,-1+i]+32 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-1+i]-48 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega][n]-2 I Sqrt[1-a^2] \[Omega][n])));
  (*\[Kappa]^(0)*)
  d\[Kappa]0[n_,i_]/;i<0=0;
  d\[Kappa]0[n_,i_]/;i>-1:=d\[Kappa]0[n,i]= -((2 (-1+a^2) dh[n,-1+i]-4 (1-a^2)^(3/2) dh[n,i]+4 \[Omega][n]^2 d\[Kappa]0[n,-4+i]-4 a^2 \[Omega][n]^2 d\[Kappa]0[n,-4+i]+16 \[Omega][n]^2 d\[Kappa]0[n,-3+i]-16 a^2 \[Omega][n]^2 d\[Kappa]0[n,-3+i]+16 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-3+i]-16 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-3+i]-4 i d\[Kappa]0[n,-2+i]+4 a^2 i d\[Kappa]0[n,-2+i]+4 i^2 d\[Kappa]0[n,-2+i]-4 a^2 i^2 d\[Kappa]0[n,-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]0[n,-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]0[n,-2+i]-a^2 m^2 d\[Kappa]0[n,-2+i]-4 \[Lambda][n] d\[Kappa]0[n,-2+i]+4 a^2 \[Lambda][n] d\[Kappa]0[n,-2+i]+4 I \[Omega][n] d\[Kappa]0[n,-2+i]-4 I a^2 \[Omega][n] d\[Kappa]0[n,-2+i]+4 I Sqrt[1-a^2] \[Omega][n] d\[Kappa]0[n,-2+i]-8 I i \[Omega][n] d\[Kappa]0[n,-2+i]+8 I a^2 i \[Omega][n] d\[Kappa]0[n,-2+i]-8 I Sqrt[1-a^2] i \[Omega][n] d\[Kappa]0[n,-2+i]-4 a m \[Omega][n] d\[Kappa]0[n,-2+i]+8 a^3 m \[Omega][n] d\[Kappa]0[n,-2+i]+4 a Sqrt[1-a^2] m \[Omega][n] d\[Kappa]0[n,-2+i]+40 \[Omega][n]^2 d\[Kappa]0[n,-2+i]-60 a^2 \[Omega][n]^2 d\[Kappa]0[n,-2+i]+16 a^4 \[Omega][n]^2 d\[Kappa]0[n,-2+i]+40 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-2+i]-48 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-2+i]+8 Sqrt[1-a^2] i d\[Kappa]0[n,-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]0[n,-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]0[n,-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]0[n,-1+i]+4 I a m d\[Kappa]0[n,-1+i]-4 I a^3 m d\[Kappa]0[n,-1+i]+16 I a i m d\[Kappa]0[n,-1+i]-16 I a^3 i m d\[Kappa]0[n,-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]0[n,-1+i]-8 Sqrt[1-a^2] \[Lambda][n] d\[Kappa]0[n,-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda][n] d\[Kappa]0[n,-1+i]-8 I \[Omega][n] d\[Kappa]0[n,-1+i]+8 I a^2 \[Omega][n] d\[Kappa]0[n,-1+i]-8 I Sqrt[1-a^2] \[Omega][n] d\[Kappa]0[n,-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega][n] d\[Kappa]0[n,-1+i]-32 I i \[Omega][n] d\[Kappa]0[n,-1+i]+32 I a^2 i \[Omega][n] d\[Kappa]0[n,-1+i]-32 I Sqrt[1-a^2] i \[Omega][n] d\[Kappa]0[n,-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega][n] d\[Kappa]0[n,-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega][n] d\[Kappa]0[n,-1+i]+32 \[Omega][n]^2 d\[Kappa]0[n,-1+i]-64 a^2 \[Omega][n]^2 d\[Kappa]0[n,-1+i]+32 a^4 \[Omega][n]^2 d\[Kappa]0[n,-1+i]+32 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-1+i]-48 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega][n]-2 I Sqrt[1-a^2] \[Omega][n])));
  (*Infinity Boundary Conditions*)
  (*h*)
  ch[n_,0]:=ch[n,0]=hl[n]["Amplitudes"]["\[ScriptCapitalI]"];
  ch[n_,i_]/;i<0=0;
  ch[n_,i_]/;i>0:=ch[n,i]=(-(1/(2 i \[Omega][n]))(a^4 (-4+i-2 I \[Omega][n]) (I (-3+i)+2 \[Omega][n]) ch[n,-5+i]+2 a^2 (-3+i-2 I \[Omega][n]) (5 I-2 I i+(-4+a^2) \[Omega][n]) ch[n,-4+i]+16 I ch[n,-3+i]+8 I a^2 ch[n,-3+i]-16 I i ch[n,-3+i]-8 I a^2 i ch[n,-3+i]+4 I i^2 ch[n,-3+i]+2 I a^2 i^2 ch[n,-3+i]+I a^2 m^2 ch[n,-3+i]-I a^2 \[Lambda][n] ch[n,-3+i]-32 \[Omega][n] ch[n,-3+i]+2 a^2 \[Omega][n] ch[n,-3+i]+16 i \[Omega][n] ch[n,-3+i]-2 I a^3 m \[Omega][n] ch[n,-3+i]-16 I \[Omega][n]^2 ch[n,-3+i]+8 I a^2 \[Omega][n]^2 ch[n,-3+i]-6 I ch[n,-2+i]+10 I i ch[n,-2+i]-4 I i^2 ch[n,-2+i]+2 I \[Lambda][n] ch[n,-2+i]+8 \[Omega][n] ch[n,-2+i]-6 a^2 \[Omega][n] ch[n,-2+i]-8 i \[Omega][n] ch[n,-2+i]+4 a^2 i \[Omega][n] ch[n,-2+i]-4 I a^2 \[Omega][n]^2 ch[n,-2+i]-I (i-i^2+\[Lambda][n]-4 I i \[Omega][n]+2 (2 I+a m-4 \[Omega][n]) \[Omega][n]) ch[n,-1+i]));		
  (*\[Kappa]^(2)*)
  c\[Kappa]2[n_,i_]/;i<0=0;
  c\[Kappa]2[n_,1]=0;
  c\[Kappa]2[n_,i_]/;i>-1:= c\[Kappa]2[n,i]=1/(2 (-1+i) \[Omega][n]) (-2 (-9 a^4 \[Omega][n] c\[Kappa]2[n,-5+i]+2 a^4 i \[Omega][n] c\[Kappa]2[n,-5+i]+30 a^2 \[Omega][n] c\[Kappa]2[n,-4+i]-4 a^4 \[Omega][n] c\[Kappa]2[n,-4+i]-8 a^2 i \[Omega][n] c\[Kappa]2[n,-4+i]+a^4 i \[Omega][n] c\[Kappa]2[n,-4+i]-24 \[Omega][n] c\[Kappa]2[n,-3+i]+a^2 \[Omega][n] c\[Kappa]2[n,-3+i]+8 i \[Omega][n] c\[Kappa]2[n,-3+i]+8 \[Omega][n] c\[Kappa]2[n,-2+i]-5 a^2 \[Omega][n] c\[Kappa]2[n,-2+i]-4 i \[Omega][n] c\[Kappa]2[n,-2+i]+2 a^2 i \[Omega][n] c\[Kappa]2[n,-2+i]+4 \[Omega][n] c\[Kappa]2[n,-1+i]-2 i \[Omega][n] c\[Kappa]2[n,-1+i])+1/2 I (a^2 ch[n,-2+i]-2 ch[n,-1+i]+ch[n,i]-40 a^4 c\[Kappa]2[n,-5+i]+18 a^4 i c\[Kappa]2[n,-5+i]-2 a^4 i^2 c\[Kappa]2[n,-5+i]+8 a^4 \[Omega][n]^2 c\[Kappa]2[n,-5+i]+112 a^2 c\[Kappa]2[n,-4+i]-60 a^2 i c\[Kappa]2[n,-4+i]+8 a^2 i^2 c\[Kappa]2[n,-4+i]-32 a^2 \[Omega][n]^2 c\[Kappa]2[n,-4+i]+8 a^4 \[Omega][n]^2 c\[Kappa]2[n,-4+i]-72 c\[Kappa]2[n,-3+i]-36 a^2 c\[Kappa]2[n,-3+i]+48 i c\[Kappa]2[n,-3+i]+24 a^2 i c\[Kappa]2[n,-3+i]-8 i^2 c\[Kappa]2[n,-3+i]-4 a^2 i^2 c\[Kappa]2[n,-3+i]-2 a^2 m^2 c\[Kappa]2[n,-3+i]+2 a^2 \[Lambda][n] c\[Kappa]2[n,-3+i]+4 a^3 m \[Omega][n] c\[Kappa]2[n,-3+i]+32 \[Omega][n]^2 c\[Kappa]2[n,-3+i]-16 a^2 \[Omega][n]^2 c\[Kappa]2[n,-3+i]+40 c\[Kappa]2[n,-2+i]-36 i c\[Kappa]2[n,-2+i]+8 i^2 c\[Kappa]2[n,-2+i]-4 \[Lambda][n] c\[Kappa]2[n,-2+i]+8 a^2 \[Omega][n]^2 c\[Kappa]2[n,-2+i]-4 c\[Kappa]2[n,-1+i]+6 i c\[Kappa]2[n,-1+i]-2 i^2 c\[Kappa]2[n,-1+i]+2 \[Lambda][n] c\[Kappa]2[n,-1+i]+4 a m \[Omega][n] c\[Kappa]2[n,-1+i]-16 \[Omega][n]^2 c\[Kappa]2[n,-1+i]));
  (*\[Kappa]^(0)*)
  c\[Kappa]0[n_,i_]/;i<0=0;
  c\[Kappa]0[n_,i_]/;i>-1:= c\[Kappa]0[n,i]=1/(4 (1+i) \[Omega][n]) (-4 (-5 a^4 \[Omega][n] c\[Kappa]0[n,-5+i]+2 a^4 i \[Omega][n] c\[Kappa]0[n,-5+i]+14 a^2 \[Omega][n] c\[Kappa]0[n,-4+i]-2 a^4 \[Omega][n] c\[Kappa]0[n,-4+i]-8 a^2 i \[Omega][n] c\[Kappa]0[n,-4+i]+a^4 i \[Omega][n] c\[Kappa]0[n,-4+i]-8 \[Omega][n] c\[Kappa]0[n,-3+i]+a^2 \[Omega][n] c\[Kappa]0[n,-3+i]+8 i \[Omega][n] c\[Kappa]0[n,-3+i]-a^2 \[Omega][n] c\[Kappa]0[n,-2+i]-4 i \[Omega][n] c\[Kappa]0[n,-2+i]+2 a^2 i \[Omega][n] c\[Kappa]0[n,-2+i]-2 i \[Omega][n] c\[Kappa]0[n,-1+i])+I (a^2 ch[n,-2+i]-2 ch[n,-1+i]+ch[n,i]-12 a^4 c\[Kappa]0[n,-5+i]+10 a^4 i c\[Kappa]0[n,-5+i]-2 a^4 i^2 c\[Kappa]0[n,-5+i]+8 a^4 \[Omega][n]^2 c\[Kappa]0[n,-5+i]+24 a^2 c\[Kappa]0[n,-4+i]-28 a^2 i c\[Kappa]0[n,-4+i]+8 a^2 i^2 c\[Kappa]0[n,-4+i]-32 a^2 \[Omega][n]^2 c\[Kappa]0[n,-4+i]+8 a^4 \[Omega][n]^2 c\[Kappa]0[n,-4+i]-8 c\[Kappa]0[n,-3+i]-4 a^2 c\[Kappa]0[n,-3+i]+16 i c\[Kappa]0[n,-3+i]+8 a^2 i c\[Kappa]0[n,-3+i]-8 i^2 c\[Kappa]0[n,-3+i]-4 a^2 i^2 c\[Kappa]0[n,-3+i]-2 a^2 m^2 c\[Kappa]0[n,-3+i]+2 a^2 \[Lambda][n] c\[Kappa]0[n,-3+i]+4 a^3 m \[Omega][n] c\[Kappa]0[n,-3+i]+32 \[Omega][n]^2 c\[Kappa]0[n,-3+i]-16 a^2 \[Omega][n]^2 c\[Kappa]0[n,-3+i]-4 i c\[Kappa]0[n,-2+i]+8 i^2 c\[Kappa]0[n,-2+i]-4 \[Lambda][n] c\[Kappa]0[n,-2+i]+8 a^2 \[Omega][n]^2 c\[Kappa]0[n,-2+i]-2 i c\[Kappa]0[n,-1+i]-2 i^2 c\[Kappa]0[n,-1+i]+2 \[Lambda][n] c\[Kappa]0[n,-1+i]+4 a m \[Omega][n] c\[Kappa]0[n,-1+i]-16 \[Omega][n]^2 c\[Kappa]0[n,-1+i]));
  (*Evaluate BCs numerically*)
  Do[
  dh[n,Num\[ScriptCapitalH]Terms];d\[Kappa]2[n,Num\[ScriptCapitalH]Terms];d\[Kappa]0[n,Num\[ScriptCapitalH]Terms];
  ,
  {n,nMin,nMax}];
  Do[
  ch[n,Num\[ScriptCapitalI]Terms];c\[Kappa]2[n,Num\[ScriptCapitalI]Terms];c\[Kappa]0[n,Num\[ScriptCapitalI]Terms];
  ,
  {n,nMin,nMax}];
  (*Define Asymptotic Phases*)
  Do[
  \[Beta]in[n] = (r\[ScriptCapitalH]-rp)^(-((2I rp \[CapitalOmega]p[n])/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p[n])/(rp-rm)) 2^(2 I \[CapitalOmega]p[n]) E^(- I \[CapitalOmega]p[n] rp);
  \[Beta]up[n] = E^(I \[Omega][n] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega][n]);
  d\[Beta]in[n] = -I 2^(1+2 I \[CapitalOmega]p[n]) E^(-I rp \[CapitalOmega]p[n]) (r\[ScriptCapitalH]-rp)^(-1-(2 I rp \[CapitalOmega]p[n])/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p[n])/(-rm+rp)) \[CapitalOmega]p[n];
  d\[Beta]up[n] = I 2^(1-2 I \[Omega][n]) E^(I r\[ScriptCapitalI] \[Omega][n]) r\[ScriptCapitalI]^(-1+2 I \[Omega][n]) \[Omega][n]+I 2^(-2 I \[Omega][n]) E^(I r\[ScriptCapitalI] \[Omega][n]) r\[ScriptCapitalI]^(2 I \[Omega][n]) \[Omega][n];
  ,
  {n,nMin,nMax}
  ];
  (*Put together asymptotic series*)
  Do[
  \[Kappa]2\[ScriptCapitalI][n] =\[Beta]up[n] Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[n,i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]2\[ScriptCapitalI][n] =  Sum[c\[Kappa]2[n,i](\[Beta]up[n] (-i)r\[ScriptCapitalI]^(-i-1)+ d\[Beta]up[n] r\[ScriptCapitalI]^-i),{i,0,Num\[ScriptCapitalI]Terms}];
  \[Kappa]0\[ScriptCapitalI][n] = \[Beta]up[n] r\[ScriptCapitalI]^-2 Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[n,i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]0\[ScriptCapitalI][n] =  Sum[c\[Kappa]0[n,i](\[Beta]up[n] (-2-i)r\[ScriptCapitalI]^(-i-3)+ d\[Beta]up[n] r\[ScriptCapitalI]^(-i-2)),{i,0,Num\[ScriptCapitalI]Terms}];
  h\[ScriptCapitalI][n] = 1/r\[ScriptCapitalI] \[Beta]up[n] Sum[r\[ScriptCapitalI]^-i ch[n,i],{i,0,Num\[ScriptCapitalI]Terms}];
  dh\[ScriptCapitalI][n] = Sum[(r\[ScriptCapitalI]^(-i-1) d\[Beta]up[n] - (i+1)r\[ScriptCapitalI]^(-i-2) \[Beta]up[n]) ch[n,i],{i,0,Num\[ScriptCapitalI]Terms}];
  
  \[Kappa]2\[ScriptCapitalH][n] = \[Beta]in[n] Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]2[n,i],{i,0,Num\[ScriptCapitalH]Terms}];d\[Kappa]2\[ScriptCapitalH][n] =  Sum[d\[Kappa]2[n,i](\[Beta]in[n] (i+1) (r\[ScriptCapitalH]-rp)^i+d\[Beta]in[n] (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  \[Kappa]0\[ScriptCapitalH][n] = \[Beta]in[n] Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]0[n,i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]0\[ScriptCapitalH][n] = Sum[d\[Kappa]0[n,i](\[Beta]in[n] (i+1)(r\[ScriptCapitalH]-rp)^i+d\[Beta]in[n] (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  h\[ScriptCapitalH][n] = \[Beta]in[n] Sum[(r\[ScriptCapitalH]-rp)^i dh[n,i],{i,0,Num\[ScriptCapitalH]Terms}];
  dh\[ScriptCapitalH][n] = Sum[((r\[ScriptCapitalH]-rp)^i d\[Beta]in[n] + \[Beta]in[n] i (r\[ScriptCapitalH]-rp)^(i-1)) dh[n,i],{i,0,Num\[ScriptCapitalH]Terms}];
  ,
  {n,nMin,nMax}
  ];*)


(* ::Section::Closed:: *)
(*Source Convolution*)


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
(*Particular Solutions*)


SyntaxInformation[\[Kappa]ParticularSolution] =
 {"ArgumentsPattern" -> {_, _, _, _, OptionsPattern[]}};
 
(*Options[\[Kappa]ParticularSolution] = {"Domain" -> Automatic,"BoundaryLocations"->Automatic,"hlMode"->Automatic,Method->Automatic,"Amplitudes"->Automatic,"SphericalTerms"->Automatic};*)
Options[\[Kappa]ParticularSolution] = {"Domain" -> Automatic,"SphericalTerms"->Automatic,"Chi"->False,"Debug"->False};


(* ::Subsection::Closed:: *)
(*Integration (OLD)*)


(*\[Kappa]ParticularSolution[ l_Integer, m_Integer, n_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /;(AllTrue[orbit["Frequencies"], InexactNumberQ]):=
 Module[{assoc, Domain, Prec,S, \[Omega],\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda],\[Lambda]l, bl,bj, rMin, rMax, a, p, e, x,s=0,\[Gamma],hl,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms=5,Num\[ScriptCapitalI]Terms=5,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH], ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,UpCoeffs,InCoeffs,
 nMin,nMax,\[Lambda]i,N0,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho],\[Alpha],P,Q,PUp,PIn,dPUp,dPIn,QUp,QIn,dQUp,dQIn,hIn,hUp,dhIn,dhUp,Amplitudes,TRIn,TRUp,ZI,ZH},
  
    
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};
  Prec = Precision[p];  
  {\[CapitalUpsilon]t,\[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Phi]\)]\)"}/.orbit["Frequencies"];
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = (1/\[CapitalUpsilon]t){\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi]};
  {t0,r0,\[Theta]0,\[Phi]0} = orbit["Trajectory"];
  
  rp = 1+Sqrt[1-a^2];
  rm = 1-Sqrt[1-a^2];
  {rMin,rMax} = {p/(1+e), p/(1-e)};
  \[Omega] = m \[CapitalOmega]\[Phi] + n \[CapitalOmega]r + k \[CapitalOmega]\[Theta];
  \[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
  
  BLs = OptionValue["BoundaryLocations"];
  Domain = OptionValue["Domain"];
  
  {r\[ScriptCapitalH],r\[ScriptCapitalI]} =  If[MatchQ[BLs,{x_/;NumericQ[x],y_/;NumericQ[y]}],BLs,SetPrecision[{rp+10^-6,40},Prec]];
  Domain = If[MatchQ[Domain,{x_/;NumericQ[x],y_/;NumericQ[y]}],Domain,{r\[ScriptCapitalH],r\[ScriptCapitalI]}];
  
  If[
  MatchQ[OptionValue["hlMode"], TeukolskyMode[_]],
  hl=OptionValue["hlMode"];S = hl["AngularFunction"];
  ,
  S = SpinWeightedSpheroidalHarmonicS[0,l,m,a \[Omega],Method->{"SphericalExpansion","NumTerms"->If[IntegerQ[OptionValue["SphericalTerms"]],OptionValue["SphericalTerms"],Automatic]}]
  (*Message[\[Kappa]PointParticleMode::hModes,l];Return[$Failed];*)
  ];
  
  Amplitudes= If[MatchQ[OptionValue["Amplitudes"],<|"\[ScriptCapitalI]"->_,"\[ScriptCapitalH]"->_|>],OptionValue["Amplitudes"],<|"\[ScriptCapitalI]"->1,"\[ScriptCapitalH]"->1|>];   
  
  
  \[Lambda] = S["Eigenvalue"]; (*These will always be the \[Lambda]j's*)
  If[a==0,
  \[Gamma]= (*2\[Pi]*) SphericalCoupling[l,l,m];
  ,
  \[Gamma] = GammaCoupling[S,S];
  ];
    
  If[ToString[OptionValue["Method"]]=="BoyeurLindquist",
  (*Set BCs*)
  {\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalI],dh\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],h\[ScriptCapitalH],dh\[ScriptCapitalH]} = {"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]"}/.If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]],KappaBCs[hl,{r\[ScriptCapitalH],r\[ScriptCapitalI]/Abs[\[Omega]]}],KappaBCsPade[m,a,\[Omega],\[Lambda],Amplitudes,{r\[ScriptCapitalH],r\[ScriptCapitalI] (l+1/2)/Abs[\[Omega]]}]];
   
  (*Define ODEs to Solve*)
  
  ODESystem\[ScriptCapitalH] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h0[r])==0,
  \[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],
  \[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH],
  h0[r\[ScriptCapitalH]] == h\[ScriptCapitalH],
  h0'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH]
  }
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h0[r])==0,
  \[Kappa][Abs[r\[ScriptCapitalI]/\[Omega]]]==\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],
  \[Kappa]'[Abs[r\[ScriptCapitalI]/\[Omega]]]==d\[Kappa]2\[ScriptCapitalI]+  a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI],
  h0[Abs[r\[ScriptCapitalI]/\[Omega]]] == h\[ScriptCapitalI],
  h0'[Abs[r\[ScriptCapitalI]/\[Omega]]]== dh\[ScriptCapitalI]
  }
  ,
  Precision[p]];
  
  {\[Kappa]In,d\[Kappa]In} ={\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalH],{\[Kappa],\[Kappa]'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  
  {\[Kappa]Up,d\[Kappa]Up} = {\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{\[Kappa],\[Kappa]'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  
  ,
 
  (*Hyperboloidal coords*)
  
  {\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalI],dh\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],h\[ScriptCapitalH],dh\[ScriptCapitalH]} = {"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]"}/. If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]],KappaBCs[hl,{r\[ScriptCapitalH],r\[ScriptCapitalI]/Abs[\[Omega]]}],KappaBCsPade[m,a,\[Omega],\[Lambda],Amplitudes,{r\[ScriptCapitalH],r\[ScriptCapitalI] (l+1/2)/Abs[\[Omega]]}]];
  
  (*Define ODEs to Solve*)
  ODESystem\[ScriptCapitalH] =
  SetPrecision[
  {-(((a^2+(-2+r) r) Q[r] (r^2+a^2 \[Gamma]))/(2 r^4))+((a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) (P[r] (-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda])))+2 a r (-I a^3-I a (-2+r) r) \[Omega])+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r])))/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4)==0,1/r^6 Q[r] ((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (I a^3+I a (-2+r) r) \[Omega])+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,P[r\[ScriptCapitalH]]==E^(-I m \[Phi]Reg[r\[ScriptCapitalH],a]+I rs[r\[ScriptCapitalH],a] \[Omega]) r\[ScriptCapitalH] (\[Kappa]2\[ScriptCapitalH]+a^2 \[Kappa]0\[ScriptCapitalH] \[Gamma]),Derivative[1][P][r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (-m \[Phi]Reg[r\[ScriptCapitalH],a]+rs[r\[ScriptCapitalH],a] \[Omega])) (r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) (d\[Kappa]2\[ScriptCapitalH]+a^2 d\[Kappa]0\[ScriptCapitalH] \[Gamma])+(\[Kappa]2\[ScriptCapitalH]+a^2 \[Kappa]0\[ScriptCapitalH] \[Gamma]) (-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega]))),Q[r\[ScriptCapitalH]]==E^(-I m \[Phi]Reg[r\[ScriptCapitalH],a]+I rs[r\[ScriptCapitalH],a] \[Omega]) h\[ScriptCapitalH] r\[ScriptCapitalH],Derivative[1][Q][r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (-m \[Phi]Reg[r\[ScriptCapitalH],a]+rs[r\[ScriptCapitalH],a] \[Omega])) (dh\[ScriptCapitalH] r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH])+h\[ScriptCapitalH] (-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega])))}
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
 {-(((a^2+(-2+r) r) Q[r] (r^2+a^2 \[Gamma]))/(2 r^4))+1/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4) (a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) (P[r] (-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda])))+2 a r (I a^3+2 a^2 m r+I a (-2+r) r+2 m r^3) \[Omega])+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r+r (a^2+r^2) \[Omega]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r]))==0,(Q[r] ((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (-I a^3-2 a^2 m r-I a (-2+r) r-2 m r^3) \[Omega]))/r^6+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r+r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,P[r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a]-I rs[r\[ScriptCapitalI]/Abs[\[Omega]],a] \[Omega]) r\[ScriptCapitalI] (\[Kappa]2\[ScriptCapitalI]+a^2 \[Kappa]0\[ScriptCapitalI] \[Gamma]))/Abs[\[Omega]],Derivative[1][P][r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I (m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a]+rs[r\[ScriptCapitalI]/Abs[\[Omega]],a] \[Omega])) ((r\[ScriptCapitalI] (a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]) (d\[Kappa]2\[ScriptCapitalI]+a^2 d\[Kappa]0\[ScriptCapitalI] \[Gamma]))/Abs[\[Omega]]+(\[Kappa]2\[ScriptCapitalI]+a^2 \[Kappa]0\[ScriptCapitalI] \[Gamma]) (-((I a m r\[ScriptCapitalI])/Abs[\[Omega]])+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]-(I r\[ScriptCapitalI]^2 \[Omega])/Abs[\[Omega]]^2))/Abs[\[Omega]]+a^2 (1-(I r\[ScriptCapitalI] \[Omega])/Abs[\[Omega]]))))/(a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]),Q[r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a]-I rs[r\[ScriptCapitalI]/Abs[\[Omega]],a] \[Omega]) h\[ScriptCapitalI] r\[ScriptCapitalI])/Abs[\[Omega]],Derivative[1][Q][r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I (m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a]+rs[r\[ScriptCapitalI]/Abs[\[Omega]],a] \[Omega])) ((dh\[ScriptCapitalI] r\[ScriptCapitalI] (a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]))/Abs[\[Omega]]+h\[ScriptCapitalI] (-((I a m r\[ScriptCapitalI])/Abs[\[Omega]])+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]-(I r\[ScriptCapitalI]^2 \[Omega])/Abs[\[Omega]]^2))/Abs[\[Omega]]+a^2 (1-(I r\[ScriptCapitalI] \[Omega])/Abs[\[Omega]]))))/(a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]])}
  ,
  Precision[p]];
  
  
  {PIn,dPIn,QIn,dQIn} ={P,P',Q,Q'}/. NDSolve[
  ODESystem\[ScriptCapitalH],  {P,P',Q,Q'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1 ][[1]];
  
  {PUp,dPUp,QUp,dQUp} = {P,P',Q,Q'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{P,P',Q,Q'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1 ][[1]];
  
  \[Kappa]In =Function[{\[Rho]}, 1/\[Rho] E^( - I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) PIn[\[Rho]]];
  \[Kappa]Up =Function[{\[Rho]}, 1/\[Rho] E^( + I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) PUp[\[Rho]]];
  
  d\[Kappa]In= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (-\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1-I \[Rho] \[Omega])+\[Rho] (2-\[Rho]-I \[Rho]^2 \[Omega])) PIn[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dPIn[\[Rho]])];
  d\[Kappa]Up= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (+\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1+I \[Rho] \[Omega])+\[Rho] (2-\[Rho]+I \[Rho]^2 \[Omega])) PUp[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dPUp[\[Rho]])];
  
  hIn =Function[{\[Rho]}, 1/\[Rho] E^( - I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) QIn[\[Rho]]];
  hUp =Function[{\[Rho]}, 1/\[Rho] E^( + I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) QUp[\[Rho]]];
  
  dhIn= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (-\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1-I \[Rho] \[Omega])+\[Rho] (2-\[Rho]-I \[Rho]^2 \[Omega])) QIn[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dQIn[\[Rho]])];
  dhUp= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (+\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1+I \[Rho] \[Omega])+\[Rho] (2-\[Rho]+I \[Rho]^2 \[Omega])) QUp[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dQUp[\[Rho]])];  
  ];
  
  TRUp = TeukolskyRadialFunction[s, l, m, a, \[Omega],
     Association["s" -> s, "l" -> l, "m" -> m, "a" -> a, "\[Omega]" -> \[Omega], "Eigenvalue" -> \[Lambda],
      "BoundaryConditions" -> "Up", "Domain" -> Domain,
      "RadialFunction" -> hUp
     ]
    ];
    
  TRIn = TeukolskyRadialFunction[s, l, m, a, \[Omega],
     Association["s" -> s, "l" -> l, "m" -> m, "a" -> a, "\[Omega]" -> \[Omega], "Eigenvalue" -> \[Lambda],
      "BoundaryConditions" -> "In", "Domain" -> Domain,"Amplitudes"->TeukolskyRadial[s,l,m,a,\[Omega]]["In"]["Amplitudes"],
      "RadialFunction" -> hIn
     ]
    ];  
  {ZI,ZH} = 4{"\[ScriptCapitalI]","\[ScriptCapitalH]"}/. Teukolsky`ConvolveSource`Private`ConvolveSource[0,l,m,n,k,<|"In"->TRIn,"Up"->TRUp|>,S,orbit];
  
  assoc =   
  KappaParticularMode[
  <|
  "Orbit"->orbit,
  "s" -> 0,
  "l" -> l,
  "j" -> l,
  "m"-> m,
  "n"->n,
  "k" ->k,
  "a" -> a,
  "\[Omega]" -> \[Omega],
  "Eigenvalue" -> \[Lambda],
  "Type" ->{"LorenzGaugeReconstructionEccentric","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e,"Inclination"->x},
  "rmin" -> rMin,
  "rmax" -> rMax,
  "Domain" -> Domain,
  "RadialFunctions" ->
  <|"Up"->(Evaluate[ZI \[Kappa]Up[#]]&), "In"->(Evaluate[ZH \[Kappa]In[#]]&)|>
  ,
  "RadialFunctionDerivatives" ->
  <|"Up"->(Evaluate[ZI d\[Kappa]Up[#]]&),"In"->(Evaluate[ZH d\[Kappa]In[#]]&)|>
  ,
  "AngularFunction" -> S,
  "h" -> <|"Up"->(Evaluate[ZI hUp[#]]&), "In"->(Evaluate[ZH hIn[#]]&)|>,
  "dh" -> <|"Up"->(Evaluate[ZI dhUp[#]]&), "In"->(Evaluate[ZH dhIn[#]]&)|>,
  "\[Gamma]"->\[Gamma],
  "Amplitudes"-><|"\[ScriptCapitalI]"->ZI,"\[ScriptCapitalH]"->ZH|>,
  "Grid"-><|"Up"->PUp["Grid"],"Up"->PIn["Grid"]|>,
  "BoundaryLocations"-><|"In"->r\[ScriptCapitalH],"Up"->r\[ScriptCapitalI]|>
  |>
  ];
  Clear[ Prec,\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda]l, bl,bj,hl,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms,Num\[ScriptCapitalI]Terms,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH], ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs];
  assoc
  ]*)


(* ::Subsection:: *)
(*Integration (NEW)*)


\[Kappa]ParticularSolution[l_Integer, m_Integer, n_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /;(AllTrue[orbit["Frequencies"], InexactNumberQ]):=
 Module[{assoc, Domain, Prec,S, \[Omega],\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda],  rMin, rMax, a, p, e, x,s=0,\[Gamma],
 rp,rm,\[CapitalOmega]p,r\[ScriptCapitalH],r\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH], ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,numterms,
 \[Rho],P,Q,PUp,PIn,dPUp,dPIn,QUp,QIn,dQUp,dQIn,hIn,hUp,dhIn,dhUp,TRIn,TRUp,\[Kappa]TRUp,\[Kappa]TRIn,ZI,ZH,Z\[Kappa]I,Z\[Kappa]H,Z\[Chi]I,Z\[Chi]H,debug,W,C0,TraceIntegral},
  debug = OptionValue["Debug"];
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};
  Prec = Precision[p];  
  {\[CapitalUpsilon]t,\[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Phi]\)]\)"}/.orbit["Frequencies"];
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = (1/\[CapitalUpsilon]t){\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi]};
  
  
  rp = 1+Sqrt[1-a^2];
  rm = 1-Sqrt[1-a^2];
  {rMin,rMax} = {p/(1+e), p/(1-e)};
  \[Omega] = m \[CapitalOmega]\[Phi] + n \[CapitalOmega]r + k \[CapitalOmega]\[Theta];
  \[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
  
  S = SpinWeightedSpheroidalHarmonicS[0,l,m,a \[Omega],Method->{"SphericalExpansion","NumTerms"->If[IntegerQ[OptionValue["SphericalTerms"]],OptionValue["SphericalTerms"],Automatic]}];
  \[Lambda] = S["Eigenvalue"]; (*These will always be the \[Lambda]j's*)
  If[a==0,
  \[Gamma]= (*2\[Pi]*) SphericalCoupling[l,l,m];
  ,
  \[Gamma] = GammaCoupling[S,S];
  ];
    
  (*Hyperboloidal coords*)
  
  {\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalI],dh\[ScriptCapitalI],r\[ScriptCapitalI]} = {"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","r\[ScriptCapitalI]"}/.KappaUpBC[l,m,a,\[Omega],\[Lambda]];
  {\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],h\[ScriptCapitalH],dh\[ScriptCapitalH],r\[ScriptCapitalH]} = {"\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]","r\[ScriptCapitalH]"}/.KappaInBC[l,m,a,\[Omega],\[Lambda]];
  If[debug,Print["Up Boundary: "<>ToString[r\[ScriptCapitalI]]<>", In Boundary: "<>ToString[r\[ScriptCapitalH]]]];
  Domain = OptionValue["Domain"];
  Domain = If[MatchQ[Domain,{x_/;NumericQ[x],y_/;NumericQ[y]}],SetPrecision[Domain,Prec],{r\[ScriptCapitalH],r\[ScriptCapitalI]}];
  
  (*Define ODEs to Solve*)
  ODESystem\[ScriptCapitalH] =
  SetPrecision[
  {-(((a^2+(-2+r) r) Q[r] (r^2+a^2 \[Gamma]))/(2 r^4))+((a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) (P[r] (-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda])))+2 a r (-I a^3-I a (-2+r) r) \[Omega])+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r])))/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4)==0,1/r^6 Q[r] ((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (I a^3+I a (-2+r) r) \[Omega])+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,P[r\[ScriptCapitalH]]==E^(-I m \[Phi]Reg[r\[ScriptCapitalH],a]+I rs[r\[ScriptCapitalH],a] \[Omega]) r\[ScriptCapitalH] (\[Kappa]2\[ScriptCapitalH]+a^2 \[Kappa]0\[ScriptCapitalH] \[Gamma]),Derivative[1][P][r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (-m \[Phi]Reg[r\[ScriptCapitalH],a]+rs[r\[ScriptCapitalH],a] \[Omega])) (r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) (d\[Kappa]2\[ScriptCapitalH]+a^2 d\[Kappa]0\[ScriptCapitalH] \[Gamma])+(\[Kappa]2\[ScriptCapitalH]+a^2 \[Kappa]0\[ScriptCapitalH] \[Gamma]) (-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega]))),Q[r\[ScriptCapitalH]]==E^(-I m \[Phi]Reg[r\[ScriptCapitalH],a]+I rs[r\[ScriptCapitalH],a] \[Omega]) h\[ScriptCapitalH] r\[ScriptCapitalH],Derivative[1][Q][r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (-m \[Phi]Reg[r\[ScriptCapitalH],a]+rs[r\[ScriptCapitalH],a] \[Omega])) (dh\[ScriptCapitalH] r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH])+h\[ScriptCapitalH] (-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega])))}
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
 {1/r (a^2+(-2+r) r) (-2+a^2+2 Sqrt[1-a^2]+2 r-2 Sqrt[1-a^2] r-r^2) (2 ((-2+r) r^2 (2+r \[Lambda])+a^4 (-2+2 I r \[Omega])+2 a^3 m r (I+2 r \[Omega])+a^2 r (6+r (-2+\[Lambda]-4 I \[Omega])+2 I r^2 \[Omega])+2 a m r^2 (-2 I+I r+2 r^2 \[Omega])) P[r]+r (a^2+(-2+r) r) ((r^3+a^2 r \[Gamma]) Q[r]-4 I (a m r+a^2 (I+r \[Omega])+r (-I+r^2 \[Omega])) Derivative[1][P][r]-2 r (a^2+(-2+r) r) Derivative[2][P][r]))==0,1/r^6 (((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (-I a^3-2 a^2 m r-I a (-2+r) r-2 m r^3) \[Omega]) Q[r]+2 I r (a^2+(-2+r) r) (a m r+a^2 (I+r \[Omega])+r (-I+r^2 \[Omega])) Derivative[1][Q][r]+r^2 (a^2+(-2+r) r)^2 Derivative[2][Q][r])==0,P[r\[ScriptCapitalI]]==E^(-I (\[Omega] rs[r\[ScriptCapitalI],a]+m \[Phi]Reg[r\[ScriptCapitalI],a])) r\[ScriptCapitalI] (a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI]+\[Kappa]2\[ScriptCapitalI]),Derivative[1][P][r\[ScriptCapitalI]]==(E^(-I (\[Omega] rs[r\[ScriptCapitalI],a]+m \[Phi]Reg[r\[ScriptCapitalI],a])) (r\[ScriptCapitalI] (a^2+(-2+r\[ScriptCapitalI]) r\[ScriptCapitalI]) (d\[Kappa]2\[ScriptCapitalI]+a^2 d\[Kappa]0\[ScriptCapitalI] \[Gamma])+(a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI]+\[Kappa]2\[ScriptCapitalI]) (-I a m r\[ScriptCapitalI]+a^2 (1-I r\[ScriptCapitalI] \[Omega])+r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]-I r\[ScriptCapitalI]^2 \[Omega]))))/(a^2+(-2+r\[ScriptCapitalI]) r\[ScriptCapitalI]),Q[r\[ScriptCapitalI]]==E^(-I (\[Omega] rs[r\[ScriptCapitalI],a]+m \[Phi]Reg[r\[ScriptCapitalI],a])) h\[ScriptCapitalI] r\[ScriptCapitalI],Derivative[1][Q][r\[ScriptCapitalI]]==(E^(-I (\[Omega] rs[r\[ScriptCapitalI],a]+m \[Phi]Reg[r\[ScriptCapitalI],a])) (-I a h\[ScriptCapitalI] m r\[ScriptCapitalI]+a^2 (h\[ScriptCapitalI]+dh\[ScriptCapitalI] r\[ScriptCapitalI]-I h\[ScriptCapitalI] r\[ScriptCapitalI] \[Omega])+r\[ScriptCapitalI] (dh\[ScriptCapitalI] (-2+r\[ScriptCapitalI]) r\[ScriptCapitalI]+h\[ScriptCapitalI] (-2+r\[ScriptCapitalI]-I r\[ScriptCapitalI]^2 \[Omega]))))/(a^2+(-2+r\[ScriptCapitalI]) r\[ScriptCapitalI])}
  ,
  Precision[p]];
  
  
  If[debug,  Print["NDSolve In"]];
  {PIn,dPIn,QIn,dQIn} ={P,P',Q,Q'}/. NDSolve[
  ODESystem\[ScriptCapitalH],  {P,P',Q,Q'},{r,Domain[[1]],(11/10)rMax},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1 ][[1]];
  
  If[debug,  Print["NDSolve Up"]];
  {PUp,dPUp,QUp,dQUp} = {P,P',Q,Q'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{P,P',Q,Q'},{r,(9/10)rMin,Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1 ][[1]];
  
  \[Kappa]In =Function[{\[Rho]}, 1/\[Rho] E^( - I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) PIn[\[Rho]]];
  \[Kappa]Up =Function[{\[Rho]}, 1/\[Rho] E^( + I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) PUp[\[Rho]]];
  
  d\[Kappa]In= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (-\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1-I \[Rho] \[Omega])+\[Rho] (2-\[Rho]-I \[Rho]^2 \[Omega])) PIn[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dPIn[\[Rho]])];
  d\[Kappa]Up= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (+\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1+I \[Rho] \[Omega])+\[Rho] (2-\[Rho]+I \[Rho]^2 \[Omega])) PUp[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dPUp[\[Rho]])];
  
  hIn =Function[{\[Rho]}, 1/\[Rho] E^( - I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) QIn[\[Rho]]];
  hUp =Function[{\[Rho]}, 1/\[Rho] E^( + I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) QUp[\[Rho]]];
  
  dhIn= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (-\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1-I \[Rho] \[Omega])+\[Rho] (2-\[Rho]-I \[Rho]^2 \[Omega])) QIn[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dQIn[\[Rho]])];
  dhUp= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (+\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1+I \[Rho] \[Omega])+\[Rho] (2-\[Rho]+I \[Rho]^2 \[Omega])) QUp[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dQUp[\[Rho]])];  
  
  
  W = (p^2-2p+a^2)(hIn[p]dhUp[p]- hUp[p]dhIn[p]);
  C0 = (p^2-2p+a^2)(hIn[p]d\[Kappa]Up[p]- dhIn[p]\[Kappa]Up[p]-hUp[p]d\[Kappa]In[p]+dhUp[p]\[Kappa]In[p]);
  If[debug,Print["Trace VoP"]];
  TRUp = TeukolskyRadialFunction[s, l, m, a, \[Omega],
     Association["s" -> s, "l" -> l, "m" -> m, "a" -> a, "\[Omega]" -> \[Omega], "Eigenvalue" -> \[Lambda],
      "BoundaryConditions" -> "Up", "Domain" -> Domain,
      "RadialFunction" -> hUp
     ]
    ];
    
  TRIn = TeukolskyRadialFunction[s, l, m, a, \[Omega],
     Association["s" -> s, "l" -> l, "m" -> m, "a" -> a, "\[Omega]" -> \[Omega], "Eigenvalue" -> \[Lambda],
      "BoundaryConditions" -> "In", "Domain" -> Domain,"Amplitudes"->TeukolskyRadial[s,l,m,a,\[Omega]]["In"]["Amplitudes"],
      "RadialFunction" -> hIn
     ]
    ];  
  
  \[Kappa]TRUp = TeukolskyRadialFunction[s, l, m, a, \[Omega],
     Association["s" -> s, "l" -> l, "m" -> m, "a" -> a, "\[Omega]" -> \[Omega], "Eigenvalue" -> \[Lambda],
      "BoundaryConditions" -> "Up", "Domain" -> Domain,
      "RadialFunction" -> \[Kappa]Up
     ]
    ];
    
  \[Kappa]TRIn = TeukolskyRadialFunction[s, l, m, a, \[Omega],
     Association["s" -> s, "l" -> l, "m" -> m, "a" -> a, "\[Omega]" -> \[Omega], "Eigenvalue" -> \[Lambda],
      "BoundaryConditions" -> "In", "Domain" -> Domain,"Amplitudes"->TeukolskyRadial[s,l,m,a,\[Omega]]["In"]["Amplitudes"],
      "RadialFunction" -> \[Kappa]In
     ]
    ];
  
  TraceIntegral = ConvolveKappaSource[0,l,m,n,k,<|"In"->TRIn,"Up"->TRUp|>,S,orbit];
  
  {ZI,ZH} = {"\[ScriptCapitalI]","\[ScriptCapitalH]"}/. TraceIntegral;
  
  {Z\[Kappa]I,Z\[Kappa]H} = ({"\[ScriptCapitalI]","\[ScriptCapitalH]"}/.ConvolveKappaSource[0,l,m,n,k,<|"In"->\[Kappa]TRIn,"Up"->\[Kappa]TRUp|>,S,orbit]) - C0/W {ZI,ZH};
  
  If[OptionValue["Chi"],
  {Z\[Chi]I,Z\[Chi]H} = {"\[ScriptCapitalI]","\[ScriptCapitalH]"}/.Teukolsky`ConvolveLorenzSource`Private`ConvolveLorenzSource[0,l,m,n,k,<|"In"->TRIn,"Up"->TRUp|>,S,orbit];
  ];
  assoc =   
  KappaParticularMode[
  <|
  "Orbit"->orbit,
  "s" -> 0,
  "l" -> l,
  "j" -> l,
  "m"-> m,
  "n"->n,
  "k" ->k,
  "a" -> a,
  "\[Omega]" -> \[Omega],
  "Eigenvalue" -> \[Lambda],
  "Type" ->{"LorenzGaugeReconstructionEccentric","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e,"Inclination"->x},
  "rmin" -> rMin,
  "rmax" -> rMax,
  "Domain" -> Domain,
  "RadialFunctions" ->
  <|"Up"->(Evaluate[ZI \[Kappa]Up[#] + Z\[Kappa]I hUp[#]]&), "In"->(Evaluate[ZH \[Kappa]In[#] + Z\[Kappa]H hIn[#]]&)|>
  ,
  "RadialFunctionDerivatives" ->
  <|"Up"->(Evaluate[ZI d\[Kappa]Up[#]+Z\[Kappa]I dhUp[#]]&),"In"->(Evaluate[ZH d\[Kappa]In[#]+ Z\[Kappa]H dhIn[#]]&)|>
  ,
  "AngularFunction" -> S,
  "HomogeneousRadialFunctions" -> <|"Up"->(Evaluate[hUp[#]]&), "In"->(Evaluate[hIn[#]]&)|>,
  "HomogeneousRadialFunctionDerivatives" -> <|"Up"->(Evaluate[dhUp[#]]&), "In"->(Evaluate[dhIn[#]]&)|>,
  "\[Gamma]"->\[Gamma],
  "Amplitudes"->If[OptionValue["Chi"],<|"\[ScriptCapitalI]"->ZI,"\[ScriptCapitalH]"->ZH,"\[Chi]"-><|"\[ScriptCapitalI]"->Z\[Chi]I,"\[ScriptCapitalH]"->Z\[Chi]H|>,"\[Kappa]"-><|"\[ScriptCapitalI]"->Z\[Kappa]I,"\[ScriptCapitalH]"->Z\[Kappa]H|>|>,<|"\[ScriptCapitalI]"->ZI,"\[ScriptCapitalH]"->ZH,"\[Chi]"-><|"\[ScriptCapitalI]"->0,"\[ScriptCapitalH]"->0|>,"\[Kappa]"-><|"\[ScriptCapitalI]"->Z\[Kappa]I,"\[ScriptCapitalH]"->Z\[Kappa]H|>|>],
  "Grid"-><|"Up"->PUp["Grid"],"Up"->PIn["Grid"]|>,
  "BoundaryLocations"-><|"In"->r\[ScriptCapitalH],"Up"->r\[ScriptCapitalI]|>,
  "NewAmps"->{Z\[Kappa]I,Z\[Kappa]H},
  "OffDiagonal"->TraceIntegral
  |>
  ];
  Clear[ Prec,\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta],
 rp,rm,\[CapitalOmega]p,r\[ScriptCapitalH],r\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH], ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,numterms,debug];
  assoc
  ]



(* ::Subsection::Closed:: *)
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


(* ::Subsection::Closed:: *)
(*Special Cases*)


\[Kappa]ParticularSolution[l_Integer, m_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]]/;AllTrue[MemberQ[orbit["Type"],#]&/@{"Equatorial","Circular"},#==True&]:=
\[Kappa]ParticularSolution[l, m, 0, 0, orbit, opts]

\[Kappa]ParticularSolution[l_Integer, m_Integer, n_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]]/;AllTrue[MemberQ[orbit["Type"],#]&/@{"Equatorial","Eccentric"},#==True&]:=
\[Kappa]ParticularSolution[l, m, n, 0, orbit, opts]

\[Kappa]ParticularSolution[l_Integer, m_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]]/;AllTrue[MemberQ[orbit["Type"],#]&/@{"Inclined","Circular"},#==True&]:=
\[Kappa]ParticularSolution[l, m, 0, k, orbit, opts]


(* ::Subsection::Closed:: *)
(*Accessing attributes*)


KappaParticularMode[assoc_Association][key_String]/;KeyExistsQ[assoc, key]:= assoc[key];

Keys[m_KappaParticularMode] ^:= Keys[m[[1]]];


(* ::Subsection::Closed:: *)
(*Numerical Evaluation*)


(*kappaReplacementRule = Derivative[n_][\[Kappa]][r]:>D[(KroneckerDelta[l,j]r^2+a^2 \[Gamma])/(2 \[CapitalDelta][r,a]),{r,n-2}]
hReplacementRule*)(*Redundant???*)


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


(* ::Section::Closed:: *)
(*Schwarzchild scattering kappa*)


(* ::Subsection:: *)
(*Integrator*)


SyntaxInformation[\[Kappa]SchwarzschildSolution] =
 {"ArgumentsPattern" -> {_, _, _, OptionsPattern[]}};
 
Options[\[Kappa]SchwarzschildSolution] = {"Domain" -> Automatic,"Debug"->False};


\[Kappa]SchwarzschildSolution[l_Integer, m_Integer, \[Omega]_, opts:OptionsPattern[]] :=
 Module[{assoc, Domain, Prec,S, \[Lambda],s=0,a,
 rp,\[CapitalOmega]p,r\[ScriptCapitalH],r\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH], ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,
 \[Rho],P,Q,PUp,PIn,dPUp,dPIn,QUp,QIn,dQUp,dQIn,hIn,hUp,dhIn,dhUp,TRIn,TRUp,\[Kappa]TRUp,\[Kappa]TRIn,debug,TraceIntegral},
  debug = OptionValue["Debug"];
  
  Prec = Precision[\[Omega]];
  a=0;
  rp = 2;
  \[CapitalOmega]p = \[Omega];
  
  S = SpinWeightedSpheroidalHarmonicS[0,l,m,a \[Omega],Method->{"SphericalExpansion","NumTerms"->0}];
  \[Lambda] = l(l+1); (*These will always be the \[Lambda]j's*)
    
  (*Hyperboloidal coords*)
  
  {\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalI],dh\[ScriptCapitalI],r\[ScriptCapitalI]} = {"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","r\[ScriptCapitalI]"}/.KappaUpBC[l,m,a,\[Omega],\[Lambda],Domain[[2]]];
  {\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],h\[ScriptCapitalH],dh\[ScriptCapitalH],r\[ScriptCapitalH]} = {"\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]","r\[ScriptCapitalH]"}/.KappaInBC[l,m,a,\[Omega],\[Lambda],Domain[[1]]];
  If[debug,Print["Up Boundary: "<>ToString[r\[ScriptCapitalI]]<>", In Boundary: "<>ToString[r\[ScriptCapitalH]]]];
  Domain = OptionValue["Domain"];
  Domain = {If[r\[ScriptCapitalH]<Domain[[1]],r\[ScriptCapitalH],Domain[[1]]],If[r\[ScriptCapitalI]>Domain[[2]],r\[ScriptCapitalI],Domain[[2]]]};
  
  (*Define ODEs to Solve*)
  
  ODESystem\[ScriptCapitalH] =
  SetPrecision[
  {-(((a^2+(-2+r) r) Q[r] (r^2+a^2 \[Gamma]))/(2 r^4))+((a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) (P[r] (-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda])))+2 a r (-I a^3-I a (-2+r) r) \[Omega])+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r])))/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4)==0,1/r^6 Q[r] ((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (I a^3+I a (-2+r) r) \[Omega])+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,P[r\[ScriptCapitalH]]==E^(-I m \[Phi]Reg[r\[ScriptCapitalH],a]+I rs[r\[ScriptCapitalH],a] \[Omega]) r\[ScriptCapitalH] (\[Kappa]2\[ScriptCapitalH]+a^2 \[Kappa]0\[ScriptCapitalH] \[Gamma]),Derivative[1][P][r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (-m \[Phi]Reg[r\[ScriptCapitalH],a]+rs[r\[ScriptCapitalH],a] \[Omega])) (r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) (d\[Kappa]2\[ScriptCapitalH]+a^2 d\[Kappa]0\[ScriptCapitalH] \[Gamma])+(\[Kappa]2\[ScriptCapitalH]+a^2 \[Kappa]0\[ScriptCapitalH] \[Gamma]) (-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega]))),Q[r\[ScriptCapitalH]]==E^(-I m \[Phi]Reg[r\[ScriptCapitalH],a]+I rs[r\[ScriptCapitalH],a] \[Omega]) h\[ScriptCapitalH] r\[ScriptCapitalH],Derivative[1][Q][r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (-m \[Phi]Reg[r\[ScriptCapitalH],a]+rs[r\[ScriptCapitalH],a] \[Omega])) (dh\[ScriptCapitalH] r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH])+h\[ScriptCapitalH] (-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega])))}
  ,
  Precision[\[Omega]]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
 {1/r (a^2+(-2+r) r) (-2+a^2+2 Sqrt[1-a^2]+2 r-2 Sqrt[1-a^2] r-r^2) (2 ((-2+r) r^2 (2+r \[Lambda])+a^4 (-2+2 I r \[Omega])+2 a^3 m r (I+2 r \[Omega])+a^2 r (6+r (-2+\[Lambda]-4 I \[Omega])+2 I r^2 \[Omega])+2 a m r^2 (-2 I+I r+2 r^2 \[Omega])) P[r]+r (a^2+(-2+r) r) ((r^3+a^2 r \[Gamma]) Q[r]-4 I (a m r+a^2 (I+r \[Omega])+r (-I+r^2 \[Omega])) Derivative[1][P][r]-2 r (a^2+(-2+r) r) Derivative[2][P][r]))==0,1/r^6 (((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (-I a^3-2 a^2 m r-I a (-2+r) r-2 m r^3) \[Omega]) Q[r]+2 I r (a^2+(-2+r) r) (a m r+a^2 (I+r \[Omega])+r (-I+r^2 \[Omega])) Derivative[1][Q][r]+r^2 (a^2+(-2+r) r)^2 Derivative[2][Q][r])==0,P[r\[ScriptCapitalI]]==E^(-I (\[Omega] rs[r\[ScriptCapitalI],a]+m \[Phi]Reg[r\[ScriptCapitalI],a])) r\[ScriptCapitalI] (a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI]+\[Kappa]2\[ScriptCapitalI]),Derivative[1][P][r\[ScriptCapitalI]]==(E^(-I (\[Omega] rs[r\[ScriptCapitalI],a]+m \[Phi]Reg[r\[ScriptCapitalI],a])) (r\[ScriptCapitalI] (a^2+(-2+r\[ScriptCapitalI]) r\[ScriptCapitalI]) (d\[Kappa]2\[ScriptCapitalI]+a^2 d\[Kappa]0\[ScriptCapitalI] \[Gamma])+(a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI]+\[Kappa]2\[ScriptCapitalI]) (-I a m r\[ScriptCapitalI]+a^2 (1-I r\[ScriptCapitalI] \[Omega])+r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]-I r\[ScriptCapitalI]^2 \[Omega]))))/(a^2+(-2+r\[ScriptCapitalI]) r\[ScriptCapitalI]),Q[r\[ScriptCapitalI]]==E^(-I (\[Omega] rs[r\[ScriptCapitalI],a]+m \[Phi]Reg[r\[ScriptCapitalI],a])) h\[ScriptCapitalI] r\[ScriptCapitalI],Derivative[1][Q][r\[ScriptCapitalI]]==(E^(-I (\[Omega] rs[r\[ScriptCapitalI],a]+m \[Phi]Reg[r\[ScriptCapitalI],a])) (-I a h\[ScriptCapitalI] m r\[ScriptCapitalI]+a^2 (h\[ScriptCapitalI]+dh\[ScriptCapitalI] r\[ScriptCapitalI]-I h\[ScriptCapitalI] r\[ScriptCapitalI] \[Omega])+r\[ScriptCapitalI] (dh\[ScriptCapitalI] (-2+r\[ScriptCapitalI]) r\[ScriptCapitalI]+h\[ScriptCapitalI] (-2+r\[ScriptCapitalI]-I r\[ScriptCapitalI]^2 \[Omega]))))/(a^2+(-2+r\[ScriptCapitalI]) r\[ScriptCapitalI])}
  ,
  Precision[\[Omega]]];
  
  
  If[debug,  Print["NDSolve In"]];
  {PIn,dPIn,QIn,dQIn} ={P,P',Q,Q'}/. NDSolve[
  ODESystem\[ScriptCapitalH],  {P,P',Q,Q'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[\[Omega]],PrecisionGoal->.7 Precision[\[Omega]],WorkingPrecision-> Precision[\[Omega]],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1 ][[1]];
  
  If[debug,  Print["NDSolve Up"]];
  {PUp,dPUp,QUp,dQUp} = {P,P',Q,Q'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{P,P',Q,Q'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[\[Omega]],PrecisionGoal->.7 Precision[\[Omega]],WorkingPrecision-> Precision[\[Omega]],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1 ][[1]];
  
  \[Kappa]In =Function[{\[Rho]}, 1/\[Rho] E^( - I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) PIn[\[Rho]]];
  \[Kappa]Up =Function[{\[Rho]}, 1/\[Rho] E^( + I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) PUp[\[Rho]]];
  
  d\[Kappa]In= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (-\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1-I \[Rho] \[Omega])+\[Rho] (2-\[Rho]-I \[Rho]^2 \[Omega])) PIn[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dPIn[\[Rho]])];
  d\[Kappa]Up= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (+\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1+I \[Rho] \[Omega])+\[Rho] (2-\[Rho]+I \[Rho]^2 \[Omega])) PUp[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dPUp[\[Rho]])];
  
  hIn =Function[{\[Rho]}, 1/\[Rho] E^( - I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) QIn[\[Rho]]];
  hUp =Function[{\[Rho]}, 1/\[Rho] E^( + I \[Omega] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) QUp[\[Rho]]];
  
  dhIn= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (-\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1-I \[Rho] \[Omega])+\[Rho] (2-\[Rho]-I \[Rho]^2 \[Omega])) QIn[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dQIn[\[Rho]])];
  dhUp= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (+\[Omega] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1+I \[Rho] \[Omega])+\[Rho] (2-\[Rho]+I \[Rho]^2 \[Omega])) QUp[\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dQUp[\[Rho]])];  
  
  assoc =   
  KappaParticularMode[
  <|
  "s" -> 0,
  "l" -> l,
  "m"-> m,
  "\[Omega]" -> \[Omega],
  "Eigenvalue" -> \[Lambda],
  "Type" ->{"LorenzGaugeReconstructionScatter","field"-> "\[Kappa]"},
  "Domain" -> Domain,
  "RadialFunctions" ->
  <|"Up"->(Evaluate[\[Kappa]Up[#]]&), "In"->(Evaluate[\[Kappa]In[#]]&)|>
  ,
  "RadialFunctionDerivatives" ->
  <|"Up"->(Evaluate[d\[Kappa]Up[#]]&),"In"->(Evaluate[d\[Kappa]In[#]]&)|>
  ,
  "AngularFunction" -> S,
  "HomogeneousRadialFunctions" -> <|"Up"->(Evaluate[hUp[#]]&), "In"->(Evaluate[hIn[#]]&)|>,
  "HomogeneousRadialFunctionDerivatives" -> <|"Up"->(Evaluate[dhUp[#]]&), "In"->(Evaluate[dhIn[#]]&)|>,
  "Grid"-><|"Up"->PUp["Grid"],"Up"->PIn["Grid"]|>,
  "BoundaryLocations"-><|"In"->r\[ScriptCapitalH],"Up"->r\[ScriptCapitalI]|>,
  "a"->0,
  "\[Gamma]"->0,
  "j"->l,
  "Amplitudes"-><|"\[ScriptCapitalI]"->1,"\[ScriptCapitalH]"->1,"\[Chi]"-><|"\[ScriptCapitalI]"->1,"\[ScriptCapitalH]"->1|>|>
  |>
  ];
  Clear[ Prec,
 rp,\[CapitalOmega]p,r\[ScriptCapitalH],r\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH], ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,debug];
  assoc
  ]



(* ::Section::Closed:: *)
(*(* Everything below here is redundant *) \[Kappa]Mode*)


(* ::Subsection::Closed:: *)
(*Output format*)


KappaMode /:
 MakeBoxes[tm:KappaMode[assoc_], form:(StandardForm|TraditionalForm)] :=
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
    KappaMode,
    tm,
    None,
    summary,
    extended,
    form
  ]
];


(* ::Subsection::Closed:: *)
(*Accessing attributes*)


KappaMode[assoc_Association][key_String]/;KeyExistsQ[assoc, key]:= assoc[key];


(* ::Subsection::Closed:: *)
(*Numerical Evaluation*)


(*toDo:*)
Derivative[n_][KappaMode[assoc_Association]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n>=2 := 
Module[{a = assoc["a"],\[Omega] = assoc["\[Omega]"],m = assoc["m"], l = assoc["l"], j = assoc["j"],\[Gamma] = assoc["\[Gamma]"],\[Lambda] = assoc["Eigenvalue"],\[Kappa]r =assoc["RadialFunctions"]["Up"][r],d\[Kappa]r =assoc["RadialFunctionDerivatives"]["Up"][r],hr =assoc["SourceFunctions"]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][r],dhr =assoc["SourceFunctions"]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[r],\[Kappa],\[Kappa]n,h,r0},

\[Kappa]n = Derivative[n][\[Kappa]][r0]//.{Derivative[i_][\[Kappa]][r0]/;i>=2 :> D[(KroneckerDelta[l,j]r0^2+a^2 \[Gamma])/(2 (r0^2-2 r0 +a^2)) h[r0]-(2(r0-1))/(r0^2-2 r0 +a^2) \[Kappa]'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])\[Kappa][r0],{r0,i-2}],Derivative[i_][h][r0]/;i>=2 :> D[-((2(r0-1))/(r0^2-2 r0 +a^2))h'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])h[r0],{r0,i-2}]};
\[Kappa]n/.{\[Kappa][r0]->\[Kappa]r,\[Kappa]'[r0]->d\[Kappa]r,h[r0]->hr,h'[r0]->dhr,r0->r}
];
Derivative[n_][KappaMode[assoc_Association]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n>=2 :=
Module[{a = assoc["a"],\[Omega] = assoc["\[Omega]"],m = assoc["m"], l = assoc["l"], j = assoc["j"],\[Gamma] = assoc["\[Gamma]"],\[Lambda] = assoc["Eigenvalue"],\[Kappa]r =assoc["RadialFunctions"]["In"][r],d\[Kappa]r =assoc["RadialFunctionDerivatives"]["In"][r],hr =assoc["SourceFunctions"]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][r],dhr =assoc["SourceFunctions"]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[r],\[Kappa],\[Kappa]n,h,r0},

\[Kappa]n = Derivative[n][\[Kappa]][r0]//.{Derivative[i_][\[Kappa]][r0]/;i>=2 :> D[(KroneckerDelta[l,j]r0^2+a^2 \[Gamma])/(2 (r0^2-2 r0 +a^2)) h[r0]-(2(r0-1))/(r0^2-2 r0 +a^2) \[Kappa]'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])\[Kappa][r0],{r0,i-2}],Derivative[i_][h][r0]/;i>=2 :> D[-((2(r0-1))/(r0^2-2 r0 +a^2))h'[r0]-1/(r0^2-2 r0 +a^2) (((r0^2+a^2)\[Omega] - m a)^2/(r0^2-2 r0 +a^2)-\[Lambda])h[r0],{r0,i-2}]} ;
\[Kappa]n/.{\[Kappa][r0]->\[Kappa]r,\[Kappa]'[r0]->d\[Kappa]r,h[r0]->hr,h'[r0]->dhr,r0->r}
];


(*Kappa itself*)
KappaMode[assoc_Association]["Up"][r:(_?NumericQ|{_?NumericQ..})] := assoc["RadialFunctions"]["Up"][r];
KappaMode[assoc_Association]["In"][r:(_?NumericQ|{_?NumericQ..})] := assoc["RadialFunctions"]["In"][r];

Derivative[n_][KappaMode[assoc_Association]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n==1 := assoc["RadialFunctionDerivatives"]["Up"][r];
Derivative[n_][KappaMode[assoc_Association]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n==1 := assoc["RadialFunctionDerivatives"]["In"][r];
(*Redundant*)
(*Derivative[n_][KappaMode[assoc_Association]["Up"]][r:(_?NumericQ|{_?NumericQ..})]/;n==2 :=1/((-2+r) r+assoc["a"]^2) (-2 (-1+r) assoc["RadialFunctionDerivatives"]["Up"][r]-(-assoc["Eigenvalue"]+(assoc["a"] assoc["m"]-(r^2+assoc["a"]^2) assoc["\[Omega]"])^2/((-2+r) r+assoc["a"]^2)) assoc["RadialFunctions"]["Up"][r]+1/2 (KroneckerDelta[assoc["l"],assoc["j"]]r^2+assoc["a"]^2 assoc["\[Gamma]"]) assoc["SourceFunctions"]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][r]);
Derivative[n_][KappaMode[assoc_Association]["In"]][r:(_?NumericQ|{_?NumericQ..})]/;n==2 :=1/((-2+r) r+assoc["a"]^2) (-2 (-1+r) assoc["RadialFunctionDerivatives"]["In"][r]-(-assoc["Eigenvalue"]+(assoc["a"] assoc["m"]-(r^2+assoc["a"]^2) assoc["\[Omega]"])^2/((-2+r) r+assoc["a"]^2)) assoc["RadialFunctions"]["In"][r]+1/2 (KroneckerDelta[assoc["l"],assoc["j"]]r^2+assoc["a"]^2 assoc["\[Gamma]"]) assoc["SourceFunctions"]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][r]);*)


(* ::Section::Closed:: *)
(*\[Kappa]PointParticleMode*)


SyntaxInformation[\[Kappa]PointParticleMode] =
 {"ArgumentsPattern" -> {_, _, _, _., _., _, OptionsPattern[]}};


Options[\[Kappa]PointParticleMode] = {"Domain" -> Automatic,"BoundaryLocations"->Automatic,"hlMode"->Automatic, "hjMode"->Automatic,"nLimits"->Automatic,"Method"->Automatic};

(*hlMode and hjMode should both be associations*)


\[Kappa]PointParticleMode[ l_Integer, j_Integer, m_Integer, nPlaceHolder_Integer, k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]]:=
Module[{},
If[
MemberQ[orbit["Type"],"Bound"]&&MemberQ[orbit["Type"],"Circular"]&&MemberQ[orbit["Type"],"Equatorial"],
Return[\[Kappa]PointParticleModeCircular[l,j,m,orbit,opts]]
]; 

If[
MemberQ[orbit["Type"],"Bound"]&&MemberQ[orbit["Type"],"Eccentric"]&&MemberQ[orbit["Type"],"Equatorial"],
Return[\[Kappa]PointParticleModeEccentric[l,j,m,orbit,opts]]
];
 
If[
MemberQ[orbit["Type"],"Bound"]&&MemberQ[orbit["Type"],"Circular"]&&MemberQ[orbit["Type"],"Inclined"],
Return[\[Kappa]PointParticleModeSpherical[l,j,m,k,orbit,opts]]
];

If[
MemberQ[orbit["Type"],"Bound"]&&MemberQ[orbit["Type"],"Eccentric"]&&MemberQ[orbit["Type"],"Inclined"],
Return[\[Kappa]PointParticleModeGeneric[l,j,m,k,orbit,opts]]
];    
]


(* ::Subsection:: *)
(*Special cases*)


(* ::Section::Closed:: *)
(*Circular*)


(*SyntaxInformation[\[Kappa]PointParticleModeCircular] =
 {"ArgumentsPattern" -> { _, _, _, _, OptionsPattern[]}};
 
Options[\[Kappa]PointParticleModeCircular] = {"Domain" -> Automatic,"BoundaryLocations"->Automatic,"hlMode"->Automatic, "hjMode"->Automatic,"Method"->Automatic};
(*
SyntaxInformation[\[Kappa]PointParticleModeCircularTest] =
 {"ArgumentsPattern" -> { _, _, _, _, OptionsPattern[]}};
 
Options[\[Kappa]PointParticleModeCircularTest] = {"Domain" -> Automatic,"BoundaryLocations"->Automatic,"hlMode"->Automatic, "hjMode"->Automatic};*)*)


(* ::Subsubsection::Closed:: *)
(*l != j*)


(*\[Kappa]PointParticleModeCircularTest[l_Integer, j_Integer, m_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /; (AllTrue[orbit["Frequencies"], InexactNumberQ]&&l!=j) :=
 Module[{source,n=0,k=0, assoc, domain, Ruser, R, S, \[Omega], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], Z, Sl,Sj,bl,bj,\[Lambda]l,\[Lambda]j, rmin, rmax, a, p, e, x,s=0,\[Gamma],hMode, hModej,Amplitudes,\[Alpha],\[Beta]},
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};  
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(\[Phi]\)]\)"}/.KerrGeoFrequencies[orbit["a"], orbit["p"], orbit["e"], orbit["Inclination"]];
  \[Omega] = m \[CapitalOmega]\[Phi] + n \[CapitalOmega]r + k \[CapitalOmega]\[Theta];

hMode = OptionValue["hlMode"];
hModej = OptionValue["hjMode"];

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
  \[Gamma] = 2\[Pi] If[a \[Omega] == 0,SphericalCoupling[l,j,m],Sum[bl[\[ScriptL]p]bj[jp]SphericalCoupling[\[ScriptL]p,jp,m],{\[ScriptL]p,bl//Keys},{jp,bj//Keys}]];
  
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
]*)


(* ::Subsubsection:: *)
(*l = j*)


(*\[Kappa]PointParticleModeCircularTest[ l_Integer, j_Integer, m_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /;(AllTrue[orbit["Frequencies"], InexactNumberQ]&&l==j):=
 Module[{source,n=0,k=0, assoc, domain, Ruser, R, S, Z, \[Omega], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda], Sl, bl, rmin, rmax,r0, a, p, e, x,s=0,\[Gamma],hSource,rp,rm,\[CapitalOmega]p,iMax = 10,jMax = 5,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,
 c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up, \[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,\[Kappa]0Up,\[Kappa]Up,\[Kappa]In,\[Alpha]In,\[Alpha]Up, \[Alpha]2In, \[Alpha]2Up, \[Alpha]0In,\[Alpha]0Up,debug,h,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp,
 ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,dRuser,BLs,DomainMax,DomainMin,numterms},
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};  
	debug = False(*OptionValue["Debug"]*);
  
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
	If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]],
	 OptionValue["hlMode"],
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
 
  \[Gamma] = 2\[Pi] If[a \[Omega] == 0, SphericalCoupling[l,j,m], Sum[bl[\[ScriptL]p]bl[jp]SphericalCoupling[\[ScriptL]p,jp,m],{\[ScriptL]p,Keys[bl]},{jp,Keys[bl]}]];
  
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
]*)


(* ::Subsubsection:: *)
(*Newer Version based off eccentric (Does any l, j values)*)


(*\[Kappa]PointParticleModeCircular[ l_Integer, j_Integer, m_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /;(AllTrue[orbit["Frequencies"], InexactNumberQ]):=
 Module[{assoc, Domain, Prec,S, \[Omega],\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda],\[Lambda]l, bl,bj, rMin, rMax, a, p, e, x,s=0,\[Gamma],hl,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms=5,Num\[ScriptCapitalI]Terms=5,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,P,Q,PUp,PIn,dPUp,dPIn,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp, ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,UpCoeffs,InCoeffs,
 \[Lambda]i,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho],\[Alpha]},
  
    
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};
  Prec = Precision[p];  
  {\[CapitalUpsilon]t,\[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Phi]\)]\)"}/.orbit["Frequencies"];
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = (1/\[CapitalUpsilon]t){\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi]};
  {t0,r0,\[Theta]0,\[Phi]0} = orbit["Trajectory"];
  
  rp = 1+Sqrt[1-a^2];
  rm = 1-Sqrt[1-a^2];
  {rMin,rMax} = {p, p};
  \[Omega] = m \[CapitalOmega]\[Phi];
  \[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
  
  BLs = OptionValue["BoundaryLocations"];
  Domain = OptionValue["Domain"];
  
  {r\[ScriptCapitalH],r\[ScriptCapitalI]} =  If[MatchQ[BLs,{x_/;NumericQ[x],y_/;NumericQ[y]}],BLs,SetPrecision[{rp+10^-6,500},Prec]];
  Domain = If[MatchQ[Domain,{x_/;NumericQ[x],y_/;NumericQ[y]}],Domain,{r\[ScriptCapitalH],r\[ScriptCapitalI]}];
  
  
  If[l==j,
  If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]],hl=OptionValue["hlMode"],Message[\[Kappa]PointParticleMode::hModesCirc,l];Return[$Failed]];
  S = hl["AngularFunction"];  
  ,
  If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]], hl=OptionValue["hlMode"], Message[\[Kappa]PointParticleMode::hModesCirc,l];Return[$Failed]];
  If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]], hj=OptionValue["hjMode"], Message[\[Kappa]PointParticleMode::hModesCirc,l];Return[$Failed]];
  S = hj["AngularFunction"];
  \[Lambda]l = hl["AngularFunction"]["Eigenvalue"];
  ];
  
  \[Lambda] = S["Eigenvalue"]; (*These will always be the \[Lambda]j's*)
  bj = S["ExpansionCoefficients"];
  bl = hl["AngularFunction"]["ExpansionCoefficients"];
  \[Gamma] = (*2\[Pi] *)Sum[bl[i]bj[k]SphericalCoupling[i,k,m],{i,Keys[bl]},{k,Keys[bj]}];
  
  
  (*Get Particular Solutions*)
  If[l==j,
  (*l==j Case ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
  {\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalI],dh\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],h\[ScriptCapitalH],dh\[ScriptCapitalH]} = {"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]"}/.KappaBCs[hl,{r\[ScriptCapitalH],r\[ScriptCapitalI]/Abs[\[Omega]]}];
  If[ToString[OptionValue["Method"]]=="Automatic",  
  (*Define ODEs to Solve*)
  
  ODESystem\[ScriptCapitalH] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h0[r])==0,
  \[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],
  \[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH],
  h0[r\[ScriptCapitalH]] == h\[ScriptCapitalH],
  h0'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH]
  }
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h0[r])==0,
  \[Kappa][r\[ScriptCapitalI]/Abs[\[Omega]]]==\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],
  \[Kappa]'[r\[ScriptCapitalI]/Abs[\[Omega]]]==d\[Kappa]2\[ScriptCapitalI] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI],
  h0[r\[ScriptCapitalI]/Abs[\[Omega]]] == h\[ScriptCapitalI],
  h0'[r\[ScriptCapitalI]/Abs[\[Omega]]]== dh\[ScriptCapitalI]
  }
  ,
  Precision[p]];
  
  
  
  {\[Kappa]In,d\[Kappa]In} ={\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalH],  {\[Kappa],\[Kappa]'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  {\[Kappa]Up,d\[Kappa]Up} = {\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{\[Kappa],\[Kappa]'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  ,
  
  
  (*Define ODEs to Solve*)
  
  ODESystem\[ScriptCapitalH] =
  SetPrecision[
  {
  -(((a^2+(-2+r) r) (r^2+a^2 \[Gamma]) Q[r])/(2 r^4))+((a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) ((-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda])))+2 a r (-I a^3-I a (-2+r) r) \[Omega]) P[r]+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r])))/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4)==0,
  (((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (I a^3+I a (-2+r) r) \[Omega]) Q[r])/r^6+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,
  P[r\[ScriptCapitalH]]==(\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH])r\[ScriptCapitalH] Exp[+I \[Omega] rs[r\[ScriptCapitalH],a]-I m \[Phi]Reg[r\[ScriptCapitalH],a]],
  P'[r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (\[Omega] rs[r\[ScriptCapitalH],a]-m \[Phi]Reg[r\[ScriptCapitalH],a])) ((-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega])) (\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH])+r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) (d\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH])),
  Q[r\[ScriptCapitalH]] == h\[ScriptCapitalH] r\[ScriptCapitalH] Exp[+I \[Omega] rs[r\[ScriptCapitalH],a]-I m \[Phi]Reg[r\[ScriptCapitalH],a]],
  Q'[r\[ScriptCapitalH]]== 1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (\[Omega] rs[r\[ScriptCapitalH],a]-m \[Phi]Reg[r\[ScriptCapitalH],a])) ((-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega])) (h\[ScriptCapitalH])+r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) (dh\[ScriptCapitalH]))
  }
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
{-(((a^2+(-2+r) r) (r^2+a^2 \[Gamma]) Q[r])/(2 r^4))+1/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4) (a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) ((-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda])))+2 a r (I a^3+2 a^2 m r+I a (-2+r) r+2 m r^3) \[Omega]) P[r]+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r+r (a^2+r^2) \[Omega]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r]))==0,(((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (-I a^3-2 a^2 m r-I a (-2+r) r-2 m r^3) \[Omega]) Q[r])/r^6+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r+r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,P[r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I \[Omega] rs[r\[ScriptCapitalI]/Abs[\[Omega]],a]-I m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a]) r\[ScriptCapitalI] (a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI]+\[Kappa]2\[ScriptCapitalI]))/Abs[\[Omega]],Derivative[1][P][r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I (\[Omega] rs[r\[ScriptCapitalI]/Abs[\[Omega]],a]+m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a])) ((a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI]+\[Kappa]2\[ScriptCapitalI]) (a^2 (1-(I r\[ScriptCapitalI] \[Omega])/Abs[\[Omega]])-(I a m r\[ScriptCapitalI])/Abs[\[Omega]]+(r\[ScriptCapitalI] (-2-(I r\[ScriptCapitalI]^2 \[Omega])/Abs[\[Omega]]^2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]])+(r\[ScriptCapitalI] (d\[Kappa]2\[ScriptCapitalI]+a^2 d\[Kappa]0\[ScriptCapitalI] \[Gamma]) (a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]))/Abs[\[Omega]]))/(a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]),Q[r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I \[Omega] rs[r\[ScriptCapitalI]/Abs[\[Omega]],a]-I m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a]) h\[ScriptCapitalI] r\[ScriptCapitalI])/Abs[\[Omega]],Derivative[1][Q][r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I (\[Omega] rs[r\[ScriptCapitalI]/Abs[\[Omega]],a]+m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a])) (h\[ScriptCapitalI] (a^2 (1-(I r\[ScriptCapitalI] \[Omega])/Abs[\[Omega]])-(I a m r\[ScriptCapitalI])/Abs[\[Omega]]+(r\[ScriptCapitalI] (-2-(I r\[ScriptCapitalI]^2 \[Omega])/Abs[\[Omega]]^2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]])+(dh\[ScriptCapitalI] r\[ScriptCapitalI] (a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]))/Abs[\[Omega]]))/(a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]])}
  ,
  Precision[p]];
  
 
  
  {PIn,dPIn} ={P,P'}/. NDSolve[
  ODESystem\[ScriptCapitalH],  {P,P'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  {PUp,dPUp} = {P,P'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{P,P'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  \[Kappa]In[r_] := 1/r E^( - I \[Omega] rs[r,a] +I m \[Phi]Reg[r,a]) PIn[r];
  \[Kappa]Up[r_] := 1/r E^( I \[Omega] rs[r,a] +I m \[Phi]Reg[r,a]) PUp[r];
  
  d\[Kappa]In[r_]:= 1/(r^2 (a^2+(-2+r) r)) E^(I (-\[Omega] rs[r,a]+m \[Phi]Reg[r,a])) ((I a m r+a^2 (-1-I r \[Omega])+r (2-r-I r^2 \[Omega])) PIn[r]+r (a^2+(-2+r) r) dPIn[r]);
  d\[Kappa]Up[r_]:= 1/(r^2 (a^2+(-2+r) r)) E^(I (+\[Omega] rs[r,a]+m \[Phi]Reg[r,a])) ((I a m r+a^2 (-1+I r \[Omega])+r (2-r+I r^2 \[Omega])) PUp[r]+r (a^2+(-2+r) r) dPUp[r]);
  
  ]
  ,
  (*l!=j Case ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
  
  \[Alpha] = (a^2 \[Gamma])/(2(\[Lambda]l-\[Lambda]));
  
  \[Kappa]In=(Evaluate[\[Alpha] hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]])&;
  d\[Kappa]In=(Evaluate[\[Alpha] hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]])&;
  \[Kappa]Up=(Evaluate[\[Alpha] hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]])&;
  d\[Kappa]Up=(Evaluate[\[Alpha] hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]])&;
  ];
 
  (*Perform matching at the particle worldline*)
  \[CapitalDelta]\[Kappa] = -(\[Kappa]Up[p]-\[Kappa]In[p]);
  \[CapitalDelta]d\[Kappa] = -(d\[Kappa]Up[p]-d\[Kappa]In[p]);
  
  If[l==j,
  HUp = hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"][p];
  HIn = -hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"][p];
  dHUp = hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[p];
  dHIn = -hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[p];
  ,
  HUp = hj["ExtendedHomogeneous"->"\[ScriptCapitalI]"][p];
  HIn = -hj["ExtendedHomogeneous"->"\[ScriptCapitalH]"][p];
  dHUp = hj["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[p];
  dHIn = -hj["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[p];
  ];
  
  BigH = {{HUp,HIn},{dHUp,dHIn}};
  Big\[CapitalDelta]\[Kappa] = {\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa]};
  
    
  
  Coeffs = LeastSquares[BigH,Big\[CapitalDelta]\[Kappa]];
  UpCoeffs = Coeffs[[1]];
  InCoeffs = Coeffs[[2]];
  
  (*Package stuff up for a neat output*)
  
  assoc = 
  
  KappaMode[
  <|
  "Orbit"->orbit,
  "s" -> 0,
  "l" -> l,
  "j" -> j,
  "m"-> m,
  "n"->0;
  "k" ->0,
  "a" -> a,
  "\[Omega]" -> \[Omega],
  "Eigenvalue" -> \[Lambda],
  "Type" ->{"LorenzGaugeReconstructionCircular","field"-> "\[Kappa]", "Radius" -> p},
  "rmin" -> rMin,
  "rmax" -> rMax,
  "Domain" -> Domain,
  "RadialFunctions" ->
  If[l==j,
  <|"Up"->(Evaluate[\[Kappa]Up[#]+UpCoeffs hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]]&), "In"->(Evaluate[\[Kappa]In[#]+InCoeffs hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]]&)|>
  ,
  <|"Up"->(Evaluate[\[Kappa]Up[#]+UpCoeffs hj["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]]&), "In"->(Evaluate[\[Kappa]In[#]+InCoeffs hj["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]]&)|>
  ],
  "RadialFunctionDerivatives" ->
  If[l==j,
  <|"Up"->(Evaluate[d\[Kappa]Up[#]+UpCoeffs hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]]&),"In"->(Evaluate[d\[Kappa]In[#]+InCoeffs hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]]&)|>
  ,
  <|"Up"->(Evaluate[d\[Kappa]Up[#]+UpCoeffs hj["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]]&),"In"->(Evaluate[d\[Kappa]In[#]+InCoeffs hj["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]]&)|>
  ],
  "AngularFunction" -> S,
  "SourceFunctions" -> hl,
  "\[Gamma]"->\[Gamma],
  "\[Alpha]"->\[Alpha],
  "\[Beta]"-><|"Up"->UpCoeffs,"In"->InCoeffs|>
  |>
  ]
 ;
  Clear[Prec,\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda]l, bl,bj, rMin, rMax,x,s,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms,Num\[ScriptCapitalI]Terms,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp, ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,
 \[Lambda]i,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho]];
  assoc
  ]*)


(* ::Section::Closed:: *)
(*Spherical*)


(*SyntaxInformation[\[Kappa]PointParticleModeSpherical] =
 {"ArgumentsPattern" -> { _, _, _, _, _, OptionsPattern[]}};
 
Options[\[Kappa]PointParticleModeSpherical] = {"Domain" -> Automatic,"BoundaryLocations"->Automatic,"hlMode"->Automatic, "hjMode"->Automatic,"Method"->Automatic};*)


(* ::Subsubsection:: *)
(*Newer Version based off eccentric (Does any l, j values)*)


(*\[Kappa]PointParticleModeSpherical[ l_Integer, j_Integer, m_Integer,k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /;(AllTrue[orbit["Frequencies"], InexactNumberQ]):=
 Module[{assoc, Domain, Prec,S, \[Omega],\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda],\[Lambda]l, bl,bj, rMin, rMax, a, p, e, x,s=0,\[Gamma],hl,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms=5,Num\[ScriptCapitalI]Terms=5,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,P,Q,PUp,PIn,dPUp,dPIn,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp, ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,UpCoeffs,InCoeffs,
 \[Lambda]i,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho],\[Alpha]},
  
    
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};
  Prec = Precision[p];  
  {\[CapitalUpsilon]t,\[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Phi]\)]\)"}/.orbit["Frequencies"];
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = (1/\[CapitalUpsilon]t){\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi]};
  {t0,r0,\[Theta]0,\[Phi]0} = orbit["Trajectory"];
  
  rp = 1+Sqrt[1-a^2];
  rm = 1-Sqrt[1-a^2];
  {rMin,rMax} = {p, p};
  \[Omega] = m \[CapitalOmega]\[Phi] + k \[CapitalOmega]\[Theta];
  \[CapitalOmega]p = \[Omega] - (a m)/(2 rp);
  
  BLs = OptionValue["BoundaryLocations"];
  Domain = OptionValue["Domain"];
  
  {r\[ScriptCapitalH],r\[ScriptCapitalI]} =  If[MatchQ[BLs,{x_/;NumericQ[x],y_/;NumericQ[y]}],BLs,SetPrecision[{rp+10^-6,500},Prec]];
  Domain = If[MatchQ[Domain,{x_/;NumericQ[x],y_/;NumericQ[y]}],Domain,{r\[ScriptCapitalH],r\[ScriptCapitalI]}];
  
  
  If[l==j,
  If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]],hl=OptionValue["hlMode"],Message[\[Kappa]PointParticleMode::hModesCirc,l];Return[$Failed]];
  S = hl["AngularFunction"];  
  ,
  If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]], hl=OptionValue["hlMode"], Message[\[Kappa]PointParticleMode::hModesCirc,l];Return[$Failed]];
  If[MatchQ[OptionValue["hlMode"], TeukolskyMode[_]], hj=OptionValue["hjMode"], Message[\[Kappa]PointParticleMode::hModesCirc,l];Return[$Failed]];
  S = hj["AngularFunction"];
  \[Lambda]l = hl["AngularFunction"]["Eigenvalue"];
  ];
  
  \[Lambda] = S["Eigenvalue"]; (*These will always be the \[Lambda]j's*)
  bj = S["ExpansionCoefficients"];
  bl = hl["AngularFunction"]["ExpansionCoefficients"];
  \[Gamma] = (*2\[Pi]*) Sum[bl[i]bj[w]SphericalCoupling[i,w,m],{i,Keys[bl]},{w,Keys[bj]}];
  
  
  (*Get Particular Solutions*)
  If[l==j,
  (*l==j Case ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
  {\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalI],dh\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],h\[ScriptCapitalH],dh\[ScriptCapitalH]} = {"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]"}/.KappaBCs[hl,{r\[ScriptCapitalH],r\[ScriptCapitalI]/Abs[\[Omega]]}];
  If[ToString[OptionValue["Method"]]=="BoyeurLindquist",  
  (*Define ODEs to Solve*)
  
  ODESystem\[ScriptCapitalH] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h0[r])==0,
  \[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH],
  \[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH],
  h0[r\[ScriptCapitalH]] == h\[ScriptCapitalH],
  h0'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH]
  }
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega]-m a)^2/(r^2-2r+a^2)-\[Lambda])h0[r])==0,
  \[Kappa][r\[ScriptCapitalI]/Abs[\[Omega]]]==\[Kappa]2\[ScriptCapitalI]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI],
  \[Kappa]'[r\[ScriptCapitalI]/Abs[\[Omega]]]==d\[Kappa]2\[ScriptCapitalI] + a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalI],
  h0[r\[ScriptCapitalI]/Abs[\[Omega]]] == h\[ScriptCapitalI],
  h0'[r\[ScriptCapitalI]/Abs[\[Omega]]]== dh\[ScriptCapitalI]
  }
  ,
  Precision[p]];
  
  
  
  {\[Kappa]In,d\[Kappa]In} ={\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalH],  {\[Kappa],\[Kappa]'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  {\[Kappa]Up,d\[Kappa]Up} = {\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{\[Kappa],\[Kappa]'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  ,
  
  
  (*Define ODEs to Solve*)
  
  ODESystem\[ScriptCapitalH] =
  SetPrecision[
  {
  -(((a^2+(-2+r) r) (r^2+a^2 \[Gamma]) Q[r])/(2 r^4))+((a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) ((-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda])))+2 a r (-I a^3-I a (-2+r) r) \[Omega]) P[r]+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r])))/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4)==0,
  (((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (I a^3+I a (-2+r) r) \[Omega]) Q[r])/r^6+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r-r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,
  P[r\[ScriptCapitalH]]==(\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH])r\[ScriptCapitalH] Exp[+I \[Omega] rs[r\[ScriptCapitalH],a]-I m \[Phi]Reg[r\[ScriptCapitalH],a]],
  P'[r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (\[Omega] rs[r\[ScriptCapitalH],a]-m \[Phi]Reg[r\[ScriptCapitalH],a])) ((-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega])) (\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] \[Kappa]0\[ScriptCapitalH])+r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) (d\[Kappa]2\[ScriptCapitalH]+a^2 \[Gamma] d\[Kappa]0\[ScriptCapitalH])),
  Q[r\[ScriptCapitalH]] == h\[ScriptCapitalH] r\[ScriptCapitalH] Exp[+I \[Omega] rs[r\[ScriptCapitalH],a]-I m \[Phi]Reg[r\[ScriptCapitalH],a]],
  Q'[r\[ScriptCapitalH]]== 1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (\[Omega] rs[r\[ScriptCapitalH],a]-m \[Phi]Reg[r\[ScriptCapitalH],a])) ((-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega])) (h\[ScriptCapitalH])+r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) (dh\[ScriptCapitalH]))
  }
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
{-(((a^2+(-2+r) r) (r^2+a^2 \[Gamma]) Q[r])/(2 r^4))+1/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4) (a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) ((-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda])))+2 a r (I a^3+2 a^2 m r+I a (-2+r) r+2 m r^3) \[Omega]) P[r]+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r+r (a^2+r^2) \[Omega]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r]))==0,(((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda]))+2 a r (-I a^3-2 a^2 m r-I a (-2+r) r-2 m r^3) \[Omega]) Q[r])/r^6+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r+r (a^2+r^2) \[Omega]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,P[r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I \[Omega] rs[r\[ScriptCapitalI]/Abs[\[Omega]],a]-I m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a]) r\[ScriptCapitalI] (a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI]+\[Kappa]2\[ScriptCapitalI]))/Abs[\[Omega]],Derivative[1][P][r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I (\[Omega] rs[r\[ScriptCapitalI]/Abs[\[Omega]],a]+m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a])) ((a^2 \[Gamma] \[Kappa]0\[ScriptCapitalI]+\[Kappa]2\[ScriptCapitalI]) (a^2 (1-(I r\[ScriptCapitalI] \[Omega])/Abs[\[Omega]])-(I a m r\[ScriptCapitalI])/Abs[\[Omega]]+(r\[ScriptCapitalI] (-2-(I r\[ScriptCapitalI]^2 \[Omega])/Abs[\[Omega]]^2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]])+(r\[ScriptCapitalI] (d\[Kappa]2\[ScriptCapitalI]+a^2 d\[Kappa]0\[ScriptCapitalI] \[Gamma]) (a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]))/Abs[\[Omega]]))/(a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]),Q[r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I \[Omega] rs[r\[ScriptCapitalI]/Abs[\[Omega]],a]-I m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a]) h\[ScriptCapitalI] r\[ScriptCapitalI])/Abs[\[Omega]],Derivative[1][Q][r\[ScriptCapitalI]/Abs[\[Omega]]]==(E^(-I (\[Omega] rs[r\[ScriptCapitalI]/Abs[\[Omega]],a]+m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega]],a])) (h\[ScriptCapitalI] (a^2 (1-(I r\[ScriptCapitalI] \[Omega])/Abs[\[Omega]])-(I a m r\[ScriptCapitalI])/Abs[\[Omega]]+(r\[ScriptCapitalI] (-2-(I r\[ScriptCapitalI]^2 \[Omega])/Abs[\[Omega]]^2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]])+(dh\[ScriptCapitalI] r\[ScriptCapitalI] (a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]]))/Abs[\[Omega]]))/(a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega]]))/Abs[\[Omega]])}
  ,
  Precision[p]];
  
 
  
  {PIn,dPIn} ={P,P'}/. NDSolve[
  ODESystem\[ScriptCapitalH],  {P,P'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  {PUp,dPUp} = {P,P'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{P,P'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  \[Kappa]In[r_] := 1/r E^( - I \[Omega] rs[r,a] +I m \[Phi]Reg[r,a]) PIn[r];
  \[Kappa]Up[r_] := 1/r E^( I \[Omega] rs[r,a] +I m \[Phi]Reg[r,a]) PUp[r];
  
  d\[Kappa]In[r_]:= 1/(r^2 (a^2+(-2+r) r)) E^(I (-\[Omega] rs[r,a]+m \[Phi]Reg[r,a])) ((I a m r+a^2 (-1-I r \[Omega])+r (2-r-I r^2 \[Omega])) PIn[r]+r (a^2+(-2+r) r) dPIn[r]);
  d\[Kappa]Up[r_]:= 1/(r^2 (a^2+(-2+r) r)) E^(I (+\[Omega] rs[r,a]+m \[Phi]Reg[r,a])) ((I a m r+a^2 (-1+I r \[Omega])+r (2-r+I r^2 \[Omega])) PUp[r]+r (a^2+(-2+r) r) dPUp[r]);
  
  ]
  ,
  (*l!=j Case ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
  
  \[Alpha] = (a^2 \[Gamma])/(2(\[Lambda]l-\[Lambda]));
  
  \[Kappa]In=(Evaluate[\[Alpha] hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]])&;
  d\[Kappa]In=(Evaluate[\[Alpha] hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]])&;
  \[Kappa]Up=(Evaluate[\[Alpha] hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]])&;
  d\[Kappa]Up=(Evaluate[\[Alpha] hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]])&;
  ];
 
  (*Perform matching at the particle worldline*)
  \[CapitalDelta]\[Kappa] = -(\[Kappa]Up[p]-\[Kappa]In[p]);
  \[CapitalDelta]d\[Kappa] = -(d\[Kappa]Up[p]-d\[Kappa]In[p]);
  
  If[l==j,
  HUp = hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"][p];
  HIn = -hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"][p];
  dHUp = hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[p];
  dHIn = -hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[p];
  ,
  HUp = hj["ExtendedHomogeneous"->"\[ScriptCapitalI]"][p];
  HIn = -hj["ExtendedHomogeneous"->"\[ScriptCapitalH]"][p];
  dHUp = hj["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[p];
  dHIn = -hj["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[p];
  ];
  
  BigH = {{HUp,HIn},{dHUp,dHIn}};
  Big\[CapitalDelta]\[Kappa] = {\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa]};
  
    
  
  Coeffs = LeastSquares[BigH,Big\[CapitalDelta]\[Kappa]];
  UpCoeffs = Coeffs[[1]];
  InCoeffs = Coeffs[[2]];
  
  (*Package stuff up for a neat output*)
  
  assoc = 
  
  KappaMode[
  <|
  "Orbit"->orbit,
  "s" -> 0,
  "l" -> l,
  "j" -> j,
  "m"-> m,
  "n"->0;
  "k" ->k,
  "a" -> a,
  "\[Omega]" -> \[Omega],
  "Eigenvalue" -> \[Lambda],
  "Type" ->{"LorenzGaugeReconstructionCircular","field"-> "\[Kappa]", "Radius" -> p, "Inclination"->x},
  "rmin" -> rMin,
  "rmax" -> rMax,
  "Domain" -> Domain,
  "RadialFunctions" ->
  If[l==j,
  <|"Up"->(Evaluate[\[Kappa]Up[#]+UpCoeffs hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]]&), "In"->(Evaluate[\[Kappa]In[#]+InCoeffs hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]]&)|>
  ,
  <|"Up"->(Evaluate[\[Kappa]Up[#]+UpCoeffs hj["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]]&), "In"->(Evaluate[\[Kappa]In[#]+InCoeffs hj["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]]&)|>
  ],
  "RadialFunctionDerivatives" ->
  If[l==j,
  <|"Up"->(Evaluate[d\[Kappa]Up[#]+UpCoeffs hl["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]]&),"In"->(Evaluate[d\[Kappa]In[#]+InCoeffs hl["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]]&)|>
  ,
  <|"Up"->(Evaluate[d\[Kappa]Up[#]+UpCoeffs hj["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]]&),"In"->(Evaluate[d\[Kappa]In[#]+InCoeffs hj["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]]&)|>
  ],
  "AngularFunction" -> S,
  "SourceFunctions" -> hl,
  "\[Gamma]"->\[Gamma],
  "\[Alpha]"->\[Alpha],
  "\[Beta]"-><|"Up"->UpCoeffs,"In"->InCoeffs|>
  |>
  ]
 ;
  Clear[Prec,\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda]l, bl,bj, rMin, rMax,x,s,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms,Num\[ScriptCapitalI]Terms,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp, ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,
 \[Lambda]i,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho]];
  assoc
  ]*)


(* ::Section::Closed:: *)
(*Eccentric*)


(*SyntaxInformation[\[Kappa]PointParticleModeEccentric] =
 {"ArgumentsPattern" -> { _, _, _,  _, OptionsPattern[]}};
 
Options[\[Kappa]PointParticleModeEccentric] = {"Domain" -> Automatic,"BoundaryLocations"->Automatic,"hlMode"->Automatic, "hjMode"->Automatic,"nLimits"->Automatic,"Method"->Automatic};*)


(*\[Kappa]PointParticleModeEccentric[ l_Integer, j_Integer, m_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /;(AllTrue[orbit["Frequencies"], InexactNumberQ]):=
 Module[{assoc, Domain, Prec,S, \[Omega],\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda],\[Lambda]l, bl,bj, rMin, rMax, a, p, e, x,s=0,\[Gamma],hl,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms=5,Num\[ScriptCapitalI]Terms=5,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp, ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,UpCoeffs,InCoeffs,
 n,nMin,nMax,\[Lambda]i,N0,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho],\[Alpha],P,Q,PUp,PIn,dPUp,dPIn},
  
    
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};
  Prec = Precision[p];  
  {\[CapitalUpsilon]t,\[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Phi]\)]\)"}/.orbit["Frequencies"];
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = (1/\[CapitalUpsilon]t){\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi]};
  {t0,r0,\[Theta]0,\[Phi]0} = orbit["Trajectory"];
  
  rp = 1+Sqrt[1-a^2];
  rm = 1-Sqrt[1-a^2];
  {rMin,rMax} = {p/(1+e), p/(1-e)};
  {nMin,nMax} = OptionValue["nLimits"];
  Do[\[Omega][n] = m \[CapitalOmega]\[Phi] + n \[CapitalOmega]r,{n,nMin,nMax}];
  Do[\[CapitalOmega]p[n] = \[Omega][n] - (a m)/(2 rp),{n,nMin,nMax}];
  
  BLs = OptionValue["BoundaryLocations"];
  Domain = OptionValue["Domain"];
  
  N0 = 5(nMax-nMin+1);
  
  {r\[ScriptCapitalH],r\[ScriptCapitalI]} =  If[MatchQ[BLs,{x_/;NumericQ[x],y_/;NumericQ[y]}],BLs,SetPrecision[{rp+10^-6,100},Prec]];
  Domain = If[MatchQ[Domain,{x_/;NumericQ[x],y_/;NumericQ[y]}],Domain,{r\[ScriptCapitalH],r\[ScriptCapitalI]}];
  
  If[l==j,
  If[AssociationQ[OptionValue["hlMode"]],hl=OptionValue["hlMode"],Message[\[Kappa]PointParticleMode::hModes,l];Return[$Failed]];
  Do[S[n] = hl[n]["AngularFunction"],{n,nMin,nMax}];  
  ,
  If[AssociationQ[OptionValue["hlMode"]], hl=OptionValue["hlMode"], Message[\[Kappa]PointParticleMode::hModes,l];Return[$Failed]];
  If[AssociationQ[OptionValue["hjMode"]], hj=OptionValue["hjMode"], Message[\[Kappa]PointParticleMode::hModes,l];Return[$Failed]];
  Do[S[n] = hj[n]["AngularFunction"],{n,nMin,nMax}];
  Do[\[Lambda]l[n] = hl[n]["AngularFunction"]["Eigenvalue"],{n,nMin,nMax}];
  ];
  
  Do[\[Lambda][n] = S[n]["Eigenvalue"],{n,nMin,nMax}]; (*These will always be the \[Lambda]j's*)
  If[a==0,
  bl[n_]:=<|l->1|>;
  bj[n_]:=<|j->1|>;
  ,
  Do[bj[n] = S[n]["ExpansionCoefficients"],{n,nMin,nMax}];
  Do[bl[n] = hl[n]["AngularFunction"]["ExpansionCoefficients"] ,{n,nMin,nMax}];
  ];
  Do[\[Gamma][n] =(*2\[Pi]*) Sum[bl[n][i]bj[n][k]SphericalCoupling[i,k,m],{i,Keys[bl[n]]},{k,Keys[bj[n]]}],{n,nMin,nMax}];
  
  
  If[l==j,
  (*l==j case==========================================*)  
  If[ToString[OptionValue["Method"]]=="Automatic",
  (*Set BCs*)
  Do[
  {\[Kappa]2\[ScriptCapitalI][n],d\[Kappa]2\[ScriptCapitalI][n],\[Kappa]0\[ScriptCapitalI][n],d\[Kappa]0\[ScriptCapitalI][n],h\[ScriptCapitalI][n],dh\[ScriptCapitalI][n],\[Kappa]2\[ScriptCapitalH][n],d\[Kappa]2\[ScriptCapitalH][n],\[Kappa]0\[ScriptCapitalH][n],d\[Kappa]0\[ScriptCapitalH][n],h\[ScriptCapitalH][n],dh\[ScriptCapitalH][n]} = {"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]"}/.KappaBCs[hl[n],{r\[ScriptCapitalH],r\[ScriptCapitalI]/Abs[\[Omega][n]]}];,
  {n,nMin,nMax}];
   
  (*Define ODEs to Solve*)
  Do[
  ODESystem\[ScriptCapitalH][n] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega][n]-m a)^2/(r^2-2r+a^2)-\[Lambda][n])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma][n]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega][n]-m a)^2/(r^2-2r+a^2)-\[Lambda][n])h0[r])==0,
  \[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH][n]+a^2 \[Gamma][n] \[Kappa]0\[ScriptCapitalH][n],
  \[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH][n] + a^2 \[Gamma][n] d\[Kappa]0\[ScriptCapitalH][n],
  h0[r\[ScriptCapitalH]] == h\[ScriptCapitalH][n],
  h0'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH][n]
  }
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI][n] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega][n]-m a)^2/(r^2-2r+a^2)-\[Lambda][n])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma][n]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega][n]-m a)^2/(r^2-2r+a^2)-\[Lambda][n])h0[r])==0,
  \[Kappa][Abs[r\[ScriptCapitalI]/\[Omega][n]]]==\[Kappa]2\[ScriptCapitalI][n]+a^2 \[Gamma][n] \[Kappa]0\[ScriptCapitalI][n],
  \[Kappa]'[Abs[r\[ScriptCapitalI]/\[Omega][n]]]==d\[Kappa]2\[ScriptCapitalI][n] + a^2 \[Gamma][n] d\[Kappa]0\[ScriptCapitalI][n],
  h0[Abs[r\[ScriptCapitalI]/\[Omega][n]]] == h\[ScriptCapitalI][n],
  h0'[Abs[r\[ScriptCapitalI]/\[Omega][n]]]== dh\[ScriptCapitalI][n]
  }
  ,
  Precision[p]];
  ,
  {n,nMin,nMax}
  ];
  Do[
  {\[Kappa]In[n],d\[Kappa]In[n]} ={\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalH][n],{\[Kappa],\[Kappa]'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  
  {\[Kappa]Up[n],d\[Kappa]Up[n]} = {\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalI][n],{\[Kappa],\[Kappa]'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  ,
  {n,nMin,nMax}
  ];
  ,
  Do[
  (*Hyperboloidal coords*)
  
  {\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],h\[ScriptCapitalI],dh\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],h\[ScriptCapitalH],dh\[ScriptCapitalH]} = {"\[Kappa]2\[ScriptCapitalI]","d\[Kappa]2\[ScriptCapitalI]","\[Kappa]0\[ScriptCapitalI]","d\[Kappa]0\[ScriptCapitalI]","h\[ScriptCapitalI]","dh\[ScriptCapitalI]","\[Kappa]2\[ScriptCapitalH]","d\[Kappa]2\[ScriptCapitalH]","\[Kappa]0\[ScriptCapitalH]","d\[Kappa]0\[ScriptCapitalH]","h\[ScriptCapitalH]","dh\[ScriptCapitalH]"}/.KappaBCs[hl[n],{r\[ScriptCapitalH],r\[ScriptCapitalI]/Abs[\[Omega][n]]}];
  
  (*Define ODEs to Solve*)
  ODESystem\[ScriptCapitalH] =
  SetPrecision[
  {-(((a^2+(-2+r) r) Q[r] (r^2+a^2 \[Gamma][n]))/(2 r^4))+((a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) (P[r] (-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda][n])))+2 a r (-I a^3-I a (-2+r) r) \[Omega][n])+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r-r (a^2+r^2) \[Omega][n]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r])))/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4)==0,1/r^6 Q[r] ((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda][n]))+2 a r (I a^3+I a (-2+r) r) \[Omega][n])+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r-r (a^2+r^2) \[Omega][n]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,P[r\[ScriptCapitalH]]==E^(-I m \[Phi]Reg[r\[ScriptCapitalH],a]+I rs[r\[ScriptCapitalH],a] \[Omega][n]) r\[ScriptCapitalH] (\[Kappa]2\[ScriptCapitalH]+a^2 \[Kappa]0\[ScriptCapitalH] \[Gamma][n]),Derivative[1][P][r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (-m \[Phi]Reg[r\[ScriptCapitalH],a]+rs[r\[ScriptCapitalH],a] \[Omega][n])) (r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) (d\[Kappa]2\[ScriptCapitalH]+a^2 d\[Kappa]0\[ScriptCapitalH] \[Gamma][n])+(\[Kappa]2\[ScriptCapitalH]+a^2 \[Kappa]0\[ScriptCapitalH] \[Gamma][n]) (-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega][n])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega][n]))),Q[r\[ScriptCapitalH]]==E^(-I m \[Phi]Reg[r\[ScriptCapitalH],a]+I rs[r\[ScriptCapitalH],a] \[Omega][n]) h\[ScriptCapitalH] r\[ScriptCapitalH],Derivative[1][Q][r\[ScriptCapitalH]]==1/(a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH]) E^(I (-m \[Phi]Reg[r\[ScriptCapitalH],a]+rs[r\[ScriptCapitalH],a] \[Omega][n])) (dh\[ScriptCapitalH] r\[ScriptCapitalH] (a^2+(-2+r\[ScriptCapitalH]) r\[ScriptCapitalH])+h\[ScriptCapitalH] (-I a m r\[ScriptCapitalH]+a^2 (1+I r\[ScriptCapitalH] \[Omega][n])+r\[ScriptCapitalH] (-2+r\[ScriptCapitalH]+I r\[ScriptCapitalH]^2 \[Omega][n])))}
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI] = 
  SetPrecision[
 {-(((a^2+(-2+r) r) Q[r] (r^2+a^2 \[Gamma][n]))/(2 r^4))+1/((1+Sqrt[1-a^2]-r)^2 r^6 (-1+Sqrt[1-a^2]+r)^4) (a^2+(-2+r) r)^2 (a^2+2 (-1+Sqrt[1-a^2])-r (-2+2 Sqrt[1-a^2]+r)) (P[r] (-((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda][n])))+2 a r (I a^3+2 a^2 m r+I a (-2+r) r+2 m r^3) \[Omega][n])+r (a^2+(-2+r) r) (-2 I (I a^2-I r+a m r+r (a^2+r^2) \[Omega][n]) Derivative[1][P][r]-r (a^2+(-2+r) r) Derivative[2][P][r]))==0,(Q[r] ((a^2+(-2+r) r) (2 a^2-2 I a m r-r (2+r \[Lambda][n]))+2 a r (-I a^3-2 a^2 m r-I a (-2+r) r-2 m r^3) \[Omega][n]))/r^6+(2 I (a^2+(-2+r) r) (I a^2-I r+a m r+r (a^2+r^2) \[Omega][n]) Derivative[1][Q][r])/r^5+((a^2+(-2+r) r)^2 Derivative[2][Q][r])/r^4==0,P[r\[ScriptCapitalI]/Abs[\[Omega][n]]]==(E^(-I m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega][n]],a]-I rs[r\[ScriptCapitalI]/Abs[\[Omega][n]],a] \[Omega][n]) r\[ScriptCapitalI] (\[Kappa]2\[ScriptCapitalI]+a^2 \[Kappa]0\[ScriptCapitalI] \[Gamma][n]))/Abs[\[Omega][n]],Derivative[1][P][r\[ScriptCapitalI]/Abs[\[Omega][n]]]==(E^(-I (m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega][n]],a]+rs[r\[ScriptCapitalI]/Abs[\[Omega][n]],a] \[Omega][n])) ((r\[ScriptCapitalI] (a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega][n]]))/Abs[\[Omega][n]]) (d\[Kappa]2\[ScriptCapitalI]+a^2 d\[Kappa]0\[ScriptCapitalI] \[Gamma][n]))/Abs[\[Omega][n]]+(\[Kappa]2\[ScriptCapitalI]+a^2 \[Kappa]0\[ScriptCapitalI] \[Gamma][n]) (-((I a m r\[ScriptCapitalI])/Abs[\[Omega][n]])+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega][n]]-(I r\[ScriptCapitalI]^2 \[Omega][n])/Abs[\[Omega][n]]^2))/Abs[\[Omega][n]]+a^2 (1-(I r\[ScriptCapitalI] \[Omega][n])/Abs[\[Omega][n]]))))/(a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega][n]]))/Abs[\[Omega][n]]),Q[r\[ScriptCapitalI]/Abs[\[Omega][n]]]==(E^(-I m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega][n]],a]-I rs[r\[ScriptCapitalI]/Abs[\[Omega][n]],a] \[Omega][n]) h\[ScriptCapitalI] r\[ScriptCapitalI])/Abs[\[Omega][n]],Derivative[1][Q][r\[ScriptCapitalI]/Abs[\[Omega][n]]]==(E^(-I (m \[Phi]Reg[r\[ScriptCapitalI]/Abs[\[Omega][n]],a]+rs[r\[ScriptCapitalI]/Abs[\[Omega][n]],a] \[Omega][n])) ((dh\[ScriptCapitalI] r\[ScriptCapitalI] (a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega][n]]))/Abs[\[Omega][n]]))/Abs[\[Omega][n]]+h\[ScriptCapitalI] (-((I a m r\[ScriptCapitalI])/Abs[\[Omega][n]])+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega][n]]-(I r\[ScriptCapitalI]^2 \[Omega][n])/Abs[\[Omega][n]]^2))/Abs[\[Omega][n]]+a^2 (1-(I r\[ScriptCapitalI] \[Omega][n])/Abs[\[Omega][n]]))))/(a^2+(r\[ScriptCapitalI] (-2+r\[ScriptCapitalI]/Abs[\[Omega][n]]))/Abs[\[Omega][n]])}
  ,
  Precision[p]];
  
  
  {PIn[n],dPIn[n]} ={P,P'}/. NDSolve[
  ODESystem\[ScriptCapitalH],  {P,P'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  {PUp[n],dPUp[n]} = {P,P'}/. NDSolve[
  ODESystem\[ScriptCapitalI],{P,P'},{r,Domain[[1]],Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity,Method->"StiffnessSwitching",InterpolationOrder->All,StartingStepSize->0.1,MaxStepSize->0.1][[1]];
  
  \[Kappa]In[n] =Function[{\[Rho]}, 1/\[Rho] E^( - I \[Omega][n] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) PIn[n][\[Rho]]];
  \[Kappa]Up[n] =Function[{\[Rho]}, 1/\[Rho] E^( + I \[Omega][n] rs[\[Rho],a] +I m \[Phi]Reg[\[Rho],a]) PUp[n][\[Rho]]];
  
  d\[Kappa]In[n]= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (-\[Omega][n] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1-I \[Rho] \[Omega][n])+\[Rho] (2-\[Rho]-I \[Rho]^2 \[Omega][n])) PIn[n][\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dPIn[n][\[Rho]])];
  d\[Kappa]Up[n]= Function[{\[Rho]},1/(\[Rho]^2 (a^2+(-2+\[Rho]) \[Rho])) E^(I (+\[Omega][n] rs[\[Rho],a]+m \[Phi]Reg[\[Rho],a])) ((I a m \[Rho]+a^2 (-1+I \[Rho] \[Omega][n])+\[Rho] (2-\[Rho]+I \[Rho]^2 \[Omega][n])) PUp[n][\[Rho]]+\[Rho] (a^2+(-2+\[Rho]) \[Rho]) dPUp[n][\[Rho]])];
  
  ,{n,nMin,nMax}];
  ]
  ,  
  (*l!=j Case ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
  Do[\[Alpha][n] = (a^2 \[Gamma][n])/(2(\[Lambda]l[n]-\[Lambda][n])),{n,nMin,nMax}];
  
  Evaluate[Table[\[Kappa]In[n],{n,nMin,nMax}]]=Table[(Evaluate[\[Alpha][n]hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]])&,{n,nMin,nMax}];
  Evaluate[Table[\[Kappa]Up[n],{n,nMin,nMax}]]=Table[(Evaluate[\[Alpha][n]hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]])&,{n,nMin,nMax}];
  Evaluate[Table[d\[Kappa]In[n],{n,nMin,nMax}]]=Table[(Evaluate[\[Alpha][n]hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]])&,{n,nMin,nMax}];
  Evaluate[Table[d\[Kappa]Up[n],{n,nMin,nMax}]]=Table[(Evaluate[\[Alpha][n]hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]])&,{n,nMin,nMax}];
  ];
  
  (*Get Particular Solutions*)
  
  
   
  (*Perform matching in the Libration region*)
  \[Lambda]i = Table[i/N0 (2\[Pi])/\[CapitalUpsilon]r,{i,0,N0-1}];
  {ti,ri,\[Theta]i,\[Phi]i}= {t0[\[Lambda]i],r0[\[Lambda]i],\[Theta]0[\[Lambda]i],\[Phi]0[\[Lambda]i]};
  
  \[CapitalDelta]\[Kappa] = -Table[Sum[(\[Kappa]Up[n][ri[[i]]]-\[Kappa]In[n][ri[[i]]])S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{n,nMin,nMax}],{i,1,N0}];
  \[CapitalDelta]d\[Kappa] = -Table[Sum[(d\[Kappa]Up[n][ri[[i]]]-d\[Kappa]In[n][ri[[i]]])S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{n,nMin,nMax}],{i,1,N0}];
  
  If[l==j,
  HUp = Table[hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  HIn = -Table[hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  dHUp = Table[hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  dHIn = -Table[hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  ,
  HUp = Table[hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  HIn = -Table[hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  dHUp = Table[hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  dHIn = -Table[hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  ];
  
  BigH = Join[Join[HUp,HIn,2],Join[dHUp,dHIn,2]];
  Big\[CapitalDelta]\[Kappa] = Join[\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa]];
  
  Coeffs = LeastSquares[BigH,Big\[CapitalDelta]\[Kappa]];
  
  UpCoeffs = Coeffs[[;;Length[Coeffs]/2]];
  InCoeffs = Coeffs[[(Length[Coeffs]/2)+1;;]];
  
  (*Package stuff up for a neat output*)
  
  assoc = 
  Association[Table[n->
  KappaMode[
  <|
  "Orbit"->orbit,
  "s" -> 0,
  "l" -> l,
  "j" -> j,
  "m"-> m,
  "n"->n;
  "k" ->0,
  "a" -> a,
  "\[Omega]" -> \[Omega][n],
  "Eigenvalue" -> \[Lambda][n],
  "Type" ->{"LorenzGaugeReconstructionEccentric","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e},
  "rmin" -> rMin,
  "rmax" -> rMax,
  "Domain" -> Domain,
  "RadialFunctions" ->
  If[l==j,
  <|"Up"->(Evaluate[\[Kappa]Up[n][#]+UpCoeffs[[n-nMin+1]] hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]]&), "In"->(Evaluate[\[Kappa]In[n][#]+InCoeffs[[n-nMin+1]] hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]]&)|>
  ,
  <|"Up"->(Evaluate[\[Kappa]Up[n][#]+UpCoeffs[[n-nMin+1]] hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]]&), "In"->(Evaluate[\[Kappa]In[n][#]+InCoeffs[[n-nMin+1]] hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]]&)|>
  ],
  "RadialFunctionDerivatives" ->
  If[l==j,
  <|"Up"->(Evaluate[d\[Kappa]Up[n][#]+UpCoeffs[[n-nMin+1]] hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]]&),"In"->(Evaluate[d\[Kappa]In[n][#]+InCoeffs[[n-nMin+1]] hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]]&)|>
  ,
  <|"Up"->(Evaluate[d\[Kappa]Up[n][#]+UpCoeffs[[n-nMin+1]] hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]]&),"In"->(Evaluate[d\[Kappa]In[n][#]+InCoeffs[[n-nMin+1]] hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]]&)|>
  ],
  "AngularFunction" -> S[n],
  "SourceFunctions" -> hl[n],
  "\[Gamma]"->\[Gamma][n],
  "\[Alpha]"->\[Alpha][n],
  "\[Beta]"-><|"Up"->UpCoeffs[[n-nMin+1]],"In"->InCoeffs[[n-nMin+1]] |>
  |>
  ],
  {n,nMin,nMax}]
  ];
  (*Clear[Prec,\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda]l, bl,bj, rMin, rMax,x,s,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms,Num\[ScriptCapitalI]Terms,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp, ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,
 \[Lambda]i,N0,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho]];*)
  assoc
  ]*)


(* ::Section::Closed:: *)
(*Generic*)


SyntaxInformation[\[Kappa]PointParticleModeGeneric] =
 {"ArgumentsPattern" -> { _, _, _,  _, OptionsPattern[]}};
 
Options[\[Kappa]PointParticleModeGeneric] = {"Domain" -> Automatic,"BoundaryLocations"->Automatic,"hlMode"->Automatic, "hjMode"->Automatic,"nLimits"->Automatic};


\[Kappa]PointParticleModeGeneric[ l_Integer, j_Integer, m_Integer,k_Integer, orbit_KerrGeoOrbitFunction, opts:OptionsPattern[]] /;(AllTrue[orbit["Frequencies"], InexactNumberQ]):=
 Module[{assoc, Domain, Prec,S, \[Omega],\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda],\[Lambda]l, bl,bj, rMin, rMax, a, p, e, x,s=0,\[Gamma],hl,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms=5,Num\[ScriptCapitalI]Terms=5,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,\[Kappa]Up,\[Kappa]In,d\[Kappa]Up,d\[Kappa]In,h0,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp, ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,UpCoeffs,InCoeffs,
 n,nMin,nMax,\[Lambda]i,N0,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho],\[Alpha]},
  
    
  {a, p, e, x} = orbit /@ {"a", "p", "e", "Inclination"};
  Prec = Precision[p];  
  {\[CapitalUpsilon]t,\[CapitalUpsilon]r, \[CapitalUpsilon]\[Theta], \[CapitalUpsilon]\[Phi]} = {"\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(t\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(r\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Theta]\)]\)","\!\(\*SubscriptBox[\(\[CapitalUpsilon]\), \(\[Phi]\)]\)"}/.orbit["Frequencies"];
  {\[CapitalOmega]r, \[CapitalOmega]\[Theta], \[CapitalOmega]\[Phi]} = (1/\[CapitalUpsilon]t){\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi]};
  {t0,r0,\[Theta]0,\[Phi]0} = orbit["Trajectory"];
  
  rp = 1+Sqrt[1-a^2];
  rm = 1-Sqrt[1-a^2];
  {rMin,rMax} = {p/(1+e), p/(1-e)};
  {nMin,nMax} = OptionValue["nLimits"];
  Do[\[Omega][n] = m \[CapitalOmega]\[Phi] + n \[CapitalOmega]r +k \[CapitalOmega]\[Theta],{n,nMin,nMax}];
  Do[\[CapitalOmega]p[n] = \[Omega][n] - (a m)/(2 rp),{n,nMin,nMax}];
  
  BLs = OptionValue["BoundaryLocations"];
  Domain = OptionValue["Domain"];
  
  N0 = nMax-nMin+1;
  
  {r\[ScriptCapitalH],r\[ScriptCapitalI]} =  If[MatchQ[BLs,{x_/;NumericQ[x],y_/;NumericQ[y]}],BLs,SetPrecision[{rp+10^-6,500},Prec]];
  Domain = If[MatchQ[Domain,{x_/;NumericQ[x],y_/;NumericQ[y]}],Domain,{r\[ScriptCapitalH],r\[ScriptCapitalI]}];
  
  If[l==j,
  If[AssociationQ[OptionValue["hlMode"]],hl=OptionValue["hlMode"],Message[\[Kappa]PointParticleMode::hModes,l];Return[$Failed]];
  Do[S[n] = hl[n]["AngularFunction"],{n,nMin,nMax}];  
  ,
  If[AssociationQ[OptionValue["hlMode"]], hl=OptionValue["hlMode"], Message[\[Kappa]PointParticleMode::hModes,l];Return[$Failed]];
  If[AssociationQ[OptionValue["hjMode"]], hj=OptionValue["hjMode"], Message[\[Kappa]PointParticleMode::hModes,l];Return[$Failed]];
  Do[S[n] = hj[n]["AngularFunction"],{n,nMin,nMax}];
  Do[\[Lambda]l[n] = hl[n]["AngularFunction"]["Eigenvalue"],{n,nMin,nMax}];
  ];
  
  Do[\[Lambda][n] = S[n]["Eigenvalue"],{n,nMin,nMax}]; (*These will always be the \[Lambda]j's*)
  Do[bj[n] = S[n]["ExpansionCoefficients"],{n,nMin,nMax}];
  Do[bl[n] = hl[n]["AngularFunction"]["ExpansionCoefficients"] ,{n,nMin,nMax}];
  Do[\[Gamma][n] = Sum[bl[n][i]bj[n][q]SphericalCoupling[i,q,m],{i,Keys[bl[n]]},{q,Keys[bj[n]]}],{n,nMin,nMax}];
  
  If[l==j,
  (*Horizon Boundary Conditions*)
  (*h*)
  dh[n_,i_]/;i<0=0;
  dh[n_,0]:=dh[n,0]=hl[n]["Amplitudes"]["\[ScriptCapitalH]"];
  dh[n_,i_]/;i>0:=dh[n,i]=-((I (-4 (-1+a^2) \[Omega][n]^2 dh[n,-4+i]-16 (-1+a^2) (1+Sqrt[1-a^2]) \[Omega][n]^2 dh[n,-3+i]-((a m-2 (1+Sqrt[1-a^2]) \[Omega][n])^2+2 I Sqrt[1-a^2] (-3+2 i) (-a m+2 (1+Sqrt[1-a^2]) \[Omega][n])-4 (1-a^2) (2+(-3+i) i-\[Lambda][n]-2 a m \[Omega][n]+4 (3-a^2+3 Sqrt[1-a^2]) \[Omega][n]^2)) dh[n,-2+i]-4 I Sqrt[1-a^2] (2 I+4 I i^2+a Sqrt[1-a^2] (3-4 i) m-2 I \[Lambda][n]-6 \[Omega][n]-6 Sqrt[1-a^2] \[Omega][n]+4 I a^3 m \[Omega][n]+8 I \[Omega][n]^2+8 I Sqrt[1-a^2] \[Omega][n]^2+i (-6 I+8 (1+Sqrt[1-a^2]) \[Omega][n])+a^2 (-2 I-4 I i^2-I m^2+2 I \[Lambda][n]+i (6 I-8 \[Omega][n])+6 \[Omega][n]-12 I \[Omega][n]^2-8 I Sqrt[1-a^2] \[Omega][n]^2)) dh[n,-1+i]))/(8 (1-a^2)^(3/2) i (2 I Sqrt[1-a^2] i-2 a m+4 (1+Sqrt[1-a^2]) \[Omega][n])));
  (*\[Kappa]^(2)*)
  d\[Kappa]2[n_,i_]/;i<0=0;
  d\[Kappa]2[n_,i_]/;i>-1:= d\[Kappa]2[n,i]=-((2 (-1+a^2) dh[n,-3+i]+4 (-1+a^2) (1+2 Sqrt[1-a^2]) dh[n,-2+i]-12 dh[n,-1+i]+22 a^2 dh[n,-1+i]-10 a^4 dh[n,-1+i]-12 Sqrt[1-a^2] dh[n,-1+i]+12 a^2 Sqrt[1-a^2] dh[n,-1+i]-8 dh[n,i]+16 a^2 dh[n,i]-8 a^4 dh[n,i]-8 Sqrt[1-a^2] dh[n,i]+12 a^2 Sqrt[1-a^2] dh[n,i]-4 a^4 Sqrt[1-a^2] dh[n,i]+4 \[Omega][n]^2 d\[Kappa]2[n,-4+i]-4 a^2 \[Omega][n]^2 d\[Kappa]2[n,-4+i]+16 \[Omega][n]^2 d\[Kappa]2[n,-3+i]-16 a^2 \[Omega][n]^2 d\[Kappa]2[n,-3+i]+16 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-3+i]-16 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-3+i]-4 i d\[Kappa]2[n,-2+i]+4 a^2 i d\[Kappa]2[n,-2+i]+4 i^2 d\[Kappa]2[n,-2+i]-4 a^2 i^2 d\[Kappa]2[n,-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]2[n,-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]2[n,-2+i]-a^2 m^2 d\[Kappa]2[n,-2+i]-4 \[Lambda][n] d\[Kappa]2[n,-2+i]+4 a^2 \[Lambda][n] d\[Kappa]2[n,-2+i]+4 I \[Omega][n] d\[Kappa]2[n,-2+i]-4 I a^2 \[Omega][n] d\[Kappa]2[n,-2+i]+4 I Sqrt[1-a^2] \[Omega][n] d\[Kappa]2[n,-2+i]-8 I i \[Omega][n] d\[Kappa]2[n,-2+i]+8 I a^2 i \[Omega][n] d\[Kappa]2[n,-2+i]-8 I Sqrt[1-a^2] i \[Omega][n] d\[Kappa]2[n,-2+i]-4 a m \[Omega][n] d\[Kappa]2[n,-2+i]+8 a^3 m \[Omega][n] d\[Kappa]2[n,-2+i]+4 a Sqrt[1-a^2] m \[Omega][n] d\[Kappa]2[n,-2+i]+40 \[Omega][n]^2 d\[Kappa]2[n,-2+i]-60 a^2 \[Omega][n]^2 d\[Kappa]2[n,-2+i]+16 a^4 \[Omega][n]^2 d\[Kappa]2[n,-2+i]+40 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-2+i]-48 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-2+i]+8 Sqrt[1-a^2] i d\[Kappa]2[n,-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]2[n,-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]2[n,-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]2[n,-1+i]+4 I a m d\[Kappa]2[n,-1+i]-4 I a^3 m d\[Kappa]2[n,-1+i]+16 I a i m d\[Kappa]2[n,-1+i]-16 I a^3 i m d\[Kappa]2[n,-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]2[n,-1+i]-8 Sqrt[1-a^2] \[Lambda][n] d\[Kappa]2[n,-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda][n] d\[Kappa]2[n,-1+i]-8 I \[Omega][n] d\[Kappa]2[n,-1+i]+8 I a^2 \[Omega][n] d\[Kappa]2[n,-1+i]-8 I Sqrt[1-a^2] \[Omega][n] d\[Kappa]2[n,-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega][n] d\[Kappa]2[n,-1+i]-32 I i \[Omega][n] d\[Kappa]2[n,-1+i]+32 I a^2 i \[Omega][n] d\[Kappa]2[n,-1+i]-32 I Sqrt[1-a^2] i \[Omega][n] d\[Kappa]2[n,-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega][n] d\[Kappa]2[n,-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega][n] d\[Kappa]2[n,-1+i]+32 \[Omega][n]^2 d\[Kappa]2[n,-1+i]-64 a^2 \[Omega][n]^2 d\[Kappa]2[n,-1+i]+32 a^4 \[Omega][n]^2 d\[Kappa]2[n,-1+i]+32 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-1+i]-48 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]2[n,-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega][n]-2 I Sqrt[1-a^2] \[Omega][n])));
  (*\[Kappa]^(0)*)
  d\[Kappa]0[n_,i_]/;i<0=0;
  d\[Kappa]0[n_,i_]/;i>-1:=d\[Kappa]0[n,i]= -((2 (-1+a^2) dh[n,-1+i]-4 (1-a^2)^(3/2) dh[n,i]+4 \[Omega][n]^2 d\[Kappa]0[n,-4+i]-4 a^2 \[Omega][n]^2 d\[Kappa]0[n,-4+i]+16 \[Omega][n]^2 d\[Kappa]0[n,-3+i]-16 a^2 \[Omega][n]^2 d\[Kappa]0[n,-3+i]+16 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-3+i]-16 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-3+i]-4 i d\[Kappa]0[n,-2+i]+4 a^2 i d\[Kappa]0[n,-2+i]+4 i^2 d\[Kappa]0[n,-2+i]-4 a^2 i^2 d\[Kappa]0[n,-2+i]-2 I a Sqrt[1-a^2] m d\[Kappa]0[n,-2+i]+4 I a Sqrt[1-a^2] i m d\[Kappa]0[n,-2+i]-a^2 m^2 d\[Kappa]0[n,-2+i]-4 \[Lambda][n] d\[Kappa]0[n,-2+i]+4 a^2 \[Lambda][n] d\[Kappa]0[n,-2+i]+4 I \[Omega][n] d\[Kappa]0[n,-2+i]-4 I a^2 \[Omega][n] d\[Kappa]0[n,-2+i]+4 I Sqrt[1-a^2] \[Omega][n] d\[Kappa]0[n,-2+i]-8 I i \[Omega][n] d\[Kappa]0[n,-2+i]+8 I a^2 i \[Omega][n] d\[Kappa]0[n,-2+i]-8 I Sqrt[1-a^2] i \[Omega][n] d\[Kappa]0[n,-2+i]-4 a m \[Omega][n] d\[Kappa]0[n,-2+i]+8 a^3 m \[Omega][n] d\[Kappa]0[n,-2+i]+4 a Sqrt[1-a^2] m \[Omega][n] d\[Kappa]0[n,-2+i]+40 \[Omega][n]^2 d\[Kappa]0[n,-2+i]-60 a^2 \[Omega][n]^2 d\[Kappa]0[n,-2+i]+16 a^4 \[Omega][n]^2 d\[Kappa]0[n,-2+i]+40 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-2+i]-48 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-2+i]+8 Sqrt[1-a^2] i d\[Kappa]0[n,-1+i]-8 a^2 Sqrt[1-a^2] i d\[Kappa]0[n,-1+i]+16 Sqrt[1-a^2] i^2 d\[Kappa]0[n,-1+i]-16 a^2 Sqrt[1-a^2] i^2 d\[Kappa]0[n,-1+i]+4 I a m d\[Kappa]0[n,-1+i]-4 I a^3 m d\[Kappa]0[n,-1+i]+16 I a i m d\[Kappa]0[n,-1+i]-16 I a^3 i m d\[Kappa]0[n,-1+i]-4 a^2 Sqrt[1-a^2] m^2 d\[Kappa]0[n,-1+i]-8 Sqrt[1-a^2] \[Lambda][n] d\[Kappa]0[n,-1+i]+8 a^2 Sqrt[1-a^2] \[Lambda][n] d\[Kappa]0[n,-1+i]-8 I \[Omega][n] d\[Kappa]0[n,-1+i]+8 I a^2 \[Omega][n] d\[Kappa]0[n,-1+i]-8 I Sqrt[1-a^2] \[Omega][n] d\[Kappa]0[n,-1+i]+8 I a^2 Sqrt[1-a^2] \[Omega][n] d\[Kappa]0[n,-1+i]-32 I i \[Omega][n] d\[Kappa]0[n,-1+i]+32 I a^2 i \[Omega][n] d\[Kappa]0[n,-1+i]-32 I Sqrt[1-a^2] i \[Omega][n] d\[Kappa]0[n,-1+i]+32 I a^2 Sqrt[1-a^2] i \[Omega][n] d\[Kappa]0[n,-1+i]+16 a^3 Sqrt[1-a^2] m \[Omega][n] d\[Kappa]0[n,-1+i]+32 \[Omega][n]^2 d\[Kappa]0[n,-1+i]-64 a^2 \[Omega][n]^2 d\[Kappa]0[n,-1+i]+32 a^4 \[Omega][n]^2 d\[Kappa]0[n,-1+i]+32 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-1+i]-48 a^2 Sqrt[1-a^2] \[Omega][n]^2 d\[Kappa]0[n,-1+i])/(16 (1-a^2)^(3/2) (1+i) (Sqrt[1-a^2]+Sqrt[1-a^2] i+I a m-2 I \[Omega][n]-2 I Sqrt[1-a^2] \[Omega][n])));
  (*Infinity Boundary Conditions*)
  (*h*)
  ch[n_,0]:=ch[n,0]=hl[n]["Amplitudes"]["\[ScriptCapitalI]"];
  ch[n_,i_]/;i<0=0;
  ch[n_,i_]/;i>0:=ch[n,i]=(-(1/(2 i \[Omega][n]))(a^4 (-4+i-2 I \[Omega][n]) (I (-3+i)+2 \[Omega][n]) ch[n,-5+i]+2 a^2 (-3+i-2 I \[Omega][n]) (5 I-2 I i+(-4+a^2) \[Omega][n]) ch[n,-4+i]+16 I ch[n,-3+i]+8 I a^2 ch[n,-3+i]-16 I i ch[n,-3+i]-8 I a^2 i ch[n,-3+i]+4 I i^2 ch[n,-3+i]+2 I a^2 i^2 ch[n,-3+i]+I a^2 m^2 ch[n,-3+i]-I a^2 \[Lambda][n] ch[n,-3+i]-32 \[Omega][n] ch[n,-3+i]+2 a^2 \[Omega][n] ch[n,-3+i]+16 i \[Omega][n] ch[n,-3+i]-2 I a^3 m \[Omega][n] ch[n,-3+i]-16 I \[Omega][n]^2 ch[n,-3+i]+8 I a^2 \[Omega][n]^2 ch[n,-3+i]-6 I ch[n,-2+i]+10 I i ch[n,-2+i]-4 I i^2 ch[n,-2+i]+2 I \[Lambda][n] ch[n,-2+i]+8 \[Omega][n] ch[n,-2+i]-6 a^2 \[Omega][n] ch[n,-2+i]-8 i \[Omega][n] ch[n,-2+i]+4 a^2 i \[Omega][n] ch[n,-2+i]-4 I a^2 \[Omega][n]^2 ch[n,-2+i]-I (i-i^2+\[Lambda][n]-4 I i \[Omega][n]+2 (2 I+a m-4 \[Omega][n]) \[Omega][n]) ch[n,-1+i]));		
  (*\[Kappa]^(2)*)
  c\[Kappa]2[n_,i_]/;i<0=0;
  c\[Kappa]2[n_,1]=0;
  c\[Kappa]2[n_,i_]/;i>-1:= c\[Kappa]2[n,i]=1/(2 (-1+i) \[Omega][n]) (-2 (-9 a^4 \[Omega][n] c\[Kappa]2[n,-5+i]+2 a^4 i \[Omega][n] c\[Kappa]2[n,-5+i]+30 a^2 \[Omega][n] c\[Kappa]2[n,-4+i]-4 a^4 \[Omega][n] c\[Kappa]2[n,-4+i]-8 a^2 i \[Omega][n] c\[Kappa]2[n,-4+i]+a^4 i \[Omega][n] c\[Kappa]2[n,-4+i]-24 \[Omega][n] c\[Kappa]2[n,-3+i]+a^2 \[Omega][n] c\[Kappa]2[n,-3+i]+8 i \[Omega][n] c\[Kappa]2[n,-3+i]+8 \[Omega][n] c\[Kappa]2[n,-2+i]-5 a^2 \[Omega][n] c\[Kappa]2[n,-2+i]-4 i \[Omega][n] c\[Kappa]2[n,-2+i]+2 a^2 i \[Omega][n] c\[Kappa]2[n,-2+i]+4 \[Omega][n] c\[Kappa]2[n,-1+i]-2 i \[Omega][n] c\[Kappa]2[n,-1+i])+1/2 I (a^2 ch[n,-2+i]-2 ch[n,-1+i]+ch[n,i]-40 a^4 c\[Kappa]2[n,-5+i]+18 a^4 i c\[Kappa]2[n,-5+i]-2 a^4 i^2 c\[Kappa]2[n,-5+i]+8 a^4 \[Omega][n]^2 c\[Kappa]2[n,-5+i]+112 a^2 c\[Kappa]2[n,-4+i]-60 a^2 i c\[Kappa]2[n,-4+i]+8 a^2 i^2 c\[Kappa]2[n,-4+i]-32 a^2 \[Omega][n]^2 c\[Kappa]2[n,-4+i]+8 a^4 \[Omega][n]^2 c\[Kappa]2[n,-4+i]-72 c\[Kappa]2[n,-3+i]-36 a^2 c\[Kappa]2[n,-3+i]+48 i c\[Kappa]2[n,-3+i]+24 a^2 i c\[Kappa]2[n,-3+i]-8 i^2 c\[Kappa]2[n,-3+i]-4 a^2 i^2 c\[Kappa]2[n,-3+i]-2 a^2 m^2 c\[Kappa]2[n,-3+i]+2 a^2 \[Lambda][n] c\[Kappa]2[n,-3+i]+4 a^3 m \[Omega][n] c\[Kappa]2[n,-3+i]+32 \[Omega][n]^2 c\[Kappa]2[n,-3+i]-16 a^2 \[Omega][n]^2 c\[Kappa]2[n,-3+i]+40 c\[Kappa]2[n,-2+i]-36 i c\[Kappa]2[n,-2+i]+8 i^2 c\[Kappa]2[n,-2+i]-4 \[Lambda][n] c\[Kappa]2[n,-2+i]+8 a^2 \[Omega][n]^2 c\[Kappa]2[n,-2+i]-4 c\[Kappa]2[n,-1+i]+6 i c\[Kappa]2[n,-1+i]-2 i^2 c\[Kappa]2[n,-1+i]+2 \[Lambda][n] c\[Kappa]2[n,-1+i]+4 a m \[Omega][n] c\[Kappa]2[n,-1+i]-16 \[Omega][n]^2 c\[Kappa]2[n,-1+i]));
  (*\[Kappa]^(0)*)
  c\[Kappa]0[n_,i_]/;i<0=0;
  c\[Kappa]0[n_,i_]/;i>-1:= c\[Kappa]0[n,i]=1/(4 (1+i) \[Omega][n]) (-4 (-5 a^4 \[Omega][n] c\[Kappa]0[n,-5+i]+2 a^4 i \[Omega][n] c\[Kappa]0[n,-5+i]+14 a^2 \[Omega][n] c\[Kappa]0[n,-4+i]-2 a^4 \[Omega][n] c\[Kappa]0[n,-4+i]-8 a^2 i \[Omega][n] c\[Kappa]0[n,-4+i]+a^4 i \[Omega][n] c\[Kappa]0[n,-4+i]-8 \[Omega][n] c\[Kappa]0[n,-3+i]+a^2 \[Omega][n] c\[Kappa]0[n,-3+i]+8 i \[Omega][n] c\[Kappa]0[n,-3+i]-a^2 \[Omega][n] c\[Kappa]0[n,-2+i]-4 i \[Omega][n] c\[Kappa]0[n,-2+i]+2 a^2 i \[Omega][n] c\[Kappa]0[n,-2+i]-2 i \[Omega][n] c\[Kappa]0[n,-1+i])+I (a^2 ch[n,-2+i]-2 ch[n,-1+i]+ch[n,i]-12 a^4 c\[Kappa]0[n,-5+i]+10 a^4 i c\[Kappa]0[n,-5+i]-2 a^4 i^2 c\[Kappa]0[n,-5+i]+8 a^4 \[Omega][n]^2 c\[Kappa]0[n,-5+i]+24 a^2 c\[Kappa]0[n,-4+i]-28 a^2 i c\[Kappa]0[n,-4+i]+8 a^2 i^2 c\[Kappa]0[n,-4+i]-32 a^2 \[Omega][n]^2 c\[Kappa]0[n,-4+i]+8 a^4 \[Omega][n]^2 c\[Kappa]0[n,-4+i]-8 c\[Kappa]0[n,-3+i]-4 a^2 c\[Kappa]0[n,-3+i]+16 i c\[Kappa]0[n,-3+i]+8 a^2 i c\[Kappa]0[n,-3+i]-8 i^2 c\[Kappa]0[n,-3+i]-4 a^2 i^2 c\[Kappa]0[n,-3+i]-2 a^2 m^2 c\[Kappa]0[n,-3+i]+2 a^2 \[Lambda][n] c\[Kappa]0[n,-3+i]+4 a^3 m \[Omega][n] c\[Kappa]0[n,-3+i]+32 \[Omega][n]^2 c\[Kappa]0[n,-3+i]-16 a^2 \[Omega][n]^2 c\[Kappa]0[n,-3+i]-4 i c\[Kappa]0[n,-2+i]+8 i^2 c\[Kappa]0[n,-2+i]-4 \[Lambda][n] c\[Kappa]0[n,-2+i]+8 a^2 \[Omega][n]^2 c\[Kappa]0[n,-2+i]-2 i c\[Kappa]0[n,-1+i]-2 i^2 c\[Kappa]0[n,-1+i]+2 \[Lambda][n] c\[Kappa]0[n,-1+i]+4 a m \[Omega][n] c\[Kappa]0[n,-1+i]-16 \[Omega][n]^2 c\[Kappa]0[n,-1+i]));
  (*Evaluate BCs numerically*)
  Do[
  dh[n,Num\[ScriptCapitalH]Terms];d\[Kappa]2[n,Num\[ScriptCapitalH]Terms];d\[Kappa]0[n,Num\[ScriptCapitalH]Terms];
  ,
  {n,nMin,nMax}];
  Do[
  ch[n,Num\[ScriptCapitalI]Terms];c\[Kappa]2[n,Num\[ScriptCapitalI]Terms];c\[Kappa]0[n,Num\[ScriptCapitalI]Terms];
  ,
  {n,nMin,nMax}];
  (*Define Asymptotic Phases*)
  Do[
  \[Beta]in[n] = (r\[ScriptCapitalH]-rp)^(-((2I rp \[CapitalOmega]p[n])/(rp-rm))) (rp-rm)^((2I rm \[CapitalOmega]p[n])/(rp-rm)) 2^(2 I \[CapitalOmega]p[n]) E^(- I \[CapitalOmega]p[n] rp);
  \[Beta]up[n] = E^(I \[Omega][n] r\[ScriptCapitalI] ) (r\[ScriptCapitalI]/2)^(2I \[Omega][n]);
  d\[Beta]in[n] = -I 2^(1+2 I \[CapitalOmega]p[n]) E^(-I rp \[CapitalOmega]p[n]) (r\[ScriptCapitalH]-rp)^(-1-(2 I rp \[CapitalOmega]p[n])/(-rm+rp)) rp (-rm+rp)^(-1+(2 I rm \[CapitalOmega]p[n])/(-rm+rp)) \[CapitalOmega]p[n];
  d\[Beta]up[n] = I 2^(1-2 I \[Omega][n]) E^(I r\[ScriptCapitalI] \[Omega][n]) r\[ScriptCapitalI]^(-1+2 I \[Omega][n]) \[Omega][n]+I 2^(-2 I \[Omega][n]) E^(I r\[ScriptCapitalI] \[Omega][n]) r\[ScriptCapitalI]^(2 I \[Omega][n]) \[Omega][n];
  ,
  {n,nMin,nMax}
  ];
  (*Put together asymptotic series*)
  Do[
  \[Kappa]2\[ScriptCapitalI][n] =\[Beta]up[n] Sum[r\[ScriptCapitalI]^-i c\[Kappa]2[n,i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]2\[ScriptCapitalI][n] =  Sum[c\[Kappa]2[n,i](\[Beta]up[n] (-i)r\[ScriptCapitalI]^(-i-1)+ d\[Beta]up[n] r\[ScriptCapitalI]^-i),{i,0,Num\[ScriptCapitalI]Terms}];
  \[Kappa]0\[ScriptCapitalI][n] = \[Beta]up[n] r\[ScriptCapitalI]^-2 Sum[r\[ScriptCapitalI]^-i c\[Kappa]0[n,i],{i,0,Num\[ScriptCapitalI]Terms}];
  d\[Kappa]0\[ScriptCapitalI][n] =  Sum[c\[Kappa]0[n,i](\[Beta]up[n] (-2-i)r\[ScriptCapitalI]^(-i-3)+ d\[Beta]up[n] r\[ScriptCapitalI]^(-i-2)),{i,0,Num\[ScriptCapitalI]Terms}];
  h\[ScriptCapitalI][n] = 1/r\[ScriptCapitalI] \[Beta]up[n] Sum[r\[ScriptCapitalI]^-i ch[n,i],{i,0,Num\[ScriptCapitalI]Terms}];
  dh\[ScriptCapitalI][n] = Sum[(r\[ScriptCapitalI]^(-i-1) d\[Beta]up[n] - (i+1)r\[ScriptCapitalI]^(-i-2) \[Beta]up[n]) ch[n,i],{i,0,Num\[ScriptCapitalI]Terms}];
  
  \[Kappa]2\[ScriptCapitalH][n] = \[Beta]in[n] Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]2[n,i],{i,0,Num\[ScriptCapitalH]Terms}];d\[Kappa]2\[ScriptCapitalH][n] =  Sum[d\[Kappa]2[n,i](\[Beta]in[n] (i+1) (r\[ScriptCapitalH]-rp)^i+d\[Beta]in[n] (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  \[Kappa]0\[ScriptCapitalH][n] = \[Beta]in[n] Sum[(r\[ScriptCapitalH]-rp)^(i+1) d\[Kappa]0[n,i],{i,0,Num\[ScriptCapitalH]Terms}];
  d\[Kappa]0\[ScriptCapitalH][n] = Sum[d\[Kappa]0[n,i](\[Beta]in[n] (i+1)(r\[ScriptCapitalH]-rp)^i+d\[Beta]in[n] (r\[ScriptCapitalH]-rp)^(i+1)),{i,0,Num\[ScriptCapitalH]Terms}];
  h\[ScriptCapitalH][n] = \[Beta]in[n] Sum[(r\[ScriptCapitalH]-rp)^i dh[n,i],{i,0,Num\[ScriptCapitalH]Terms}];
  dh\[ScriptCapitalH][n] = Sum[((r\[ScriptCapitalH]-rp)^i d\[Beta]in[n] + \[Beta]in[n] i (r\[ScriptCapitalH]-rp)^(i-1)) dh[n,i],{i,0,Num\[ScriptCapitalH]Terms}];
  ,
  {n,nMin,nMax}
  ];
  (*Define ODEs to Solve*)
  Do[
  ODESystem\[ScriptCapitalH][n] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega][n]-m a)^2/(r^2-2r+a^2)-\[Lambda][n])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma][n]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega][n]-m a)^2/(r^2-2r+a^2)-\[Lambda][n])h0[r])==0,
  \[Kappa][r\[ScriptCapitalH]]==\[Kappa]2\[ScriptCapitalH][n]+a^2 \[Gamma][n] \[Kappa]0\[ScriptCapitalH][n],
  \[Kappa]'[r\[ScriptCapitalH]]==d\[Kappa]2\[ScriptCapitalH][n] + a^2 \[Gamma][n] d\[Kappa]0\[ScriptCapitalH][n],
  h0[r\[ScriptCapitalH]] == h\[ScriptCapitalH][n],
  h0'[r\[ScriptCapitalH]]== dh\[ScriptCapitalH][n]
  }
  ,
  Precision[p]];
  ODESystem\[ScriptCapitalI][n] = 
  SetPrecision[
  {
  ((-2+2 r) \[Kappa]'[r]+ (a^2-2 r+r^2)\[Kappa]''[r]+(((r^2+a^2)\[Omega][n]-m a)^2/(r^2-2r+a^2)-\[Lambda][n])\[Kappa][r])==(1/2)(r^2+a^2 \[Gamma][n]) h0[r],
  ((-2+2 r) h0'[r]+ (a^2-2 r+r^2)h0''[r]+(((r^2+a^2)\[Omega][n]-m a)^2/(r^2-2r+a^2)-\[Lambda][n])h0[r])==0,
  \[Kappa][r\[ScriptCapitalI]]==\[Kappa]2\[ScriptCapitalI][n]+a^2 \[Gamma][n] \[Kappa]0\[ScriptCapitalI][n],
  \[Kappa]'[r\[ScriptCapitalI]]==d\[Kappa]2\[ScriptCapitalI][n] + a^2 \[Gamma][n] d\[Kappa]0\[ScriptCapitalI][n],
  h0[r\[ScriptCapitalI]] == h\[ScriptCapitalI][n],
  h0'[r\[ScriptCapitalI]]== dh\[ScriptCapitalI][n]
  }
  ,
  Precision[p]];
  ,
  {n,nMin,nMax}
  ];
  ];
  (*Get Particular Solutions*)
  If[l==j,
  (*l==j Case ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
  Do[
  {\[Kappa]In[n],d\[Kappa]In[n]} ={\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalH][n],  {\[Kappa],\[Kappa]'},{r,Domain[[1]],rMax},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  
  {\[Kappa]Up[n],d\[Kappa]Up[n]} = {\[Kappa],\[Kappa]'}/. NDSolve[
  ODESystem\[ScriptCapitalI][n],{\[Kappa],\[Kappa]'},{r,rMin,Domain[[2]]},
  AccuracyGoal->.7 Precision[p],PrecisionGoal->.7 Precision[p],WorkingPrecision-> Precision[p],MaxSteps->Infinity(*,Method->"StiffnessSwitching"*)][[1]];
  ,
  {n,nMin,nMax}
  ]
  ,
  (*l!=j Case ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~*)
  Do[
  \[Alpha][n] = (a^2 \[Gamma][n])/(2(\[Lambda]l[n]-\[Lambda][n])),{n,nMin,nMax}];
  
  Evaluate[Table[\[Kappa]In[n],{n,nMin,nMax}]]=Table[(Evaluate[\[Alpha][n]hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]])&,{n,nMin,nMax}];
  Evaluate[Table[\[Kappa]Up[n],{n,nMin,nMax}]]=Table[(Evaluate[\[Alpha][n]hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]])&,{n,nMin,nMax}];
  Evaluate[Table[d\[Kappa]In[n],{n,nMin,nMax}]]=Table[(Evaluate[\[Alpha][n]hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]])&,{n,nMin,nMax}];
  Evaluate[Table[d\[Kappa]Up[n],{n,nMin,nMax}]]=Table[(Evaluate[\[Alpha][n]hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]])&,{n,nMin,nMax}];
  ];
 
  (*Perform matching in the Libration region*)
  \[Lambda]i = Table[i/N0 (2\[Pi])/\[CapitalUpsilon]r,{i,0,N0-1}];
  {ti,ri,\[Theta]i,\[Phi]i}= {t0[\[Lambda]i],r0[\[Lambda]i],\[Theta]0[\[Lambda]i],\[Phi]0[\[Lambda]i]};
  
  \[CapitalDelta]\[Kappa] = -Table[Sum[(\[Kappa]Up[n][ri[[i]]]-\[Kappa]In[n][ri[[i]]])S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{n,nMin,nMax}],{i,1,N0}];
  \[CapitalDelta]d\[Kappa] = -Table[Sum[(d\[Kappa]Up[n][ri[[i]]]-d\[Kappa]In[n][ri[[i]]])S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{n,nMin,nMax}],{i,1,N0}];
  
  If[l==j,
  HUp = Table[hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  HIn = -Table[hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  dHUp = Table[hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  dHIn = -Table[hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  ,
  HUp = Table[hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  HIn = -Table[hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  dHUp = Table[hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  dHIn = -Table[hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[ri[[i]]]S[n][\[Theta]i[[i]],0]Exp[I m \[Phi]i[[i]] - I \[Omega][n]ti[[i]]],{i,1,N0},{n,nMin,nMax}];
  ];
  
  BigH = Join[Join[HUp,HIn,2],Join[dHUp,dHIn,2]];
  Big\[CapitalDelta]\[Kappa] = Join[\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa]];
  
    
  
  Coeffs = LeastSquares[BigH,Big\[CapitalDelta]\[Kappa]];
  UpCoeffs = Coeffs[[;;Length[Coeffs]/2]];
  InCoeffs = Coeffs[[(Length[Coeffs]/2)+1;;]];
  
  (*Package stuff up for a neat output*)
  
  assoc = 
  Association[Table[n->
  KappaMode[
  <|
  "Orbit"->orbit,
  "s" -> 0,
  "l" -> l,
  "j" -> j,
  "m"-> m,
  "n"->n;
  "k" ->k,
  "a" -> a,
  "\[Omega]" -> \[Omega][n],
  "Eigenvalue" -> \[Lambda][n],
  "Type" ->{"LorenzGaugeReconstructionEccentric","field"-> "\[Kappa]", "Semi-latus Rectum" -> p, "Eccentricity" -> e},
  "rmin" -> rMin,
  "rmax" -> rMax,
  "Domain" -> Domain,
  "RadialFunctions" ->
  If[l==j,
  <|"Up"->(Evaluate[\[Kappa]Up[n][#]+UpCoeffs[[n-nMin+1]] hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]]&), "In"->(Evaluate[\[Kappa]In[n][#]+InCoeffs[[n-nMin+1]] hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]]&)|>
  ,
  <|"Up"->(Evaluate[\[Kappa]Up[n][#]+UpCoeffs[[n-nMin+1]] hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"][#]]&), "In"->(Evaluate[\[Kappa]In[n][#]+InCoeffs[[n-nMin+1]] hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"][#]]&)|>
  ],
  "RadialFunctionDerivatives" ->
  If[l==j,
  <|"Up"->(Evaluate[d\[Kappa]Up[n][#]+UpCoeffs[[n-nMin+1]] hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]]&),"In"->(Evaluate[d\[Kappa]In[n][#]+InCoeffs[[n-nMin+1]] hl[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]]&)|>
  ,
  <|"Up"->(Evaluate[d\[Kappa]Up[n][#]+UpCoeffs[[n-nMin+1]] hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalI]"]'[#]]&),"In"->(Evaluate[d\[Kappa]In[n][#]+InCoeffs[[n-nMin+1]] hj[n]["ExtendedHomogeneous"->"\[ScriptCapitalH]"]'[#]]&)|>
  ],
  "AngularFunction" -> S[n],
  "SourceFunctions" -> hl[n],
  "\[Gamma]"->\[Gamma][n],
  "\[Alpha]"->\[Alpha][n],
  "\[Beta]"-><|"Up"->UpCoeffs[[n-nMin+1]],"In"->InCoeffs[[n-nMin+1]]|>
  |>
  ],
  {n,nMin,nMax}]
  ];
  (*Clear[Prec,\[CapitalUpsilon]t,\[CapitalUpsilon]r,\[CapitalUpsilon]\[Theta],\[CapitalUpsilon]\[Phi], \[CapitalOmega]r, \[CapitalOmega]\[Phi], \[CapitalOmega]\[Theta], \[Lambda]l, bl,bj, rMin, rMax,x,s,hj,
 rp,rm,\[CapitalOmega]p,Num\[ScriptCapitalH]Terms,Num\[ScriptCapitalI]Terms,r\[ScriptCapitalH],r\[ScriptCapitalI],ch,dh,c\[Kappa]2,d\[Kappa]2,c\[Kappa]0,d\[Kappa]0,\[Beta]in,\[Beta]up,d\[Beta]in,d\[Beta]up,\[Kappa]2\[ScriptCapitalI],d\[Kappa]2\[ScriptCapitalI],\[Kappa]2\[ScriptCapitalH],d\[Kappa]2\[ScriptCapitalH],\[Kappa]0\[ScriptCapitalI],d\[Kappa]0\[ScriptCapitalI],\[Kappa]0\[ScriptCapitalH],d\[Kappa]0\[ScriptCapitalH],\[Kappa],\[Kappa]2In,\[Kappa]2Up,\[Kappa]0In,
 \[Kappa]0Up,h\[ScriptCapitalI],dh\[ScriptCapitalI],h\[ScriptCapitalH],dh\[ScriptCapitalH],hIn,hUp, ODESystem\[ScriptCapitalH],ODESystem\[ScriptCapitalI],r,BLs,numterms,Coeffs,
 \[Lambda]i,N0,t0,r0,\[Theta]0,\[Phi]0,ti,ri,\[Theta]i,\[Phi]i,\[CapitalDelta]\[Kappa],\[CapitalDelta]d\[Kappa],HUp,HIn,dHUp,dHIn,BigH,Big\[CapitalDelta]\[Kappa],\[Rho]];*)
  assoc
  ]


(* ::Section::Closed:: *)
(*End Package*)


(* ::Subsection::Closed:: *)
(*Protect Symbols*)


SetAttributes[{KappaMode, \[Kappa]PointParticleMode}, {Protected, ReadProtected}];


(* ::Subsection::Closed:: *)
(*End*)


End[];
EndPackage[];
