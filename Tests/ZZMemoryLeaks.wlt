VerificationTest[
  orbit = KerrGeoOrbit[0.3`32, 10.`32, 0, 1];
  TeukolskyPointParticleMode[-2, 2, 2, 0, 0, orbit];
  (* leaked Module variables keep their Temporary attribute; symbols whose names merely end in $n, such as the
     a$2 (for a^2) of the generated generic-orbit Lorenz integrand, are part of the code *)
  Select[Names["Teukolsky`*`Private`*$" ~~ DigitCharacter ..], MemberQ[Attributes[#], Temporary] &],
  {},
  TestID -> "Memory leaks"
]
