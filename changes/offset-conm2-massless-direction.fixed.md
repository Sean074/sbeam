- **SOL 103 solves offset `CONM2`s with no rotary inertia.** It stopped with "not positive
  definite" or, for some offsets, returned wrong frequencies without a message: re-run such
  models, and any SOL 144 modal maneuver, 145 or 146 run on them. A negative mass matrix is
  refused by grid and component (#158).
