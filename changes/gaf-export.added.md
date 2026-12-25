- **`MKAERO1` and `AERO` are read**, and a SOL 103 `MODEXP(OP4)` subcase is wired to write
  the generalized aerodynamic forces as `QHHL` with `<deck>_qhh.csv`. The steady k = 0
  matrix is computed for each Mach; a deck with k > 0 stops until the doublet-lattice
  kernel exists (#12, #14).
