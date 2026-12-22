- **A result that is zero by symmetry is written as `0.0`**, not as a round-off residual, in the f06, the
  load BDFs and the CSVs: any value below 1e-10 of the largest of its kind in its block. Two runs of one
  deck now write the same files; the solver's own numbers are unchanged (#126).
