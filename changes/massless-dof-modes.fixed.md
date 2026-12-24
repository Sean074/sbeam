- **SOL 103 frequencies are right for models with massless DOFs** (all mass in CONM2s):
  the lowest modes were lost in round-off, up to 27 % low. Such a model now returns only
  the modes it has, with a warning when ND asks for more, and a massless mechanism is
  refused by grid and component (#94).
