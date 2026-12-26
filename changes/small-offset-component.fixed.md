- **SOL 103 is right when one `CONM2` offset component is much smaller than another.**
  v0.6.1 could print a false 0 Hz mode without a message, or refuse the model: re-run
  models with offset masses and no rotary inertia. The tests for massless directions and
  mechanisms no longer depend on the deck's units (#159).
