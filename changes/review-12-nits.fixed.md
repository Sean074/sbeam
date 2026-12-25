- **A bulk-data field that is not a number is refused with its card and field named**,
  on every card, instead of Python's bare conversion error. `write_op4` refuses a value
  too wide for its field, and `build_gaf_set` refuses a `PSTRIP` strip body as the
  precheck does (#143).
