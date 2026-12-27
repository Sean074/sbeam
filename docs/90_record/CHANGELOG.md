# Changelog

Built from the fragments in `changes/` at each release cut by
`scripts/build_changelog.py` (process standard P1 §3.2). Never edited by hand.

Versioning: [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

---

## 0.6.2 -- 2026-12-26

### Fixed

- **SOL 103 is right when one `CONM2` offset component is much smaller than another.**
  v0.6.1 could print a false 0 Hz mode without a message, or refuse the model: re-run
  models with offset masses and no rotary inertia. The tests for massless directions and
  mechanisms no longer depend on the deck's units (#159).

## 0.6.1 -- 2026-12-26

### Fixed

- **SOL 103 solves offset `CONM2`s with no rotary inertia.** It stopped with "not positive
  definite" or, for some offsets, returned wrong frequencies without a message: re-run such
  models, and any SOL 144 modal maneuver, 145 or 146 run on them. A negative mass matrix is
  refused by grid and component (#158).

## 0.6.0 -- 2026-12-25

### Breaking changes

- Every number in an f06 is in a cell of 14 characters with a leading blank, so negative values no longer run into the column before (was 13). SOL 146 gates added: the solver against time integration, an aircraft free in plunge and pitch, a lateral gust on a fin, a section cut over aero boxes (#148).

### Added

- `RFAFIT` fits the `MKAERO1` table with Roger's rational functions and writes the coefficients into the modal export's OP4, with gust columns and monitor-load rows, for a time-domain aeroelastic model. `A0` is held at Q(0) and the low-frequency damping slope is matched, which removes the fit's low-frequency drift. `sbeam.solver.rfa.state_space` assembles the state matrices (#147).
- SOL 145 solves flutter by the PK method: `FLUTTER`, `FLFACT` and `FMETHOD` in MSC's layouts, doublet-lattice aerodynamics at each iterated reduced frequency, MSC's flutter summary in the f06 with a table of flutter and divergence speeds, `<stem>_flutter.csv`, and V-g and V-f plots in the viewer (#149).
- **SOL 146 dynamic gust response**: a discrete gust by the Fourier method (`TLOAD1`),
  a harmonic gust (`RLOAD1`) and continuous turbulence (`RANDPS`, `TABRNDG`, `TABRND1`),
  vertical or lateral, with doublet-lattice aerodynamics at every frequency. Monitor and
  section-cut loads: time histories, envelopes, RMS, N₀, correlation coefficients. MSC's
  HA146C does not run (#16).

### Changed

- `RFAFIT` warns when a monitor load's own row is fitted more than 2 % away from the table, naming the loads and whether to raise `NLAG` or `NGUST`; the report prints the fit error of each load. Surfaces in tandem need more roots than the defaults (#151).
- Every f06 now opens with the bulk data the run read and did not use (a set no subcase selects, a property or table no card names, an aerodynamic model the solution does not build), with the reason; the same is warned on the terminal. The job still runs (#153).

### Fixed

- A subcase's mass case (`MASSCASE` or MSC's `MASSSET`) is the mass of every solution: SOL 101 and 103 read it and solved at the base mass without a message; SOL 145 and 146 refused it; a `GRAV` load in SOL 144 used the base mass. Case control a solution does not act on is listed in the f06 (#157).
- SOL 145: the report defines the DAMPING column for oscillatory and real roots (the real-root number is MSC's printed one, half the g of its Eq. 2-176) and names a speed whose roots do not number twice the modes; the divergence gate is scored on the run's own modes; `PARAM,LMODES` given twice is refused in either order (#152).

## 0.5.0 -- 2026-12-25

### Added

- **`MKAERO1` pairs with k > 0 are computed**: a doublet-lattice kernel (MSC's parabolic
  method, panels in any plane) gives complex `Q_hh(M, k)` in `QHHL`. On the BAH wing with
  a tail it matches the `QHH` MSC NASTRAN wrote at 30 Mach–k pairs to 2.5e-5 (#14).
- **`MKAERO1` and `AERO` are read**, and a SOL 103 `MODEXP(OP4)` subcase is wired to write
  the generalized aerodynamic forces as `QHHL` with `<deck>_qhh.csv`. The steady k = 0
  matrix is computed for each Mach; a deck with k > 0 stops until the doublet-lattice
  kernel exists (#12, #14).
- **Goland wing with the GAF export** (`sample/goland_wing/goland_wing_gaf.bdf`): the
  handoff gate to Flaps. sbeam's kernel matches Flaps' own doublet lattice within 1 % when
  given Flaps' mid-chord box force; as shipped it gives the flutter speed Flaps converges
  to with mesh refinement (#145).
- **`docs/20_theory/00_sources.md` lists the sources sbeam cites** by sstandards
  register key and maps the local names (QRG, AAUG, ZUM) to them; the register is
  vendored beside it. Existing citations are unchanged and still give PDF pages
  (#139, #141).
- **The sstandards process standard P1 is vendored**, unedited, as
  `docs/10_standard/00_process_standard_P1.md` (P1 §0.1, #140).

### Changed

- **An item closes through `scripts/close.sh`** with one fragment in `changes/`; the
  changelog is built from the fragments at the release cut and there is no history
  entry at any tier (process standard P1 §3, §5).
- **Unsteady downwash takes the plunge of each box from the spline at its ¾-chord
  control point** (`g_cp`), exact on a swept spline axis; before, the first elastic
  mode's `Q_hh` column of HA144A at k = 0.5 was off by 1.6e-3 (#144).
- **The `docs/` tree follows process standard P1 §10.1**: history, verification records
  and the changelog are under `docs/90_record/`, design notes under `docs/25_notes/`, the
  first-analysis tutorial under `docs/60_guide/`, and figures inside the entry that uses
  them. The viewer shows the same pages (#138).
- **A result that is zero by symmetry is written as `0.0`**, not as a round-off residual, in the f06, the
  load BDFs and the CSVs: any value below 1e-10 of the largest of its kind in its block. Two runs of one
  deck now write the same files; the solver's own numbers are unchanged (#126).
- **sbeam follows sstandards process standard P1** (solo profile): `CLAUDE.md` is re-cut
  to the P1 contract with project rules SB-1 to SB-7 and four registered deviations
  (P-SB1 to P-SB4), and the vendored conformance test passes in the suite (#135).
- **Theory pages explain the methods**: the doublet-lattice page is a derivation (integral
  equation, full kernel, line integral in and out of plane, limits, use of Q_hh) with a
  figure; a new page derives the CONM2 block, the CBUSH spring, massless degrees of freedom
  and the reduced modal model; the steady page no longer calls the doublet lattice future
  work (#146).
- **The developer environment is built from a committed `uv.lock`**:
  `uv sync --locked --extra dev`. The pins of `requirements-ci.txt` and
  `requirements-compat.txt` are now the `dev` and `compat` extras of `pyproject.toml`;
  CI installs with uv (process standard P1 §11).

### Fixed

- **The beam-methods convergence gate has a round-off floor.** The 20-element frequency
  error (5.2e-8) was held to 0.5 %, tighter than two CI runs of one commit agree; the
  comparison now allows 2e-9 of the frequency. No solver change (#134).
- **SOL 103 frequencies are right for models with massless DOFs** (all mass in CONM2s):
  the lowest modes were lost in round-off, up to 27 % low. Such a model now returns only
  the modes it has, with a warning when ND asks for more, and a massless mechanism is
  refused by grid and component (#94).
- **A bulk-data field that is not a number is refused with its card and field named**,
  on every card, instead of Python's bare conversion error. `write_op4` refuses a value
  too wide for its field, and `build_gaf_set` refuses a `PSTRIP` strip body as the
  precheck does (#143).

## [0.4.2] — 2026-11-28

Milestone v0.4.2, **documentation in the viewer**. The user documentation ships in the
wheel and is read, navigated and searched from a Documentation page of the viewer, so it
matches the installed version and needs no network (#128–#131). The beam-methods notebook
is replaced by a page whose claims are tested (#132). No solver change: no file under
`sbeam/` or `sample/` differs from v0.4.1.

### Added
- **The user documentation ships in the wheel (#128).** A built wheel now carries the
  guides, the theory pages and tutorials, the figures, the verification records and this
  changelog under `sbeam_tools/_docs` (26 pages and 9 figures; the wheel grows from 459 kB
  to 958 kB). The two process guides, the backlog, the history and the reviews are not
  shipped. `sbeam_tools/common/user_docs.py` is the one list of pages: it says where the
  pages are read from (the wheel's copy, or the repository in a checkout or an editable
  install) and where each link goes (another page, a figure, or the file's GitHub address
  at the installed version's tag). `setup.py` is new and does the copy; `MANIFEST.in` puts
  the pages in a source distribution.
- **The viewer has a Documentation page (#129).** It shows the pages shipped in the wheel:
  below the start message when no deck is open, and as the last tab when one is. A **Page**
  list changes page inside the session; **On this page** lists the headings. Tables, code,
  math and the nine figures are drawn in place. A link to another page opens a second
  viewer tab on that page and heading (`?doc=<page>#<anchor>`), so the first tab keeps its
  deck; a link to a file that is not shipped opens GitHub at the installed version's tag.
  Checked in a browser: every expression of the three pages with math renders. Guide:
  `06_viewer.md`, Documentation Page.
- **The Documentation page has a search box (#130).** It looks for a term in every shipped
  page and lists the sections that hold it, the card's own section of the card reference
  first. A single word is matched as a whole word (`TRIM` does not find `TRIMVAR`).
  Choosing a result opens the page at that heading without leaving the session. No index
  is built: the pages are read on each search, about 50 ms.
- **Each authoring form links to its card's documentation (#131).** Every card form of the
  Aeroelastic Authoring tab, the case-control editor and the Aero Correction tab carry a
  one-line link that opens the card's section of the card reference in a second viewer
  tab, so the form keeps what was typed. The forms restate no field rule.

### Fixed
- **Two heading links in the maneuver guide went nowhere (#128).** The links to the mass
  case sections in `05c_sol144_maneuver.md` used anchors that no heading has. Found by the
  new link gate, which checks every link and heading anchor of every shipped page.
- **Display equations in `00_beam_methods.md` did not render in the viewer (#129).** The
  page written for #132 put `$$` on the same line as the formula, which GitHub accepts and
  Streamlit does not. Every `$$` now stands on a line of its own, and a gate holds every
  shipped page to that.

### Changed
- **The beam-methods notebook is now a page whose claims are tested (#132).**
  `docs/20_theory/00_beam_methods.ipynb` is replaced by `00_beam_methods.md`. The notebook
  had no saved outputs, CI never ran it, and most of its cells checked numpy matrices of
  their own, not the solver. Its text also disagreed with the code: `I1` and `I2` were on
  the wrong bending planes, the torsional inertia used `J` where the code uses `I1 + I2`,
  and the stress formula was not the one the code applies. The page derives the CBAR
  stiffness and mass matrices with the code's signs and links to the solver guides for the
  rest. `tests/docs/test_beam_methods.py` gates it: the element matrices equal the
  integrals of the shape functions entry by entry, the mesh-convergence table and the
  sample-deck table are recomputed with the solver, and the frequency error falls by 16
  when the element count doubles. No solver change.

### Documentation
- **Deviation register reviewed for the v0.4.2 release gate (2026-11-28, #133).** The
  milestone's closed issues (#128–#132) touch no card and no case-control command: no file
  under `sbeam/` or `sample/` differs from v0.4.1, so no row changes. Every *defect* row
  names an open issue (#22, #85, #89, #103, #109, #125).
- **Hand walk of the Documentation page (2026-11-28, #133).** Walked by a person at the
  running viewer, from the editable install and from a wheel installed in a clean
  environment: the page with no deck loaded, display math, a figure, links to shipped and
  unshipped pages, search, and an authoring form's link.

## [0.4.1] — 2026-11-28

Milestone v0.4.1, **viewer authoring and reduced-model export**. An engineer authors, runs
and reviews every case capability from the viewer without editing a BDF by hand (scope
agreed in #11; #111–#118, #120, #122–#124, #127; the CPINJ form #119 is parked). The SOL 103
free-free modal model is written as OP4 + Universal file by `MODEXP` (#100, #106, #107). The
audit follow-ons close with it: vendor layouts for the ZAERO-named cards (#87), the f06 in
MSC's layouts (#90), docs that contradicted the code (#91), MSC's DMIJ/DMIK corrections
(#104) and the deviation register with its release gate (#95). Some entries change what a
deck means or refuse a deck that ran: see Breaking changes.

### Added
- **Monitors can be placed in the viewer (#116).** A new *Monitors* sub-tab has forms for
  AECOMP, MONPNT1 (aerodynamic and structural) and MONSECT, and draws the monitors on the
  3D model: each reference point, the grids or boxes a monitor sums, and a line in each
  cut plane. The drawing is read from the solver's own monitor and cut plans.
  `write_aecomp`, `write_monpnt1` and `write_monsect` are the writers. With every monitor
  card removed from `ha144a_fullspan_sbeam.bdf` and typed back through the forms, the
  exported deck has the original's cards and the run gives its monitor and section loads.
  Every one of the 21 authorable card families now has an editor.
- **Mass cases can be authored in the viewer (#115).** A new *Mass cases (MASSCASE)* sub-tab
  shows mass and C.G. for the baseline and every mass case, and has a MASSCASE form: label,
  SCALE, CONM2 pickers for ADD and DELETE, and a table of REPLACE pairs. `write_masscase`
  is the card's writer. With two of the three mass cases of `ha144a_massset_sweep.bdf`
  removed and authored through the form, the exported deck has the original's cards and the
  run gives the original's trims. A case from an MSC `MASSSET` entry is listed, not edited.
- **Gust cases can be authored in the viewer (#117).** A new *Gust (GUSTLF)* sub-tab on the
  authoring tab has a GUSTLF card form and a **Generate gust cases** panel. The panel takes
  the inputs `sbeam-cases` takes (unit system, TRIM template, g, V_C / V_D / V_B, altitudes,
  mass cases, first SID) and calls `sbeam_tools.cases.gust`; it adds the TRIM and GUSTLF
  cards and the subcases to the open deck. From the inputs recorded in
  `cessna210_flagship_gust.bdf` it writes that deck's cards, identical as text. Every card
  family now has an editor. For this the gust tool gained `airplane_from_model` (build the
  cases from a model in memory), `trim_card`, `gustlf_card` and `gust_subcase`.
- **The SOL 144 results page shows four f06 blocks it left out (#118).** Above the
  derivative table it now says that coefficients are in basic axes and shows MSC's
  transformation to the AEROS reference frame; on HA144A that frame has z down, so MSC's CZ
  has the opposite sign. It also shows the injected operating point (CPINJ), the injected
  aero loads (LOADINJ and un-splined boxes) and the applied structural load as one
  resultant, each only when the result has it. The numbers come from the result and from
  `coefficient_frame` and `applied_load_resultant`, two functions in
  `sbeam/results/f06_writer.py` now shared with the f06 writer; the f06 text is unchanged.
- **Viewer journey test (#112).** `tests/viewer/test_journey.py` takes every sample deck
  that opens on its own (34) through the viewer: open from the picker, every tab drawn, the
  case-control editor and one card per card-family editor submitted unchanged, the export
  parsed and compared with the deck on disk field by field, then the run. It found the
  defects of #123 and #122. It drives widgets, not a browser.
- **The viewer opens a deck from disk (#111).** A new "Open from disk" panel in the sidebar
  lists every deck under `sample/` and takes a typed path. A deck opened this way is parsed
  where it stands, so a relative `INCLUDE` resolves. Before this the only route was upload,
  which parses from a temporary file: none of the six `cessna210_flagship` drivers could be
  opened. An uploaded deck with an `INCLUDE` now says to open it by path. All routes share
  one loader that puts every model-dependent session key back to its default, so nothing of
  the previous deck survives. The sample list appears only in a source checkout (a wheel does
  not ship `sample/`).
- **Reduced modal model export, `MODEXP`** (#100, Tier L). In a SOL 103 subcase,
  `MODEXP(OP4,UF) = n` writes `<deck>.op4` and `<deck>_dofmap.csv`, which give each PHIA and
  PHIX row's grid and component, plus `<deck>.uf`. sgear and Flaps read these files.
  - **`.op4`** is MSC OUTPUT4 ASCII in double precision. It holds MHH = ΦᵀMΦ,
    KHH = ΦᵀKΦ, PHIA (the a-set modes) and PHIX (the modes at the grids of SET n).
  - **`.uf`** is a Universal file with datasets 15, 82 and 55.
  - **Free-free models** have their rigid modes replaced by geometric motions about the
    C.G., mass-orthonormalised. Mass normalisation is required.
  - **Case-control `SET`** is MSC's own (QRG p.625: THRU, EXCEPT, ALL; run- or
    subcase-scoped). `MODEXP` is sbeam-only.
  - **Gates:**
    - the new `sample/goland_wing/goland_wing_modes.bdf` (the Flaps demo Goland wing) gives Flaps
      2.3.4's 7.370 / 14.119 Hz to 4 figures;
    - a tributary-lumped variant gives the closed form's 49.48 / 87.10 rad/s within 0.3 %;
    - on a free-free beam, MHH = I and KHH = diag(ω²) to 1e-8;
    - pyNastran reads the OP4 back to 1e-12 with no warnings.
  - The Flaps `import` / `amviz` check is manual.
- **MSC's aero correction matrices `DMIJ W2GJ` and `DMIK WKK` are read** (#104, Tier M).
  MSC has no W2GJ or WKK card; it enters them as matrices on aero box IDs (AAUG 2023.1
  p.144; QRG 2024.1 p.1617, p.1623). sbeam maps them onto its native per-CAERO1 W2GJ / WKK
  data. A term not entered is zero, as in MSC, so a WKK box with no term has no lift.
  - **Refused:** any other matrix name (FA2J, WTFACT, …); complex terms; a W2GJ with more
    than one column; a WKK term off the diagonal; a box whose force and moment weights
    differ; a term on a DOF the box does not have (MSC drops it silently); a deck giving
    both the matrix and native cards; a DMIK WKK in a model with PSTRIP panels.
  - **`DMI` stays refused.** Its row numbers need the order of the CAERO1 entries in the
    j-set, which the manuals do not state. `sample/ha144a/HA144A.bdf` therefore still does not run.
  - Real fields now accept the double-precision `D` exponent (`1.0D0`, QRG p.1619 remark 9).
  - **Gates:** the new `sample/ha144a/ha144a_fullspan_dmij.bdf` trims to `ha144a_fullspan_sbeam.bdf`'s
    numbers (rel 1e-12; f06 and load BDF identical). A non-uniform DMIK WKK gives the native
    WKK's operator bit for bit. pyNastran reads all 224 terms to the same values.

### Breaking changes
> **Version exception (owner's decision, 2026-11-27).** `08_release_process.md` §1 puts a
> breaking change in the next MINOR release. These ship in 0.4.1, as the milestone plan
> names it: sbeam has no outside users yet. The rule is unchanged and this is not a
> precedent.

- **Two SOL 144 decks that ran are now refused (#124).** A subcase with both `MANVR` and
  `TRIM` (or `GUSTLF`, or `DIVERG`) ran the maneuver and ignored the rest; a `TRIMWGT = n`
  naming no TRIMWGT card ran the trim with no objective. Neither gave a message. Both now
  stop before the run. **Fix a deck:** keep one driver per subcase, and delete a `TRIMWGT`
  selector that names no card.
- **Viewer: a card of the loaded deck is no longer edited in place (#113).** Choosing a loaded
  card, changing a field and pressing Apply is refused with a message. Use **Save as new
  SID**, which adds the edit as a new card, then select that card in the case control.
  Before, the edit was applied in memory and could be run, but the export was blocked until
  the card was saved under a new SID; what ran and what exported could differ. A card
  authored in the session is edited and deleted as before. For a loaded MANCMD or MANVR the
  two-pass command builder writes new cards and selects the new MANVR in the subcase (#114).
- **sbeam's ZAERO-named cards are renamed; ZAERO's and MSC's cards keep their vendor
  layouts** (#87; pre-1.0 MINOR break). sbeam had borrowed ZAERO card names with its own
  layouts and meanings. ZAERO's MLOADS family, for example, drives an aeroservoelastic
  state-space run (ZAERO 9.2 UM PDF p.383–400), so a ZAERO deck was refused with confusing
  messages or misread (MLDTIME field 6). CLAUDE.md rule 7: a vendor name keeps the vendor
  layout, and an sbeam extension takes a name no vendor defines. None of the new names
  appears in the MSC 2024.1 QRG or the ZAERO 9.2 UM.

  | Old | New |
  |---|---|
  | `MLOADS` (bulk and case control) | `MANVR` |
  | `MLDTRIM` | `MANTRIM` |
  | `MLDTIME` | `MANTIME` |
  | `MLDCOMD` | `MANCMD` |
  | `MLDPRNT` | `MANPRNT` |
  | `CHORDCP` | `CPINJ` |
  | `SPLINE0` | `LOADINJ` |
  | `ATTACH` | `BODYATT` |
  | `TRIMOBJ` (bulk and case control) | `TRIMWGT` |
  | `TRIMCON` | `TRIMINEQ` |

  The old names are refused, with a message naming the new card. A new "sbeam-only
  cards" table in `02_card_reference.md` lists every card no vendor defines, its nearest
  vendor card and why that card is not used. Each card's own section is headed
  **sbeam-only card**.

  Vendor layouts now read as the vendor writes them:
  - **TRIMVAR** is read in ZAERO's layout, `IDVAR LABEL LOWER UPPER TRIMLNK DMI SYM
    INITIAL` (PDF p.511). TRIMLNK, DMI and user-input derivatives are refused; SYM is
    ignored.
  - **TRIM** is read in MSC's layout (QRG PDF p.2992): two pairs on line 1, **AEQR** in
    field 9 (blank or 1.0; any other value is refused), then the pairs continue.
  - **The `RHOREF` pseudo-label is refused.** The density moves to a new field 4, `RHO`,
    on `MANTRIM`; the modal maneuver solver needs it.
  - **AEROS field 9 (sbeam's MACH) is refused** (MSC's AEROS ends at SYMXY, QRG p.1151).
    The Mach is TRIM's. `build_aero_model` without `mach=` builds at M = 0. The `sbeam`
    command and the viewer build the seed model at the first subcase's flight Mach, through
    the new `sbeam.solver.sol144_util.flight_mach`, so a one-Mach job still builds one AIC.
    The seed Mach changes no result; a modal maneuver run was checked to be bit-identical
    with seeds at M = 0 and M = 0.9.
  - **DIVERG without a Mach is refused.** It used to run at the AEROS Mach.

  Unread fields are now refused on MANTIME (fields 7–9), MANTRIM (5–9), BODYATT (8–9),
  LOADINJ (7–9) and TRIMINEQ (6–9).

  pyNastran now reads AEROS and TRIM in every repo deck and agrees field by field, so
  both left the compat suite's allowance list. Every sample deck's f06/CSV output is
  identical apart from the card names printed.

  **Migrate a deck:**
  - rename the cards above;
  - move `RHOREF, ρ` from the TRIM to field 4 of its MANTRIM;
  - put a third TRIM pair on the continuation;
  - delete AEROS field 9 and give the Mach on TRIM;
  - write TRIMVAR as `ID, LABEL, LB, UB, , , , INIT`.

  sbeam→MSC conversion is recorded as a parked command-line tool in `sbeam_tools/`, not a
  solver feature (`docs/30_future/02_parked.md`).

### Documentation
- **Deviation register reviewed for the v0.4.1 release gate (2026-11-28).** The cards and commands
  touched by the milestone's closed issues were probed against the parser, the pre-run check
  and one end-to-end run; every existing row states what the code does, and every *defect*
  row names an open issue. Three rows were missing and are added: a SOL 144 subcase with
  neither `TRIM` nor `DIVERG` is refused; `LOAD` on a `DIVERG`-only subcase is refused; two
  `SUPORT` entries on one grid are accepted with no message (defect, #125). The QRG pages
  read for them do not state MSC's behaviour, and the rows say so.
- **README brought up to date.** It listed `MONPNT3` as supported (refused since #86), said
  PBAR K1/K2 are silently ignored (refused), said CBUSH needs CID = 0 (a CORD2R is read,
  #62), said unrestrained derivatives are not computed (AE8b, 2026-07-05), and said SOL 144
  cases are authored in the BDF and decks are opened by upload only (#111 to #117). Added:
  `MASSSET`, `DMIJ`/`DMIK`, `MODEXP`, the `[dev]` extra the tests need, the `sbeam`
  command, and the check before a SOL 144 run (#124). One stale sentence on AE8b in
  `05c_sol144_maneuver.md` is corrected, and `MASSSET` joins the "at a glance" list in
  `02_card_reference.md`.
- **Deviation register** (#95, part D1). The new `docs/10_standard/12_deviation_register.md`
  lists every known difference between sbeam and MSC NASTRAN / ZAERO in one place: sbeam's
  behaviour, the vendor's, the manual and PDF page, and a disposition (refused, warned,
  ignored, by design, defect with its issue). It is seeded from the 2026-11-16 audit and
  checked against the parser as it stands; a known difference missing from it is a defect.
  It is a single source in `CLAUDE.md` and `docs/00_INDEX.md`, and the README and the
  overview now say sbeam reads a documented subset and refuses the rest. Three statements
  in `02_card_reference.md` are corrected on the way: `PARAM,COUPMASS`'s lumped-mass
  default now cites QRG p.859, large-field cards are read (the Unsupported-cards section
  said they were not), and SPLINE2 `DZ < 0` / `DTOR ≤ 0` are refused (the limitations table
  said warned).
- **Vendor fields tables for every MSC card** (#95, part D2). Each of the 39 MSC card
  sections in `02_card_reference.md` now ends with a table of MSC's fields (with the QRG
  page), sorted into read, refused, ignored with the reason, and not checked. The tables
  are generated from `tests/docs/test_field_dispositions.py`, a new gate that changes one
  field at a time on a valid card (326 probes) and fails if the parser stops doing what a
  table says, if a table in the document drifts from the data, or if a card in "Supported
  cards at a glance" has no table. Found on the way and filed as #109: data in a field MSC
  leaves blank is accepted and dropped with no message on 15 cards (CORD2R, CROD, PROD,
  PLOTEL, PBAR, CBUSH, CONM2, SPC, FORCE, MOMENT, GRAV, PAERO1, SPLINE2, AESTAT, MONPNT1).
  Newly documented as ignored: PAERO1 `B1`–`B6`, GRAV `MB`. Corrected: RBAR `TREF` is
  refused as an unread line, not ignored.
- **"External reference" column on the verification tables (#95, part D3).** Every row of the
  V-suite, VAL2 and gust tables in `00_program_overview.md` now says where its expected number
  comes from: a vendor's printed number with its page, a closed form, another named program, or
  **None** when the gate compares sbeam with itself. No V-suite or gust row is checked against
  an MSC or ZAERO number. A short table lists the SOL 144 gates that do carry one (HA144A,
  AAUG 2023.1 PDF p.233–237).
- **Release gate item and sample-deck compatibility tags (#95, part D4; closes #95).** The
  pre-release gate (`08_release_process.md` §3) now requires the deviation register to be
  reviewed for every card touched in the milestone. The first line of every sample deck is
  `$ COMPAT: MSC-runnable` (17 files: only cards and commands MSC defines) or
  `$ COMPAT: sbeam-extension` (20 files); `sbeam-cases` writes the tag on a generated gust
  deck. Two tests hold the tags, one against sbeam's list of sbeam-only names and one against
  the cards pyNastran does not know. No sample deck has been run in MSC. `CEND` being optional
  in MSC is now cited (QRG 2024.1 PDF p.150).
- **The CPINJ form is parked (#119).** No sample deck uses CPINJ and no load case needs it
  authored from the viewer, so it is written up in `docs/30_future/02_parked.md` and the
  issue is closed. CPINJ is still read and solved, and typed into the deck by hand.
- **Run progress in the viewer is not built (#120, closed with the measurement).** The
  issue's first task was to time a long run. The Run button was timed on all 32 sample decks
  that have a case control: the longest is 1.4 s (`cessna210_flagship_gust.bdf`, 12
  subcases), the next 0.8 s, the median 0.2 s, all 32 together 9.4 s. A progress bar for a
  run of about a second has no user. It is worth reopening when a deck runs for more than
  about ten seconds, which the v0.7.0 design-case matrix may produce.
- **Viewer scope for v0.4.1 agreed (#11).** `docs/30_future/designs/v040_gui_scope.md` is no
  longer a draft. Decided: the viewer authors cases on a model loaded from a BDF, not the
  model; it becomes a thin UI over `sbeam_tools/cases` before any new form is built; the
  journey-test bar of #11 stands. The work is eleven issues on v0.4.1, #111 to #121, and the
  production-ready definition of done moves to the hand-walk issue #121. No viewer code
  changed. The survey was re-checked against the code: the GUSTLF selector and gust results
  block are present since #98, and a deck that uses `INCLUDE` cannot be opened by upload
  (#111).
- **`sample/` is one folder per model family, with a README** (#108, Tier S). The 38 sample
  files move, names unchanged, into `sample/beam/`, `sample/validation/`,
  `sample/goland_wing/`, `sample/ha144a/` and `sample/cessna210_flagship/`. The new
  `sample/README.md` gives each file's purpose and marks the ones that are not decks to run
  on their own (bulk-only, overlay, archive listing, generated). **A path such as
  `sample/simple_beam.bdf` is now `sample/beam/simple_beam.bdf`**; `INCLUDE`s are unaffected
  because each family moved whole. Tests find a deck by file name through
  `tests/samples.py`, the deck-sweeping gates collect recursively and refuse an empty
  sweep, and `tests/docs/test_sample_readme.py` fails when the README and the folders
  disagree. Entries below this one keep the paths that were true when they were written.
- **Stick models carry a visualisation outline for mode animation** (#107, from the Flaps
  hand check). Flaps `amviz` draws translations only, so the Goland torsion mode animated
  as bending. `sample/goland_wing/goland_wing_modes.bdf` now ends with massless LE/TE grids on RBE2s
  and 37 PLOTELs. They are outside the MODEXP SET, so frequencies and PHIX are unchanged,
  and its mode 5 now visibly twists the tip chord. The idiom (standard cards, no export
  option) and the patched-Flaps requirement for real-mode dataset 55 are in `04` and `10`.
  Gates check four things:
  - frequencies and PHIX match the deck without the outline;
  - every outline T3 equals T3 − R2·x;
  - the tip LE and TE move in opposite senses in torsion and together in flap;
  - dataset 82 has 49 segments.
- **Docs that contradicted the code or MSC corrected** (#91, audit S19/A19/M14/C12/M11).
  `02_card_reference.md`:
  - the case-control table now says that DISPLACEMENT, SPCFORCES, FORCE and STRESS are
    accepted but always printed, and it lists GUSTLF;
  - AEFACT endpoints are not constrained, as in MSC (CAERO1 remark 2);
  - URDD1 was added to the AESTAT labels;
  - the stale "trim cards not yet consumed" wording is gone;
  - the SPLINE1 field list is MSC's;
  - the constraints table says CBAR offsets and EIGRL V1/V2 are refused;
  - the MLOADS family is marked as sbeam's own layout, not ZAERO's.

  Theory §2.8: Mach comes from TRIM, with AEROS as the fallback, and M ≥ 1 is refused (not
  capped at 0.99). The SOL 101/103 output lists in `03` and `04` drop a case-control echo
  that is never written, and give the SPC-force layout and the eigenvalue columns actually
  printed. The `05c` SOL 144 f06 table lists every block. Items the audit raised that v0.4.0
  had already fixed: the PARAM list, the EIGRL example, GRID CD, the order-sensitivity claim,
  the keyword list in `01`, and the `bdf_field.py` docstring.

---

### Fixed
- **CI was red from the #117 push on (2026-11-26).** Eight `cast()` calls round
  `st.selectbox` in `sol144_authoring_ui.py` are needed by the type stubs of a newer
  streamlit and are refused as unnecessary by pyright on the pinned one (1.50.0,
  `requirements-ci.txt`). pyright failed, so pytest did not run in CI for five pushes. The
  casts are removed. One test, `test_an_uploaded_include_driver_says_to_open_it_by_path`,
  then failed on the pinned streamlit only: it passed AppTest's session state to the
  loader, and that object has no `keys()` there. The test now uses a plain mapping. No
  viewer behaviour changes. Both were found by running the three gates in an environment
  built from `requirements-ci.txt`; the local `.venv` has newer packages and hid both.
- **The pull-up preset prescribed no pitch rate (#127).** The "Symmetric pull-up" recipe
  wrote `PITCH = 0` at every load factor. An airplane holding n g on a curved path is
  rotating at q = (n − 1)·g/V, so the TRIM carries `PITCH = (n − 1)·g·c_ref/(2V²)`; this is
  the repo's own standard (`05c_sol144_maneuver.md`, the flagship's `TRIM 2`) and ZAERO's
  stated value for `QRATE` (User's Manual PDF p.512). The recipe now writes it, and the
  viewer panel asks for the true airspeed, which has no default. On the flagship at 2.5 g
  the old value trimmed with 1.35° too little elevator and a hinge moment 12% low; wing
  root bending moved 0.1%. **A TRIM pre-filled from this preset before this change at
  n ≠ 1 has `PITCH = 0` and should be corrected.** Decks are not changed; the zero-rate
  case is not kept as a recipe.
- **`cessna210_flagship_gust.bdf` was not what its generator writes (#117).** The deck is
  marked "GENERATED, do not hand-edit; regenerate", but twelve comment lines lacked the
  `rho = …` the emitter prints. It is regenerated, and a test now regenerates it from the
  command in its header and compares every line. No card changed.
- **An interaction that should change nothing changed the deck in the viewer (#123).** Found
  by the journey test (#112); none raised an error.
  - **Case-control Apply dropped the applied load of every SOL 144 trim subcase**, so
    pressing Apply on `val_thrust_trim.bdf` removed the thrust. It also dropped everything
    the editor has no widget for: `LABEL`, `SUBTITLE`, `SET`, `MODEXP`, `PARAM,GRDPNT`. A
    GRAV-only LOAD set could not stay selected. Apply now edits the loaded case control
    instead of rebuilding it.
  - **The export left out the deck's own bulk cards.** A single-file deck exported as
    `INCLUDE 'model.dat'`, a file that does not exist; the gust driver exported without its
    TRIM and GUSTLF cards. The export now carries the loaded deck's bulk section unchanged.
  - **"Edit existing" in the card editors did not show the selected card.** The form kept
    its previous values and Apply wrote them: choosing SUPORT 90 and pressing Apply changed
    its DOFs from `3` to `35`. Each card now has its own form widgets. A loaded card
    submitted unchanged is no longer marked as authored (which blocked the export with a
    duplicate SID). TABLED1 could not be applied at all (`AttributeError`).
  - **A second deck inherited the first deck's widget values**: with the subcase editor
    open, opening another deck and pressing Apply wrote the first deck's TRIM selections
    into it. Every model widget's key now carries the deck's number in the session.

  **Check any deck exported from the viewer before this change**: a SOL 144 deck with a LOAD
  on a trim subcase lost it, and a deck with cards after an INCLUDE lost those cards.
- **The viewer refused to run a gust subcase (#122).** Its pre-launch check counted only
  TRIM, DIVERG and MANVR as subcase drivers, so every subcase of
  `cessna210_flagship_gust.bdf` was blocked with "needs a driver", though `GUSTLF` names its
  own TRIM and the command line runs the deck. A GUSTLF subcase is now a trim subcase in the
  viewer's checks, a missing GUSTLF or a TRIM selector that disagrees with the card is
  reported, and a gust run's suggested file name ends `_gust`. Found by #111's test that
  opens every sample deck.
- **MODEXP's Universal file drew no PLOTEL** (#106, found by the Flaps hand check,
  flaps_env#1). The trace builder read every element's grids as GA/GB with a default of
  None; PLOTEL names them G1/G2, so each PLOTEL was skipped with no message. Each family
  now has an explicit accessor. Trace lines are also split into datasets 82 of at most 250
  entries, the limit other UFF readers apply (*unverified*; Flaps ignores it).
- **CI type check red since #90** (follow-up to #90). `gpwg.py` and the f06 GPWG matrix
  printer annotated arrays as bare `np.ndarray`, which strict pyright rejects under CI's
  pinned numpy 2.0.2 (13 errors). pytest was skipped as a result, so the #90/#100/#106/#107
  tests had not run in CI. They now use `sbeam.types.FloatArray`. `.gitignore` now also
  covers every output `sbeam <deck>` writes; #100's `.op4`, `.uf` and `_dofmap.csv`
  showed as untracked files.
- **A WKK or WT2 `AECORR` on a PSTRIP strip panel did nothing** (#104). Both scale the VLM
  operator, which strip panels are not part of, so the card was dropped with no message
  (WKK = 0 left the operator unchanged). Both are now refused; correct a strip panel's
  slope with `STRIPK`. `CPINJ` already refused strip panels. No repo deck is affected.

### Changed
- **The case control is checked against the model before any subcase is solved (#124).**
  `sbeam.solver.precheck.check_case_control` holds the rules once: a selector that names no
  card, a subcase with no driver, MANVR combined with TRIM, a LOAD on a subcase that drops
  it, a MANVR subcase with no SUPORT, a modal MANVR without RHO. The command line stops with
  every fault listed. Before, most of these failed from inside the solver when the subcase
  was reached, one at a time, after the earlier subcases had been solved. The viewer shows
  the same list before Launch and no longer holds its own copy of these rules. `parse_bdf`
  is unchanged: a deck that cannot yet run can still be read.
- **Maneuver case construction moved from the viewer to `sbeam_tools/cases/maneuver.py`
  (#114).** The trim recipes (`MANEUVER_PRESETS`), the command-history shapes (`gen_*`) and
  the two-pass command builder (`resolve_increment_tables`) are now a tool a script can call;
  the viewer keeps the widgets. Two behaviour changes:
  - The builder returns a `Resolution` and no longer rewrites a card of the loaded deck. For
    a loaded MANCMD or MANVR it writes new ones and reports which subcases must select the
    new MANVR; the viewer applies that. Run from a script on `ha144a_mloads_massset.bdf`
    it reproduces the deck's hand-written command table from the solved trim.
  - The pull-up recipe's load factor defaults to 1.0 (level flight), not 2.5: the limit load
    factor is the user's input.

  The pull-up recipe's `PITCH = 0` was moved as it was and is fixed under #127.
- **The viewer re-parses the deck after every card edit (#113).** The session model is the
  parser's reading of one text: the loaded deck's bulk section, the authored cards, and the
  aero-correction cards. An edit is written into that text and parsed; if the parser refuses,
  the form shows the parser's message and nothing changes. So a parser rule holds for a card
  typed into a form, and the deck the Run button solves is the deck the export writes.
  - `validate_sol144_authoring`, about 180 lines restating the parser's cross-reference pass,
    is deleted. `tests/viewer/test_reparse_authoring.py` lists the 18 card rules it held and
    shows the parser refuses each. What remains, `check_case_control`, checks the case
    control against the model: 12 rules the parser does not look at (#124).
  - Cards the old path accepted and the parser refuses are now refused in the form. Found so
    far: an AESURF whose two box lists share boxes, and a SUPORT on a grid that does not
    exist.
  - The Aero Correction tab's **Apply to model** puts its cards into the same text. They
    were in the viewer's model but not in the Case Control tab's export.
  - `parse_bdf` and `parse_bulk_file` take `text=`: the deck's content when it is not on
    disk, with the path used for messages and to resolve the deck's own INCLUDEs.
  - A re-parse of the flagship deck takes about 5 ms.
- **The f06 follows MSC's layouts where a consumer can compare it** (#90; audit O5–O8,
  C11). All numbers are unchanged; only the presentation moves. Every sample deck's
  CSV and load-BDF output is identical to before.
  - **SOL 103.** The real-eigenvalue table gains MSC's EXTRACTION ORDER and GENERALIZED
    STIFFNESS columns (φᵀKφ), and each eigenvector carries MSC's `EIGENVALUE =` /
    `CYCLES = … R E A L   E I G E N V E C T O R   N O .` heading (AAUG 2023.1 PDF p.437).
    **Breaks text parsers of the old table:** Sean074/smodal#12 is filed for smodal's
    `parse_f06`, which would otherwise read RADIANS as Hz.
  - **PARAM,GRDPNT** now prints MSC's GRID POINT WEIGHT GENERATOR block once per run
    (QRG p.885). It shows MO = DᵀMD about the reference point, S, the mass and C.G. per
    direction, I(S), I(Q) and Q. The reduction reproduces MSC's HA144B printout
    (AAUG p.269). It used to be ignored with a warning. GRDPNT may be given in bulk data
    or case control; two different values are refused.
  - **Page headings.** A subcase's own TITLE, plus SUBTITLE and LABEL, reach the f06,
    following MSC's rules (QRG p.679, p.658, p.471). The subcase TITLE used to be stored
    and dropped, and SUBTITLE and LABEL were ignored. The viewer's case-control export
    writes all three.
  - **Trim variables** print MSC's ID, TYPE (RIGID BODY / CONTROL SURFACE), TRIM STATUS
    (FIXED / FREE), value and units, with MSC's INTERCEPT row (AAUG p.235). This replaces
    PRESCRIBED / FREE.
  - **Stability derivatives.** One table, in MSC's layout (AAUG p.233): six coefficients
    per trim variable, with RIGID, ELASTIC RESTRAINED and ELASTIC UNRESTRAINED columns.
    The elastic columns now carry CX and CY (new in `restrained_derivs` and
    `unrestrained_derivs`). The separate LATERAL/DIRECTIONAL block is gone.
  - **Static-trim monitors** print the AERO / INERTIA / APPLIED / REACTION breakdown
    under each structural monitor's total, as the transient blocks did.
  - TRIMF stays accepted with a warning: its describers, SET and rigid load sets need
    #85, #100 and #103 (filed as #105).
- **AESTAT refuses a label that is not one of MSC's standard rigid-body labels** (#91).
  MSC reads ANGLEA, SIDES, ROLL, PITCH, YAW and URDD1–URDD6 (QRG 2024.1 PDF p.1153, Table 1)
  and gives any other label its forces through AELINK or DMI (p.1154 remark 3), which sbeam
  does not read. Before, a label such as `THRUST` got a zero aerodynamic column with no
  message. No repo deck uses one.

## [0.4.0] — 2026-11-22

Milestone v0.4.0, **faithful NASTRAN input** (#99). The deck is read as MSC NASTRAN lays it
out, with ZAERO's layout where only ZAERO has the card and pyNastran as the independent
parse gate: MSC field layouts (CBUSH, CONM2, TABLED1, EIGRL, MONPNT1, AECORR, mass
combinations), input that is refused rather than skipped on every surface, order-independent
bulk data, and a pyNastran cross-parse of every repo deck in CI. Found by the 2026-11-16
MSC/ZAERO/NASTRAN-95/pyNastran compatibility audit and closed with it: #48, #49, #51,
#55–#84, #86, #96–#98, #102. Several entries change what a deck means: see Breaking changes
(notably #84, silent for an unconverted deck). Filed out of scope: #103 (MSC monitor output
form, v0.7.0).

### Breaking changes
- **MONPNT1 is read in MSC's two-line layout and is aerodynamic or structural by its
  AECOMP; MONPNT3 is refused** (#86; pre-1.0 MINOR break). MSC: `MONPNT1 NAME LABEL`
  (LABEL in fields 3–9) / `AXES COMP CP X Y Z CD`, "either an aerodynamic or a structural
  MONPNT1, depending on the data provided in the COMP field" (QRG 2024.1 PDF p.2303–2304,
  remark 2). sbeam read its own one-line layout, aero-only, and had a structural `MONPNT3`
  with the same layout, where MSC's MONPNT3 is a grid point force cut (p.2307); MSC-form
  decks failed with misleading messages. Now a MONPNT1 on a SET1 AECOMP runs the structural
  integrator sbeam's MONPNT3 ran; MSC's MONPNT3 is refused (grid point forces are not
  computed; #103); a one-line MONPNT1 is refused with migration advice; CD other than CP
  and an aerodynamic/structural pair sharing a NAME (allowed by MSC, but sbeam keys output
  by name) are refused. LABEL keeps its spaces across fixed-field columns. Output is
  unchanged: the f06 and `monitor_loads.csv` still label the kinds `MONPNT1`/`MONPNT3`
  (#103 takes up MSC's naming and rigid/elastic columns). **Migrate a deck:** move AXES … Z
  to a continuation and write `MONPNT3` as `MONPNT1`; write line 1 in small field, as
  NASTRAN and pyNastran need for a label over 8 characters. The 30 cards in ten repo decks
  are converted; every output is bit-identical. pyNastran now reads every repo MONPNT1 and
  agrees field for field (`tests/compat`). Found by the 2026-11-16 audit (M8, A9, P10).
- **Signed per-box aero data is along MSC's element normal** (#84; pre-1.0 MINOR break,
  **silent for an unconverted deck**). MSC's CAERO1 element system has y from P1 toward P4
  and z = x × y (QRG 2024.1 PDF p.1344, remark 4, Figure 9-5), and the downwash is the
  box's normal velocity (AAUG 2023.1 PDF p.30, p.144), so a W2GJ on a port wing or a fin
  drawn root to tip is signed along −z or −y. sbeam read W2GJ, AECORR targets and CHORDCP
  Cp along its own +z/+y normal on every surface, so the same W2GJ on a port wing gave
  the same lift whichever way the wing was drawn. Now each box carries `msc_sign` (+1 or
  −1), the three cards are read as `msc_sign · value`, the correction builders write
  values in MSC's frame, and the f06 `DELTA-CP` column prints along MSC's normal
  (`result.box_cp` stays along sbeam's normal; new `result.box_msc_sign`). WKK and STRIPK
  are ratios and unchanged. The solve normal is unchanged. **Migrate a deck:** negate the
  W2GJ, AECORR and CHORDCP data of every CAERO1 whose MSC normal opposes sbeam's (port
  surfaces and fins drawn root to tip). The 15 such cards in nine repo decks are
  converted (flagship port wing, port tailplane, fin and vertical body panels; HA144A
  full-span port wing; the twisted-wing validation deck) and every sample output is
  bit-identical. Gates `tests/aero/test_msc_element_normal.py` and
  `tests/results/test_f06_sol144_labels.py::TestDeltaCpFrame`. Charter §2–§3 amended.
  Found by the 2026-11-16 audit (A7).
- **AECORR carries its build Mach in field 5; the targets start in field 6** (#72; pre-1.0
  MINOR break). The WT2 target is a loading in circulation units on the Prandtl–Glauert
  geometry at the Mach it was built at, but the card had no Mach and the card reference
  called it "target cp per box". The solver re-ratioed it against the reference at each
  TRIM Mach, so a card built at M1 gave the bare `1/β` trend at M2 instead of the VLM's
  three-dimensional one (1.2247 against 1.1292 for M 0.2 → 0.6 on a 20 × 4 wing). The
  ratio is now formed once at the card's MACH, against the model being solved, and applied
  at every TRIM Mach, as MSC applies a WKK (AAUG 2023.1 PDF p.144). Storing the ratio
  itself on the card was tried and rejected: it let the cruciform body panels load the
  wing (flying-box ΔCp moved by up to 1.08, gate B4; branch `wip/72-wkk-ratios`). The
  card reference now states the units. **Migrate a deck:** insert the build Mach in
  field 5; an old card is refused by the target-length check, which says so. The two repo
  decks (built at Mach 0) are reflowed with the same target tokens and give identical
  results; the correction builders write MACH. Gate `tests/aero/test_aecorr_mach.py`.
  Found by the 2026-11-16 audit (M2).
- **The sbeam mass-case card and command are renamed `MASSSET` → `MASSCASE`** (#78; pre-1.0
  MINOR break). MSC has its own `MASSSET` bulk entry, `MASSSET ID S0 S1 ID1 S2 ID2 …` (Mass
  Combination Definition, QRG 2024.1 PDF p.2018), and a case-control `MASSSET = n` that
  selects it (p.482). sbeam's payload card had the same name and a different layout, so
  MSC's `MASSSET,11,1.0,1.0,0,1.0,101` was read as label `1.0`, scale 1.0, with ID1/S2/ID2
  dropped, and `MASSSET 12 2.0 0.5 0` scaled the mass by 0.5 where MSC scales it by 1.0. An
  sbeam extension takes a name no vendor defines (rule 7): `MASSCASE` appears in none of
  the nine MSC and ZAERO manuals in the reference library. `MASSSET` is now refused in
  bulk data and in case control, naming `MASSCASE`. **Migrate a deck:** rename the bulk
  card and the case-control command; the fields are unchanged. The five repo decks are
  renamed and give identical results. The Python names (`Massset`, `bulk.masssets`,
  `massset_sid`) are unchanged. Found by the 2026-11-16 audit (A8, C9).
- **TABLED1 extrapolates linearly outside the table, as MSC does; it used to hold the end
  value** (#70; pre-1.0 MINOR break). MSC: "interpolation within the table and
  extrapolation outside the table using the two starting or end points" (QRG 2024.1 PDF
  p.2896–2897, remark 6). A command ramp that stops before the end of an MLOADS run now
  keeps ramping. **Migrate a deck:** end each table with two points of equal y to hold the
  value. The transient solvers warn, naming the table, when one is extrapolated at a
  non-zero slope inside the run window (MSC gives no message). No repo deck is affected:
  every table covers its run and ends flat. The viewer's shape generators now add the
  hold point. `XAXIS`/`YAXIS = LOG` was accepted and evaluated linearly; it is refused.
- **EIGRL: V1/V2 and a blank ND are refused** (#70). MSC selects roots from V1, V2 and ND
  together (QRG p.1802, Table 9-13). sbeam returns the lowest ND modes only: V1/V2 were
  warned and not applied (`V1 = 0.1` still returned the rigid-body modes), and with ND
  blank sbeam returned every mode where MSC returns the lowest root. Both are refused, as
  is a NORM other than MASS or MAX (`POINT` was read as MASS). NASTRAN short reals
  (`1.-1`) are now read in EIGRL and GUSTLF `ALT`. Every repo EIGRL gives ND only.
  Found by the 2026-11-16 audit (S12, S13, A14, P13).
- **CBUSH is read in MSC's layout** (#62; pre-1.0 MINOR break). MSC: `CBUSH EID PID GA GB
  GO/X1 X2 X3 CID` / `S OCID S1 S2 S3` (QRG 2024.1 PDF p.1378–1380). sbeam read field 7
  as CID, took the orientation vector from the continuation and did not read fields 6, 8
  and 9, so `CBUSH,4,40,1,2,3` (GO) and a CID in field 9 were accepted and dropped: a
  NASTRAN spring got the default orientation, which with unequal K1–K3 changes the
  answer. Now: the vector is fields 6–8; an integer in field 6 is GO and is refused (not
  supported); CID in field 9 is read, `0` = basic and `> 0` = a CORD2R (new: it was
  "0 only"); PID defaults to EID; `S ≠ 0.5` and `OCID` are refused. MSC's axis rules are
  enforced (p.1379 remarks 5–6): a grounded or coincident-grid spring needs a CID, and a
  spring with no vector and no CID may have K1 and K4 only — sbeam used to pick basic y.
  **Migrate a deck:** move X1 X2 X3 from the continuation to fields 6–8, and give a
  grounded spring `CID 0` in field 9; an old-layout card is refused with that advice.
  One repo deck changed (`v20_cbush_grounded_spring.bdf`, CID 0 added; same answer).
  pyNastran reads the same PID, grids, vector and CID from four crafted cards. Found in
  the #58 sweep; confirmed by the 2026-11-16 audit. A separate defect found on the way,
  a two-grid CBUSH with lateral stiffness resisting rigid rotation, is filed as #97.
- **CONM2 products of inertia take NASTRAN's sign** (#66; pre-1.0 MINOR break, **silent**).
  MSC: the fields are `I21 = ∫ρ x₁x₂ dV`, `I31`, `I32`, and "the negative signs for the
  off-diagonal terms are supplied automatically" (QRG 2024.1 PDF p.1449–1450, remark 5).
  sbeam put the three fields into the inertia matrix unnegated, so every ported NASTRAN
  deck with a product of inertia had its inertia coupling reversed; the card reference
  said to negate them by hand but nothing refused or warned. The matrix is now
  `[[I11, −I21, −I31], [−I21, I22, −I32], [−I31, −I32, I33]]`. **Migrate a deck written
  for the old rule: negate I21, I31 and I32 on every CONM2.** Both signs are legal input,
  so sbeam cannot detect an unconverted deck. No repo deck sets a product of inertia; no
  shipped number changes. Gate: one CONM2 carrying the NASTRAN-defined inertia of four
  point masses gives the same 6×6 mass as the four offset point masses, in basic and in
  a rotated CID. Found by the 2026-11-16 audit (S3).
- **DIVERG is read in MSC's layout; the solver reports divergence q only** (#73; pre-1.0
  MINOR break). sbeam read field 4 as an sbeam-only `RHOREF` density and started the Mach
  list in field 5, so MSC's own example `DIVERG,70,2,.5,.8,.9` lost Mach 0.5 and gave a
  V_div from a "density" of 0.5, and AAUG 2023.1 p.148's `DIVERG 100 5 0.0` ran at the
  AEROS Mach instead of 0.0. Fields 4 onward are now Mach numbers (QRG 2024.1 PDF p.1603);
  a Mach after a blank field (remark 4) and duplicate Machs (remark 3) are refused; Mach 0.0
  is accepted, as in MSC's example. Like MSC (remark 2) the f06 prints `Q-DIV` only:
  `DivergRoot.v_div`, `Diverg.rhoref` and `Sol144DivergResult.rhoref` are removed. The
  viewer's divergence table takes a density to show `V = √(2q/ρ)`; theory §5.5.1 explains
  the conversion, units and the Mach-matched point. Sweep (QRG blank-field rules on list
  cards): AEFACT (p.1141 remark 2) and AELIST (p.1145 remark 3) now refuse an embedded
  blank that was skipped. **Migrate a deck:** delete the density from field 4 of each
  DIVERG card. No repo deck used DIVERG; no shipped number changes. Found by the
  2026-11-16 audit (M5, A2, P5).
- **WKK multiplies each box's lift, as in MSC** (#71; pre-1.0 MINOR break). sbeam inverted
  `diag(w)·AJJ`, which applied the weight as `1/w` on the downwash side: WKK = 1.1 gave
  0.909× the lift, and a non-uniform weight moved load onto neighbouring boxes. The
  corrected operator is now `diag(w)·AJJ⁻¹`, MSC's `{P_k} = q[W_kk][S_kj][A_jj]⁻¹{w_j}`
  (AAUG 2023.1 PDF p.40 eq 2-21, p.70 eq 2-106; NX Nastran identical). A zero weight is
  accepted and removes that box's lift; it used to be refused as singular. **Migrate a
  deck:** replace each WKK weight `w` with `1/w` to keep the old answer for a uniform
  weight. No repo deck used WKK; no shipped number changes. Found by the 2026-11-16
  audit (M1, A1).
- **The input file is read as NASTRAN reads it: INCLUDE, ENDDATA, BEGIN BULK** (#81;
  pre-1.0 MINOR break). Found by the 2026-11-16 audit (C7, C8, P11). Page numbers are
  PDF pages of the MSC QRG 2024.1:
  - `INCLUDE` inserts its file where it stands, anywhere in the input, nested up to 10
    deep (p.465, p.1984). A bulk data file is INCLUDEd **below** `BEGIN BULK`. sbeam used
    to read an INCLUDE above `BEGIN BULK` as bulk data, where MSC and pyNastran read it as
    case control and lose the model. A file of bulk cards INCLUDEd there is now refused,
    naming the file, and an INCLUDE after `BEGIN BULK` (refused before as an unknown card)
    is read. A quoted filename may span lines (p.1984 remark 2).
  - `ENDDATA` ends the bulk data (p.1808). sbeam read on, and applied a FORCE placed after
    it; a card after `ENDDATA` is now refused. A file INCLUDEd ahead of more bulk data
    must not end in `ENDDATA`.
  - `BEGIN SUPER=n`, `BEGIN BULK TRMC=n` and the other partitioned-section forms
    (p.286–287) are refused; they used to be merged into the main bulk.
  - `parse_case_control` refuses an `INCLUDE`; `parse_bdf` expands them first and sets
    `CaseControl.includes` to the main deck's bulk INCLUDEs. `parse_bulk_file` expands
    INCLUDEs too.
  - **Migrate a deck:** move bulk `INCLUDE` lines below `BEGIN BULK`, and delete `ENDDATA`
    from INCLUDEd bulk files. The Cessna 210 flagship drivers and overlays were migrated;
    the viewer export and `sbeam-cases` gust decks now write INCLUDEs below `BEGIN BULK`.
    No shipped number changes.
- **An unknown case-control command is refused** (#80; pre-1.0 MINOR break). The parser
  dropped every line above `BEGIN BULK` that it did not know, without a message. Found
  by the 2026-11-16 audit. Page numbers are PDF pages of the MSC QRG 2024.1:
  - Any line that is not a known command now stops the run and is named in the error.
    A misspelt `LOAD` or `SPC` used to run an unloaded or unconstrained model.
  - `PARAM,name,value` in case control (p.570) follows the bulk rules, so
    `PARAM,AUNITS` and `PARAM,WTMASS` are refused there too.
  - `AESYMXZ` and `AESYMXY` are refused. In MSC they decide the symmetry (p.252);
    sbeam reads it from `AEROS` only.
  - `SUBCOM`, `SYMCOM`, `SYM`, `REPCASE`, `SUBSEQ` and `SYMSEQ` are refused (p.210). A
    `SUBCOM`'s lines used to overwrite the previous `SUBCASE`.
  - `SOL SESTATIC`, `SEMODES` and `AESTAT` are read as 101, 103 and 144 (p.186–187);
    they used to crash. DMAP (`COMPILE`, `ALTER`) is refused.
  - Commands may be abbreviated to four or more characters when unique (p.209), and
    MSC's names `SPCFORCES`, `ELFORCE`, `ELSTRESS` and `APRESSURE` are read. `DISP = ALL`
    and `SPCFORCES = ALL` used to be dropped. This part was moved here from #85.
  - A selector or output request with describers, such as
    `DISPLACEMENT(PRINT,PUNCH) = ALL`, is refused until #85 settles them; it used to be
    dropped.
  - Headings and executive statements (`ID`, `TIME`, `CEND`, `ECHO`, `SUBTITLE`, `LABEL`,
    `MONITOR`, …) are accepted and ignored; `GPFORCE` and `TRIMF` are accepted with a
    warning. The full tables are in `docs/10_standard/02_card_reference.md`.
- **Case control above the first `SUBCASE` is read, and `SUBCASE` IDs must increase** (#79;
  pre-1.0 MINOR break). Selectors and output requests were stored only inside a subcase;
  anything above the first `SUBCASE` was dropped without a message. Found by the
  2026-11-16 audit:
  - `SPC = 1` and `LOAD = 10` above `SUBCASE 1` ran an unconstrained, unloaded model.
    They are now defaults for every subcase, and a subcase's own line overrides them
    (MSC AAUG 2023.1 PDF p.752).
  - A deck with no `SUBCASE` wrote a 0-byte f06 and printed "Written". Its commands now
    run as subcase 1. A deck with nothing to run is refused by the `sbeam` command, and
    no f06 is written; `parse_bdf` still reads it for its bulk data.
  - A repeated or descending `SUBCASE` ID is refused (QRG 2024.1 PDF p.651 remark 1). A
    repeated ID used to overwrite the earlier subcase's results.
  - `= NONE` on an output request now cancels it; it used to turn the request on.
  No repo deck changes: only the archive listing `sample/HA144A.bdf` has commands above
  its subcases, and it is not runnable.

- **A card with data on a line sbeam does not read is refused** (#63; pre-1.0 MINOR
  break). Handlers that read one line (or one continuation) used to drop any further line
  without a message. The dispatcher now refuses such a card, naming the line. Found this
  way by the 2026-11-16 audit:
  - `LOAD` reads every continuation; a 3-line LOAD used to lose its last components.
  - `PBAR` reads its third line: non-blank K1/K2 (shear factors) and I12 ≠ 0 are refused.
  - `PBUSH` reads its flag lines in any order: K is read, RCV ignored, and non-zero B,
    GE, M or T refused. `PBUSH 1 M 5.` used to give K1 = 5.
  - `AESURF` refuses `NOLDW` (field 9) and MSC's limits continuation.
  - `EIGRL` option lines (`NORM=MAX`) and MSC's two-line `MONPNT1` are refused.
  No repo deck changes.

- **Every card is read in NASTRAN's 10-field layout, whatever its input format** (#64;
  pre-1.0 MINOR break). A free-field line longer than 10 fields used to keep all its
  tokens on one line, so handlers read past field 9 and put values in the wrong place:
  `CONM2,1,2,,10.,0.,0.,0.,,1.,0.,2.,0.,0.,3.` gave I21 = 1, I31 = 2 where NASTRAN reads
  I11 = 1, I22 = 2, I33 = 3, and `CBAR,...,,56,56` lost its pin flags. The data now runs on
  into automatic continuations 8 fields at a time (QRG p.1049–1051).
  - Large-field cards (`GRID*`, `*` continuations, fixed or free) are read.
  - A field-10 continuation marker (`+L1`, `+`, `*`) on a free-field line is accepted
    for every card; it used to fail with `could not convert '+L1'`.
  - **CONM2 refuses a non-blank field 9.** sbeam used to read I11 there; NASTRAN leaves
    it blank, so `CONM2, 1, 2, 0, m, x1, x2, x3, I11` must become
    `CONM2, 1, 2, 0, m, x1, x2, x3, , I11`. Two repo decks and the card-reference example
    are converted; `v9_conm2_offset_bending.bdf`, which relied on the misread, is
    rewritten so its numbers do not change.
  - A continuation line with no card before it, and a card that switches from large to
    small field mid-row, are refused.
  - TRIMVAR LB/UB and DIVERG NROOT take their defaults when the field is blank. Fixed
    field used to give TRIMVAR LB = UB = 0.0, pinning the variable (part of #77).

- **Unknown bulk-data cards refuse the deck instead of being skipped** (#55; pre-1.0 MINOR
  break). An unknown keyword used to be skipped with a `UserWarning`, so a typo (`FROCE`)
  silently dropped a load, and MSC's `DMI,W2GJ` silently dropped HA144A's 0.1° wing
  incidence. Any keyword that is not implemented now refuses the deck in one
  `ValueError`, which lists every offending card and suggests the nearest supported
  keyword (`FROCE x1 (did you mean FORCE?)`). Only listing-only cards (`ECHOON`,
  `ECHOOFF`) are still ignored with a warning, as are PARAMs sbeam does not read.
  - `DMI`, `DMIG`, `DMIAX`, `DMIJ`, `DMIJI`, `DMIK` and `TABDMP1` are listed as
    unsupported. The DMI message points to the native `W2GJ`/`WKK` cards.
  - `PARAM,AUNITS` ≠ 1 is refused like `WTMASS`: MSC reads TRIM URDD* in g with it, and
    sbeam would have trimmed at 1 model-unit/s².
  - `PARAM,COUPMASS` ≤ 0 is refused: it asks for lumped mass, and sbeam always uses
    consistent mass. `COUPMASS > 0` is accepted.
  
  Every repo deck that parsed before still parses. Decks with vendor or tool-specific
  cards must drop them.

### Added
- **MSC's multiple mass combination is read: `BEGIN MASSID` sections, the bulk `MASSSET`
  and the case-control `MASSSET`** (#102). MSC builds a mass case as `M_ID = S0 · Σ
  Si·M_IDi` from the base model (ID 0) and incremental sections `BEGIN MASSID=n` (QRG
  2024.1 PDF p.286–287, p.482, p.2018). sbeam refused all three; its own mass case is the
  sbeam-only MASSCASE, whose overlay CONM2s another NASTRAN would put in the base mass. Now
  a section's CONM2s are increments that enter only the combinations naming them, scaled by
  S0·Si, and `MASSSET = n` selects a combination per subcase. sbeam reads CONM2 in a section
  and refuses any other card (MSC also takes element and material changes, and ignores
  grids and parameters there). MASSCASE is unchanged and stays for DELETE/REPLACE; IDs of
  the two must differ, and each selector must name its own kind of card. New sample
  `ha144a_mass_combination_sweep.bdf` reproduces the MASSCASE sweep bit for bit and adds an
  S0 = 2.0 combination checked by hand. pyNastran 1.4.1 reads the sections with its
  `use_new_deck_parser` switch (now set in the compat job) and agrees on every increment
  CONM2 and selector; it stores the bulk MASSSET unread, so S0/Si/IDi have no independent
  reader. An old sbeam-layout `MASSSET, SID, LABEL, SCALE` is refused naming MASSCASE.
  Gates `tests/aero/test_mass_combination.py`.
- **CI cross-parses every repo deck with pyNastran** (#83). A new `compat` job reads the
  exact bulk lines sbeam parses with pyNastran 1.4.1 (an independent MSC-format reader,
  BSD-3, test-only) and requires every field both read to agree, every field sbeam does
  not read (CBAR offsets, PBAR I12/K1/K2, RBAR CMA/CMB, PBUSH B/GE …) to hold NASTRAN's
  default, and every card pyNastran rejects to be a listed sbeam extension with its issue.
  Open disagreements are listed with their issues and fail when fixed (strict xfail /
  stale-entry check). Own lockfile `requirements-compat.txt`, since pyNastran needs
  numpy < 2. Ten sample decks had SET1/AELIST lists that NASTRAN would read with blank
  fields mid-list (a long free-field line followed by a continuation); they are reflowed
  into full rows, with the same lists.

### Documentation
- Mission re-stated and the milestone map re-cut (#99): sbeam is a NASTRAN/ZAERO-format beam
  aeroelastic solver that exports a modal model (OP4 + Universal 55, for sgear) and GAFs for
  flutter, solved externally in Flaps (`Sean074/flaps_env`); SOL 145 dropped from #14; v0.4.0
  re-described as *faithful NASTRAN input*, new v0.4.1 (viewer + modal export #100), v0.5.0
  DLM + GAF export gated through Flaps; #101, #102 filed. `00_backlog.md`, `CLAUDE.md`.
- **Draft scope for the v0.4.0 GUI work** (#11, not agreed):
  `docs/30_future/designs/v040_gui_scope.md` — four decisions to make, a survey of what
  the viewer can author, run and review against the solver's capabilities, the boundary
  debt to clear first, and twelve proposed child issues in order. Written from a code
  survey, not a hand walk. One defect found by the survey is filed as #98 (the viewer
  drops the GUSTLF selector on case-control export).
- **NASTRAN rules cited from the COSMIC manual; the no-copy rule's reason recorded** (#61).
  The RBE3 deviation table and the element-ID paragraph in the card reference now cite
  the COSMIC NASTRAN User's Manual (NASTRAN-93 `um/BULK.TXT`), in place of rules stated
  from memory. Chained rigid elements are allowed there, and double dependency is not.
  Element IDs are documented as unique across all elements, which sbeam does not enforce
  (MSC's HA144A shares a CBAR/CONM2 EID). `02_parked.md` records why COSMIC code is
  never copied (licence, benchmark independence) and cites `crspls.f` as the theory
  source for the parked RBE3 kinematics.

### Changed
- **Bulk-data parser split into a dispatch table and family modules** (#48; no behaviour
  change). `parse_bulk_data` (McCabe complexity 212, in a 2,161-line module) is now a
  ~20-line loop over one card iterator, which replaces ~20 copies of the
  continuation-collecting loop. It dispatches through per-family handler tables
  (`bulk_structural`, `bulk_aero`, `bulk_trim`), then runs the cross-card checks in
  `bulk_xref`. A new card is now one handler plus one table entry. The public entry points
  (`parse_bdf`, `parse_bulk_file`, `parse_bulk_data`) are unchanged. Internal moves:
  `expand_int_list_with_thru` and the field helpers (`to_float`, …) are now in
  `sbeam.parser.bulk_fields`, and the supported keyword set is `bdf_reader.HANDLED_CARDS`.
  Every sample and integration deck (61) parses to an identical `BulkData`, with identical
  errors and warnings, before and after.

### Fixed
- **A WKK card no longer switches off every AECORR WT2 card** (#96). The operator was built
  with `if WKK … elif WT2`, so a WKK on any surface, even a unit weight on the wing, left the
  tail's WT2 calibration unapplied without a message (the viewer warned; the solver and the
  `sbeam` command did not). Both corrections act after the solve since #71, so they now
  combine across surfaces: `diag(w)·diag(r)·AJJ⁻¹`. A surface carrying both is refused,
  naming the two cards, and so is a second WT2 card on one surface, which used to overwrite
  the first. Decks with one kind of correction are bit-identical. Gates in
  `tests/aero/test_corrections.py::TestWkkAndWt2Together` (the issue's probe, bit-exact).
- **A two-grid CBUSH between separated grids no longer resists rigid-body rotation** (#97).
  The element acted on the relative grid motions with no arm to the spring, so a PBUSH with
  K2, K3, K5 or K6 between grids 2 apart gave ∓4.0e6 at Ty for a rigid rotation of 1 rad,
  and a free-free model with such a spring (an engine mount, a pylon attachment) lost
  rigid-body modes. MSC places the spring at P = GA + S·(GB − GA) and joins it to the grids
  by rigid links (QRG 2024.1 PDF p.1378 field S, p.1380 Figure 9-20, p.1381 remark 11); sbeam now does the
  same, and **reads `S`** where it was refused. Force recovery follows. Coincident and
  grounded springs are bit-identical; K1/K4-only springs along GA–GB give the same answer;
  every sample deck is unchanged. `OCID` (the S1–S3 offset) is still refused. Gates
  `tests/assembly/test_cbush_rigid_link.py`: hand-derived 12×12, the six rigid motions for
  any K, S and axes, and a free-free two-mass SOL 103 model with six rigid modes and the
  closed-form elastic frequencies.
- **Run-to-run reproducibility of the flagship SOL 144 outputs is gated** (#49). The
  ~1e-10 noise seen on 2026-10-24 in the zero-level monitor components of the gust deck
  does not reproduce at this commit, nor at the commit where it was found (`6882c1f`):
  two runs of the gust and MLOADS decks write identical f06, CSV and load-BDF files on
  Apple Accelerate and on OpenBLAS (numpy 1.26.4), threaded and single-threaded, and across
  `PYTHONHASHSEED` values. No thread pin or print floor is added without a cause. New gate
  `tests/integration/test_run_reproducibility.py` runs each deck in two processes with
  different hash seeds and requires byte-identical output apart from the DATE line, so
  CI's Linux/OpenBLAS job catches the noise if it returns.
- **The viewer no longer drops the GUSTLF selector** (#98). The case-control export and
  the subcase editor wrote a fixed list of selectors that did not include `GUSTLF`, so
  `cessna210_flagship_gust.bdf` came back from the viewer with no driver on any of its
  subcases and no message. The selector is now carried through, with a `GUSTLF SID`
  picker beside `MASSCASE SID`, a line in the analysis summary, and the gust load
  condition (n, Δn, URDD3) on the SOL 144 results page. Gates: the export round-trips a
  subcase built from every `SubcaseControl` field, so a selector added to the parser
  later cannot be dropped the same way, and round-trips every repo driver deck.
- **SOL 144 f06 labels that misled a comparison with MSC** (#82). Checked against MSC's
  own HA144A listing (AAUG 2023.1 PDF p.233–237):
  - **Coefficient frame.** sbeam prints coefficients in basic axes; MSC prints the AEROS
    reference frame, so on HA144A CZα is +5.070976 in sbeam and −5.070975 in MSC. The
    header said just "CZ". The STABILITY DERIVATIVES block now states the frame and
    prints MSC's "TRANSFORMATION FROM BASIC TO REFERENCE COORDINATES". No number moves.
  - **URDD rows were per unit basic acceleration**, while the trim variable of that name
    is a reference-frame component. They are now per unit of the label: restrained URDD3
    on HA144A is CZ −1.0097e-4, CMY +7.691e-5 (was +/−; MSC −9.804e-5, +7.362e-5).
    A deck with no RCSID is unchanged.
  - **Hinge moments.** The per-variable rows were rigid and the "TOTAL (TRIM)" row
    elastic, in one column. The derivative block now has RIGID and RESTRAINED columns
    (new: `Sol144TrimResult.hinge_moments_restrained`), and the trimmed moment moves to
    its own CONTROL SURFACE POSITION AND HINGE MOMENT block. HA144A: restrained/rigid
    ratios within 1e-3 of MSC's, trimmed ELEV moment 5083.0 against 2 × 2544.685.
  - **AEROF/APRES `BOX ID`** was a running index 1..N; it is the NASTRAN box ID (1000,
    1001 …), as in MSC's force listing (new: `Sol144TrimResult.box_ids`).
  Found by the 2026-11-16 audit (O1–O4).
- **A deck with more than one CAERO1 interference group is refused** (#76). MSC:
  "aerodynamic elements with different IGIDs are uncoupled" (QRG 2024.1 PDF p.1343; AAUG
  2023.1 p.122). sbeam parsed IGID and never read it, so panels in different groups still
  interfered and the result differed from MSC's with no message. All CAERO1 cards must
  now share one IGID. Uncoupling the AIC blocks was the alternative; nothing consumes it
  (rule 5). No repo deck uses two groups. Found by the 2026-11-16 audit (M6, A6).
- **SPLINE2 `USAGE = FORCE` / `DISP` and out-of-range `DZ` / `DTOR` are refused** (#75).
  MSC: a FORCE or DISP spline is in only one of the force and displacement transforms
  (QRG 2024.1 PDF p.2848 remark 5, p.2850 remark 9). sbeam stored the word and solved
  every spline as BOTH, and accepted any other word (`XYZ`). `DZ < 0` and `DTOR ≤ 0`
  (p.2849: DZ ≥ 0.0, DTOR > 0.0) were replaced by 0.0 and 1.0 with a warning while the
  spline was built; they are refused at parse. A value in the blank field of the
  continuation is refused. No repo deck is affected. Honouring FORCE/DISP stays with
  #28. Found by the 2026-11-16 audit (M4, A5, A18).
- **PARAMs that change NASTRAN's answer are refused** (#69; completes the #55 sweep).
  `PARAM,INREL` (inertia relief, QRG 2024.1 PDF p.888), `G` (p.884), `W3`/`W4` (p.956) and
  `LMODES` (p.895) were skipped with the unknown-card warning and the run continued; any
  value but the NASTRAN default now refuses the deck, in bulk data and in case control.
  A deck relying on `INREL` ran constrained or singular in SOL 101. Listed output and
  solution-control PARAMs (`POST`, `PRTMAXIM`, `GRDPNT`, `AUTOSPC`, `MAXRATIO`, `BAILOUT`)
  are accepted with `BDF card 'PARAM,X' ignored (reason)`; any other PARAM keeps the
  unknown-card warning. No repo deck is refused. Found by the 2026-11-16 audit (S18).
- **Structural field rules are enforced** (#68; page numbers are QRG 2024.1 PDF pages).
  - **MAT1 blanks** (p.2020–2021 remark 2): a blank E, G or NU is computed from
    `E = 2(1+NU)G`; E and G both blank is refused; NU with one modulus blank sets both
    to 0.0. `MAT1,1,,4.e6,0.3` gave E = 0.0 where MSC computes 1.04e7. E ≤ 0, G ≤ 0 and
    NU outside (−1, 0.5) are refused. Repo decks: only the stored NU changes (now derived
    from E and G; nothing computes with it).
  - **RBAR CMA/CMB** (p.2692 remark 4): a partial dependent set (`CMB = 123`) was ignored
    and all six GB DOFs made dependent; it is refused.
  - **GRID PS, SUPORT C** must be unique digits 1–6 (p.1944, p.2870): `PS = 7` constrained
    T1 of the next grid and SUPORT `C = 0` indexed the previous grid's R3. A SUPORT pair
    after a blank pair was dropped and is refused.
  - **SPC D ≠ 0** is refused at parse; SOL 144 and MLOADS took it as zero silently.
  - **LOAD**: a repeated Li was summed twice (p.2008 remark 2, "must be unique"); a pair
    with only S or only L was skipped. **GRAV** sharing a SID with FORCE or MOMENT was
    summed (p.1941 remark 3 forbids it). All refused.
  Found by the 2026-11-16 audit (S8, S9, S10, S11, S20, P3, P14).
- **CBAR is read by MSC's field rules: offsets refused, OFFT validated, G0 decided by
  field 6, PID defaults to EID** (#67; QRG 2024.1 PDF p.1360–1363). (1) The offsets
  W1A–W3B on the continuation were dropped without a message; any non-zero offset is now
  refused. (2) OFFT accepted any text; it must be one of MSC's eight codes, and `B..`
  (orientation in basic) is honoured on a grid with a CD. (3) "If an integer is specified
  in field 6, then G0 is used" (p.1362): `CBAR 1 1 1 2 13 0 0` was read as the vector
  (13, 0, 0) and is now refused as the unsupported G0 form; so is the integer vector
  `0, 1, 0`, which sbeam accepted — **write vector components as reals.** (4) A blank PID
  failed with `int('')`; it now defaults to the EID on CBAR and CROD (p.1360, p.1522).
  No repo deck is affected. Found by the 2026-11-16 audit (S2, S17, P2, P7, N1).
- **A GRID CD that would change the answer is refused** (#65). MSC: CD is the frame "in
  which the displacements, degrees-of-freedom, constraints, and solution vectors are
  defined at the grid point" (QRG 2024.1 PDF p.1944). sbeam uses CD only to rotate the
  printed results and applied everything else along the basic axes, so `SPC1,1,1,2` on a
  grid with a rotated CD constrained basic T1 where NASTRAN constrains CD-x, with no
  message. A grid with CD ≠ 0 is now refused when a card names a direction at it: a
  partial component set on GRID PS, SPC, SPC1, SUPORT, RBE2, RBAR or RBE3; a CBAR
  orientation vector at GA (QRG p.1360); any CBUSH (p.1378). Whole triads (`123`, `456`,
  `123456`) mean the same in every frame and stay accepted, as do FORCE, MOMENT and CONM2
  (own CID) and rods, so CD as an output frame keeps working (V-CS3, the SPCFORCE frame
  gate). The issue proposed refusing every CD ≠ 0; this narrower rule refuses exactly the
  cases where sbeam and NASTRAN would solve different models. No repo deck is refused.
  Found by the 2026-11-16 audit (S1).
- **TRIMVAR, TRIMOBJ and TRIMCON are checked and acted on, or refused** (#77). The solver
  skipped any of these cards whose label was not a free trim variable, so a misspelt
  label, and the card reference's own `CL` / `CM` examples, dropped the bound, weight or
  constraint with no message. Now: every label must be an AESTAT or AESURF label;
  TRIMVAR needs `LB < UB` and one card per label; a TRIMOBJ needs at least one pair,
  no repeated label and weights ≥ 0. **Every trim is checked against the TRIMVAR bounds
  and the TRIMCON set**, not only an over-determined one with redundancy to spend: a
  determined trim or a prescribed value outside a limit refuses the run. A TRIMOBJ whose
  weighted labels leave the redundancy undetermined is refused; it used to fall back to
  unit weights on every free variable. TRIMCON cards under more than one SID are refused:
  no command selects a set, and cards of every SID were applied to every trim. The blank
  `LB`/`UB` defect in fixed-field (bounds read as 0.0, pinning the variable) was fixed
  with #64 and is now gated. The docs no longer call this ZAERO's formulation: ZAERO's
  TRIMVAR is `IDVAR LABEL LOWER UPPER …` (ZUM 9.2 PDF p.511) and its objective is built
  from TRIMFNC functions; the layout decision is #87. No repo deck uses these cards; no
  shipped number changes. Found by the 2026-11-16 audit (P6, A11, A12, M10).
- **SPLINE2 projects its axis into the panel plane, as MSC does; a dihedral wing splined
  with CID 0 no longer loses its side force** (#74). MSC: "The spline axis for panels is
  the projection of the y-axis of coordinate system CID, projected onto the plane of the
  panel" (QRG 2024.1 PDF p.2849, SPLINE2 remark 2). sbeam took the CID z-axis as the
  deflection and force direction, so `sample/val_dihedral_trim.bdf` with CID 0 (legal in
  MSC) transferred Fz only: 100 % of each semi-span's side force was dropped with no
  message. The deflection direction is now the panel normal, the axis is CID y projected
  into the panel, and the CID x- and z-axes are not read. A y-axis normal to the panel is
  refused. **Numbers that move:** decks whose CID z was already the panel normal are
  unchanged (HA144A family, lateral, thrust, dihedral sample). The flagship wing's CIDs
  991/992 had z 0.024° off the panel normal, which put a chordwise force of 4.2e-4 × Fz
  on the wing; its operators move by 4.2e-4, 1g ELEV −0.06792834 → −0.06796414 rad,
  ANGLEA 0.04174227 → 0.04174605 rad, Q-DIV 5.373047E+04 → 5.373092E+04, and the
  wing-root monitor FX 1.48 N → 0. The MLOADS deck's absolute elevator table is re-baked
  to the new trim. Invariant gate: on every repo deck each rigid-body motion moves every
  SPLINE2 box along its own normal. Design note
  `docs/30_future/designs/spline2_panel_plane.md`. Found by the 2026-11-16 audit (M3, A15).
- **A rotated AEROS ACSID is refused; documented "must be" rules are enforced** (#58).
  sbeam takes the freestream along basic +x and never reads ACSID, so **a deck whose
  ACSID was rotated relative to basic ran with the flow in the wrong direction**. ACSID
  must now be 0 or a CORD2R with axes parallel to basic. Any origin is accepted, so
  HA144A's `AEROS, 1, 100` (basic moved to x = 12.5) still runs, and gives results
  identical to ACSID = 0. The card reference said RCSID "must be 0"; it now describes
  what RCSID does. A sweep of every documented "must be" rule found more that were not
  enforced, now refused:
  - a GRID SEID ≠ 0 was ignored, so the grid silently joined the residual structure;
  - the CBAR G0 orientation form (integer X1, X2/X3 blank) was read as the vector
    (G0, 0, 0);
  - a negative AEROS, TRIM or DIVERG Mach ran as |M|.
  
  The EIGRL text claimed V1/V2 bound the extraction and that ND or V2 was required;
  neither was true, and it now describes the behaviour (V1/V2 warn and are not applied,
  no ND returns all modes). Also found and filed as #62: NASTRAN-layout CBUSH cards lose
  their orientation.
- **Every rigid-element dependent DOF must have a valid source; offset RBE3s warn** (#60).
  Four cases were skipped without a word when building the rigid-element transform. **An
  RBE3 REFC DOF that no Ci covers was left unconstrained**, so the usual NASTRAN RBE3
  (`REFC=123456`, `Ci=123`) had free reference rotations. REFC weights summing to zero
  were skipped the same way. A DOF made dependent by two rigid elements kept only the
  last one's constraint. An RBE3 independent DOF that another element made dependent lost
  its share of the average. All four are now refused. An RBE3 with independent grids
  offset from REFGRID now warns, since sbeam applies no lever arm there and NASTRAN does.
  The two sample decks that used such an RBE3 now use an RBAR. `beam_vib1.bdf`'s spectrum
  changes from 1.0334 / 1.0334 / 11.80 / 11.80 / 37.28 Hz to 1.0168 / 1.0239 / 9.1735 /
  9.5743 / 20.861 Hz, now including the offset mass's torsional inertia; it equals the
  same mass placed at the tip with CONM2 X2 = 1.0. `simple_beam.bdf`'s results at grids
  1–6 are unchanged. Full NASTRAN RBE3 kinematics is parked.
- **RBE3 is read strictly by field type, and nothing is skipped** (#59). The handler
  guessed where weight groups started and skipped any field it could not read as an
  integer. A typo grid vanished, a `UM` section became independent grids, and REFC/Ci
  were never checked as DOF strings, so **a REFC digit `7` silently constrained DOF 1 of
  the next grid in the index**. Groups are now read as in NASTRAN (a real WT, a DOF
  string C, at least one grid), and a field that fits nowhere refuses the card. `UM` is
  refused as not supported. `ALPHA`/`TREF` are ignored with a warning, since sbeam has no
  thermal loads. Note: an integer weight after a group's grids still reads as a grid
  ID, as it does in NASTRAN; the card reference says to write every WT as a real.
  Found in the same sweep: a non-integer CBUSH CID (`A`, `1.5`) was swallowed and read
  as 0; it is now refused.
- **Duplicate PLOTEL, RBE2, RBE3, CONM2 and EIGRL IDs are refused** (#57). These five
  cards had no duplicate check, so a second card with the same ID silently replaced the
  first. **A reused CONM2 EID dropped a mass without a word**, and a reused RBE2 EID
  untied the first card's dependent grids. Each now raises `Duplicate <CARD> EID/SID n`,
  like every other ID-keyed card. ID spaces are unchanged: CONM2 may still share an EID
  with a CBAR, as MSC's HA144A does, and rigid elements and PLOTEL keep their own spaces.
  A new invariant gate reads every ID-keyed card type twice and expects a refusal, so a
  new card type cannot skip the check. The TRIMOBJ example in the card reference did not
  parse (its continuation line had no comma after the `+`) and is corrected.
- **Bulk data is order-independent, and every reference between cards is checked** (#51).
  - **Card order.** A deck that defined an element before its GRIDs, property or material
    failed at parse (e.g. `sample/HA144A.bdf`: `CBAR 101: property PID=100 not found`).
    NASTRAN bulk data has no such rule. Cards are now read first and cross-referenced once
    all are read (`parser/bulk_xref.py`), so any order parses.
  - **One-sided uniqueness checks.** Three were enforced by only one of the two cards
    involved: CBUSH did not join the shared element-ID check, PAERO1 did not check
    PSTRIP, and MONPNT1/MONPNT3 did not check MONSECT. A clash was therefore caught in one
    card order only. All three are now checked both ways, and MONPNT1 against MONPNT3 too.
  - **Silent drops.** Several references were never checked. **A FORCE, MOMENT or CONM2 on
    an undefined grid was dropped and the run completed** without that load or mass (a
    SOL 101 deck with its only FORCE on a missing grid wrote all-zero displacements).
    SPC/SPC1/SUPORT/RBE3 grids were also unchecked, as were GRID CD, CORD2R RID, unused
    PBAR/PROD MIDs, CONM2/FORCE/MOMENT/CAERO1/SPLINE2/ATTACH/AEROS frames and SPLINE0/ATTACH
    targets. A `WKK` or `AECORR` on an unknown CAERO1 was silently not applied. Every one
    now refuses the deck at parse with the card, field and missing ID. The table is in
    `02_card_reference.md`, Format Rules.
  - **Effect on existing decks.** A deck with several faults may now report a different
    error first. No shipped deck is affected: all 61 parse to an identical `BulkData`,
    except HA144A, which now gets past the card-order error and stops at its
    weight-unit `PARAM,WTMASS` (#39).
- **Release checklist §5 pointed at a removed CLAUDE.md card table** (#56). The item now
  confirms new cards in `02_card_reference.md` and solver types in `00_program_overview.md`,
  the single sources.

---

## [0.3.0] — 2026-10-25

Milestone v0.3.0, **solver capability mature**. SOL 144 + MLOADS engineering-complete including
lateral, with thrust in trim, stable documented output schemas, the CBAR and rod element defects
closed, and the solver/viewer import boundary enforced. Deferred at the cut: #7 (Trefftz CDi)
to v0.5.0, #29 (tail-gust posing) to v0.7.0, #51 (parser card order) to v0.4.0.

### Breaking changes
- **Monitor and section-cut CSVs gain an `applied` block** (#6; pre-1.0 MINOR break per
  `08_release_process.md` §1, same release as the #31 stabilisation so no released consumer
  breaks). `monitor_loads.csv` gains `Fz_applied` after `Fz_react`; `section_loads.csv` (and,
  through the shared block, `maneuver_section_loads.csv`) gains `c1_applied … c6_applied`
  after the `_react` block; `maneuver_monitor_loads.csv` carries `Fz_applied` through the
  shared monitor columns. The new columns are `0.0` on every subcase without a `LOAD`, so all
  existing numbers are unchanged. Contract: `10_export_schemas.md` §3.
- **Exported CSV identity block aligned and `massset` made an integer** (#31; pre-1.0 MINOR
  break per `08_release_process.md` §1). Every CSV now starts `case, [mloads,] massset,
  mass_case`: the four transient (MLOADS) files gain the `mass_case` column after `massset`,
  and `massset` is written as `0` for a baseline subcase instead of an empty cell, so the
  column keeps one dtype across a baseline run and a MASSSET sweep (it flipped between
  `float64`-NaN and `int64` before). The three load BDFs (`aero_loads`, `maneuver_loads`,
  `maneuver_qs_loads`) always carry a fourth comment line `$ MASSSET=<sid> (<label>)`
  (`MASSSET=0 (BASELINE)` for baseline; `maneuver_qs_loads.bdf` had no mass-case line at
  all). Numbers are unchanged. Contract: new `docs/10_standard/10_export_schemas.md`.
- **CBAR force and stress output moved to the NASTRAN/MSC layout** (DEF-M18, #21; pre-1.0
  MINOR break per `08_release_process.md` §1). f06 `FORCES IN BAR ELEMENTS` now carries the
  two-line MSC header and order `BEND-MOMENT END-A/END-B (PLANE 1, PLANE 2) | SHEAR (PLANE 1,
  PLANE 2) | AXIAL FORCE | TORQUE`, with every value a +x-face internal resultant and the
  NASTRAN plane signs `M1 = +Mz`, `M2 = −My` (both positive when they compress the +y/+z
  fibres). `STRESSES IN BAR ELEMENTS` is the two-row-per-element MSC block: **bending-only**
  `SA1–SA4`/`SB1–SB4` at C, D, E, F (all four always printed, (0, 0) points as 0.0), `AXIAL`,
  and `SA/SB-MAX/MIN = AXIAL + max/min(bending)`; the old single-row `SA(END-A)/SB(END-B)`
  **total**-stress table is gone. `BarForce` fields are renamed, not redefined:
  `m1_a, m2_a, m1_b, m2_b, v1, v2, axial, torque` (was `bm1_a`…`shear1`…, where `bm1_a` was
  the raw nodal **My**, i.e. MSC plane 2, and end-A moments were on the opposite face from
  end B). `BarStress` is `sa1–sa4, sb1–sb4, axial, sa_max, sa_min, sb_max, sb_min` (was
  `sa, sa_d, …` totals). Viewer force/stress tables follow the same columns. An
  MSC-trained f06 reader can now be used unchanged; one that was mapped onto the old sbeam
  columns must be retired.

### Added
- **Symmetry invariant gate** (#53, Tier S, gates only).
  `tests/integration/test_symmetry_invariants.py` covers every mirror-symmetric SOL 144
  sample and every symmetric subcase, MLOADS transients included. Each must have zero lateral
  net-load resultant (so nothing for a lateral pin or SUPORT to react), mirror-equal box
  forces, displacements and net nodal loads, zero off-axis derivatives, and antisymmetric free
  labels that solve to zero. Symmetry is detected from the deck (grids, CAERO1 surfaces paired
  before boxes, elements, CONM2s per mass case). Labels are classified by the parity of their
  D_jx column, so new decks and surfaces are gated with no edits, and a pinned
  `EXPECTED_SYMMETRIC` set fails loudly if detection drifts. Run against the pre-#52 tree it
  fails on all seven flagship runs; a permanent test restores the old uniform WT2 reference and
  asserts the gate fires. Tolerance 1e-9 relative (fixed code ≤ 1e-13). About 6 s.
- **Applied structural load in the SOL 144 trim RHS — thrust and engine torque in a trim**
  (#6, Tier L; design note `docs/30_future/designs/thrust_in_trim_applied_load.md`, agreed
  2026-10-24). A `TRIM` subcase may select a `LOAD` set (`FORCE`/`MOMENT`, or a `LOAD`
  combination of them): `assemble_load_vector` adds it to the trim RHS beside the aerodynamic
  and inertial loads, un-scaled by `q`, and the existing Schur reduction carries both its rigid
  moment about the reference and its elastic aero coupling. Which free label balances it
  follows from the trim card alone — with `SUPORT 135` and `URDD1` free the thrust accelerates
  the aircraft (`m·URDD1 = T + Fx_aero`) and the pitch trim sees the thrust moment about the
  CG; with `SUPORT 35` the x-component is reacted at the SPC and the pitch trim sees the moment
  about that point. `net_loads` = aero + inertial + applied (so `maneuver_closure` is the full
  net load and `maneuver_loads.bdf` carries it, header naming the `LOAD` set); new f06 block
  `APPLIED STRUCTURAL LOAD (LOAD=<sid>)` with the six-component resultant about the reference;
  `MonitorLoad.applied` / `SectionCutStation.applied` columns (f06 source line `+ APPLIED`,
  viewer contribution "Applied") present only when the subcase selected a `LOAD`, so every
  shipped f06 is byte-identical. `Sol144TrimResult.applied_loads`, `.load_sid`. The DEF-M4
  refusal of `TRIM` + `LOAD` is retired; `GRAV` in a trim `LOAD` set is refused (gravity enters
  through `URDD3`). **Propeller handedness decided** (charter §10): clockwise seen from behind
  ⇒ torque reaction `+Mx` basic (roll toward port), swirl downwash on the starboard side. New
  deck `sample/val_thrust_trim.bdf` (V-THR: wing + tail + elevator, engine grid on an `RBAR`
  pylon 0.5 below the nose, surge free) and `SUBCASE 3` of `sample/val_lateral_aileron_rudder.bdf`
  (engine-torque `MOMENT`, `AIL = −2.01°`). Gates `tests/aero/test_thrust_trim.py` (Schur
  identity 1e-10, rigid 2×2 closed form 1e-6 on a stiffened copy for both recipes, linearity,
  closure/surge, nose section cut and every-grid MONPNT3, derivatives untouched, refusals,
  CLI) and `tests/aero/test_lateral_cases.py` G8 (torque trim = 2×2 restrained solve, `AIL < 0`).
  Docs: `05c` "Applied structural load in a trim", charter §9/§10, card reference
  (`FORCE`/`MOMENT`/`LOAD`/`GRAV`/`SUPORT`/`TRIM`/`MONPNT3`), export schemas, overview
  (limitations, VAL2), theory `01` §7.3 and `02` §7.2 rewritten.
- **Lateral trim cases: aileron pair + rudder validation deck, conventions and gates**
  (#10, Tier L; design note `docs/30_future/designs/lateral_cases_aileron_rudder.md`,
  closes the v0.3.0 "including lateral" promise with #8/#9). New
  `sample/val_lateral_aileron_rudder.bdf` — the AR 8 reference wing plus a vertical fin on a
  stiff spine, an aileron pair as one `AESURF` (`CID1` starboard / `CID2` port, both hinge
  +y outboard), a rudder (hinge +y **down**, so positive = TE-port = +Fy), `SUPORT 46`,
  monitors and a section cut, and two determined trims: steady roll (`ROLL` prescribed,
  `AIL`/`RUD` free) and steady sideslip (`SIDES` prescribed). Gates V-LAT2
  (`tests/aero/test_lateral_cases.py`): rudder `CY_δr > 0`, `CMZ_δr > 0`, `CMZ/CY` = the
  force-centroid arm (1e-10), `CY_δr/CY_β,fin` within ±15 % of the thin-airfoil flap factor
  τ(0.25) = 0.609 (measured 1.05 τ); aileron `C_lδa` in the strip-theory band [0.6, 1.0]
  (measured 0.66) and the pair hinge moment = 2 × one half; both trims equal the 2×2 solve
  of the solver's restrained derivative table (1e-8), `AIL < 0` for `ROLL > 0`, `RUD < 0`
  for `SIDES > 0`; lateral monitors non-zero; CLI writes f06 + both CSVs. **Rudder
  convention (charter §6):** positive = TE-port = nose-port = `+CMZ` basic (textbook δr);
  the authoring consequence is a *downward* hinge +y — the issue's "+y up" candidate gives
  the mirror. Docs: charter §5 lateral recipes + §6 rudder, `05c` "Lateral trim cases"
  subsection and corrected recipes paragraph (V-C5 never gated them), overview VAL2 row,
  card reference examples, backlog decision map.
- **First-analysis tutorial** (#46). `docs/20_theory/03_first_analysis_tutorial.md` takes a
  new user from an empty folder to a plotted SOL 101 result in ten minutes: a six-grid steel
  cantilever typed in by hand with every card explained, one CLI run, the four f06 blocks
  read line by line against the closed-form tip deflection, root reaction and root stress
  (all three reproduced to the printed digit), the deflected shape in the viewer and from a
  short Python script through the public API, and where to go next (SOL 103 variant with
  its expected first frequency, the Cessna 210 tutorial). Linked from the README above the
  guide index and first in the `00_INDEX.md` theory table. Gate
  `tests/docs/test_first_analysis_tutorial.py` lifts the deck and the script out of the page,
  runs them and asserts every quoted number, the modal frequency and every relative link.
  README on the way: `PLOAD1` limitation text updated to the #45 refusal, supported-card
  table gains `CROD`/`CONROD`/`PROD`, `MASSSET`, `CHORDCP`, `GUSTLF`, `MONSECT`.
- **Python API guide** (#47). `docs/10_standard/11_python_api.md` names the public
  programmatic entry points by layer — parse (`parse_bdf`, `parse_bulk_file`, …), model
  queries (`compute_gpwg`, `resolve_mass_case`, `build_grid_index`), run (`run_sol101`,
  `run_sol103`, `build_aero_model`, `AeroCache`, `run_sol144_trim`, `run_sol144_diverg`,
  `run_maneuver_qs`, `run_maneuver_modal`, `ManeuverBasisCache`), the result dataclasses
  and their key fields, and the f06/CSV/BDF writers — with the DOF-layout rule, the
  error contract, the CLI's SOL 144 build-once orchestration as a runnable example, and
  an explicit rule that everything else under `sbeam/` is internal (no stability promise;
  a listed name or field changing is a CHANGELOG breaking change). Gate
  `tests/docs/test_python_api_guide.py`: every import in the guide resolves, every name
  the CLI imports is in the guide, every listed result field exists, both examples run.
  Pointers from `00_INDEX.md`, `00_program_overview.md` (Entry Points), `01_beam_model.md`
  and `CLAUDE.md`.
- **Export schema guide and gates** (#31). `docs/10_standard/10_export_schemas.md` is the
  authoritative contract for the six CSVs and three load BDFs (headers, types, `massset`
  sentinel, row ordering, BDF comment header, a reserved element-force CSV schema for #36);
  `tests/results/test_export_schema.py` asserts every header constant, every written first
  line, the identity block, the integer `massset` in baseline and MASSSET runs, the BDF
  `$ MASSSET=` line, and that every column is named in the guide. `08_release_process.md`
  §1 names the export schemas beside the f06 format; `ManeuverResult` gains
  `massset_label`; the CLI output table lists `section_loads.csv`.
- **`CROD` / `PROD` / `CONROD` rod element and a minimal line-element interface** (#38,
  Tier L; design note `docs/30_future/designs/rod_element_crod.md`). Axial `EA/L` + torsion
  `GJ/L` along GA→GB, no orientation vector, consistent translational mass with no
  torsional inertia (MSC/NASTRAN-95 rod convention), `CONROD` held natively behind a
  `rod_section` accessor. New `sbeam/assembly/elements.py` registry (`iter_line_elements`,
  `line_element`, mass helpers) now drives stiffness/mass assembly and GPWG, and
  `sbeam/solver/element_recovery.py::recover_line_elements` replaces the four per-solver
  CBAR recovery loops (SOL 101, SOL 144 trim/static, MLOADS); rodless decks are
  bit-identical. Results gain `rod_forces`/`rod_stresses` (`RodForce`, `RodStress`); the
  f06 prints NASTRAN `FORCES / STRESSES IN ROD ELEMENTS` blocks for `( C R O D )` and
  `( C O N R O D )` after the CBAR blocks (`AXIAL FORCE`, `TORQUE`; `AXIAL STRESS = P/A`,
  `TORSIONAL STRESS = T·C/J`). Viewer: dashed rod traces, rod table, "Rod Forces" tab and a
  pre-solve warning for rod-only grids with free rotations (no AUTOSPC); the half-span
  mirror tool unfolds rods. Element EIDs are now checked unique across CBAR/CROD/CONROD/
  CBUSH and PIDs across PBAR/PROD (the docs already claimed the CBAR check). Gates
  V24–V27 (δ = PL/EA, θ = TL/GJ; two-strut statics; CONM2-on-struts 2-DOF modes; CROD ≡
  CBAR `PA=PB=56`), NASTRAN-95 `srod1.f`/`srod2.f` term-by-term mapping, registry
  coverage, parser errors, and the new `sample/pylon_strut_engine.bdf` free-body gate.
  Rod CSV export is deferred to #31.
- **`MONPNT1`/`MONPNT3` on transient (MLOADS) maneuvers** (#2). The deck's monitor points
  are now evaluated at every output sample, not only on static trims:
  `ManeuverStep.monitor_loads`, an f06 `MONITOR POINT INTEGRATED LOADS ( SAMPLE n … )`
  block at the critical sample printing the per-source rows (`AERO`, `INERTIA (RIGID)`,
  `ELASTIC INERTIA`, `DAMPING`, `REACTION`) under `TOTAL`, a `MONITOR POINT ENVELOPE`
  block, `<stem>.maneuver_monitor_loads.csv` (the static `monitor_loads.csv` schema
  verbatim with sample/time identity columns and the full contribution split) and
  `<stem>.maneuver_monitor_envelope.csv`; viewer table, envelope and downloads.
  `MonitorLoad` gains `elastic_inertia` / `damping` columns (transient samples only).
  `monitor_points.py` is split into `prepare_monitor_points` + `evaluate_monitor_point`
  (static outputs byte-identical). Gates V-TMON1–3: held at trim equals the static
  monitor; an every-grid `MONPNT3` equals the sample closure and closes with the
  reaction; a monitor over the members outboard of a cut station equals the section-cut
  row column by column, and fails without the elastic column.
- **Quasi-static gust load cases (FAR/CS 23.341)** — the mandatory certification gust
  cases, delivered as ordinary balanced-maneuver trims with no DLM dependency (#1).
  - `sbeam_tools/cases/gust.py` — preprocessing tool, deliberately **outside** the
    solver package: it owns the ISA atmosphere, the 23.333(c) `U_de` altitude schedule
    and `ρ₀` in a declared unit system, reads `S`/`c̄`/`W`/rigid `CZ_α` out of the deck
    itself, and emits a runnable SOL 144 driver of `TRIM` + `GUSTLF` pairs.
  - `GUSTLF` card + `GUSTLF =` case-control command — a **provenance card**: only
    `TRIMID`, `N` and `G` reach the solution (`URDD3 = −N·G` through the existing
    `load_factor_to_urdd3`); `U_de`, `V_EAS`, `K_g`, `μ`, `a`, `ASRC` and altitude are
    recorded and echoed to a new f06 block, never entering an equation. This keeps the
    regulation's dimensional content out of a solver whose card fields are unit-neutral
    by charter (§7), and the f06 block states that sbeam does not compute the gust.
  - `sample/cessna210_flagship_gust.bdf` — generated 12-case deck (V_C/V_D × three mass
    cases × ±), showing gust cases exceeding the deck's 2.5 g maneuver condition.
  - 40 gates: S-GUST1–6a, V-GUST1–7, P-GUST1–6. The external anchor is the regulation's
    own Imperial constant — a consistent-units implementation must reproduce `498` to
    0.11 %, since `498 ≡ 2/(ρ₀·1.6878)`.
- **`sbeam_tools/` — the pre/post toolchain becomes a first-class half of the product**
  (#33). `sbeam_tools/{common,cases,report}` sits beside the solver: `common/` holds the
  unit systems, ISA atmosphere and deck reader; `cases/` holds case construction (the
  gust family, with the 23.337 maneuver points to follow in #4); `report/` is the
  placeholder for cross-run reduction (#5). `scripts/` is retired and the gust generator
  moved into it — output verified byte-identical, and its S-GUST gates pass with only an
  import-path change.
  - New console command **`sbeam-cases`** replaces `python scripts/gust_load_factor.py`.
  - **The toolchain now ships.** `pyproject.toml` packaged `sbeam*` only, so a built
    wheel contained no tools at all; `scripts/` worked purely because an editable
    install puts the repo root on `sys.path`.
  - **`streamlit` and `plotly` are no longer mandatory.** They were hard dependencies of
    every install, so a solver run in CI or a batch pipeline pulled in a web framework;
    they are now the `viewer` extra (`pip install sbeam[viewer]`).
  - **The boundary is enforced, not just documented** — `tests/tools/test_import_boundary.py`
    fails if anything under `sbeam/` imports `sbeam_tools`, `streamlit` or `plotly`.
    Relocation alone enforces nothing; Python imports across any boundary. `sbeam/viewer/`
    is the one declared exception until it relocates in v0.4.0 (#34), and a second gate
    fails if that exception list grows.
- `sbeam_tools/` is linted and type-checked in CI (ruff invocation and pyright `include`
  both widened), so the tools ship gated rather than untyped.
- **Aero-correction data ingestion moved out of the solver** (#32). `section_data.py` — the
  section-coefficient CSV schema, its validation, its degree↔radian conversions and the
  condition/Mach selection — is now `sbeam_tools/corrections/`, together with the
  `TOTAL`-block readers (`split_total_rows`, `parse_body_targets`) that had been sitting in
  `sbeam/aero/body_correction.py`. `mirror_halfspan` moved to `sbeam_tools/common/mirror.py`.
  The solver keeps the correction **solvers**, whose min-norm solve against the global AIC
  genuinely needs solver data.
  - This removed an **undeclared** charter §7 exception rather than declaring it: six
    unit-conversion sites and a degrees-based public API were inside the solver package.
  - `sbeam/` (outside the viewer) is now free of **pandas** as well as streamlit and
    plotly — nothing in the solver reads tabular data any more. All three are in the
    import gate.

### Fixed
- **CI green again on the release branch** (#54). Pinned pyright had failed every push since
  2026-10-21 (8 errors: unused loop variables, Optional narrowing defeated by `getattr`, a
  private cross-module import now `maneuver_qs.refuse_load_in_mloads`, two annotations), so
  pytest had not run in CI. The flagship body "no warnings" gate now counts UserWarnings only,
  so spurious BLAS FP flags no longer trip it. The CI runner is pinned to `ubuntu-24.04`:
  `ubuntu-latest` moved to 26.04, which has no Python 3.9, so the 3.9 job had failed at setup
  on the same pushes. Restoring 3.9 exposed one 3.9-incompatible `X | Y` annotation in
  `tests/solver/test_rod_recovery.py` (#38), now `Union`. No behaviour change.
- **`PARAM,WTMASS` other than 1.0 refuses the deck at parse** (#39, DEF-M22; PR #40). A
  weight-unit deck used to run with mass and `GRAV` loads wrong by a factor of g behind an
  unknown-card warning. Every other `PARAM` is still skipped with the `Unknown BDF card
  'PARAM,<name>' — skipped` warning (the PR had made them silent).
- **WT2 aero correction made a symmetric airplane asymmetric when it had a fin** (#52, Tier M).
  WT2 pressure matching calibrated every box against a normalwash of −1 on *every* box, which
  is a sideslip on a vertical surface. On `cessna210_flagship_bulk.bdf` the fin's reference
  side load induced an antisymmetric normalwash on the tailplane, so the corrected HTP at
  α = 3°, β = 0 carried 55 % more load to port than to starboard. The same bug produced a
  116 N·m rolling moment in the 1g trim, nonzero `CMX` derivatives from pure pitch inputs, and a
  −39 N side force on the cruciform's vertical body panel. Each surface is now calibrated on
  its own incidence axis (`corrections.wt2_reference_cp`: α for horizontal surfaces, β for
  y-normal ones), and `apply_wt2`, the operator assembly and both correction builders share
  that one helper. Decks with no vertical surface are unchanged bit-for-bit. Regenerated: the
  flagship W2GJ/AECORR block, both body overlays, the MLOADS `TABLED1 300` initial elevator,
  and `cessna210_flagship_gust.bdf`. The CSV `TOTAL` targets were re-derived from the
  corrected bare airplane (Cm_α −1.6087 + 0.20 → −1.4087; Cl_β −0.0367). Flagship numbers
  move: rigid CZ_α 5.3335 → 5.3079, Cm_α −1.692 → −1.609, 1g ELEV −3.78° → −3.89°.
  `test_pair_straddles_one_g` now uses the 8-character card-field tolerance it always needed.
- **`LOAD` in an `MLOADS` or `DIVERG`-only subcase was silently dropped** (#6, DEF-M4 class,
  found in review). The transient solvers rebuilt their initial-condition subcase without
  `load_sid` and the divergence sweep never read it, so a payload or thrust `LOAD` on such a
  subcase vanished without a word. Both now raise, naming the subcase and the SIDs
  (`maneuver_qs._refuse_load_in_mloads`, shared by the modal solver; `run_sol144_diverg`).
  Carry-through of a constant applied load into the transient is filed as #50.
- **DEF-M16 — AESURF `CID2`/`ALID2` were parsed, validated and written back, then ignored**
  (#9, Tier M; design note `docs/30_future/designs/lateral_cases_aileron_rudder.md`). The
  second hinge/AELIST pair — NASTRAN's mechanism for the opposite half of an antisymmetric
  aileron — loaded nothing in `build_djx` and produced no hinge moment, silently, and the
  viewer's AESURF form dropped the fields on re-save. Both halves are now consumed through
  one geometry owner, `aesurf_hinges` (each half rotates about its own CID +y through its
  own origin; the hinge moment is summed over halves and reported once per label); the
  form has CID2/ALID2 widgets; the parser requires CID2 and ALID2 together, both CIDs to
  exist in CORD2R, and no box in both halves. **Convention decided (charter §6):** an
  aileron pair is authored `CID1` = starboard, `CID2` = port, both hinge +y outboard;
  positive `AIL` = starboard TE-down / port TE-up = roll toward port = `+CMX` (textbook δa,
  ZAERO `ANTISYM` semantics). Gates `tests/aero/test_aesurf_pair.py`: pair ≡ two single-half
  labels box for box and in hinge moment, antisymmetric column, `CMX_δa > 0` with every other
  rigid coefficient zero on the planar wing (the first absolute lateral sign pinned), and the
  parser rules. No shipped deck uses the second pair, so no shipped number changes.
- **DEF-M15 — lateral rate scales had the wrong sign, and the rate columns were planar-wing
  shortcuts** (#8, Tier M; design note `docs/30_future/designs/lateral_cases_aileron_rudder.md`).
  `rigid_rate_scales` mapped sway/roll/yaw body rates (basic +y/+x/+z) to `+SIDES`, `+ROLL`,
  `+YAW` although the labels are defined wind-relative and about −x/−z (charter §5); a
  free-flight lateral rate would have been anti-damped through `B_hh`. DOFs 2/4/6 are now
  `−1/V`, `−b/2V`, `−b/2V`, and the force-side yaw-rate wing term inherits the sign
  (`+2(y/V)·f_ref`). Generalized on first find: the PITCH/ROLL/YAW `build_djx` columns are now
  one kinematic rule, `(2/L_ref)·n̂·(ê × (r − r_ref))` about the RCSID origin
  (`_rate_column`), instead of `−(2/c)(x−x_ref)` / `−(2/b)·y` unprojected. The old PITCH
  column loaded every **vertical** panel under pitch rate — on the flagship a sideforce
  coefficient of 1.88 per unit PITCH on the fin, a yawing moment of 0.79, and pitch damping
  3.3 % low; the HA144A body-panel deck had the same spurious `CY_q = −0.27`. ROLL now
  references the RCSID origin's y (was hard-wired to y = 0; identical on every shipped deck)
  and sees a fin's height (`C_yp`), and dihedral panels carry `n_z` in both columns.
  **Shipped numbers:** HA144A, the planar wing and every PITCH = 0 case are bit-identical;
  the flagship 2.5 g pull-up (`TRIM 2`, PITCH = 0.00284) moves ANGLEA by +0.002 %, ELEV by
  +0.5 % (−0.16824 → −0.16910 rad), total CY from 5.3e-3 to 9e-7, and the whole-aircraft
  aero monitor loses a 203 N spurious sideforce; wing-root section loads change by < 0.01 %.
  V-LAT dihedral `C_lp` 0.5300 → 0.5381 (cos Γ). Gates: `tests/aero/test_rate_column_kinematics.py`
  (every physical-rate column equals `(1/V)·n̂·v` built from `assembly/rigid_body.py`, fin
  pitch-rate column exactly zero, ROLL follows the RCSID origin) and a free-flight gate that
  every rigid diagonal of `B_hh` is damping with SUPORT 23456 on the flagship
  (`tests/solver/test_modal_basis.py`). Closes #24 item 4 (ROLL reference).
- **Unit-system leaks removed from `sbeam/`** (#30, Tier S). The viewer's preset gravity
  defaulted to `32.174` under a "model units" label (an SI user got a load factor ~3.3×
  wrong); it now prefills from a "Deck unit system" selector (`sbeam_tools.common.units`)
  and stays editable. The `TRIM.velocity()` error no longer tells SI users to type
  `0.002377`; `aero_model` no longer names `Pa`; two slug/lb/kg docstrings reworded.
  Charter §7 now cites the executable CHORDCP conversion site and the tolerance constant
  by name, says `sbeam_tools/` not `scripts/`, and states the no-unit-constant rule.
  New gate `tests/tools/test_unit_neutrality.py` greps every `sbeam/` module for unit
  constants and unit words (allow-list guarded).
- **DEF-M18 — CBAR force table on raw nodal moments with half-swapped plane labels** (#21,
  Tier M). `recover_bar_forces` now goes through `bar_internal_resultants` (#37), so end-A
  moments are on the same +x face as end B and as the stresses; `BENDING-1` no longer
  labels My (MSC plane 2). Stress and force are consistent by construction
  (`SAi = −M1·yᵢ/I1 − M2·zᵢ/I2` on the printed moments). Gates G1–G7 in
  `tests/solver/test_cbar_force_layout.py`, `tests/results/test_f06_sol101.py` and the
  DEF-M13 alignment gate; NASTRAN-95 `sbar2.f` field mapping asserted on the nodal vector.
  Design note `docs/30_future/designs/cbar_force_stress_output_layout.md`.
- **DEF-M21** (#37) — CBAR fibre stress at **end B** had the bending term sign-flipped: the
  one stress formula was applied to raw nodal moments at both ends, and only end A's nodal
  moment happens to be the negated face moment. Stresses are now recovered from +x-face
  internal resultants (`bar_internal_resultants`, the single nodal-to-internal conversion),
  with `σ = P/A − Mz·y/I1 + My·z/I2` at both ends. End-A stresses are bit-identical; end-B
  bending stresses change sign on every deck with a non-zero end-B moment (SOL 101 and SOL
  144 f06/viewer). Gates: signed two-plane closed form on the cantilever, per-plane sign
  anchors, stress continuity at every shared node, the end-B equilibrium identity, and the
  nodal-load jump condition on the trimmed HA144A. The PBAR `I1`/`I2` rows in the card
  reference had the planes swapped (code was right): I1 is bending in the element x–y plane
  (about z), I2 in x–z (about y). `SA/SB` stay total (axial + bending) stresses; the NASTRAN
  bending-only layout and the force-table faces are #21.
- **DEF-M17** (#20) — CBAR pin releases (PA/PB) are now **statically condensed** instead of
  zeroed, in assembly and in every force-recovery path from one helper
  (`released_local_stiffness`); the consistent mass is condensed congruently with the same
  transformation. Zeroing left every pin-flagged element over-stiff (fixed–pinned 4× too
  stiff; a clamped–pinned span reported the clamped–clamped frequency) and recovered
  non-zero forces at released DOFs. Released end forces are now exactly zero. Releasing the
  same translation/torsion digit (1–4) at both ends is refused at parse time (internal
  mechanism; use `56` for a two-force member) — `PA=PB=456` decks must change to `56`.
  Gates V21–V23 (δ = PL³/3EI, clamped–pinned 11.30667 Hz, N=4 mass-condensation
  regression) and a 121-combination invariant test. No shipped deck used pin flags.
- **DEF-M20** (#23) — a prescribed negative `URDD3` against an absent or z-up RCSID now
  warns instead of silently trimming inverted lift. Closed with #1, which is what makes
  the trap reachable in ordinary work: a down-gust is a genuine negative-`n` case.
- The f06 trim-variable table reported `URDD3` as `FREE` on a gust subcase, because the
  prescribed set was read from the TRIM card alone; a `GUSTLF`-supplied value is now
  reported `PRESCRIBED`.
- The parse-time DOF diagnostic counted a `GUSTLF`-driven TRIM as over-determined,
  warning on every generated gust case.

### Changed
- **The viewer moved from `sbeam/viewer/` to `sbeam_tools/viewer/`** (#34), and the import
  boundary gate (`tests/tools/test_import_boundary.py`) now covers **all** of `sbeam/` with no
  exclusion: the solver package contains no GUI code and never imports `streamlit`, `plotly`
  or `sbeam_tools`. Launch with the new `sbeam-view` console command (the same as
  `streamlit run sbeam_tools/viewer/app.py`; needs the `viewer` extra). Python imports change
  from `sbeam.viewer.*` to `sbeam_tools.viewer.*` (internal per `11_python_api.md`). The move is
  import paths only, with no logic changes. The unit-neutrality gate still scans the viewer, and
  the default coverage report now includes `sbeam_tools`.
- **Process changes from the #52 defect review** (`docs/50_reviews/2026-10-25_wt2_reference_defect_review.md`).
  CLAUDE.md rules 1–3 gain the † clauses: design notes list the assumptions that stop
  holding when code is extended; closure, regeneration and target-achieved gates don't
  count as benchmarks; rule-3 sweeps target the broken assumption. New rule 6, "explain
  before you gate". The symmetry invariant gate is filed as #53. The "Supported Cards" list
  moved from `CLAUDE.md` to the top of `02_card_reference.md` (keeps CLAUDE.md inside its
  ~150-line budget), and its no-refused-card gate now reads it there.
- **`sample/HA144A.bdf` header corrected** (Tier S, raised with #51). The archive note blamed
  its parse failure on unsupported MSC cards and still listed SOL 144 and SPLINE2 as
  unsupported. It now gives the real reasons the verbatim listing does not run: card order
  (CBARs before their PBAR — the order-dependence defect #51), the half-span `SYMXZ=1`
  model, and DMI aero corrections that sbeam skips. It points to
  `sample/ha144a_fullspan_sbeam.bdf` for running the case. Comments only; no card changed.
- **Sign-wording hygiene batch closed** (#24, Tier S, four items from the 2026-08-09
  sign-convention review, landed with #8/#10): (1) the flagship MLOADS comment called a
  +2° ELEV ramp a "nose-up pull" — on this aft tail +ELEV is nose-down (the deck's own 2.5 g
  gate trims more TE-up); reworded to "elevator TE-down step (restrained: tail-lift
  increase)" in `sample/cessna210_flagship_bulk.bdf` and its test echo, and the stale
  "(CID 995 x-axis)" hinge note corrected to the y-axis; (2) the viewer steady-roll preset
  labelled its parameter "rad/s" — ROLL is the reduced rate `pb/2V`, label and default
  fixed, both lateral presets now say which `SUPORT` DOF they need; (3) the preset guidance
  said a pull-up carries `PITCH = 0` — it carries `PITCH = (n − 1)·g·c/(2V²)` as the
  flagship `TRIM 2` does (`model/maneuver_presets.py`, `05c`); (4) the ROLL spanwise
  reference, decided in #8 (RCSID origin).
- **Decks carrying known-but-unsupported NASTRAN cards are refused at parse** (#45). `PLOAD1`
  (and `PLOAD`/`PLOAD2`/`PLOAD4`, `RFORCE`, `SPCD`, dynamic loads, `CBEAM`/`PBEAM`/`PBARL`,
  `CTUBE`, `CELAS*`, `CONM1`, shells, `MAT2`/`MAT8`, `CORD1*`/`CORD2C`/`CORD2S`, `MPC`,
  `SPCADD`, `RBE1` — the `_UNSUPPORTED_CARDS` set) used to parse, solve and report with the
  card silently dropped behind a generic `UserWarning` nobody collected. The parser now
  counts them and raises one `ValueError` listing every offender
  (`Unsupported bulk data card(s): PLOAD1 x2 (distributed CBAR load), ...`); the CLI exits
  with `Parse error:` and no f06, the viewer shows the parse error. Truly unknown keywords
  still warn and skip, and the CLI now prints those as `Parser warning:` on stderr. Table
  and alternatives: `02_card_reference.md` "Unsupported cards"; a gate keeps the set,
  the handlers, `CLAUDE.md` Supported Cards and the doc table consistent.
- **Transient `net_loads` is now the full applied load** — aero + rigid inertia + elastic
  d'Alembert + damping (#3). The exported `<stem>.maneuver_qs_loads.bdf` cards, the closure
  and the DEF-M5 critical-sample metric all read it, so the cards applied statically to the
  same model reproduce the sample's internal loads (new gate G1, 1.6e-14 direct/modal, 4.6e-7
  through the 8-character cards; fails by 1.5 % without the terms). Free-flight closure is
  unchanged (the terms have zero resultant); on the direct solver the closure and the
  critical sample can move — on the shipped C210 deck the critical sample is now 9, not 21,
  a 1e-5 near-tie. Transient f06/card labels name all four terms.
- **The loads process is defined, and re-sequenced to a new v0.7.0 milestone
  (2026-09-05).** `docs/30_future/loads_process.md` writes down the five stages an
  external loads engineer runs — model, declare, generate, run, report/downselect,
  deliver — with the tool boundaries, the case-index contract and the artefacts that are
  now public interfaces. Writing it found five gaps in issues about to be implemented,
  including an f06 block citing a regulation the solver cannot know is true, and #2/#31
  being mis-prioritised once the **LRA is defined as `MONPNT3` monitor points** (which
  also cancels the load-transfer capability the delivery package was assumed to need).
  - **v0.3.0's aim is now a mature *solver*.** The process (#4, #5, and new #35
    `sbeam-critic` downselect, #36 LRA delivery package) moves to
    [v0.7.0](https://github.com/Sean074/sbeam/milestone/6), after the dynamic-gust work
    (#16) so the toolchain is built once against the complete set of case families rather
    than retrofitted twice. Mission statement updated: **solver first, process second**,
    scope broadened to FAR/CS-25 alongside -23.
  - `docs/30_future/designs/vn_matrix_23337.md` — V-n design note (#4): certification-basis
    selection across Parts 23 and 25 (the rulesets share their envelope *shape*, differing
    only in `n_max`'s floor and `n_min`'s definition), applicability guards, corner-point
    generation and the case index. Its end-to-end anchor is the flagship deck's own
    hand-authored `PITCH = 2.8402e-3` at 2.5 g, written before the tool existed.
- **Development process moved to GitHub milestones + issues (2026-09-05).** Milestones =
  planned releases (v0.3.0 → v1.0.0 ladder); the backlog's 28 open items migrated to
  issues #1–#28 with full bodies; `docs/30_future/00_backlog.md` reduced to the mission +
  milestone map. Development now runs on `release/X.Y.0` branches (one commit per closed
  issue), MINOR releases cut at milestone completion with `-beta.N` interim baselines;
  best practices adopted from the sloads process review (explicit issue close, no-squash
  milestone merge, hotfix back-merge rule) — `docs/10_standard/08_release_process.md`
  §§2–2a. CI now also triggers on `release/**` pushes.

---

## [0.2.0] — 2026-09-05

Everything since v0.1.0: static aeroelastics Phases A (steady VLM + corrections),
B (splining), C (SOL 144 trim/derivatives/divergence/monitor loads) and G0 (transient
maneuver loads), plus the release-hygiene and process work below. Cut per the 2026-08-04
slim release process (`docs/10_standard/08_release_process.md`) — versions are decoupled
from phase completion. Verification baseline: `docs/verification/v0.2.0.md`.

### Fixed

**AJJ vectorized-vs-scalar gates were hardware-dependent (2026-09-05)**

`tests/aero/test_vlm_vectorized.py` asserted BIT-FOR-BIT equality between the
vectorized `build_ajj` and the scalar reference loop. That holds on any one machine
but not across CPUs — SIMD/FMA dispatch differs, and the first CI run of these tests
(they predate CI reaching main) failed on two of the three runners with max abs diff
2.2e-16. Switched the six AJJ equivalence gates to the fallback the file itself had
documented for exactly this case, `assert_allclose(atol=1e-15, rtol=1e-14)` — well
inside every downstream tolerance. The `build_skj` gate stays exact (elementwise
products, no reductions).

**`python -m sbeam.main` was a silent no-op (2026-09-05)**

`sbeam/main.py` had no `if __name__ == "__main__"` guard, so the README-documented
invocation `python -m sbeam.main model.bdf` imported the module and exited 0 without
parsing or solving anything. Found by the release-gate viewer/CLI smoke test. The
`sbeam` console script and `python -m sbeam` (via `__main__.py`) were unaffected.
Guard added; the flagship trim deck now runs end-to-end through the documented command.

### Changed

**CI toolchain pinned — `requirements-ci.txt` lockfile (2026-09-05)**

The first CI run on the merged aeroelastics work failed its pyright gate on Python
3.11/3.12 only: those jobs resolved newer numpy/scipy stubs than the verified local
environment (the 3.9 job, resolving the same numpy 2.0.2, was green through the full
suite). CI now installs the exact verified toolchain from `requirements-ci.txt`
(numpy 2.0.2, scipy 1.13.1, pandas 2.3.3, streamlit 1.50.0, plotly 6.7.0,
pytest/ruff/pyright pins) before `pip install -e . --no-deps`, so the type gate can no
longer drift independently of the code. Version bumps are made deliberately, in lockstep
with the local venv, re-running all three gates.

**Pyright-gate restoration — 127 strict-mode errors cleared (2026-09-05)**

Typing-hygiene sweep with no behavior change, restoring the documented CI gate
(`ruff → pyright → pytest`, all green; suite 1741 passed / 6 xfailed before and after):

- Boolean masks and integer index arrays retyped from `FloatArray` to the existing
  `BoolArray`/`IntArray` aliases (`aero/strip.py` `strip_box_mask`, `aero/aero_model.py`,
  `aero/body_correction.py` panel/body indices, `results/section_cuts.py` masks/rows).
- Missing parameter/return annotations added in `results/load_export.py`,
  `viewer/case_control_ui.py`, `viewer/results_view.py`, `viewer/sol144_authoring.py`
  (`cc: CaseControl`, typed trim/maneuver result dicts) and
  `viewer/sol144_authoring_ui.py`.
- Optional accesses guarded instead of assumed (`results/section_envelope.py`,
  section-cut/envelope viewer rendering, `resolve_increment_tables` now refuses a
  missing case control with a UI error instead of crashing).
- Possibly-unbound variables initialised (`maneuver_modal.py` `u_l_trim` — now an
  explicit `None` outside "displacement" recovery; `sol144_authoring_ui.py` generator
  `y1`/`amp`).
- **Renamed for legitimate cross-module use:** `model/card_writers._FAMILIES` →
  `FAMILIES`, `parser/bdf_reader._expand_int_list_with_thru` →
  `expand_int_list_with_thru` (both were consumed by the SOL 144 authoring layer).
- Dead tuple-unpacking fallback dropped in `validate_sol144_authoring` (increments are
  always `IncrementSpec`); redundant `getattr` guards replaced by direct attribute
  narrowing in `load_export.write_section_loads_csv`.

**Sign-convention extraction — charter §§1/5/6 expansion, §§9–11, convention figures (2026-08-09)**

Documentation-only change set from a full sign-convention review (state variables,
controls, internal loads, powered effects); no code touched. Every claim verified
against code with citations.

- **Conventions charter expanded** (`docs/10_standard/09_conventions.md`): textbook-axes
  comparison (basic = body axes rotated 180° about y; CMX/CMZ = −L/−N, C_lp/C_nr
  positive-when-damped), **SIDES = −β_textbook** stated for the first time, rate-label
  senses, URDD-vs-aero-label frame asymmetry; new §9 internal loads & output signs (CBAR
  end-B recovery, MONSECT face = CBAR end-B sign, SPCFORCE/CD-frame note, applied-load
  and CONM2 signs), §10 engines/powered-effects position, §11 convention-figure index.
- **Erroneous 2026-08-04 charter note retracted:** the `maneuver_presets.py:25` "(RCSID
  z-down)" docstring it flagged is correct — every shipped aircraft deck's RCSID is
  z-down stability axes; guard gap filed as DEF-M20.
- **Two figures added** (`docs/figures/sign_conventions_state.svg`,
  `sign_conventions_internal_loads.svg`), completing the four-figure sign-convention set
  with `maneuver_rates.svg` + `section_cut.svg`.
- **CONM2 card reference**: documented that I21/I31/I32 are direct positive tensor
  entries — the opposite of MSC NASTRAN's negated products (`02_card_reference.md`).
- **Critical-case report item extended** (backlog [E]): the deliverable now includes a
  TeX → PDF report whose front matter must embed the four convention figures as a
  sign-convention appendix.
- **Defects filed with bodies** (backlog): DEF-M15 `rigid_rate_scales` DOF-2/4/6 lateral
  sign (verified analytically; latent anti-damping), DEF-M16 `AESURF CID2/ALID2`
  silently ignored, DEF-M17 pin releases ignored in CBAR force recovery, DEF-M18 CBAR
  f06 plane labels vs MSC, DEF-M19 missing OLOAD block, DEF-M20 URDD3 RCSID-orientation
  guard, plus a four-item sign-wording hygiene batch.
- **Required convention decisions indexed** (backlog): the six deliberate choices the
  review left open (aileron and rudder sign conventions, CBAR end-A moment face,
  propeller handedness/swirl tabulation, bank-angle/turn-coordination scope, ROLL
  spanwise reference), each pinned to the first consuming step's design note.

**Development-process overhaul — mission re-point, tiered closure, conventions charter (2026-08-04)**

Documentation-only change set implementing the 2026-08-04 development process review
(`docs/50_reviews/2026-08-04_development_process_review.md`; findings F1–F8,
recommendations R1–R17). No code touched.

- **Mission declared:** a FAR/CS-23-style loads process (maneuver + gust cases, section
  loads, critical-case reporting), stated in `CLAUDE.md` and the backlog; SOL 145/DLM is
  the phase after loads sufficiency.
- **Backlog re-pointed** (`docs/30_future/00_backlog.md`): closed content purged (~40 %
  of the file), every item mission-tagged [E]/[V], P-rank/letter numbering retired in
  favour of plain step numbers at promotion. **New essential items:** quasi-static gust
  cases (Pratt, 23.341), V-n design-case matrix generation, loads envelope +
  critical-case report. ~40 off-mission items moved with full write-ups to the new
  `docs/30_future/02_parked.md` (Phase 2/3 enhancements, SOL 108–112, fidelity
  follow-ons, tooling ideas) with explicit out-of-scope declarations (ground loads,
  engine case sets, unsymmetric gust, ASE). DEF-L2–L7 flagged for re-triage — their
  finding bodies were never recorded. Stale P1–P12 pointer fixed in
  `01_static_aero_plan.md`.
- **Tiered closure (S/M/L)** replaces the size-invariant 3-part rule in `CLAUDE.md`,
  plus five new working rules: design-note-before-code for physics steps,
  benchmark-first definition of done (AE13 lesson), generalize-on-first-find
  (M6→M12/M7→M13 lesson), findings-filed-with-bodies (DEF-L lesson), no speculative
  features (WT1 lesson).
- **Review process tiered** (`07_code_review_process.md` §0): light checklist for S
  changes, touched-area scoping for M, full 11-step process only for L/physics;
  ~2-week/5-step review cadence replaces multi-week review waves; documentation drift
  reclassified CRITICAL → MAJOR.
- **Release process slimmed** (`08_release_process.md`): monthly-or-5-steps cadence
  rule, bounded gate (CI + closed-form/VAL2 suite + changelog + tag), versions decoupled
  from phases, unbounded doc-consistency audit dropped (enforced per-change instead).
- **Conventions charter added** (`docs/10_standard/09_conventions.md`): the single
  source for signs/axes/frames/reference points/units (x-aft basic frame, panel-normal
  box forces at ¼-chord, washout-positive internal normalwash vs NASTRAN-sign W2GJ,
  RCSID-origin moment reference, nose-up-positive CMY, cid1-y hinge axis, radian trim
  angles, URDD3 = −n_z·g) with the single-source helper table; physics design notes must
  cite it. One wording defect flagged for opportunistic fix: the "(RCSID z-down)"
  docstring parenthetical at `model/maneuver_presets.py:25`.
- **CLAUDE.md rewritten as rules + pointers** (~150-line budget): card-field tables,
  annotated module tree, and results prose replaced by pointers to their authoritative
  single sources (`02_card_reference.md`, `00_program_overview.md`, per-solver guides);
  card name list corrected to include TRIMVAR/TRIMCON/TRIMOBJ.
- **Docs index** gains the `50_reviews/` section, the parked file, and the charter;
  `00_program_overview.md` Version-and-Phase table refreshed (G0 complete, SOL 108–112
  parked) and marked authoritative for the module tree + verification tables.

### Removed

**DEF-R7 — the deprecated WT1 AIC correction path (2026-08-03)**

`AECORR METHOD=WT1` was deprecated by DEF-H2/H3 (2026-07-31) with a parser `UserWarning`
but left working; the release boundary completes the retirement. Removed `apply_wt1`
(`aero/corrections.py`), the WT1 branch of `_assemble_vlm_operator` (`aero/aero_model.py`)
and the `TestApplyWt1`/`TestWt1Deprecation` characterization classes. **Breaking for any
deck carrying `AECORR METHOD=WT1`:** the parser now raises a `ValueError` naming the
removal instead of warning. No shipped deck was affected — no `AECORR` card appears in
`sample/` or `tests/**/*.bdf` — so the only breakage is a hand-written legacy deck, which
was producing wrong numbers (`f_target/β²` at Mach > 0, and strip aliasing across CAERO1s).
`WT2` and the section-correction path are unchanged and strictly more capable. WT1 rows
stripped from `05a_aero_vlm.md`, `02_card_reference.md`, `05_aeroelastics.md`,
`01_beam_model.md`, `06_viewer.md`, `00_program_overview.md`, `00_INDEX.md`, theory
§3.3 and the three `30_future/designs/` proposals.

### Added

**Propeller-effects modelling position — documentation (2026-08-03)**

Closes the last release-required item. sbeam has no propulsion model of any kind; powered
aerodynamics enter only through the existing `W2GJ`/`WT2`/`CHORDCP` correction cards, built
from powered CFD or flight-test data. Nothing on the subject existed in the doc set before
this. New `docs/20_theory/02_realistic_airplane_sol144.md` **§7** (former §7/§8 renumbered
to §8/§9) covers: which of the five distinct powered effects lands on which card (slipstream
q → `cn_a`/`WT2`; swirl Δα → `a0`/`W2GJ`, antisymmetric about each nacelle; propeller normal
force → body `TOTAL` row; tail immersion → the tail's own rows); why the thrust-line moment
has no card at all and what to do instead, given that a trim subcase carrying both `TRIM` and
`LOAD` is refused (DEF-M4); what a frozen correction cannot do (one power setting, no
movement with α or with the trim, no thrust lapse, OEI as its own set); and the build
workflow. Card-level summaries added to `05a_aero_vlm.md` and `05_aeroelastics.md`, plus a
new **Propulsion** block in the `00_program_overview.md` Known Limitations index.

Writing §7.2 also surfaced that DEF-M4's close-out promised a follow-on backlog item for an
applied-structural-load term in the SOL 144 trim RHS which was never filed — now logged.

**Step 67a — quasi-steady yaw-rate wing term (2026-08-02)**

The wing half of theory §7.2 Eq. 28: a yaw rate's spanwise dynamic-pressure asymmetry
`ΔU(y) = −r·y`. Being an edgewise-velocity perturbation it is not a normalwash, so it
enters as a **loading-scaled force column** `Δf_j = −(4/b_ref)(y_j − y_ref)·YAW·f_j,steady`
(`aero/integration.py`: `yaw_rate_force_scale`, `build_fjx_yaw`, `build_fj_rigidrate_yaw`)
rather than as a `build_djx` column. Because it is scaled by the trim loading, SOL 144 now
solves the trim as a **fixed point** (`_stage_refine_yaw_rate`: solve → rescale → re-solve,
≤ 8 iterations at 1e-10 relative), and the increment flows into the totals, per-box forces,
flight-load export and net maneuver load; the rigid/restrained derivative and hinge-moment
columns pick up the direct term, the unrestrained (AE8b) block through `Q_ax_a`. The Phase
G0 solvers take the same term with the reference loading frozen at the IC trim.
New `Sol144TrimResult.yaw_rate_iters` and an f06 TRIM VARIABLES echo when the term is live.

Delivers the roll-rate cross-derivative `C_lr` — matching the closed form
`−(4/(S·b²))Σ(y−y_ref)²F_z` to 1e-12 and `C_L/4` within 15 % on the rectangular AR=8 deck,
and **exactly proportional to the trim C_L**, the property that motivated the loading-scaled
form over a lift-slope proxy. Gated on `YAW` being a trim label and nonzero, so every
existing deck is bit-identical. Gate: `tests/aero/test_yaw_rate_wing.py` (19 tests).

**Step 67b — yaw-rate wing drag asymmetry, the wing C_nr (2026-08-02)**

Scaling the panel-normal box forces gives C_lr but *no* yaw moment — a planar wing has no
streamwise force (no leading-edge suction), and the wing's yaw damping is an induced-**drag**
asymmetry. Each box now gets its share of the Trefftz integral as a streamwise force
(`aero/vlm.py`: `trefftz_box_drag`, with `trefftz_cdi` and it both reading a shared
`_trefftz_wake` so total and distribution cannot drift apart; `box_circulation` supplies Γ from
a ΔCp field via `Γ = cp·area/(2·width)`, no second solve). `build_fx_induced_drag` adds that
field to the yaw column's reference loading, so trim, derivatives, hinge moments and both
transient solvers pick it up through the Step 67a machinery unchanged. Result:
`C_nr = +(4/(S·b²))Σ(y−y_ref)²F_x,drag` → `CDi/4` for elliptic loading, hence **C_nr ∝ CL²**;
measured ~1.45·CDi/4 on the rectangular AR=8 deck, where tip-heavy downwash pushes drag outboard.

The **symmetric** drag stays out of the baseline load, `CX`, `CD_wind` and the export — sbeam
reports `CD_wind` as the Trefftz CDi, not the near-field projection. What the trim carries is the
drag's *asymmetry* under a yaw rate: a real antisymmetric fore-aft wing load whose resultant is
the reported C_nr. The `trefftz_cdi` refactor is verified bit-identical (CDi/e/CL as hex floats
on five decks). Gate: `tests/aero/test_yaw_rate_drag.py` (14 tests). Known limitation: no profile
drag, so the wing C_nr is the induced part only — an under-prediction of a damping derivative; a
per-surface `CD0` input is backlogged.

### Fixed

**DEF-M13 — f06 header/data column drift in five more blocks (2026-08-03)**

DEF-M7 fixed the maneuver time-history table; the identical 15-or-14-character-header-over
13-character-data drift was still present in the `DISPLACEMENT VECTOR` header (four
hand-written copies: SOL 101 displacement + SPCFORCE, SOL 103 eigenvector, SOL 144
divergence mode shape), the CBAR force and CBAR stress blocks, the `MONITOR POINT
INTEGRATED LOADS` totals, the CBUSH force block, the SPLINE0 body-load injection echo and
the aero box-pressure block. Numbers were always correct — this was a readability/parse
defect in the listing. All headers now go through a new `f06_writer._hdr(lead, *labels)`
helper laying every label on the shared `_FIELD_W`, which also de-duplicates the four
copies of the grid-row header. New general gate `tests/results/test_f06_column_alignment.py`:
for every header line in a real f06, the `_FIELD_W` characters ending at each column label
must parse as a float, and adjacent labels must not abut. Verified to fail on the pre-fix
writer and pass after.

**Q1 — SPC reactions now written in the grid's CD output frame (2026-08-03)**

The `.f06` SPCFORCE block rotates each reaction into the grid's `CD` frame, matching the
DISPLACEMENT block. Previously it wrote basic CID 0 while displacements were written in
`CD`, so a deck with `CD ≠ 0` on a constrained grid reported the two blocks in different
frames. The backlog had accepted this as "matches NASTRAN"; it does not — NASTRAN's
"global" output system is the assembly of the per-grid `CD` frames, not basic CID 0.

The rotation is **write-time only**: `Sol101Result.reactions` remains in basic CID 0,
because `results/section_cuts.py` and the MONPNT3 integrators consume those vectors as
basic-frame quantities. Recovery stays in basic as well, which is correct — `SPC`/`SPC1`
DOF digits are themselves basic-frame regardless of the grid's `CD` (now documented).
Gate: `tests/results/test_f06_sol101.py::TestSpcForceCdFrame` (CD = 0 unchanged; 90°-about-Z
rotation checked component-by-component; stored reactions unmutated by the write).

### Changed

**Sample hygiene — DD-1 / DD-3 / DD-9 (2026-08-03)**

The 2026-07-31 sample review's hygiene batch, executed after checking its premises — three
of which did not hold, so **no deck was deleted and no deck content changed**; the work was
headers and docs:

- **DD-1** — `sample/val_wing_taper_dihedral.bdf` was filed as a zero-ref duplicate. It is
  the `taper_dih` case in `tests/aero/test_vae3_cross_check.py` and the controlled half of
  the W2GJ washout A/B pair documented in `05a_aero_vlm.md`. Kept; both it and `_twist` now
  record the measured pair in their headers (CL 0.2669 vs 0.1851 at α = 3°). The doc's
  0.268/0.186 were stale by exactly the DEF-M2 body-axis projection factor and are refreshed.
- **DD-3** — `sample/beam_vib.bdf`'s `RHO=0` was filed as a defect. Git shows it was set
  deliberately (`a4fc728`) to make the deck a tip-mass-dominated case; the ~10⁶-Hz modes 4–5
  are the expected artifact of a massless beam with one lumped mass. Both `beam_vib.bdf` and
  `beam_vib1.bdf` kept, both headers rewritten to describe the cards they actually contain.
  Separately, `docs/10_standard/04_modal_analysis.md` cited `beam_vib.bdf` for an
  RBE2-with-CONM2 example whose cards were deleted in `516016a`; the snippet is now labelled
  illustrative and notes that no shipped deck uses the pattern.
- **DD-9** — the "extend the ha144a canard SET1" item named the wrong spline (the warnings
  are on the *wing* splines 1601/2601) and proposed an impossible edit: one of eight wing box
  strips sits beyond the SET1 range because the structure ends at y = ±15 while the panel
  reaches y = ±20, and y = ±15 is the outermost structural grid in the model. Documented as
  an expected warning in the five affected decks rather than suppressed; the 10 % threshold
  in `aero/spline.py` is deliberately left alone.
- `sample/val_cantilever_modes.bdf` — the stale `f₂ ≈ 2.58 Hz (XY)` comment corrected to the
  second XZ bending mode at 16.16 Hz (the deck's own `SPC1` suppresses the XY family), matching
  the frequency VAL2 already gates.
- `sample/HA144A.bdf` — archive notice added: not runnable by design, kept for the published
  Table 7-1 reference values, with a pointer to the runnable transcription.

**Doc-pointer sweep (2026-08-03)**

`sample/ha144a_sbeam.bdf` (the half-span HA144A deck, removed long ago) was still cited by
two sample-deck provenance comments and by a copy-pasteable snippet in
`docs/40_history/06_sol144_static_aeroelastic.md`; the comments are reworded and the
history snippet is annotated as a non-runnable historical record rather than rewritten.
`05a_aero_vlm.md` no longer overstates `tests/aero/test_strip_body.py`'s coupling to
`sample/cessna210_flagship_section_data.csv` — that test builds `BodyTargets`
programmatically and reads no CSV; the tests that do exercise the deck-plus-CSV pair are
`test_body_correction.py` and `test_cessna210_flagship_body.py`.

**Q3 — program-level "Known Limitations" section (2026-08-03)**

`docs/10_standard/00_program_overview.md` gains a Known Limitations section grouped as
Theory / Coordinate systems / Loads and constraints / Output. Q3 originally asked only for
the `GRAV` `CID = 0` line, which was already in the card-reference constraints table — the
real gap was that no program-level limitations section existed anywhere. Written as an
**index** into the authoritative per-card table rather than a second copy of it. Two
limitations were previously undocumented: `SPC`/`SPC1` directions are always basic-frame
regardless of `CD`, and the per-block results output frames (f06 displacements/reactions in
`CD`, CBAR forces in element local axes, CBUSH forces and all viewer tables in basic).
`03_static_analysis.md` "SPC Reaction Forces" now states the recovery vs output frames.

**Lint pass — ruff + pyright residuals (2026-08-02)**

Repo-wide `ruff check` and `card_writers` pyright-strict residuals cleared alongside
DEF-M12: unused imports/variable and placeholder-less f-strings removed, two test files'
mid-file section imports hoisted to the top, `card_writers.write_card` loosened to
`Sequence[Field]` (its callers pass narrower list types — invariance false-positives),
and `write_authored_block`'s `bulk` parameter annotated `BulkData`. No behavior change;
full suite green.

**Backlog priority table re-ranked and renumbered (2026-08-02)**

`docs/30_future/00_backlog.md` priority table re-ranked after the 2026-08-02 delivery
wave: the three release-required work packages now hold P1–P3 (DEF-M12 export field
width, Step 67 yaw-rate wing term, release hygiene batch), DEF-M14 holds P4, and the
former P14–P18 design items renumber to P5–P9. Docs only — the new labels supersede
the 2026-07-31 numbering; dated references in `docs/40_history/` keep the old labels.

**P13 — DEF-R1/R2/R3/R4 refactor batch: decompose `sol144.py` (2026-08-02)**

Internal refactor, **no numeric changes** — every f06/BDF/CSV output verified
bit-identical (four-deck gate) and the full suite green after each of five commits.

- `sbeam/solver/sol144.py` (1990 lines) split into an orchestrator plus five sibling
  modules: `sol144_util.py` (AeroCache, URDD frame rotations, `load_resultant`,
  `build_inertial_cols`, `get_suport_local`, moment resultants), `sol144_trim_solve.py`
  (Schur trim solvers), `sol144_derivs.py` (rigid/restrained/unrestrained + hinge
  derivatives), `sol144_diverg.py` (divergence + `run_sol144_diverg`) and
  `sol144_static.py` (DEF-R3 — the Step-50 `run_aeroelastic_static` reference path,
  no production callers). `sol144.py` re-exports every public and test-pinned name,
  so existing imports are unaffected.
- `run_sol144_trim` (~570 lines) decomposed into a 13-line orchestrator over 12
  `_stage_*` helpers threaded through a `_TrimState` dataflow context.
- DEF-R2: deleted the dead per-trim `lu_factor(K_aa)` (an O(n³) factorization per
  trim with zero consumers) and the `Sol144TrimResult.k_aa_lu` field — trim solves
  get faster; `Sol144Result.k_aa_lu` (Step-50) unchanged.
- DEF-R4: the ~125 duplicated lines between `build_body_correction` and
  `build_strip_body_correction` extracted into shared helpers
  (`_body_panel_geometry`, `_body_panel_indices`, `_solve_body_min_norm`,
  `_summarize_body_result`); the WT2 `Aecorr` card emission stays contiguous as
  the DEF-R7 retirement seam. Dead `_NORM_TOL` deleted.
- Hygiene: duplicate function-local imports hoisted, dead `_expand_to_g` alias
  removed, unused `_compute_restrained_derivs` params dropped, `Fz_x`/`Fz_y`
  locals renamed.
- Lint follow-up (same day): the shared helpers are the split modules' **public
  API** — leading underscores dropped in their new homes (`solve_rom`,
  `compute_hinge_moments`, `divergence_roots`, `build_qaa_aset`, …); the
  `sol144` facade keeps the historic underscore names bound as aliases and
  declares the full surface in `__all__`, so every existing import still works.
  `_TrimState` stage fields are now `field(init=False)` with non-Optional types
  (premature reads fail loudly instead of passing `None`).

### Added

**Step 69 (P12) — Viewer SOL 144 / MLOADS case authoring UI (2026-08-02)**

The viewer now authors SOL 144 cases end-to-end, closing the Tier 1 production authoring
loop (previously the case-control editor was SOL 101/103-only and SOL 144 decks were
BDF-authored, read-only).

- `sbeam/model/card_writers.py` — comma free-field serializers for the full 15-family
  condition-card surface (AESTAT/AESURF/AELIST/SUPORT/TRIM/TRIMVAR/TRIMOBJ/TRIMCON/
  DIVERG/MLOADS/MLDTRIM/MLDTIME/MLDCOMD/MLDPRNT/TABLED1), all reals via `fmt_real8`,
  parser round-trip tested.
- Case-control editor: SOL 144 selectable; per-subcase driver radio + TRIM/TRIMOBJ/
  DIVERG/MLOADS/MASSSET pickers + AEROF/APRES; fixes the silent loss of aeroelastic
  fields when a loaded SOL 144 deck was round-tripped; `export_bdf_text` now emits the
  full keyword surface, all INCLUDEs (multi-INCLUDE loss fixed), and authored bulk cards
  inline.
- New **Aeroelastic Authoring** tab: per-family form editors with apply-to-session
  (`authored_cards` tracking, result-cache invalidation), user-chosen SIDs with
  clash detection and a clone-as-new export policy (the parser raises on duplicate SIDs).
- Maneuver presets (pull-up / steady roll / steady sideslip) pre-filling the TRIM form;
  TABLED1 shape generators (cosine ramp default, ramp, step, doublet); **two-pass
  MLDCOMD automation** — command tables authored as increments, resolved to absolute
  per-mass-case TABLED1s from the solved trim value in one click.
- `validate_sol144_authoring` pre-launch/pre-export gate (parser parity + solver
  preconditions: one driver per subcase, AESURF-only modal commands, RHOREF on modal IC
  TRIM, SUPORT with MLOADS, AELIST box ranges, unresolved increments, duplicate SIDs);
  errors disable Launch and downloads, warnings join the pre-solve list.
- Exports: run BDF (driver + INCLUDEs, provenance header) and authored-cards-only
  snippet. Docs: `06_viewer.md` authoring chapter (supersedes the "BDF-authored only"
  convention), `MASSSET` added to the case-control keyword table in
  `02_card_reference.md`.

**Step 68 — MONSECT section cuts on transient (MLOADS) maneuvers (2026-08-02)**

`MONSECT` running loads are now produced at **every output sample** of a transient maneuver, on
both the direct l-set and the free-flight modal solvers, closing the transient half of Monitor
Phase 2.

The enabling physics is a load column no static trim has: the **elastic d'Alembert load**
`−M·ü_e` (and the modal/Rayleigh damping force), recovered per sample in the g-set and reported
as its own contribution. It matters locally and cancels globally — mean-axis orthogonality gives
`M·Φ_e ξ̈_e` zero rigid-row resultant, so the existing closure diagnostics were blind to it while a
wing cut was out by 1.21 % on the HA144A elevator-step run. With the term the cut matches the CBAR
internal force to 3.7e-11.

- `results/section_cuts.py` split into `prepare_section_cuts` (geometry, masks, on-plane
  warnings — once per run) and `evaluate_section_cut` (masked sums per sample); the static
  entry points are unchanged and bitwise identical.
- `results/section_envelope.py` — per-station, per-component max/min over the run with the
  **driving sample**, which is generally not the DEF-M5 critical sample (on the shipped deck:
  driving sample 5, critical sample 11). Both are reported and labelled distinctly.
- f06: `SECTION CUT RUNNING LOADS ( SAMPLE n, T = … )` at the critical sample and a
  `SECTION CUT ENVELOPE` block. New exports `<stem>.maneuver_section_loads.csv` (the static
  schema verbatim plus `mloads`/`sample`/`time`/`critical` and the elastic/damping columns) and
  `<stem>.maneuver_section_envelope.csv`.
- Viewer: station table at the selected sample, a cut × station × component time history with
  critical- and driving-sample markers, the envelope table, and both CSVs as downloads.
- `sample/ha144a_fullspan_mloads.bdf` gains a `MONSECT` right-wing cut.

`net_loads`, the closure diagnostic and the critical-sample metric are deliberately unchanged;
whether the exported cards should carry the elastic inertia is recorded as a follow-on.

**Step 63 — free-flight rigid-body coupling: the self-balancing maneuver (2026-08-02)**

`sbeam/solver/maneuver_modal.py::run_maneuver_modal` rewritten as the **free-flight** modal
transient solver (G0-b): the rigid modal coordinates are states of the coupled h-set Newmark
system (`M_hh Δξ̈ + (C_s − q·B_hh)Δξ̇ + (K_hh − q·Q_hh)Δξ = q·Q_hc·Δδ_c(t)`, perturbation about
the IC trim, one unsymmetric `K̂` LU), so the net (aero + inertial) load closes to ≈ 0 for an
arbitrary commanded control history — no per-step trim solve. Rigid trim labels
(ANGLEA/PITCH/URDD…) become **outputs**; commanding one in MLDCOMD under the modal solver is a
`ValueError` at parse and solve time (the direct solver keeps prescribed-rigid studies); RHOREF
on the IC TRIM is now mandatory for modal runs (`B_hh` needs `V = √(2q/ρ)`). Recovery reuses the
shared `recover_step` unchanged via the label-fill identity (attitude labels carry the
SUPORT-frame `η_r`, rate/URDD labels the mean-axis `ξ̇_r`/`ξ̈_r`); closure is the discrete Newmark
residual (~round-off) at every dt. Fixed-Φ MASSSET cases gain an exact case-mean-axis
re-orthogonalization. New outputs: MLDPRNT `NZ_REL` load-factor column, f06
`FREE FLIGHT` line, per-step `xi_r/xi_r_dot/xi_r_ddot`/`nz_rel`, live ANGLEA/PITCH/URDD history
columns. New sample deck `sample/ha144a_mloads_massset.bdf` (free-flight elevator maneuver ×
3-MASSSET payload sweep). New helpers `rigid_rate_scales`, `rigid_state_label_increments`,
`urdd_basic_to_rcsid`. G0-b gates in `tests/solver/test_maneuver_freeflight.py` (zero-command
equilibrium; O(dt²) convergence; settled state = Step 53 trim ≤1e−6; short-period vs AE8b 2-DOF
hand calc; mass sweep physics; sample-deck end-to-end).

**Behavior changes (Step 63):** the NMODES/METHOD/ZETA modal solver is now free-flight only —
Step 62's prescribed-rigid modal mode no longer exists (its ELEV-ramp identity gates are
re-anchored to the full-basis free-flight solution). The **viewer** now dispatches modal MLOADS
subcases to the modal solver (it previously ran every MLOADS deck through the direct solver
silently).

**Fixed (exposed by the Step 63 settled-state gate):** `run_sol144_trim` reported FREE URDD trim
variables in the basic frame on RCSID decks (the Schur sensitivity column is the basic-frame
`M_ax`), sign-flipping the label on a z-down stability axis and corrupting
`inertial_loads`/`net_loads`/`maneuver_closure` downstream. Latent since Step 52 — every earlier
deck prescribed its URDDs. Free URDD labels are now rebuilt from the basic triple via
`urdd_basic_to_rcsid`.

**Step 62 — modal transient maneuver solver (prescribed rigid) + fixed-Φ mass-case gates (2026-08-02)**

New `sbeam/solver/maneuver_modal.py::run_maneuver_modal`: the Phase G0 transient maneuver
solve in the coordinates of the Step 61 free-free basis, with mode-acceleration recovery
(inertia relief through the direct solver's `K_eff_ll`). Same increment-1 physics
(Level-1 quasi-steady, open-loop, rigid motion prescribed through the δ(t) labels); the
mean-axis modes are re-based into the restrained frame
(`ψ_e = φ_e − Φ_r(Φ_r[r])⁻¹φ_e[r]`) so that with all modes retained the modal solution is
an exact change of coordinates of the direct l-set system — matched to ~1e−14 on a deck
with distributed mass, with the documented CONM2-only near-identity (~1e−5 net loads,
massless-DOF condensation). Fixed-Φ MASSSET cases: one basis per job
(`ManeuverBasisCache`, shared across subcases by `main.py`), mass side swapped per case,
CG-shift warning above 5 % of c_ref. Gates in `tests/solver/test_maneuver_modal.py`
(full-basis identity, NMODES convergence on smooth commands, mode-acceleration ≥10× over
mode-displacement, hold-at-trim, ζ-damping decay, fixed-Φ exactness/approximation, cache
build-once, D4 threshold). Docs: theory §7.9, `05c_sol144_maneuver.md`,
`02_card_reference.md`.

**Behavior change:** the MLOADS NMODES/METHOD/ZETA fields — parsed-and-ignored with a
warning since Step 61 — now select the modal solver (any of the three nonzero;
`METHOD=-1` = modal with all modes/defaults). All-zeros MLOADS cards run the direct
l-set solver (`run_maneuver_qs`) unchanged and warning-free; the ignored-warning is
retired. `ManeuverStep` gains `modal_coords`; `ManeuverResult` gains `massset_sid`,
`n_modes_used`, `basis_info`; the f06 transient block gains a `MODAL SOLVER` basis
summary (modal runs only — direct-solver output is byte-identical).

### Changed

**P9 — vectorized `build_ajj` (broadcast Biot–Savart) + DEF-R6 LU/gecon batch (2026-08-02)**

The VLM AIC build is no longer the model-size constraint: the pure-Python n² loop in
`aero/vlm.py` is rewritten as a chunked broadcast Biot–Savart, **bit-for-bit identical**
to the scalar kernels (retained as reference implementations) and **~120× faster**
(6.9 s → ~0.05 s at 400 boxes on the dev machine); `trefftz_cdi`'s O(n²) wake sum and
`build_skj` are vectorized in the same pass. New equivalence gates in
`tests/aero/test_vlm_vectorized.py` (random irregular geometry, degenerate-guard cases,
chunked-vs-unchunked). DEF-R6 removes the redundant O(n³) work on the same hot path:

- New `sbeam/linalg_utils.py: estimate_cond_1norm` — LU + LAPACK `gecon` 1-norm
  condition estimate replacing every full-SVD `np.linalg.cond`; the LU is returned and
  reused for the subsequent solve (factor once). Warning/singularity thresholds are
  unchanged; reported values are now 1-norm estimates.
- `check_conditioning` returns the LU; all three `_assemble_vlm_operator` branches and
  `section_correction` factor once; `apply_wt2` accepts a precomputed `ajj_inv` so the
  WT2 path no longer inverts the same AIC twice.
- SOL 144 `_solve_direct` factors `K_eff` once (gecon singularity check + `lu_solve`);
  SOL 101's dense RBE3 path likewise.
- `run_maneuver_qs` seeds the `AeroCache` before the IC trim, eliminating the second
  full AIC build when no cache is passed in.

### Added

**P8 / Monitor Phase 2 — `MONSECT` section-cut running loads (2026-08-02)**

The per-station shear / bending / torque table a stress group sizes a surface from, for
every static SOL 144 trim subcase and every `MASSSET` payload case. A section cut is the
`MONPNT3` free-body sum with the collection filtered by a plane test and the moment
reference moved onto the plane, so this is a station sweep around the existing integrand —
no new solve, no re-splining, no re-reduction.

- **New card `MONSECT`** (`NAME, LABEL, COMP, CID, AXIS, SIDE, TOL` + station
  continuations, optional `NORMAL` override). `COMP` accepts either AECOMP list type:
  `SET1` ⇒ aero + inertia + reaction, `AELIST` ⇒ aero only. `AXIS` defaults to **2 (CID
  y)**, sbeam's `SPLINE2` convention, so a cut reuses the surface's spline CORD2R and its
  stations run along the elastic axis.
- **`sbeam/results/section_cuts.py`** (new) — `compute_section_cuts`; the Phase 1 helpers
  `monitor_frame` / `to_cp` / `grid_resultant` promoted from private in `monitor_points.py`
  (rename only; MON1/MON3 output unchanged).
- **Output** — `SECTION CUT RUNNING LOADS` f06 block (with an explicit component legend),
  `<stem>.section_loads.csv` (mass-case columns, labelled + raw components, aero/inertia/
  reaction split, running-load differences), and a viewer panel with a station table and a
  spanwise chart.
- **Samples** — `MONSECT` cards added to `sample/ha144a_fullspan_sbeam.bdf` and
  `sample/cessna210_flagship_bulk.bdf` (inherited by all flagship drivers), both reusing
  the wing's existing `SPLINE2` CID as the cut frame.
- **Docs** — new figure `docs/figures/section_cut.svg`; theory §7.3a "Section loads — the
  free-body cut" (Figure 7); `MONSECT` card reference; "Section-Cut Running Loads" in
  `05c_sol144_maneuver.md`.
- **Gates** — 31 new tests (V-SEC1–V-SEC10, P-SEC). V-SEC2 checks the outboard resultant
  against the CBAR internal force from `K·u` (machine precision on HA144A); V-SEC6
  reproduces wing-fuel bending relief across the flagship's three payload cases.

Two notes for users of the design draft: components are **axis-named**, not cyclically
rotated — only `N` (force along the station axis) and `Mt` (moment about it) are role
names, so at `AXIS = 2` the vertical shear is `Vz` and the wing bending moment `Mx`, not
relabelled neighbours. And a `MONSECT` is **never parity-doubled** on a `SYMXZ ≠ 0` half
model: a wing cut is already the per-side load, and the output is annotated
`HALF-MODEL (LOADS PER SIDE)` instead. Transient (`MLOADS`) section cuts are backlog P8b.

**Step 66 — flagship stage 2: body panels (2026-08-02)**

Fuselage aerodynamics on the flagship, and the first **VLM-coupled (cruciform) body panel
to run through a SOL 144 trim** anywhere in the repo. The flagship bulk is left
byte-identical: the panels arrive as an overlay file, composed by a driver that `INCLUDE`s
bulk and overlay in turn.

- `sample/cessna210_flagship_body_cruciform.bdf` / `..._body_strip.bdf` — two overlays over
  one geometry (`CAERO1 6000` 2×8 and `7000` 2×16, the EIDs the bulk reserved), `SPLINE0`
  to GRID 900, an all-372-box `MONPNT1`, and baked body-correction cards.
- `sample/cessna210_flagship_body.bdf` (cruciform, 1g + 2.5g) and
  `..._body_strip_drv.bdf` (strip, 1g).
- A `TOTAL` target block in `sample/cessna210_flagship_section_data.csv`.
- `docs/20_theory/02_realistic_airplane_sol144.md` §6 — the body layer.

**Multi-`INCLUDE` support** (`parser/case_control.py`, `parser/bdf_reader.py`). A case
control section may name several `INCLUDE` files; the bulk is their concatenation in order,
followed by any inline bulk after `BEGIN BULK`. `CaseControl.includes` is the ordered list
and `include` remains the first entry. This is what lets a deck be built in layers rather
than copied.

The two variants differ in exactly one field — the `CAERO1` property ID — and are matched on
geometry, targets and body-lift share, so they trim within 0.003° of α and produce identical
rigid Cm_α (−1.4921 /rad, a +0.20 destabilising increment on the bare −1.6921). What differs
is contamination: the strip changes the flying-surface ΔCp response by **1.8e-15** (its
influence block is diagonal), the cruciform by **4.5e-1**. Both airplanes have exactly the
right total moments; one of them got there by substantially redistributing the wing loading.

Two findings worth repeating. **The body correction matches moments and leaves body lift
unconstrained** — at the `PSTRIP` default slope the strip body trims out carrying 11 % of the
airplane weight on the fuselage, every total exact and the trim closed; the deck sets
`PSTRIP, 20, 0.35` to bring it to 2.2 %, and the API gap is on the backlog. And **an
`AELIST` does not follow the mesh**: the bulk's 324-box whole-airplane monitor silently
under-reports by exactly the 215.6 N body resultant once the panels are added, so both the
old and the extended collection are kept and the difference is gated.

**Step 65 — flagship realistic-airplane SOL 144 sample family + theory doc (2026-08-01)**

The first deck anywhere in the repo where a **corrected AIC drives a trim**, and the first
that pairs `MLOADS` with `MASSSET`. One bulk model, three thin case-control drivers over it
by whole-bulk `INCLUDE`:

- `sample/cessna210_flagship_bulk.bdf` — Cessna 210-like full-span airframe: 324-box
  5-surface mesh (1000-spaced CAERO1 EIDs; 6000/7000 reserved for Step 66 body panels),
  quarter-MAC reference grid spliced into the fuselage load path with a z-down stability
  `CORD2R`, `SUPORT,900,35`, 1081.0 kg at 22.0 % MAC, four `SPLINE2` (DTHY = 0.0) plus an
  `ATTACH` on the fin, a part-chord 32-box elevator on the straight ⅔-chord line, two
  `MONPNT1` + two `MONPNT3`, three `MASSSET` cases (996.0/1201.0/1560.0 kg exercising
  DELETE/ADD/REPLACE and an offset CONM2), and the full `MLOADS` chain.
- `..._trim.bdf` (1g cruise + 2.5g pull-up), `..._massset.bdf` (payload sweep),
  `..._mloads.bdf` (elevator-ramp transient), `..._section_data.csv`.
- `docs/20_theory/02_realistic_airplane_sol144.md` — tutorial: the deck layer by layer with
  a "what breaks if you get this wrong" note per layer, then the f06 read block by block
  against hand-check anchors.

Results: CL closes on n·W at both load factors (rel 1e-6), rigid CZ_α = 5.33 /rad with the
elastic-restrained column +3.5 % on it, divergence at 23× the cruise q, elevator −3.91 °/g,
whole-aircraft `MONPNT1` = n·W with `MONPNT3` ≈ 0 (1.5e-11 N).

**The correction is pre-baked from 3D-informed section data**, and that is the family's
central lesson. A VLM strip already carries the finite-wing downwash, so its installed slope
(0.086 → 0.047 /deg on this wing, 0.044 /deg on the HTP) is far below the 2D section value;
tabulating the 2D slope and letting WT2 enforce it double-counts the downwash and drives the
wing alone to an unphysical 6.0 /rad. The committed table is anchored to the model's own 3D
strip loading and scaled to the Helmbold AR-7.72 target, so the correction adds camber,
washout and section moment (CL₀ 0 → 0.099) while moving the lift slope only 5.21 → 5.33 /rad.

Also in this step:
- **Wing stiffness calibrated** rather than inherited — the previous PBAR values left the
  wing effectively rigid (+0.44 % elastic, divergence 175× q). Established empirically that
  `I2`, not `I1`, resists flapwise bending for a wing CBAR along global Y with orientation
  vector (1,0,0); the inherited comment had them swapped. Cross-section area re-sized as the
  mass property it also is (the old `A = 0.020` fuselage was 564 kg of structure at
  CG x = 4.06, which put the design CG out of reach).
- **First `ATTACH` card in any `.bdf`/`.dat` in the repo** (the fin), closing the coverage
  gap found during DEF-M11 — the card had only ever been exercised by Python fixtures.
- **`MLDCOMD` tables are absolute, hence mass-case specific.** First coverage of MLOADS ×
  MASSSET: a table authored for the baseline trim does not start at another mass case's
  trimmed elevator, so the run begins with a step input. Deck-authoring property, not a
  solver defect — re-authored for the case, the initial condition reproduces to 3e-16.
  Documented in `05c_sol144_maneuver.md`.
- **Docs fix:** `02_card_reference.md` described the `AESURF` `CID1` hinge as that system's
  **x**-axis; the code uses the **y**-axis (`integration.build_djx` → `R[:, 1]`). Following
  the documented convention yields an identically-zero elevator column and an unexplained
  singular-matrix failure in the trim solve.

Gated by `tests/aero/test_cessna210_flagship.py` (24 checks, ~28 s), including a wing-root
inertia-relief gate (bending per unit weight falls 0.760 → 0.635 → 0.586 as fuel enters the
wing) that no other test covered.

### Removed

- `sample/airplane_aero.bdf` (its NCHORD/NSPAN box-aspect-ratio sizing rationale moved into
  the flagship bulk header), `sample/cessna210_aero.bdf` and
  `sample/cessna210_section_data.csv` — superseded by the flagship family.
  `tests/aero/test_cessna210_example.py` is re-pointed at the flagship with its numeric
  assertions **re-derived** for the 3D-informed table (they were tied to the old flat 2D CSV).
- `sample/cessna210_body.bdf`, `sample/cessna210_strip.bdf` and
  `sample/cessna210_body_section_data.csv` (Step 66) — SOL 101 decks whose correction ladder
  never reached a trim. Folded into the flagship family; `test_cessna210_body_example.py`,
  `test_body_correction.py`, `test_strip_body.py` and `test_section_data.py` re-pointed, and
  the no-`SUPORT` load-injection warning they happened to cover is now built explicitly in
  `test_sol144_body_injection.py` rather than relying on a deck to keep that property.

**Offset-tip-mass coupled bending-torsion sample deck (2026-08-01)**

`sample/val_cantilever_offset_mass_modes.bdf` — a SOL 103 cantilever with a tip CONM2 whose
CG sits 1.5 m off the elastic axis (m = 5000 kg, I11 = 5000 kg·m²). The offset mass block
(the `m·[r]×` translation-rotation coupling plus the `m·d²` parallel-axis term) produces two
genuinely coupled bending-torsion modes: f₁ ≈ 0.1489 Hz (bending-dominant, ~10 % twist
participation) and f₂ ≈ 0.7466 Hz (torsion-dominant). The deck header carries the tip-dominant
2-DOF closed form with Rayleigh beam-mass corrections; the FE result matches it to 1.4e-5 /
9.6e-4 relative. Unlike V12 (which SPCs everything but Rx), both partitions stay free — this
is the shipped demonstration that a mass off the elastic center couples the mode families.

Gated in CI alongside the VAL2 decks: `tests/integration/test_sample_verification.py` gains
`TestValCantileverOffsetMassModes` (3 tests — coupled-pair frequencies vs the closed form at
rel 2e-3, twist-participation ratios of both mode shapes, and a decoupling check that zeroing
the CONM2 offset separates the families). Docs: `04_modal_analysis.md` verification Case 6,
`00_program_overview.md` VAL2 table row.

Alongside it, the 2026-08-01 torsion-capability review recorded the three known torsion gaps
as backlog items (`docs/30_future/00_backlog.md`, Phase 2+ table): CBAR end offsets (WA/WB),
shear-center offset / PBAR I12 bend-twist coupling, and restrained warping of open
thin-walled sections.

**VAL2 — closed-form CI gates for the four sample verification decks (2026-08-01)**

The four `CLAUDE.md` "Verification Test Cases" are now enforced by CI against the decks that
ship them. Previously they were exercised only by `docs/20_theory/00_beam_methods.ipynb`,
which CI never runs — the V1–V20 suite gates its own private decks under
`tests/integration/bdf/`, not `sample/` — so a regression in the decks users copy could reach
a release unnoticed.

`tests/integration/test_sample_verification.py` (11 tests, 4 solves, 0.6 s) parses each
shipped deck, solves it through `run_sol101`/`run_sol103` and asserts the analytical result:

| Deck | Gates |
|------|-------|
| `sample/val_cantilever_static.bdf` | tip Tz = PL³/3EI, tip Ry = PL²/2EI, root Fz = P and My = −P·L |
| `sample/val_ss_static.bdf` | mid-span Tz = PL³/48EI, P/2 at each support |
| `sample/val_cantilever_modes.bdf` | f₁ (β₁ = 1.875104) and f₂ (β₂ = 4.694091), ascending-order guard |
| `sample/val_free_free_modes.bdf` | six rigid-body modes < 1e-3 Hz, mode 7 elastic (>1e3 separation), f₇ against the free-free closed form (β = 4.730041) |

Beam properties are read back out of the parsed deck rather than declared as module constants,
so a deck edit cannot silently drift away from the values a test compares against. Static
gates run at `rel = 1e-9` — the consistent Euler-Bernoulli formulation is exact at the nodes
for point loads, so the measured error is round-off (~1e-13 relative); modal gates run at
`rel = 1e-5` (f₁) and `2e-4` (f₂, f₇), 6–11× the measured discretisation error. Signs are
gated, not just magnitudes.

Note for anyone reading `val_cantilever_modes.bdf`: its header's "f₂ ≈ 2.58 Hz (XY)" comment
is stale — the deck's own `SPC1, 1, 12, …` suppresses the XY bending family, so f₂ is the
second XZ bending mode at 16.16 Hz (mode 4, 71.95 Hz, is first torsion). No production code
and no CI-config change.

### Fixed

**DEF-M12 — correction-card export truncated under a strict 8-char free-field reader (2026-08-02)**

`aero/section_correction.card_lines` wrote every `W2GJ`/`AECORR`/`STRIPK` value as
`%.6E` (12–13 characters), so a strict NASTRAN/ZAERO free-field reader truncated each
field to its first 8 characters — e.g. `-3.490660E-02` read back as `-3.49066`, a 100×
silent corruption on the viewer's corrected-BDF download and the body-card exports
(the same defect DEF-M6 fixed for the `FORCE`/`MOMENT` load export). `card_lines` now
delegates to the shared `model/card_writers.write_card` serializer, routing every real
through `parser/bdf_field.fmt_real8`; NaN/inf now raise instead of silently writing
`NAN`. Width gates (every token ≤ 8 chars) added to the section-correction, strip-body,
and full-corrected-deck round-trip tests; the section-correction round-trip tolerance
relaxed `rel=1e-5 → 5e-4` (the 8-char floor for signed values, not exporter slop).

**Inline bulk data was silently discarded alongside an `INCLUDE` (2026-08-02)**

`parse_bdf` replaced the lines after `BEGIN BULK` with the included file rather than
appending to them, so cards typed into a driver deck vanished without a word. Found while
adding multi-`INCLUDE` support for the Step 66 body overlays.

**`parse_bdf` / `parse_bulk_file` accept a `Path`, not just a `str` (2026-08-01)**

Both readers were annotated `filepath: str` while only ever calling `open(filepath)` and
`os.path.dirname(os.path.abspath(filepath))` — all of which take any `os.PathLike[str]`. The
annotation understated what the functions accept, so every `parse_bdf(BDF_DIR / "model.bdf")`
call site was a type error (21 in `tests/integration/test_verification.py`, 6 in the viewer
tests) and the other 68 call sites carried a redundant `str(...)` wrapper to work around it.

Both signatures now take `StrPath = Union[str, os.PathLike[str]]`, a new alias in
`sbeam/types.py` (the first non-array alias there; documented in the
`docs/10_standard/00_program_overview.md` alias table). Runtime behaviour is unchanged — this
is an annotation widening only, and no call site needed editing.

While fixing this, both integration verification modules were brought up to the project's
"every function signature is annotated" standard: fixture return types and the test-method
parameters that consume them are now typed (`Sol101Fixture`/`Sol101BulkFixture` in
`test_verification.py`, `StaticFixture`/`ModalFixture` in `test_sample_verification.py`),
clearing 67 and 22 strict-mode errors respectively. These were invisible to CI — `pyrightconfig.json`
sets `"include": ["sbeam"]` — but Pylance applies strict mode to any open file, so the editor
disagreed with CI. Annotating `TestB3MultiSubcase._make_model` also pinned down that it returns
a `CaseControl`, not the `SubcaseControl` its sibling `TestR12NoLoadSid._make_model` returns.
`test_verification.py`'s docstring said "V1–V19" while the file has run V20 since the CBUSH
step; corrected.

**DEF-M2 — `solve_rigid_cl` now reports body-axis force/moment components (2026-08-01)**

⚠️ **Behaviour change on canted decks.** The rigid VLM path integrated lift as
`2·Σ Γ·‖Δs⃗‖`, crediting the whole Kutta–Joukowski force *magnitude* to body-z with no `n_z`
projection, and computed `CM` from the pressure form over lift surfaces only. `build_skj`
produces a genuine vector `F_j = area_j·n̂_j·cp_j`, and the normalwash RHS already carries one
`cos Γ` — so the trim/f06 totals scaled as `cos²Γ` while the rigid path scaled as `cos Γ`, an
`1/cos Γ` disagreement (1.1547 at 30° dihedral). Inside the viewer, the Aero tab's CZ/CM
metrics disagreed with the S&C derivative table *on the same tab*.

`CX`/`CY`/`CZ` are now the three columns of a single per-box force vector
`f_box = 2·Γ·width·n̂ ≡ skj @ cp`, summed over every box; `CM` is `−Σ Fz·(x_force − xref)`,
verbatim `sol144.pitch_moment`. The two paths are now identical **by construction**, gated at
1e-12 by the new V-AE3-DIH test on three canted decks. The `dy` variable was renamed `width`:
it is the panel width (setting `chord_box`, weighting the Trefftz integral), never the
vertical-force lever, and conflating the two roles was the defect.

Values that move, all explained by the deck's dihedral — measured at α = 3°:

| Deck | Wing dihedral | CZ and CM ratio (new/old) |
|------|---------------|---------------------------|
| `val_vlm_dihedral`, `val_vlm_anhedral`, `val_dihedral_trim` | 10.000° | 0.98481 = cos 10° |
| `val_wing_taper_dihedral`, `..._twist` | 5.000° | 0.99619 = cos 5° |
| `cessna210_aero`, `_body`, `_strip` | 1.504° | 0.99969 (load-weighted blend with the flat tail) |

The other 8 aero sample decks are planar and bit-identical. `CY` is now summed over every box,
so a canted wing's real side force is reported (it cancels to ~1e-17 on symmetric builds)
rather than being dropped because the surface was classified "lift". `cl_section` is
deliberately unchanged — it is a section *normal-force* coefficient `cn`, which is what the
section-correction path ingests from CFD; that asymmetry is now documented at both ends.
`trefftz_cdi`'s internal `CL_l` was projected so `CDi = CZ²/(π·AR·e)` holds against the
returned `CZ`; the nonplanar-wake `Di` kernel itself is a separate physics question, raised as
backlog **DEF-M14** rather than changed silently here.

**DEF-M11 — ATTACH force transfer completed for canted and vertical panels (2026-08-01)**

`_build_attach_rows` (`sbeam/aero/spline.py`) filled only the z-displacement row of `g_disp`
— `Tz` plus the z-component of `ω×r`. Since `g_disp` is copied into `g_load`, the operator
whose transpose transfers box forces to the structure, the in-plane `Fx`/`Fy` of any
non-z-normal ATTACH box never reached the master grid, taking the roll and yaw moments with
them. On a 26.57° dihedral panel a true box force of `(0, −0.5, 1.0)` transferred as
`(0, 0, 1.0)` — half the lift dropped as side force — with `Mz` entirely lost and `Mx` short
by the `Fy·rz` term; a vertical fin panel transferred nothing at all. All three rows now
carry the full rigid-body transform `u = t + ω×r` (translation identity plus `skew(ω)·r`),
so `g_dispᵀ f` is the exact `F = Σ f_j`, `M = Σ r_j × f_j`, completing the pairing with the
box-normal-general `g_slope` from DEF-H1.

**No shipped result changes.** For a z-normal panel the box force is pure `Fz`, so the added
rows multiply by zero — gated by a bit-identity test. The audit also found that no `.bdf` or
`.dat` file in the repo contains an `ATTACH` card at all; the card is exercised only by
Python-built test fixtures, which is now logged as a sample-coverage gap in the backlog.

New gates in `tests/aero/test_spline.py` (`TestAttachInPlaneForceTransfer`): V-B3d-DIH
(dihedral, all six components to 1e-14), V-B3d-VERT (fin), and a kinematic-exactness check
that `g_disp @ u` reproduces `t + ω×r` per box. All three were confirmed to fail against the
pre-fix source.

### Changed

**DEF-M deliverable-integrity batch — M5, M6, M7, M10 (2026-08-01)**

Four defects in what *leaves* the program — the f06 tables, the exported bulk-data cards and
the shipped sample decks. No solver math changed; every fix is at the handoff boundary.

- **DEF-M6 — exported `FORCE`/`MOMENT` cards now fit the NASTRAN 8-character field.** The
  exporter wrote 12-13 character reals into a comma free-field card; free field does not
  exempt a card from the 8-character width, so a strict reader truncated `4.715932E+03` to
  `4.715932`. New `sbeam/parser/bdf_field.py` provides `fmt_real8`, which picks whichever of a
  fixed-point or NASTRAN implicit-exponent spelling reproduces the value more closely, and
  `parse_real`, which `bdf_reader._to_float` now delegates to so the read and write formats
  are one definition. Non-finite values raise instead of writing `NAN` into a card.
  **0 oversized fields across 1456** exported over the four HA144A decks, from 66 in one
  export. Two per-grid export round-trip tolerances moved `1e-6` -> `1e-5`: that is the
  8-character field floor (a sign costs a significant figure), not exporter slop.
- **DEF-M5 — the critical maneuver sample is one metric on one numbering.** The selector
  (`argmax ‖closure‖`, the aero/inertia *balance residual*, ~0 on a balanced maneuver), the
  f06 label, the printed column (`max|net_loads|` over all six DOFs, mixing forces and
  moments) and the MLDPRNT index (0-based vs the f06's 1-based) were four different things,
  and the exported critical-sample BDF was taken at a sample the table disowned. All now use
  `results.peak_grid_force` — the peak per-grid net translational force — on 1-based
  numbering. `CLOSURE_F`/`CLOSURE_M` stay in the MLDPRNT table as the balance diagnostic
  they are.
- **DEF-M7 — f06 maneuver time-history columns align with their headers.** 15-character
  header cells over 13-character data drifted a full column with 5 trim variables; header
  and rows now share one `_FIELD_W`.
- **DEF-M10 — the HA144A whole-aircraft `MONPNT3` accounts for all of the inertia.**
  `SET1 1310` omitted grid 97 (93.236 slug, exactly 18.75 % of the model), so the
  `WHOLE AIRCRAFT` monitor reported ~+3000 lb of phantom lift on a balanced trim; it now
  closes to 0. The same defect was found and fixed in `ha144a_fullspan_mloads.bdf` and
  `ha144a_massset_sweep.bdf` (which also omitted the four fuel-overlay stations). New solver
  warning when a monitor integrates the *whole* aero load but only part of the mass — scoped
  that way so it cannot fire on deliberate section cuts, and measured against the active
  MASSSET case rather than every `CONM2` card.

Two follow-ons filed while verifying, both the same defect classes in adjacent code and
neither in this batch's scope:
- **DEF-M12** — `aero/section_correction.card_lines` writes the same oversized fields into
  `W2GJ`/`AECORR`/`STRIPK` correction cards and should route through `fmt_real8`.
- **DEF-M13** — four more f06 blocks (monitor totals, displacement vector, bar forces, bar
  stresses) carry the same header/data column drift DEF-M7 fixed in the maneuver table.
  Numbers are correct; the listing layout is not.

**Project-wide type annotations + pyright CI gate (2026-07-30)**

- New `sbeam/types.py` with the shared aliases every physical quantity now uses:
  `FloatArray`, `ComplexArray`, `IntArray`, `BoolArray`, `SparseMatrix`, `LuFactor`.
  All 275 bare `np.ndarray` annotations and 488 bare `dict`/`list`/`tuple`/`set`
  annotations across 41 modules are now parameterised; the type information moved out of
  trailing comments and into the signatures (`BulkData` alone gained 54 field types).
- New `pyrightconfig.json` (strict, Python 3.9) and a `pyright` step in CI after `ruff`;
  `pyright` added to the `dev` extra. The three unknown-type rules and
  `reportConstantRedefinition` are disabled with the rationale documented in
  `docs/10_standard/00_program_overview.md` §Coding Standards.
- `Optional` dereferences that could raise a bare `AttributeError` now go through explicit
  guards: `require_aeros(bulk)` (`BulkData.aeros`) and `AeroModel.require_g_disp()` /
  `require_g_slope()`, each raising a descriptive `ValueError`.
- Cross-module helpers promoted from private to public names, matching what they already
  are in practice: `_get_transform` → `get_transform`, `_node_dofs` → `node_dofs`,
  `_build_inertial_cols` → `build_inertial_cols`, `_get_suport_local` → `get_suport_local`,
  `_compute_rigid_derivs` → `compute_rigid_derivs`, `_pitch_moment` → `pitch_moment`,
  `_urdd_rcsid_to_basic` → `urdd_rcsid_to_basic`, `_load_resultant` → `load_resultant`,
  `_check_conditioning` → `check_conditioning`, `_pair_to_bdf` → `pair_to_bdf`,
  `_card_lines` → `card_lines`, `_build_id_to_k` → `build_id_to_k`,
  `_nchord_per_caero` → `nchord_per_caero`, `_emit_force_moment_cards` →
  `emit_force_moment_cards`, `_RATIO_WARN` → `RATIO_WARN`.
- `AsetReduction.reduce_matrix` gained `@overload`s so a dense input (or `dense=True`) is
  typed as returning `FloatArray` rather than the dense-or-sparse union.
- Behaviour is unchanged throughout: the full suite is identical before and after
  (1187 passed, 6 xfailed).

### Deprecated

**DEF-H2 + DEF-H3 — `AECORR METHOD=WT1` deprecated (2026-07-31)**

- The WT1 per-strip force-matching AIC correction is deprecated. It still parses and runs
  unchanged — no numerics were altered — but the parser now raises a `UserWarning` naming
  both defects and pointing at `WT2` / the section-correction path.
- **DEF-H2:** `build_aero_model` hands `apply_wt1` the Prandtl–Glauert-compressed boxes, so
  the reference strip force is integrated over compressed areas and chords while the Göthert
  `1/β` factor and the Γ→ΔCp conversion (physical chords) are applied afterwards. The
  delivered strip force is `f_target/β²` — measured at exactly **1.5625 (= 1/0.64) at
  M = 0.6**, a 56 % overshoot. Exact at M = 0 only, which is where all four pre-existing WT1
  tests ran.
- **DEF-H3:** `apply_wt1` groups strips by `box.i_span`, which restarts per parent CAERO1, so
  a card selected for one surface rescales every surface sharing an `i_span` index. Measured
  on a wing+tail deck: wing and tail are scaled by the *same* per-`i_span` ratio, so the tail
  is corrupted although no card names it and the wing misses its own target.
- **Deprecated rather than fixed** — `WT2` is genuinely multi-surface and
  `section_correction.py` divides by β, so both are correct and strictly more capable; WT1
  offers no capability they lack. Both defects are pinned by new characterization tests in
  `tests/aero/test_corrections.py` so they cannot drift silently. Hard removal is deferred to
  a release boundary and tracked as backlog **DEF-R7**.
- Docs: `05a_aero_vlm.md`, `02_card_reference.md`, `05_aeroelastics.md`, `01_beam_model.md`
  and theory §3.3 mark WT1 deprecated. Two false claims were corrected in the process — 05a's
  "`WKK` and `WT1` still act on the primary CAERO1 only" (deleted; also struck from DEF-L6),
  and the card-reference rule that WT1's `f_target` length matches "the number of distinct
  span strips in the CAERO1" (it is counted model-wide).
- No shipped deck is affected: no `AECORR` card appears anywhere in `sample/` or
  `tests/**/*.bdf`.

### Fixed

**DEF-M silent-input batch — M4, M8, M9 + DEF-R5, DEF-L1, F1 (2026-08-01)**

Six defects, one theme: the deck said something, the program read it, discarded it, and
reported a converged answer anyway. **Several previously-accepted decks now fail loudly** —
that is the point of the batch, but it is a breaking change for any deck relying on the
silent behaviour.

- **F1 — colliding NASTRAN box IDs are now fatal.** A CAERO1 owns the `NSPAN*NCHORD`
  consecutive box IDs from its EID, so two CAERO1s numbered closer together overlap. The
  ID formula was reimplemented three times, each last-wins: on a 2×(30×2) case **10 of 120
  boxes were silently unreachable**, and `MONPNT1` resolves AELIST box IDs through that map
  with a direct lookup, so a collision dropped a box's load from the monitor total. New
  `panel.build_box_id_map` is the single derivation and validates once in
  `build_aero_model`; `AeroModel.require_box_id_to_k()` serves all four consumers.
  `mirror.py` now clears the box-ID *span*, not just the EIDs, when offsetting a mirrored
  half-model.
- **Sample decks renumbered.** Eight decks collided (`airplane_aero`,
  `cessna210_aero`/`_body`/`_strip`, `val_vlm_dihedral`/`_anhedral`/`_rect_ar8`/`_byu_wing`)
  and are renumbered to **`EID = 1000 × k`**, with the `SPLINE0` box ranges and the
  section-data CSV `caero` columns updated in lockstep. Results are **bit-identical** —
  `caero.eid` is a label that never enters an arithmetic expression, and meshing is in
  sorted-EID order.
- **DEF-M8a — W2GJ.** Duplicate cards per CAERO1 (silently shadowed by a bare `break`),
  short data (silently zero-padded) and long data (silently truncated) are all fatal. A
  W2GJ naming a CAERO1 not in the model — previously dead data no loop ever visited — is
  reported by the new `build_wg_all`.
- **DEF-M8b — WKK.** Was selected by the primary (lowest-EID) CAERO1 and applied to every
  box: a multi-surface deck hit a raw numpy shape error and a WKK on a non-primary surface
  was ignored. Now a per-surface scatter with length, duplicate and zero-weight checks (a
  zero weight makes the corrected AIC singular).
- **DEF-L1 — STRIPK, body targets, section data.** Duplicate STRIPK per CAERO1 and short
  STRIPK data (was a silent fall-back to PSTRIP `SLOPE0`) are fatal; `parse_body_targets`
  NaN-checks the four required TOTAL columns; `build_body_correction` rejects a PSTRIP
  panel; `validate_section_data` gains an optional `caero_eids` binding and a duplicate-eta
  check grouped by `(caero, var, mach, a_lo, a_hi)`.
- **DEF-M9 — an SPC on an RBE2/RBAR/RBE3-dependent DOF is now fatal.** It used to be
  filtered out of `reduce_to_aset` silently: the constraint never applied, the DOF stayed
  free to follow its master, and no reaction was reported. The error names every offending
  grid/DOF and the owning element. Verified safe first — no deck in `sample/` or `tests/`,
  and no inline fixture, trips it.
- **DEF-R5 — `sol101` ported onto the shared `reduce_to_aset`.** It hand-rolled the same
  reduction including its own copy of M9's bug, so the fix now lands once for SOL 101, 103,
  144 and the maneuver solvers. Verified numerically inert: displacements, reactions and
  CBAR end forces bit-identical across 31 decks.
- **DEF-M4 — `LOAD` in a TRIM subcase now raises.** `run_sol144_trim` never read
  `subcase.load_sid`; the trim RHS has no `f_struct` term, so the request vanished. The
  error points at `run_aeroelastic_static`, which does support it. Adding `f_struct` to the
  trim RHS is backlogged separately — it is a capability change with unresolved physics.
- `AsetReduction.expand_to_g` gains a no-rigid-elements fast path, so the SOL 101 port does
  not turn a cheap scatter into an O(n²) identity matvec on every static solve.
- Two stale "inverts via lstsq" docstrings corrected to `np.linalg.solve`.
- **Retired:** `test_partial_w2gj_data_fills_remaining_zeros`, which pinned the silent
  zero-pad as intended behaviour.

**Q4 + DEF-M3 — one mass model for `M_ax` (2026-07-31)**

- **`build_inertial_cols` is now `M_ax = −M_gg·Φ_r`**, formed from the same consistent
  `assemble_global_mass` the elastic equations use, instead of a separate hand-rolled
  *lumped* inertia model. The `M_ax = −M_aa·Φ_r` identity is now definitional rather than
  incidental (`reduce_rect` is `Tᵀ·` and `T Φ_r_a = Φ_r_g`).
- **Fixes DEF-M3** — the inertia-relief columns silently ignored CONM2 offset transport
  (the *grid* position was used as the moment arm, so an offset mass lost its parallel-axis
  `m·d²` inertia entirely), products of inertia (`i21/i31/i32` were never read, so yaw
  acceleration produced no roll reaction), CONM2 `CID` rotation, and PBAR `nsm`.
- **Fixes Q4** — lumped CBAR half-masses had no counterpart to the consistent-mass
  translation↔rotation coupling, so the identity broke on rotational rows whenever
  `rho > 0` (O(10 %) of the peak column value).
- **Behaviour change on decks with distributed CBAR mass or non-trivial CONM2s.** `M_ax`
  enters the trim equilibrium as `C_ax = q·Q_ax + M_ax` and is what `inertial_loads`,
  `net_loads` and the exported `FORCE`/`MOMENT` stress handoff are recovered from, so trim
  variables and maneuver loads move. Every shipped deck is **bit-identical** (all are
  CONM2-only with `rho = 0`); with `rho = 2700` forced onto `ha144a_fullspan_mloads`,
  ANGLEA goes 166.6637 → 166.7048 and peak displacement 33.193 → 33.447.
- **New `sbeam/assembly/rigid_body.py`** — `build_rigid_vectors_g`, the single derivation of
  the g-set rigid-body geometry, shared by `sol144.build_inertial_cols` and
  `modal_basis.build_rigid_modes` (which keeps ownership of the a-set restriction and its
  RBE3/RBAR round-trip check). It lives in `assembly/` because `modal_basis` imports
  `sol144`, so `sol144` cannot import back.
- **`build_inertial_cols` gained an optional `M_gg=` parameter** so callers that already
  hold the mass matrix do not assemble it twice; `assemble_aset_operators` and
  `run_sol144_trim` both pass theirs, removing a duplicate assembly from the trim path.
- New gates in `tests/aero/test_trim_urdd.py::TestInertialColsFullMassModel` check the
  closed-form rigid-body resultant (`F = −m a`, `M = −I_ref α`) rather than re-deriving
  through the same code path; the Q4 pin becomes
  `test_m_ax_identity_exact_with_consistent_cbar_mass` (exact to 1e-12 on all rows).

**Step 64 / DEF-M1 — SPLINE0 / un-splined box loads now enter the trim equilibrium (2026-07-31)**

- **Behaviour change — trim results on body-panel decks change by design.** Aero boxes with
  no structural spline (`SPLINE0`-declared body panels, or boxes no spline card covers)
  generate real force that reached the printed totals, the stability derivatives and MONPNT1,
  but never the trim force balance, `grid_loads`, MONPNT3 or the `FORCE`/`MOMENT` export.
  Since the A9 cruciform / A10 strip body workflows exist to carry residual Cm/Cn on exactly
  such panels, the printed aircraft and the balanced aircraft were different aircraft.
  Measured on the new `sample/ha144a_body_trim.bdf`: trimmed all-box lift missed the weight
  by **31.5 %** before the fix (21032 lb vs 15999 lb), and by **9.4e-15** after.
- Root cause: force transfer used the transpose of the displacement spline (the NASTRAN
  virtual-work convention), under which `u_box = 0 ⇒ f_g = 0` is a theorem — zero
  displacement necessarily meant zero load path. ZAERO avoids this with a separate
  force-mapping spline (`SPLINEF`); sbeam had adopted `SPLINE0`/`ATTACH` without it.
- **New third operator `g_load` = `g_disp` + rigid-load rows** (`aero/spline.py`), delivering
  each uncoupled group's exact 6-component resultant (all three force components) at a master
  grid. Read forward those rows are the rigid-body interpolation `u_k = u_m + θ_m × r_k`, so
  the virtual-work pairing is restored rather than broken: `SPLINE0` now means "`ATTACH` for
  loads, zero for incidence". `g_slope` stays zero — injected boxes load the structure but
  take no downwash from it — so `Q_aa` gains rows at the master grid but no columns.
- **`SPLINE0` gains field 5 `GRID`** naming the master structural grid; blank defaults to the
  SUPORT grid. `ValueError` on an unknown grid; `UserWarning` (never a raise) when a deck has
  neither, so SOL 101 body-panel decks such as `sample/cessna210_body.bdf` still build.
- New `build_spline_operators()` returning `SplineOperators(g_slope, g_disp, g_load, covered,
  injections)`; `build_g_spline()` kept as a kinematics-only wrapper. `AeroModel` gains
  `g_load`, `load_injections` and `require_g_load()`. All 13 force-transfer sites — `build_qaa`,
  `build_fg`, `Q_ax`, `grid_loads`, `compute_structural_loads`, `maneuver_qs`, the Step 61 modal
  GAFs — now use `g_load`; the viewer's displacement overlay deliberately stays on `g_disp`.
- New f06 `INJECTED AERO LOADS` block (source card, master grid, box count, resultant), emitted
  only when injection is active, so decks without uncoupled boxes are byte-identical.
- New sample `sample/ha144a_body_trim.bdf` (full-span HA144A + `PSTRIP` cruciform body panels)
  exercising both master-resolution paths; new gates in `tests/aero/test_spline.py` (V-M1a–f),
  `tests/integration/test_sol144_body_injection.py` and `tests/parser/test_aero.py`.
  Fully-splined decks are bit-identical (`load_injections == []` asserted).
- Follow-on backlogged: `SPLINEF`, the general distributed force-mapping spline (one master
  grid is exact for the global balance, approximate for local internal loads).

**DEF-H1 — ATTACH `g_slope` pitch sign inverted, spurious roll incidence (2026-07-31)**

- `aero/spline.py` wrote `g_slope[..,Ry] = -1.0` and `g_slope[..,Rx] = +1.0` for ATTACH-
  splined boxes. Since `g_slope` carries nose-up-positive incidence (`build_djk = -I`),
  nose-up pitch of a master grid produced washout and unit roll injected incidence that
  does not physically exist — so every ATTACH deck ran with sign-inverted aeroelastic
  feedback through `Q_aa`, trim and divergence. Measured end-to-end on a splined
  cantilever at q=800: the ATTACH route reported a 7 % lift *gain* where the validated
  SPLINE2 route gives a 1.2 % loss. No shipped sample deck uses ATTACH.
- The slope rows are now derived from the box normal —
  `g_slope[..,Ry] = +n_z`, `g_slope[..,Rz] = -n_y`, `Rx` zero, from
  `α = -(ω × x̂)·n̂` — which reduces to the correct `+1 / 0` for a flat panel and also
  handles dihedral and vertical ATTACH panels, unlike the previous constants.
- Tests: V-B3b corrected to `+1`; new V-B3e (roll → zero incidence), V-B3f (ATTACH matches
  SPLINE2 under a general rigid rotation) and a new `tests/aero/test_attach_sol144.py`
  V-B3g solver-level regression. Each was confirmed to fail against the pre-fix source.
- Docs: `05b_splining.md` kinematics and gate list re-derived (its "energy consistency"
  line had carried the wrong sign too), `02_card_reference.md` sign convention added,
  theory §4.4 corrected — it claimed ATTACH reuses the RBE2/RBE3 machinery, which it never
  did. The remaining `g_disp` z-row-only limitation is logged as backlog DEF-M11.

**Dead code and red CI lint (2026-07-30)**

- `ruff check sbeam/` had been failing (44 findings; 29 of them present 30 commits back).
  All unused imports and dead locals removed across `sbeam/` and `tests/`; the CI lint step
  now covers `tests/` as well. Three of the findings were introduced by Step 61
  (`maneuver_qs.py` kept importing `build_inertial_cols`/`get_suport_local` after they moved
  to `modal_basis`, plus a dead `grid_index` local).
- Removed two private SOL 144 helpers left dead by the Step 59/61 refactors:
  `_compute_aset_data` (superseded by `reduce_to_aset`) and `_compute_aero_forces`.
- `Sol144DivergResult` f06 output guarded `root.v_div` (`Optional[float]`) before formatting;
  `write_monitor_csv` guarded the MONPNT1 `aero`/`inertia`/`reaction` columns, which are
  `None` for aero-only monitors.
- `BodyCorrectionResult.cards` is typed `dict[int, tuple[W2gj, Union[Aecorr, Stripk]]]` —
  the strip-body builder stores `Stripk`, not `Aecorr`, so the two `*_cards_to_bdf`
  formatters now select by type instead of assuming one variant.
- `get_spc_dofs`, `assemble_global_mass`, `compute_gpwg` and `reduce_to_aset` declare their
  `Optional[int]` SID parameters (they were already called with `None`).

### Added

**Step 61 — Free-free maneuver modal basis + h-set operator set (2026-07-30)**

- New `sbeam/solver/modal_basis.py` — the basis layer of the Phase G0 modal architecture
  (Steps 61–63), built and validated **standalone**; the modal transient solver that consumes
  it lands with Step 62, so no analysis behaviour changes in this step.
  - `build_rigid_modes` — the single owner of the geometric rigid-body basis `Φ_r` (one column
    per SUPORT DOF, about `suport_pos`); `designs/rbmref_card.md` reuses it rather than
    deriving its own `B_target`.
  - `build_maneuver_basis` → `ManeuverBasis` (`Φ = [Φ_r | Φ_e]`, `M_hh`, `K_hh`, `M_rr`,
    elastic frequencies, rigid→trim-label map, diagnostics): one `solve_modes` call per job,
    mean-axis mass-orthogonalization of the elastic modes against `Φ_r`, NMODES truncation of
    the elastic partition only.
  - `build_hset_gafs` → `HsetGafs` (`Q_hh` via the reused `coupling.build_gaf`, `Q_hx`/`Q_hc`,
    the rigid-rate `B_hh`, `f_h0`, `C_hh = diag(2ζω)`); all operators dynamic-pressure free.
  - `assemble_aset_operators` — the shared a-set assembly for both maneuver paths, on top of
    Step 59's `reduce_to_aset`. `maneuver_qs` now calls it; its behaviour is unchanged.
- New `aero/integration.py::build_dj_rigidrate` — normalwash per unit *physical* rigid-body
  rate; each column is the corresponding `build_djx` column rescaled (plunge `−1/V`, pitch
  `c_ref/2V`, roll/yaw `b_ref/2V`), keeping the `Ω×r` geometry in one place.
- `MLOADS` gains fields 7–9: `NMODES` (retained **elastic** modes — rigid modes are always all
  retained), `METHOD` (EIGRL sid for the basis eigensolve, `0` = internal all-modes default)
  and `ZETA` (uniform elastic modal damping ratio). The shipped quasi-steady solver parses and
  warns that it ignores all three until Step 62.
- `TRIM` gains the sbeam `RHOREF` pseudo-label (`TRIM, 1, 0.9, 40.0, RHOREF, 2.3769-3, ...`):
  the freestream density, used only for `V = √(2q/ρ)`, which the transient rate terms require.
  Back-compatible — decks without it are unaffected; `Trim.velocity()` raises when it is absent.
  `sample/ha144a_fullspan_mloads.bdf` updated to carry it.
- 30 new tests: `tests/solver/test_modal_basis.py` (the five Step 61 gates — basis
  orthogonality, `M_rr` vs GPWG, the `M_ax = −M_aa Φ_r` identity, `Q_hh`/`K_hh` vs the static
  ROM, `K_hh` rigid block — plus condensation, truncation and error paths), plus
  `TestBuildDjRigidRate` and the new TRIM/MLOADS card cases.

**Step 60 — `MASSSET` payload / mass cases for static SOL 144 (2026-07-30)**

- New `MASSSET` bulk card (`Massset` in `model/mass.py`, `bulk.masssets`): a named mass
  configuration built from the baseline model mass — `SCALE` multiplies the baseline, then
  `ADD` / `REPLACE` / `DELETE` continuation rows overlay, swap, or drop CONM2 cards.
  `REPLACE` takes (baseline EID, overlay EID) **pairs**. EIDs named by `ADD` or by a
  `REPLACE` overlay slot are marked overlay-only (`bulk.overlay_conm2_eids`) and excluded
  from the baseline mass; an EID may not be both overlay and baseline.
- Case-control `MASSSET = sid` per subcase (`SubcaseControl.massset_sid`), MSC-style.
- New `model/mass_overlay.py`: `resolve_mass_case` / `effective_conm2s`.
  `assemble_global_mass`, `compute_gpwg`, `sol144._build_inertial_cols`, `run_sol144_trim`
  and `run_maneuver_qs` all take an optional `massset_sid` (`None` = baseline, unchanged).
  Only mass-derived quantities are rebuilt per case — stiffness, splines, the VLM AIC and
  the whole `AeroCache` are geometry/Mach-only and shared untouched across a sweep.
- Output: `Sol144TrimResult` gains `massset_sid` / `massset_label` / `massset_mass` /
  `massset_cg`; the f06 subcase header gains `MASSSET`/`LABEL`/`MASS` and `CG` lines when a
  case is selected (baseline f06 output is byte-identical to before); load-card exports stamp
  the case in their comment block; the viewer GPWG panel gains a mass-case selector and the
  analysis-plan summary names the case per subcase.
- New sample deck `sample/ha144a_massset_sweep.bdf` — full-span HA144A, one TRIM card, three
  payload conditions (EMPTY 16000 lb / HALFFUEL 18500 lb / FULLFUEL 21000 lb) exercising all
  three ops.
- 42 new tests (`tests/parser/test_massset.py`, `tests/aero/test_massset_sweep.py`): card
  round-trip and every negative case; the equivalence gate (a MASSSET case is identical to a
  hand-edited deck with the same final CONM2 set — same `M_gg`, GPWG and trim); baseline
  unchanged; per-case Step 53 closure ≈ 0 and lift = case weight; three subcases sharing one
  `AeroModel` (object identity); heavier case ⇒ larger trimmed ANGLEA and further-aft CG.
- `mirror_halfspan` now rejects decks containing MASSSET cards — whether a payload item
  mirrors is model intent, not geometry.

### Changed

- **`*.monitor_loads.csv` gains two columns** (`massset`, `mass_case`) after `case`, naming
  the mass configuration each row was integrated at (`BASELINE` when no MASSSET is selected).
  Consumers that index the CSV by column position rather than header name need updating.

**Step 59 — shared `reduce_to_aset` a-set reduction (behavior-identical refactor, 2026-07-06)**

- New `sbeam/assembly/reduction.py`: `reduce_to_aset(bulk, grid_index, spc_sid)` returns an
  `AsetReduction` dataclass (`T`, `dep_dofs`, `red_dofs`, `free_local`, `free_dofs`) with
  `reduce_matrix` / `reduce_rect` / `reduce_vector` / `expand_to_g` methods — the single owner
  of the RBE3/RBAR-then-SPC g-set → a-set reduction previously duplicated across
  `sol144._build_qaa_aset`, `sol144._compute_aset_data`, `sol103.run_sol103`, and
  `maneuver_qs._assemble_operators`. All four consumers re-pointed;
  `sol144._compute_aset_data` and `sol144._expand_to_g` retained as thin wrappers/aliases.
- `Sol103Result` gains optional a-set eigendata fields `phi_free`, `free_dofs`, `K_free`,
  `M_free` (default `None`), populated by `run_sol103` — the retention consumed by the
  Step 61 modal basis and the `matrix_gaf_export` GAF loop.
- Behavior-identical: full suite unchanged, SOL 103/144 f06 and all
  `ha144a_fullspan_mloads.bdf` maneuver/monitor/load exports verified bit-identical pre/post
  (modulo embedded run timestamps). New `tests/assembly/test_reduction.py` (11 tests) proves
  equivalence against the pre-refactor reduction logic on an RBE3+SPC model.

### Documentation

**`docs/10_standard/05_aeroelastics.md` split by area (2026-07-05)**

- The 1,842-line aeroelastics code-standard guide is split into three area guides:
  `05a_aero_vlm.md` (Phase A — VLM, AIC corrections, CHORDCP, section synthesiser, body
  panels, viewer aero tab), `05b_splining.md` (Phase B — SPLINE2/ATTACH/SPLINE0,
  `build_g_spline`, load transfer), and `05c_sol144_maneuver.md` (Phases C + G0 — SOL 144
  trim/derivatives/divergence, running & output, transient maneuver loads, monitor points).
- `05_aeroelastics.md` retained as the index: architecture overview, validation status,
  supported-card table, and the file map. All section content carried over verbatim
  (heading-diff verified against the pre-split file).
- Phase-specific cross-references re-pointed (`02_card_reference.md`,
  `01_aeroelastics_theory.md`, backlog, CLAUDE.md, `docs/00_INDEX.md`); generic references
  continue to resolve via the index.

**Critical design review of `docs/30_future` + backlog restructure (2026-07-05)**

- `docs/30_future/00_backlog.md` rewritten as a priority-ordered plan (P1–P12 across four
  tiers) toward a production aeroelastic process: SOL 144 early-design sufficiency first
  (Steps 59–63 Phase G0 plan with `MASSSET` payload sweeps pulled forward to Step 60,
  monitor section cuts, viewer authoring), then SOL 145 + DLM (Phase D). All six
  `designs/*` proposals reviewed with recorded verdicts; stale prerequisites flagged
  (AE4 closed by AC7; `matrix_reuse_store` Phase 0 already delivered by Step 56/AC5);
  single owners assigned for shared infrastructure (`reduce_to_aset` → Step 59,
  rigid-basis builder → Step 61 with RBMREF folded in, MKAERO1/export bundle →
  `matrix_gaf_export`).
- Closed-item summaries (AC1–AC8, Phase G0 increment 1, monitor Phase 1, Steps 50–58)
  removed from the backlog — all were already fully recorded in
  `docs/40_history/00_completed_development.md`.
- `docs/30_future/02_static_aero_zaero_review.md` archived to `docs/40_history/archive/`
  (all 8 goals actioned via now-closed steps); `docs/00_INDEX.md` updated.
- **Completed-development record split by area (2026-07-05):**
  `docs/40_history/00_completed_development.md` (4500+ lines) split into seven area files —
  `01_program_foundation.md`, `02_sol101_static.md`, `03_sol103_modal.md`,
  `04_viewer_gui.md`, `05_aero_vlm_spline.md`, `06_sol144_static_aeroelastic.md`,
  `07_maneuver_transient.md` — with `00_completed_development.md` retained as the index
  (file map, defect-ID legend, principles). All 130+ step/defect entries carried over
  verbatim (verified by heading diff). `CLAUDE.md` step-completion rule, `docs/00_INDEX.md`,
  and the release-process doc updated to point at the area files.
- **H1 (2026-07-05):** `docs/30_future/01_static_aero_plan.md` pruned per its own
  self-removal rule — the closed Step 39–58 bodies (duplicated in `40_history`) replaced by
  a one-line delivered-step map, and the Phase D/E/F/G0/G placeholders retired in favour of
  `designs/dlm_rfa_flutter_gust.md` + the backlog. Retained as a compact architecture
  reference (layer diagram, matrix nomenclature, as-built module map, references,
  validation-case index).

### Fixed

**High-q flexible-coupling fidelity (AE14) — Step AC7 (2026-07-05)**

- **HA144A full-span deck: fuselage PBAR doubled** — the mirror of the MSC half-span deck
  had doubled the centreline masses but not the centreline fuselage stiffness, so the
  full-span fuselage (carrying both wings) flexed ×2. This drove most of the 5–28% q=1200
  restrained-derivative errors, the wrong-signed rate-column increments, **and the entire
  AE8a "accepted trim bias"** (superseded: q=40 trim now matches NASTRAN Listing 7-2 to 5
  digits, ANGLEA 0.16918 vs 1.6919E-1).
- **SPLINE2 rewritten as the NASTRAN infinite beam spline** (MSC Aeroelastic UG
  Eqs. 2-48…2-63), replacing the cubic Hermite: spline axis = CID **y-axis** (MSC
  convention), rigid chord arms (off-axis SET1 grids legal; the EA-collinearity
  restriction is gone), `DTOR = EI/GJ` now used, `DZ`/`DTHX`/`DTHY` as attachment
  flexibilities (0 = rigid, > 0 = spring, negative = detached; field `dthz` renamed
  `dthy` per the MSC card). Fixes the canard chordwise-camber contamination and the
  missing twist-gradient term; rigid-body modes exact by construction. The HA144A deck's
  MSC SPLINE2/SET1/CORD2R card values are restored verbatim; `val_dihedral_trim.bdf` and
  the cantilever test deck converted to the new convention.
- **Result:** q=40 restrained columns all ≤0.20%; q=1200 CZα/CZq/CMq gated live (≤2/2.5%,
  restrained and unrestrained). The remaining moment/ELEV residual (3–5%, wing-root TE
  boxes behind the canard — steady-VLM vs k→0-DLM interference) is documented and
  re-scoped as backlog Step AC8/AE15. q_div sentinel re-pinned 4034 → 3809.8.

### Added

**CFD/wind-tunnel steady-pressure injection (CHORDCP) — Step 54 / AC6 (2026-07-05)**

- **New `CHORDCP` card** (sbeam extension): per-box physical steady Cp of a CAERO1 at a
  required reference AOA (ALPHREF, degrees; optional data MACH). When present, the SOL 144
  mean flow is the injected CFD/test distribution instead of the program-computed W2GJ
  baseline, and the trim perturbs about the measured operating point with an **absolute**
  solved ANGLEA.
- **Equivalent-normalwash substitution** at assembly (`corrections.apply_chordcp` +
  `aero_model._apply_chordcp_injection`): min-norm solve of the corrected wash→ΔCp
  operator over the VLM sub-block with `+ n_z·α_ref` re-referencing; composes with
  WKK/WT1/WT2 corrections and PSTRIP strip panels (strips keep their wash); dead-row
  (unreproducible) injected Cp raises. No solver load-path changes — all consumers
  (trim, maneuver, monitor points, viewer) pick the injection up through `aero.wg`.
- **v1 coverage rule:** every VLM CAERO1 needs exactly one card, one shared ALPHREF;
  KC7 validation and warnings (Mach mismatch, trimmed AOA > 2° from ALPHREF, W2GJ
  discard); `mirror_halfspan` rejects the card; f06 gains an `INJECTED OPERATING POINT`
  echo block; viewer flags active injection and blocks correction derivation on
  CHORDCP decks. Identity/scaling/integral acceptance gates in
  `tests/aero/test_chordcp.py`; docs: card reference, `05_aeroelastics.md`, theory §3.4
  (Eq. 13′). Partial coverage + viewer authoring recorded as backlog follow-ons.

**GUI — small viewer gaps closed — Step AC5 (2026-07-05)**

- **Maneuver exports in the viewer** — the transient-maneuver results view gained download
  buttons for the MLDPRNT ASCII time-history (`<stem>.mldprnt.txt`) and the critical-sample
  net-load BDF (`<stem>.maneuver_qs_loads.bdf`), built in-memory from the same
  `results/maneuver_output.py` builders the CLI uses (byte-identical content per subcase).
- **F06 transient-maneuver block** — new `build_f06_sol144_maneuver_text` (run summary,
  per-output-time MANEUVER TIME HISTORY table with the critical sample marked,
  critical-sample closure/displacement/CBAR detail), wired into **both** the viewer f06
  export and the CLI `.f06` (no maneuver f06 block existed anywhere before).
- **All six aerodynamic trim totals** — `sol144.py` now computes and stores total CY, CMx
  (roll), and CMz (yaw) (full 3-component `aero_moment_resultant` about the RCSID origin)
  alongside CZ/CX/CMy/CL_wind; shown as a second metrics row in the viewer trim view and
  added to the f06 AERODYNAMIC TOTALS block. (The backlog's "already computed" claim was
  wrong — these were new solver outputs.)
- **Body panels visually distinct** — `build_aero_box_figure(..., body_eids=)` draws body
  boxes as a separate purple "Body panels" legend trace: PSTRIP strip bodies automatically
  (`AeroBox.is_strip`), cruciform bodies via the EIDs remembered in
  `st.session_state.aero_body_eids` when the Aero Correction tab builds a body correction.
- **Bulk-aware SOL 144 run summary** — the pre-solve Planned-Analysis line now advertises
  hinge moments (AESURF), monitor loads (MONPNT1/3), aero totals, and the maneuver exports.
- **MLOADS sample deck** — `sample/ha144a_fullspan_mloads.bdf` (static trim subcase + an
  ELEV-ramp quasi-steady pitch-up MLOADS subcase); none existed before.
- **Docs** — `06_viewer.md` executive-control/SOL 144 run-path reconcile + all new UI
  documented; `05_aeroelastics.md`/`CLAUDE.md` output lists updated.
- **Tests** — f06 maneuver-block unit tests, trim-totals gates (lateral totals vanish on
  the symmetric HA144A; CY cross-checked per-box), body-panel trace-split tests, summary
  tests, and AppTest Flow D (MLOADS deck end-to-end in the viewer). Suite: 1075 passed.

**Wing-root interference residual investigated and accepted (AE15) — Step AC8 (2026-07-05)**

- Study A2 (`docs/20_theory/studies/a2_wing_root_interference.md`) closes the residual
  re-scoped from AC7: sbeam's VLM implementation is **exonerated** by an independent
  cross-check (DLR PanelAero substituted through the full SOL 144 chain agrees to 1.6e-8
  at operator level and to 4+ decimals on every derivative column); the q=1200
  moment/ELEV residual (2.9–5.3%) is attributed to a canard-wake/wing-root interference
  **discretization** difference — MSC's steady AIC is near-mesh-converged on the coarse
  8×4 mesh where a horseshoe VLM is not (sbeam at NCHORD=8–12 matches NASTRAN's
  coarse-mesh values to ~0.5–2.3%; strip-level confirmation at the pinned Listing 7-2
  trim state). Residual ACCEPTED; the six q=1200 gates stay xfail citing the study.
  No product code changed. Modeling guidance: align upstream/downstream spanwise
  breakpoints (misaligned canard staggers corrupt even rigid derivatives ±135–295%);
  use NCHORD ≥ 8 on wake-washed surfaces.

**SPLINE9 design proposal (2026-07-05)**

- **`docs/30_future/designs/spline9_hermite_beam_spline.md`** — design proposal for an
  sbeam-extension FE-consistent cubic-Hermite beam spline as an opt-in alternative to the
  NASTRAN infinite beam spline (SPLINE2 since AC7), rebuilt on the current conventions
  with the AC7-found twist-gradient defect fixed. Includes a convergence-study go/no-go
  gate to be run before any implementation. Indexed in `docs/00_INDEX.md`; summarized
  under "Future development" in the backlog.

**Minor solver warnings + cosine chordwise spacing — AE12/A7/A8 / Step AC4 (2026-07-05)**

- **SPLINE2 DTOR/DTHZ warnings (AE12)** — `build_g_spline` now warns when a SPLINE2 card carries
  a value the beam spline ignores: `DTOR ≠ 1.0`, or `DTHZ` outside {0.0, −1.0} (−1.0 is NASTRAN's
  "Rz detached", which matches sbeam's behaviour and stays silent — the HA144A decks run
  warning-free). The misidentified PG-normal half is closed with a guard-test pair
  (`TestPrandtlGlauertNormalCopy`) locking in that the normal copy is exact for all `mesh_caero1`
  output. Side finding: the HA144A cards carry only the benign detached values, exonerating AE12
  as the prime suspect for the AE14 high-q coupling gap (backlog AC7 suspect list updated).
- **`panel.cosine_chord_fractions(n)` (A7)** — LE-concentrated half-cosine chordwise breakpoints
  for AEFACT/LCHORD use (opt-in; uniform NCHORD meshing unchanged for NASTRAN fidelity), plus a
  pre-solve `build_aero_model` warning when a VLM CAERO1 has fewer than 4 chordwise boxes.
- **Box aspect-ratio warning (A8)** — pre-solve warning (one per CAERO1) when any box AR
  (spanwise/streamwise edge) falls outside [0.5, 2.0], reporting count and worst AR. PSTRIP strip
  body panels are exempt from both A7/A8 checks. 16 new tests; suite 1053 passed / 6 xfailed.

**Theory tutorial: aeroelastic stability derivatives (2026-07-05)**

- **`docs/20_theory/aeroelastic_derivatives.md`** — new-engineer-level tutorial on the three SOL 144
  derivative columns (rigid / elastic-restrained / elastic-unrestrained mean-axis) as implemented in
  sbeam (MSC Nastran algorithms), plus the equivalent ZAERO Ch. 12 modal formulation, the HA144A
  worked numbers, and the two documented wrong turns. Indexed in `docs/00_INDEX.md`; cross-linked
  from `01_aeroelastics_theory.md` §5.4.

**Unrestrained (mean-axis) stability derivatives — AE8b / Step AC2 (2026-07-05)**

- **`sol144._compute_unrestrained_derivs`** — the missing UNRESTRAINED derivative column, a literal
  implementation of the MSC SOL 144 mean-axis / inertia-relief algorithm (MSC Aeroelastic Analysis
  User's Guide Eqs. 2-111…2-134, sourced into `.refs/`; DMAP names kept in comments). Validated at
  q=40 against Table 7-1 (all six longitudinal derivatives within 1%, W2GJ intercepts within 1%)
  and proven operator-correct at both q by an independent ZAERO Ch. 12 modal mean-axis cross-check
  (agreement to 4+ decimals). New `Sol144TrimResult.unrestrained_derivs` / `.unrestrained_intercepts`;
  f06 gains the ELASTIC UNRESTRAINED column block + intercepts line; the viewer derivative table
  gains the unrestrained columns. V-AE1e restrained columns completed against Table 7-1 q=40.
  The q=1200 gates are XFAILed pending the NEW backlog item AC7/AE14 (high-q flexible-coupling
  fidelity: restrained q=1200 columns are independently 5–28% off — the coupling, not the operator).

### Fixed

**W2GJ sign convention inverted vs NASTRAN — AE8a root cause / Step AC3 (2026-07-05)**

- **`integration.build_wg`** now negates W2GJ card data into the internal washout-positive
  normalwash: card values follow the NASTRAN convention (positive = nose-up incidence, like ANGLEA
  — MSC Eq. 2-104 / HA144A "+0.001745 rad = +0.1 deg wing incidence"); sbeam previously applied
  deck incidence backwards. W2GJ **writers** (`section_correction`, both `body_correction`
  emitters) flipped to match, so generated cards stay NASTRAN-convention and round-trip. With the
  fix, sbeam's rigid intercepts match Table 7-1 to 4 sig figs (CZ0 +0.008419 vs +0.008421,
  CM0 −0.006007 vs −0.006008). The HA144A trim offset becomes −0.093° ANGLEA / +0.104° ELEV
  (≤0.31% FS, q-invariant) and is documented as the accepted residual bias.

**Decoupled strip body panels (Step A10, 2026-06-15)**

- **New panel type — `PSTRIP` + `STRIPK` cards** (`model/aero.py`, `parser/bdf_reader.py`): a CAERO1
  whose PID references a `PSTRIP` (instead of a `PAERO1`) is a **decoupled strip body panel** — no
  horseshoe vortex, no wake, and **no AIC coupling** to or from any other box. Its block of the ΔCp
  operator is **diagonal** (`ΔCp = slope·(α·n_z + β·n_y + Δα)`, operator diagonal `-slope/β`), so it
  **cannot contaminate** the lifting surfaces (their inverse is bit-identical with or without the
  strip, even overlapping it) and carries no interference/fence effect — a pure load device. `PSTRIP`
  sets the nominal per-box slope (default π — half the 2π flat plate, "50% normal surface"); `STRIPK`
  overrides it per box. This is the clean resolution of the cruciform's authority-equals-contamination
  limit (theory §3.7).
- **`sbeam/aero/strip.py`** — `is_strip_caero`, `strip_box_mask`, `strip_box_slopes`; `build_aero_model`
  excludes strip boxes from the VLM AIC inversion and scatters the diagonal strip block into
  `ajj_inv_corr` (refactored the operator assembly into `_assemble_vlm_operator`). `AeroBox` gains an
  `is_strip` flag; `solve_rigid_cl`'s raw (no-operator) path rejects strip decks.
- **`build_strip_body_correction`** (`body_correction.py`) — strip analogue of `build_body_correction`:
  sets per-box slope (`STRIPK`) and Δα (`W2GJ`) so the total airplane Cm_α/Cm0, Cn_β/Cn0, Cl_β/Cl0 hit
  targets, contamination-free with no WT2-ratio conditioning concern. `strip_body_cards_to_bdf`
  formatter. Aero Correction Stage 6 auto-detects panel kind (PSTRIP → strip / PAERO1 → cruciform) and
  routes to the matching builder (`viewer/aero_correction_view.py`).
- **Sample** `sample/cessna210_strip.bdf` (strip variant of the cruciform deck) and **tests**
  `tests/aero/test_strip_body.py` (parser round-trip; diagonal/zero-coupling operator; exact
  decoupling and overlap-harmless; π-slope ⇒ sectional cl_α=π; correction hits all six targets to
  machine precision on a full rebuild).

**Multi-surface body planes (2026-06-15)**

- **`sbeam/aero/body_correction.py`** — `build_body_correction` now accepts a **list of EIDs** (as well
  as a single `int`, backward compatible) for `horiz_eid` / `vert_eid`, so a body plane can be defined
  by several CAERO1s — e.g. a fuselage side split into a panel by the wing, one running to the fin TE,
  and one for the lower body. All listed panels are tuned by **one** joint min-norm solve over every
  body box (the per-box weights already route each box to pitch / yaw / roll by its normal), and each
  panel emits its own `(W2gj, Aecorr)` pair. Distributing a plane across more boxes gives the solve
  more freedom and generally **lowers** `ratio_max` (e.g. the Cessna body dropped ~93→~32 split across
  4 panels). New `_as_eid_list` helper; verified to machine precision on a 1-horizontal + 3-vertical
  body.
- **Aero Correction tab** — the horizontal / vertical body-panel pickers are now `st.multiselect`
  (`viewer/aero_correction_view.py`), so a plane can be built from several panels in the UI; defaults
  to the auto-guessed surfaces.
- **Tests** — `test_eid_int_and_singleton_list_equivalent` (int ≡ one-element list) and
  `test_multi_surface_body_plane` (a 2-panel vertical body hits all targets, one card pair per panel)
  in `tests/aero/test_body_correction.py`; the viewer test asserts the pickers are multiselects.

**Cruciform body panels — total-aircraft moment correction (Step A9, 2026-06-14)**

- **`sbeam/aero/body_correction.py`** — represent the fuselage (sbeam has no body element) with a
  cruciform of two flat VLM `CAERO1` surfaces (horizontal +Z, vertical +Y) and tune them so the
  **total airplane** matches CFD / wind tunnel after the flying surfaces are matched to section data:
  Cm_α, Cm0 (pitch, horizontal panel) and the full sideslip set Cn_β, Cn0, Cl_β, Cl0 (yaw + roll,
  vertical panel). `build_body_correction` is a **direct, exact, non-iterative** linear solve: a
  joint minimum-norm WT2 per-box-ratio solve over the body boxes sets the slopes (decoupled from the
  flying surfaces — `diag(r)·A⁻¹`; the roll metric `Cl_β` couples to both panels via the `y·n_z`
  arm, so all slope constraints are solved together), then a joint minimum-norm W2GJ solve against
  the actual corrected operator sets the offsets (accounting for the body camber's induced load on
  the wing). Moment-primary — the body's lift/side-force is a minimum-norm by-product. Exposes
  `BodyTargets`, `split_total_rows` / `parse_body_targets` (CSV `TOTAL` block: `cm_a`→Cm_α,
  `cm0`→Cm0, `cn_a`→Cn_β, `a0`→Cn0, optional `cl_a`→Cl_β, `cl0`→Cl0), and `body_cards_to_bdf`.
- **Aero Correction tab — Stage 6 "Body panels — total-aircraft moment match"**
  (`viewer/aero_correction_view.py`): auto-guesses the horizontal/vertical body panels, seeds the
  six targets (Cm_α/Cm0, Cn_β/Cn0, Cl_β/Cl0) from the CSV `TOTAL` block, builds + shows a
  baseline/target/achieved/residual table with the max body WT2 ratio, and applies the flying + body
  card pairs (body SIDs 9301/9401) or downloads them. `build_body_correction` gains an `aero=`
  argument so the page reuses one AIC build.
- **Refined Cessna 210 sample** — `sample/cessna210_body.bdf` adds the cruciform body panels
  (`CAERO1` 400 horizontal 2×8, 500 vertical 4×8 — the spanwise z-resolution gives the roll
  authority — `SPLINE0` zero structural coupling) and **fixes the empennage so the vertical tail
  intersects the horizontal tail** (VTP root extended from z=0.80 down to z=0.60, crossing the HTP
  plane at z=0.70). Companion `cessna210_body_section_data.csv` carries the flying-surface section
  rows plus a `TOTAL` block (with the optional `cl_a`/`cl0` roll columns).
- Tests: `tests/aero/test_body_correction.py`, `tests/aero/test_cessna210_body_example.py`, and
  Stage-6 coverage in `tests/viewer/test_aero_correction_view.py`.

**Aero tab — corrected / uncorrected / Δ rigid-derivative table (A-GUI5, 2026-06-14)**

- The Aero-tab **Rigid stability & control derivatives** table gains a **Values** radio
  (Corrected / Uncorrected / **Δ (corr − uncorr)**), replacing the former Aero/Raw **Naming**
  toggle (the raw SOL 144 names stay available via `rigid_derivative_table(..., naming="raw")`
  for f06 cross-checks, just not as a UI control). The radio appears only when a correction card
  is present (an uncorrected baseline exists); otherwise the corrected table shows alone.
- `rigid_derivative_table` gains a `state` argument; the uncorrected operator is rebuilt by the new
  `aero_view._uncorrected_cp_operator` (inverts the stored raw `aero_model.ajj`, re-applies the
  Göthert `1/β` and Γ→ΔCp `2/chord` scaling — the no-correction branch of `build_aero_model` — and
  swaps it in via `dataclasses.replace`), so the same `_compute_rigid_derivs` machinery produces the
  uncorrected and difference matrices.

**Aero Correction page — α/β split, cp comparison, 5-sig-fig formatting, full corrected-BDF export (A-GUI4, 2026-06-14)**

- **Separate α and β operating points.** The Aero Correction build condition now takes two angles
  (Operating α / β); each surface is corrected on the one axis given by its table `var`
  (`section_data.surface_var`; ALPHA→α, BETA→β; `incidence_deg` kept as a single-axis fallback).
  A surface carrying both axes (`MIXED`) is skipped. `build_from_section_data_multi` gains
  `alpha_deg`/`beta_deg`.
- **Canted-surface warning.** `aero_view.surface_dihedral_deg` computes each surface's |Γ|; the build
  status table shows it and warns when `20° ≤ Γ ≤ 70°` (a single-axis section correction blends α/β).
- **Preview no longer vanishes** when switching the Preview surface — the CSV upload is re-parsed only
  when the file actually changes (upload-id guard), instead of resetting the build on every rerun;
  the preview chart also carries a stable key.
- **Aero tab Cp view toggle** — Corrected / Uncorrected / **Δ (corr − uncorr)** drives both the 3D
  box-pressure mesh (Δ uses a zero-centred diverging scale, **ΔCp** colour bar) and the span-load
  curves (`build_span_loading_figure(..., mode=)`; `build_aero_box_figure(..., cp_cmid=, cp_title=)`).
- **Span-load per-surface show/hide** — a **Show surfaces** multiselect (default all, multi-select)
  thins a busy multi-surface span-loading plot via `build_span_loading_figure(..., surfaces=)`; each
  surface keeps a fixed colour so hiding one does not recolour the others.
- **Full corrected BDF export.** `build_corrected_bdf` splices the W2GJ/AECORR cards into the uploaded
  model text (before `ENDDATA`) with a provenance header (source CSV, date, Mach/α/β, corrected
  CAEROs) — a self-contained, re-parseable model. Editable filename defaults to
  `suggest_corrected_name` (`<stem>_M0p30_A2p0_B0p0.bdf`); build one per Mach. (A separate
  correction file + `INCLUDE` is not used: sbeam's parser honours only a single whole-bulk INCLUDE.)
- **5-significant-figure formatting across all viewer tables/metrics** via new
  `viewer/format_utils.py` (`fmt` — decimal down to exp −4, uppercase `E` below; `fmt_mass` — 0.1-unit
  masses; `style_numeric` — Styler for float columns). Applied to the model-data tabs, GPWG, item
  inspector, SOL 101/103/144 result tables and metrics, the rigid-derivative and per-surface tables,
  and the Aero/Aero-Correction Plotly hovers/ticks (`.5~g`).

**Aero — genuine wind-axis CL/CD reported alongside body-axis CZ (2026-06-14)**

- `solve_rigid_cl` (`sbeam/aero/vlm.py`) now returns, in addition to the existing body-axis force
  coefficient (`CL` ≡ new explicit `CZ`): `CX` (body streamwise), `CL_wind` (wind-axis lift
  `CZ·cosα − CX·sinα`), and `CD_wind` (wind-axis drag = Trefftz `CDi`). The wind-axis lift is the
  force ⊥ to U∞ and equals `CZ` only at α≈0; the existing `CL` key keeps its body-axis meaning so
  the α-linearity / AoA-equivalence / parallel-axis-CM identities (and all existing tests) are
  unchanged. Because a surface-normal-pressure VLM has no leading-edge suction, `CX≈0` and the
  near-field drag is unreliable — so `CD_wind` is the far-field Trefftz value, not the near-field
  projection.
- SOL 144 trim (`sbeam/solver/sol144.py`, `Sol144TrimResult`): new `total_cx` and `total_cl_wind`
  (`CZ·cosα − CX·sinα` at the trimmed α). `total_cl` is unchanged (body-axis CZ; balances weight).
- Viewer: the Aero tab shows **CL (wind)**, **CD (induced)**, **CZ (body)**, CY, CM with an
  axis-convention caption; the per-surface table is labelled body-axis (CZ). The SOL 144 trim
  summary shows **CZ (body)** and **CL (wind)**. f06 "AERODYNAMIC TOTALS" prints
  `TOTAL CZ (BODY)` and `TOTAL CL (WIND)`; the trimmed-loads BDF export comment says `CZ=`.
- Tests: `tests/aero/test_vlm.py` — new wind-axis cases (CZ alias, CX≈0 on a planar wing,
  `CL_wind = CZ·cosα − CX·sinα < CZ`, `CD_wind == CDi`). Docs: theory §5.4, 05_aeroelastics.md,
  06_viewer.md.

**Viewer — Aero Correction tab: build correction cards from CFD/test section data (2026-06-14)**

- New `sbeam/viewer/aero_correction_view.py` (`render_aero_correction_tab`) + a new **Aero
  Correction** tab (right of **Aero**, shown when the deck has CAERO1s). Front end over the
  existing `section_data` / `section_correction` engine — no solver/engine changes.
- Workflow: download a mesh-seeded CSV template → fill with section coefficients → upload
  (validated inline) → pick a **condition** (exact-match Mach + operating incidence) → **Build
  correction cards** (`build_from_section_data_multi`, reserved SIDs 9001/9101) with per-surface
  region coverage (`operating_region`) and extrapolation/skip warnings → preview input-vs-achieved
  (`build_section_correction_figure`) + per-strip diagnostics → **Apply to model** or **Download
  cards (.bdf)**.
- **Apply to model** injects the `(W2gj, Aecorr)` pairs into `bulk.w2gjs` / `bulk.aecorrs` and
  nulls the Aero-tab results so the existing Aero tab runs the corrected solve; re-applies replace
  the tool's own previously-injected SIDs (tracked in `aero_corr_sids`) rather than stacking.
  Warns on a pre-existing WKK (WKK precedence shadows WT2) or a non-generated WT2 on a corrected
  surface. **Download cards (.bdf)** emits the same pairs via `cards_to_bdf`.
- New session keys (reset on upload): `aero_corr_model`, `aero_corr_df`, `aero_corr_result`,
  `aero_corr_sids`.
- Tests: new `tests/viewer/test_aero_correction_view.py` (5) — template CSV schema round-trip;
  build→inject→rebuild corrected-CL hits the prescribed section slope; AppTest renders, Build
  button appears with a table, Apply injects cards and a re-apply does not stack.
- Docs: `06_viewer.md` new "Aero Correction Tab" section + module-map row + test table;
  `05_aeroelastics.md` "Aero Correction page" paragraph.

**Aero — section force + moment correction synthesiser (2026-06-14)**

- New `sbeam/aero/section_correction.py`: `build_section_correction(...)` generates a
  **W2GJ + WT2 (AECORR) card pair** that reproduces a target *section line* per span strip —
  force slope, moment slope (i.e. aerodynamic centre), zero-α lift offset (α₀/camber), and
  zero-α pitching moment (Cm0) — with **minimal change** to the uncorrected chordwise load.
  `cards_to_bdf()` formats the pair as bulk data. This fills the gap that `apply_wt1` (per-strip
  force only, cannot move the a.c. or produce load at α=0) cannot.
- Decomposition: the slope pair (dF/dα, dM/dα) → per-box **WT2** (reshapes the α-driven chordwise
  load to set force slope + a.c.); the offset pair (F₀, M₀) → **W2GJ** camber line (the load at
  α=0). The WT2 ratio is calibrated on the unit-incidence reference and is independent of `wg`, so
  the build is one decoupled pass (WT2 first, then W2GJ through the corrected operator). WT2 is a
  uniform per-strip scale (no shape change) plus a minimum-norm perturbation orthogonal to the
  force for the a.c. mismatch — it degenerates exactly to the uniform WT1 scaling when the target
  a.c. equals the VLM a.c.
- Guards: single CAERO1 only (matches the existing full-length WT2 target path); NCHORD ≥ 2 per
  strip (a moment needs two chordwise boxes). Emitted WT2 target is in Γ-units and mirrors
  `apply_wt2`'s near-zero-reference guard, so the card and the solver operator are identical.
- Tests: new `tests/aero/test_section_correction.py` (8 tests) — no-op identity; uniform-r pure
  slope scaling; full (slope/a.c./α₀/Cm0) match verified both in the diagnostics and end-to-end
  through `build_aero_model`; NCHORD<2 / multi-surface / length-mismatch guards; BDF round-trip.
- Docs: theory §3.5 (synthesis method) + §3.3 WT1 clarification; standard-doc section, module-map
  row, and clarified `apply_wt1` entry.

**Viewer — Aero tab honours AIC corrections; section-correction preview plots (2026-06-14)**

- `solve_rigid_cl` (`aero/vlm.py`) gains an optional `cp_operator` argument (the corrected
  ΔCp operator `AeroModel.ajj_inv_corr`). When supplied, `ΔCp = cp_operator @ rhs` directly,
  so any AIC correction (WKK / WT1 / WT2) **and** the baked-in Prandtl–Glauert factor are
  honoured — the same operator SOL 144 uses. With no correction the result is numerically
  identical to the prior build-and-solve path (verified). `mach` is then ignored (β baked in).
- The viewer **Aero tab** (`viewer/app.py`) now passes `cp_operator=aero_model.ajj_inv_corr`, so
  a deck with WKK/WT1/WT2 (e.g. the section force+moment correction) shows the corrected CL / CM /
  cp / section loads — previously only the W2GJ camber was reflected. A caption flags which
  correction method is active.
- New `viewer/aero_view.build_section_correction_figure(boxes, df, data_result, caero_eid)`:
  spanwise preview for the section-correction page — section force-slope `cn_α(η)` and zero-α
  moment `cm0(η)`, overlaying the user input (markers at the table η-stations) with the achieved
  correction recovered on the mesh strips (line), so interpolation/end-clamping is visible.
- Tests: `test_corrections.py` `TestSolveRigidClCorrectedOperator` (identity with no correction;
  WKK=1.5 scales CL by 1/1.5; shape guard); `test_cessna210_example.py` preview-figure trace +
  achieved-vs-input check. Pre-existing lint debt in `test_corrections.py` cleaned up.

**Viewer — Aero tab: rigid S&C derivative table, uncorrected-vs-corrected span loading (2026-06-14)**

- The Aero tab's coefficient output is now a **full-width** panel below the 3D view instead of
  being crammed into the narrow control column.
- New `viewer/aero_view.rigid_derivative_table(aero_model, bulk, naming)`: the **full rigid
  stability & control derivative matrix** (rows ANGLEA/SIDES/ROLL/PITCH/YAW + AESURF controls;
  columns the six force/moment coefficients per radian/label). Reuses the SOL 144 machinery
  (`build_djx` + `_compute_rigid_derivs`, rigid `u_a = 0`) so it matches the f06 rigid derivatives
  with no trim/structure solve. A **Naming** toggle switches conventional aero symbols
  (CL/CY/Cl/Cm/Cn/CX) ↔ raw SOL 144 names (CZ/CY/CMX/CMY/CMZ/CX).
- New `viewer/aero_view.build_span_loading_figure(boxes, cp_corr, cp_unc, aeros)`: per-CAERO1
  spanwise **section normal force `cn(η)` and moment `cm(η)`** (about each strip's local ¼-chord),
  as **line** plots — one line per surface, grouped by `(caero_eid, i_span)`. This fixes the old
  single-bar strip that merged strips sharing an `i_span` across surfaces and showed force only.
  When a correction card is present the **uncorrected** baseline is overlaid dashed.
- `viewer/app.py` `_render_aero_tab`: also solves the uncorrected baseline
  (`cp_operator=None, mach=aero_model.mach`) when a correction card exists (new `aero_result_unc`
  session key); renders the span figure + derivative table + per-surface table full-width.
- `build_aero_box_figure` gains `strip: bool = True`; the Aero tab passes `strip=False`
  (scene-only). SOL 144 results view and existing crash tests use the default — unchanged.
- Tests: `test_aero_view.py` (+6 — derivative-table shape/naming/cross-check/AESURF rows/None,
  span figure single & multi-surface, scene-only figure); `test_cessna210_example.py` (+1 — rigid
  CLα ≈ 5.2/rad and 5-surface span figure). Suite 429 → 437.

**Sample — Cessna 210-like VLM aero model + section-correction example (2026-06-14)**

- `sample/cessna210_aero.bdf`: a full-span, 5-surface VLM model (wing + HTP + VTP, both
  halves explicit; SI units) of a Cessna 210-like GA aircraft (span 11.2 m, MAC 1.47 m, area
  16.24 m², 1.5° dihedral high wing), with a light coherent stick structure so it is a complete,
  viewable SOL 101 deck. 324 boxes (NCHORD=6).
- `sample/cessna210_section_data.csv`: per-surface section coefficients driving the multi-surface
  W2GJ+WT2 correction — wing (NACA 64-415-like) with **two α-regions** (pre/post-onset), symmetric
  HTP, and a `BETA` VTP. Demonstrates `section_data.build_from_section_data_multi`.
- `tests/aero/test_cessna210_example.py` (3 tests): the deck meshes to 5 surfaces / 324 boxes; the
  multi build corrects all surfaces (wing per-strip slope reproduces cn_a, wing carries a camber
  moment, HTP does not); and through the corrected operator the WT2 slope (~0.091→>0.11 /deg) and
  the W2GJ camber (CL(0)>0.2) both take effect.
- Note: with the Aero-tab corrected-operator wiring (above), the viewer now reflects the **full**
  correction (W2GJ camber + WT2 slope/a.c.); load the deck plus the generated correction cards and
  press Compute Aero to see the corrected CLα and span loading.

**Aero — section force+moment correction extended to multi-surface (2026-06-14)**

- `section_correction.py` gains `build_section_correction_multi(boxes, ajj, targets, *,
  sid_w2gj_base, sid_aecorr_base, beta=1.0)` — corrects any number of CAERO1 surfaces in one
  global build, emitting a `W2GJ`+`WT2` card pair **per surface**. The AIC is global, so the WT2
  ratio is a per-box vector (1 on uncorrected boxes) and the W2GJ camber offset is **one global
  linear solve** over all corrected strips (camber on one surface induces load on the others).
  `build_section_correction` is now a thin single-surface wrapper; `cards_to_bdf` accepts either
  result. New `SurfaceTargets` / `MultiSectionCorrectionResult` / `SurfaceDiagnostics`.
- `aero_model.build_aero_model`: the WT2 branch now **combines all `WT2` `AECORR` cards** into one
  global Γ-unit target (each card fills its own surface's boxes; uncorrected surfaces default to
  ratio 1) instead of using only the primary CAERO1's card. `W2GJ` was already accumulated per
  surface; `WKK`/`WT1` still act on the primary CAERO1. Backward compatible: a single WT2 card on a
  single-surface deck is unchanged.
- **Prandtl–Glauert fix:** the builder now takes the raw `ajj_pg` plus an explicit `beta=√(1−M²)`
  and applies 1/β only to the *physical* force, keeping the emitted WT2 target in pure Γ-units.
  (The earlier "pass β·ajj_pg" convention double-counted β in the card at M>0; M=0 was unaffected.)
- `section_data.py`: `build_from_section_data_multi(boxes, ajj, df, *, mach, incidence_deg, …)`
  corrects every surface in the table at one flight point — per-surface region selection (the
  region containing `incidence_deg`), surfaces with no containing region skipped (`.skipped`).
  Strip geometry is now per-surface; β is derived internally from `mach` (pass the raw `ajj_pg`).
- Tests: +5 (multi-surface engine end-to-end through `build_aero_model`; partial correction leaves
  the other surface at r=1/wg=0; multi-card BDF round-trip; section-data multi build + per-surface
  region selection/skip). Full aero suite 351 passing; ruff clean.

**Aero — spanwise section-data ingestion for the correction GUI (2026-06-14)**

- New `sbeam/aero/section_data.py`: turns a user table of **section coefficients** (a function
  of span, Mach, and a linearised α/β region) into the per-strip dimensional targets and drives
  `build_section_correction`. Tidy/long CSV schema (`caero, eta, mach, var, a_lo, a_hi, cn_a, a0,
  cm_a, cm0, xref`); coefficients are local-chord normalised, per degree, moment about a chord
  fraction `xref` (default ¼c). Functions: `validate_section_data`, `available_conditions`,
  `template_dataframe` (seeds the `st.data_editor` / template download with the strip η stations),
  `build_from_section_data`, `operating_region`.
- Conversion: `f_slope = cn_a·(180/π)·A`, `alpha_0 = a0·π/180`, `m_slope = cm_a·(180/π)·c·A`,
  `m_0 = cm0·c·A`, `moment_ref = LE_x + xref·c` (local chord `c`, strip area `A`). Spanwise values
  are interpolated from the table η-stations onto the mesh strip mid-spans (`AeroBox.span_frac`),
  clamped with an `extrapolated` flag.
- v1 selection: Mach matched exactly (no Mach interpolation); a single operating region built per
  call (the caller warns if the trim incidence leaves `[a_lo, a_hi]`). `ajj` must be the
  PG-consistent AIC at the chosen Mach (`β·ajj_pg`).
- Tests: new `tests/aero/test_section_data.py` (20 total with section_correction) — validation
  guards, condition listing, force/moment coefficient-conversion correctness, end-to-end CL-slope
  match through `build_aero_model`, extrapolation flag, Mach/region selection, operating-region
  helper. Docs: standard-doc "Spanwise section-data input" section + module-map row.

**Viewer — W2GJ baseline incidence folded into the Aero-tab rigid solve (2026-06-14)**

- `solve_rigid_cl` (`aero/vlm.py`) gains an optional `wg` argument (the per-box baseline
  normalwash from W2GJ — camber/twist/built-in incidence). It is added to the flow-tangency
  RHS with the **SOL 144 sign convention** (`rhs = -(α·n_z + β·n_y) + wg`), so a positive
  `wg` (downwash slope) reduces lift, matching the trim solver. `wg=None` (default) is a zero
  vector — identical to the prior rigid-AoA behaviour, so all existing callers are unchanged.
- The viewer Aero tab (`viewer/app.py`) now passes `aero_model.wg`, so decks that differ only
  by a W2GJ twist produce visibly different CL/CM/cp/section loads. A caption flags when a
  non-zero baseline incidence is active. Example: the new `sample/val_wing_taper_dihedral.bdf`
  vs `sample/val_wing_taper_dihedral_twist.bdf` decks (5° dihedral, taper 0.8; the second adds a
  linear 0→−2° washout) now read CL 0.268 → 0.186 at α = 3° in the Aero tab.
- New verification `TestBaselineNormalwashWg` (`tests/aero/test_vlm.py`): `wg=None` ≡ zero
  vector; the AoA-equivalence identity `solve_rigid_cl(α, wg=0) ≡ solve_rigid_cl(0, wg=-α·n_z)`
  that pins the sign; positive `wg` reduces CL; linear washout unloads the tip monotonically;
  shape-mismatch raises.
- Sample decks added: `sample/val_wing_taper_dihedral.bdf` and
  `sample/val_wing_taper_dihedral_twist.bdf`.

**Viewer — Aero tab surface-normal toggle (2026-06-14)**

- New **Show surface normals** checkbox on the Aero tab (`viewer/app.py`,
  `key="aero_show_normals"`). When enabled, `build_aero_box_figure` draws each aero box's
  outward unit normal (`AeroBox.normal`) as a green `go.Cone` arrow rooted at its
  collocation point, scaled to the median box chord, via the new `_add_normal_vectors`
  helper in `viewer/aero_view.py`. Arrows track the deflected mesh when `box_disp` is
  supplied, and toggling re-renders the cached `aero_model` without recomputing the AIC.

**Viewer — SOL 144 results & Case Control rework (Step 57, 2026-06-13)**

The viewer now runs and renders SOL 144 (static aeroelastic trim, divergence sweep, and
Phase G0 transient maneuver loads) — the closing item that surfaces the full SOL 144 chain
in the UI.

- **Run wiring (`viewer/app.py`):** new `_run_sol144` mirrors the `main.py` routing — one
  `AeroModel` + `AeroCache` shared across subcases, dispatching each subcase to
  `run_sol144_trim` / `run_sol144_diverg` / `run_maneuver_qs`. New session keys
  `sol144_result` / `sol144_diverg_result` / `maneuver_result` / `aero_model_144`; the
  Results tab dispatches to the new renderer and the f06 export covers SOL 144 trim + diverg.
  The pre-solve "no SPC" warning no longer misfires on SOL 144 (trim is SUPORT-restrained).
- **Results view (`viewer/results_view.py`):** `render_sol144_results` — trim summary
  metrics (q, Mach, CL, CMy, trim mode), trim-variable table (free/prescribed),
  rigid-vs-elastic stability-derivative table, `q_div` readout, hinge-moment and
  monitor-point integrated-load tables, maneuver-closure resultant, the DIVERG per-Mach
  roots table, and the transient-maneuver time histories with a per-sample deflected shape.
- **Canted, spline-deflected aero mesh (`viewer/aero_view.py`):** `build_aero_box_figure`
  gains an optional `box_disp` arg that rigidly translates each box's corners by the
  spline-interpolated structural displacement (`g_disp @ u_g`). The mesh is drawn from the
  z-bearing box corners, so ±Γ dihedral geometry renders canted in 3-D, never flattened to
  an xy-projection.
- **Case Control page rework (`viewer/case_control_ui.py`):** the tab now leads with a
  SOL-aware, read-only **Planned Analysis** summary (`summarize_case_control` +
  `_SOL_SUMMARY` registry covering SOL 101/103/144 with a generic fallback) and a **Launch
  Analysis** button (via an `on_launch` callback); the subcase editor is demoted behind an
  "Edit case control" toggle. SOL 144 case control is read-only in the editor (launch-only).
- **Tests:** `tests/viewer/test_apptest_integration.py::test_flow_c_sol144_render_and_run`
  loads the ±Γ dihedral deck (`sample/val_dihedral_trim.bdf`), runs the trim, asserts all
  panels render and the cached aero mesh is canted (box-corner z range > 0 — the
  flattening-regression guard); `tests/viewer/test_case_control_summary.py` covers the
  summary registry for SOL 101/103/144.

**SOL 144 — `DIVERG`-card divergence sweep, mode shape & V_div (Step 55, 2026-06-13)**

A `DIVERG` case-control request now drives a full aeroelastic-divergence sweep, generalising
the single critical `q_div` shipped with Step 56.

- **Card (`sbeam/model/aero.py`, `sbeam/parser/bdf_reader.py`):** `DIVERG  SID  NROOTS  RHOREF
  M1 M2 …` — `RHOREF` (sbeam extension, field 4) is the reference density for `V_div`
  (default 0.0 ⇒ omitted); the Mach list moves to field 5+. The `DIVERG=` case-control hook
  already existed.
- **Solver (`sbeam/solver/sol144.py`):** new `run_sol144_diverg` solves the restrained-l-set
  eigenproblem `K_ll φ = q·Q_ll φ` (`_divergence_roots`, dense generalised eig) for the lowest
  `NROOTS` real-positive divergence pressures, sorted ascending, at each card Mach; returns the
  g-set divergence **mode shapes** (max-abs normalised) and `V_div = √(2·q_div/ρ)`. Reuses the
  trim a-set reduction and the multi-Mach `AeroCache`.
- **Results / f06 (`results/results.py`, `results/f06_writer.py`):** `Sol144DivergResult`
  (`DivergMachResult`/`DivergRoot`) and `build_f06_sol144_diverg_text` — per-Mach `AERODYNAMIC
  DIVERGENCE` table (`Q-DIV`, `V-DIV`) plus a mode-shape block per root.
- **CLI (`main.py`):** a SOL 144 subcase with `DIVERG=sid` runs the sweep (with trim when a
  TRIM is also present, standalone otherwise) and appends its f06 block. No TRIM card required.
- **Tests:** `tests/aero/test_step55_diverg.py` — closed-form eigen-core, machine-precision
  agreement of the lowest sweep root with the validated single `q_div` on HA144A, `V_div`
  mapping, mode-shape sizing/normalisation, multi-Mach compressibility, parser, and f06 block.

**Monitor points — `MONPNT1` / `MONPNT3` integrated section loads (2026-06-13)**

Static integrated section loads for the structures/loads handoff from each SOL 144 trim subcase,
replicating NASTRAN `MONPNT1` (aero-only) and `MONPNT3` (aero + inertia + reaction, splined to
structural grids) with sbeam-native RBE3/RBAR pass-through.

- **BDF parsing** (`sbeam/model/aero.py`, `sbeam/parser/bdf_reader.py`): `MONPNT1`, `MONPNT3`,
  `AECOMP` cards (`AELIST` box-collection and `SET1` grid-collection lookup paths) with full
  cross-reference validation. Card layout `MONPNT1/3, NAME, LABEL, AXES, COMP, CP, X, Y, Z`.
- **Integration** (`sbeam/results/monitor_points.py`, new): `integrate_monpnt1` sums the trimmed
  `box_forces` over the AELIST collection; `integrate_monpnt3` sums the g-set `grid_loads` (aero),
  `inertial_loads` (inertia), and recovered SPC/SUPORT reaction over the SET1 grids. Both transform
  to the monitor `cp` frame and apply the AEROS-`SYMXZ` parity factor (single-sourced; 1.0 full-span,
  2.0 + `*WHOLE-AIRPLANE*` annotation for a direct half-model). Reuses vectors already on
  `Sol144TrimResult` and `sol101.recover_reactions` (no `G_kg` re-derivation). Wired into
  `run_sol144_trim`; carried as `Sol144TrimResult.monitor_loads`.
- **Output** (`sbeam/results/f06_writer.py`, `sbeam/results/load_export.py`, `sbeam/main.py`): a
  `MONITOR POINT INTEGRATED LOADS` f06 block and a per-run CSV (`<stem>.monitor_loads.csv`) with the
  six totals plus the diagnostic `Fz_aero/Fz_inertia/Fz_react` breakdown. HDF5 export deferred.
- **Tests:** `tests/parser/test_monitor.py` (7), `tests/results/test_monitor_points.py` (7),
  `tests/results/test_monitor_output.py` (3), `tests/aero/test_monitor_ha144a.py` (V-MON1, 6 —
  whole-aircraft `MONPNT1`==`MONPNT3` spline conservation, `MONPNT3` lift = 1g weight within 1%).
  `sample/ha144a_fullspan_sbeam.bdf` carries the four monitor cards.

**Phase G0 increment 1 — DLM-free quasi-steady transient maneuver loads (2026-06-13)**

A ZAERO `MLOADS`-style **transient** maneuver-loads capability without the DLM: time-integrate the
elastic airframe response to a prescribed (open-loop) pilot-command history from a Step 53
balanced-trim initial condition, recovering the net (aero + inertial) maneuver loads per output time.

- **ZAERO `MLOADS` card set** (`sbeam/model/maneuver.py`, `sbeam/parser/bdf_reader.py`,
  `sbeam/parser/case_control.py`): `MLOADS` (driver), `MLDTRIM` (initial-condition TRIM sid),
  `MLDCOMD` (command label → time history), `MLDTIME` (t0/tend/dt/tout), `MLDPRNT` (ASCII output),
  and the general `TABLED1` tabular function (linear interp, held extrapolation). Selected by an
  `MLOADS = sid` subcase entry under SOL 144; full cross-reference validation.
- **Solver** (`sbeam/solver/maneuver_qs.py`): `run_maneuver_qs` — Level-1 quasi-steady (`Ω×r`),
  open-loop, restrained l-set Newmark-β (β=¼, γ=½) integration of
  `M_ll ü + C_ll u̇ + (K_ll − q·Q_ll) u = f_aero_l + q·Q_ax_l·δ(t) + M_ax_l·a(t)`. The steady VLM is
  re-evaluated at the instantaneous deformation and trim-variable state each step; per-step recovery
  of displacements, CBAR loads, aero box forces, net (aero + inertial) grid loads, and closure.
  Directly integrates the l-set so the steady state equals the Step 53 static load exactly.
- **Output** (`sbeam/results/maneuver_output.py`, `sbeam/main.py`): MLDPRNT ASCII time-history table
  (`<stem>.mldprnt.txt`) and the critical-sample net-load FORCE/MOMENT export
  (`<stem>.maneuver_qs_loads.bdf`).
- **Tests:** `tests/aero/test_maneuver_cards.py` (13 — card round-trip + validation) and
  `tests/aero/test_maneuver_qs.py` (7 — G0→Step 53 machine-precision identity, quasi-static settling
  to the new balanced trim, per-step closure, MLDPRNT + critical-load export round-trips). Full suite
  870 pass.
- **Scope:** increment 1 is open-loop prescribed-kinematics; free-flight rigid-body re-balancing,
  modal reduction (`NMODES`), unsteady corrections (apparent mass / downwash lag / Wagner), and the
  closed-loop control layer are documented Phase G0 follow-ons (`docs/30_future/00_backlog.md`).

**Step 53 — balanced maneuver loads & inertia relief (2026-06-14)**

SOL 144 now emits the net (aero + inertial) grid load for each balanced static maneuver — the
load-generating deliverable for downstream stress and the non-zero inertia column that monitor
points (MON3) will consume.

- **`Sol144TrimResult.net_loads` / `inertial_loads`** (`sbeam/results/results.py`,
  `sbeam/solver/sol144.py`): `inertial_loads = M_ax · a_all` uses the final trim accelerations
  (prescribed AND solved-free URDD), via the new shared helper `_urdd_rcsid_to_basic` (extracted
  from the previously-inline prescribed RCSID→basic transform); `net_loads = grid_loads +
  inertial_loads`. Both reduce to the aero-only / zero case for a 1g determined trim, so existing
  results are unchanged.
- **Closure gate (V-C5 / KC9):** `Sol144TrimResult.maneuver_closure` stores the body-frame
  6-resultant of the net load (`_load_resultant`); a pure free aircraft (SUPORT, no SPC) with a
  non-zero residual raises a `UserWarning` (gravity double-count / mass-model guard).
- **Export:** `build_maneuver_load_cards_text` / `write_maneuver_load_cards`
  (`sbeam/results/load_export.py`) write the net load as FORCE/MOMENT cards to
  `<stem>.maneuver_loads.bdf` (CLI: `sbeam/main.py`). Per-grid emission factored into
  `_emit_force_moment_cards`, shared with the aero-only export.
- **Presets:** `sbeam/model/maneuver_presets.py` — `load_factor_to_urdd3(n_z, g) = −n_z·g` plus
  documented TRIM recipes for pull-up/push-over, steady roll, steady sideslip. Gravity is folded
  into the URDD load factor (NASTRAN convention); no separate `GRAV` term in SOL 144.
- **Tests:** `tests/aero/test_maneuver_loads.py` (V-C5) — full-span HA144A symmetric pull-up:
  net symmetric resultant ≈ 0, lift = `n_z·W`, exact `n_z`-linear `net_loads` + CBAR loads,
  per-grid export round-trip. 850 tests pass.

### Changed

**Step AC1 closed — documentation scrub widened to a full project-documentation review (2026-07-03)**

- **`docs/10_standard/05_aeroelastics.md`** — stale "⚠ Known Defects" table replaced with
  "Validation status & known limitations" (AE1 and AE2–AE10 rows removed as resolved; AE8 split
  into AE8a/AE8b; the blanket "do not use SOL 144 trim results" warning replaced — trim is
  validated and gated at ≤0.4% FS). Stale "Step 52 WIP" section rewritten as CLOSED. Title and
  scope broadened to Phases A–C + G0; supported-cards table and module map completed.
- **R23 closed** — `docs/10_standard/03_static_analysis.md` `recover_bar_forces` signature
  corrected to the per-element 6-arg form.
- **`sbeam/solver/sol144.py`** — `run_sol144_trim` docstring no longer claims over-determined
  trim raises `NotImplementedError` (it is implemented; docstring-only change).
- **README.md** — brought up to current capability: SOL 144 (trim/divergence/monitor points) and
  Phase G0 `MLOADS` in the tagline and Analysis Types; supported-cards table extended to all 51
  parsed cards; new Aeroelastics limitations section; solvers limitation corrected.
- **`docs/10_standard/02_card_reference.md`** — completed against the parser dispatch (51/51
  cards): new Splining (SET1/SPLINE2/ATTACH/SPLINE0/SPLINE1), SUPORT, and Phase G0
  (MLOADS/MLDTRIM/MLDTIME/MLDCOMD/MLDPRNT/TABLED1) sections; case-control table gained
  MLOADS/AEROF/APRES/TRIMOBJ. **RBE2 constraint equation corrected** (full 6×6 lever-arm
  rigid-body matrix, not a direct DOF copy). Ten details ported from the old beam-model card
  tables (CONM2 assembly + singular-mass warning, MAT1 G-derivation, CBAR local-axis pin
  releases, CBUSH rules, CORD2R non-collinearity, GRAV reaction correction, WKK inversion,
  RBE3 limitation, RBE2+CONM2 pattern).
- **`docs/10_standard/01_beam_model.md`** — de-duplicated against the card reference: ~645 lines
  of duplicate per-card field tables removed; now the data-model & parser guide with a compact
  card summary; stale SOL-101/103-only parser claims fixed.
- **`docs/10_standard/00_program_overview.md`** — SOL 144 + MLOADS in purpose/CLI sections
  (incl. the five auxiliary output files); module tree regenerated (17 missing modules);
  version/phase table rewritten to current phase status.
- **`docs/10_standard/06_viewer.md`** — Run-Analysis and F06-Export sections reconciled with the
  SOL 144 viewer code paths; CLI-only exports noted (backlog Step AC5).
- **`docs/00_INDEX.md`** / **CLAUDE.md** — scope descriptions and assembly module list updated.
- Audit outcome: no doc deletions warranted (no orphans, no dangling links); the only merge was
  the 01→02 card-table consolidation. Card fields now live in `02_card_reference.md` only.

**Backlog restructured into the steady-aeroelastic close-out plan; AE13 and A5 closed (2026-07-03)**

- **`docs/30_future/00_backlog.md`** rewritten as the ordered aeroelastic completion plan
  (Steps AC1–AC6): AC1 documentation scrub (stale `05_aeroelastics.md` defect table, R23,
  stale `run_sol144_trim` docstring), AC2 AE8b unrestrained derivatives, AC3 AE8a trim offset,
  AC4 AE12/A7/A8 warnings, AC5 viewer gap close-out (maneuver exports, f06 maneuver block,
  trim CX/CY + roll/yaw totals, body-panel visualization, run-summary string, viewer-doc
  reconcile), AC6 Step 54 CHORDCP (optional). Scope decision recorded: steady-complete only;
  Phase G0 follow-ons and DLM/flutter stay under "Future development"; SOL 144/MLOADS case
  *authoring* UI recorded as a deferred future item (viewer runs/displays SOL 144 but cases
  are authored in the BDF).
- **AE13 (validation gap) CLOSED** — its three planned permanent gates (V-AE1 HA144A acceptance,
  V-AE2 swept-spline rigid-body, V-AE3 coupling-path/rigid-solver cross-check) plus the V-AE1g
  ADA370433 rigid-derivative benchmark are all implemented and green; residual flexible
  unrestrained-derivative coverage rides with AE8b. Moved to
  `docs/40_history/00_completed_development.md`.
- **A5 (aero model viewer-only) CLOSED** — expected-state verdict: SOL 144 CLI dispatch landed
  with AE10/Step 56; SOL 101/103 correctly do not consume the aero model. Moved to
  `docs/40_history`.
- **AE1 validated-trim reference-baseline table** moved from the backlog to `docs/40_history`
  (AE1 itself closed 2026-06-13); closed-narrative blocks (Step 52/53/58 closure summaries,
  "closed in this branch" lists, Phase A/B status paragraphs) removed from the backlog — the
  backlog now carries open items only.

**Cruciform body panels moved clear of the empennage (2026-06-15)**

- **`sample/cessna210_body.bdf`** — the body panels overlapped the empennage: the horizontal panel
  (z=0.60, chord to x=8.00) sat just under the HTP (z=0.70) and the vertical panel (y=0, z=0.10–1.30,
  chord to x=8.00) was **coplanar with the VTP** (also y=0), so body boxes — and their semi-infinite
  +X trailing legs — interpenetrated the tail and dumped a spurious load onto the real surfaces. Both
  panels are now **compact and clear of the tail**: they terminate at x=5.00 (ahead of the VTP LE 6.60
  / HTP LE 6.90), the horizontal panel drops to z=0.30 (below the HTP) and the vertical panel sits
  **wholly below the VTP root** (z=0.05–0.45). Half-spans/heights shrunk to ~0.40 to minimise the
  field they shed on the wing/tail. Box counts (372) and SPLINE0 ranges are unchanged. Measured
  ‖ΔCp‖ contamination of the lifting-surface boxes drops markedly vs the overlapping deck.
- **`sample/cessna210_body_section_data.csv`** — `TOTAL` targets revised from the original
  (Cm_α=−6.9, Cn_β=0.52, Cl_β=−0.24) to a **realistic fuselage increment** over the flying baseline
  (Cm_α=−19.92, Cn_β=0.368, Cl_β=−0.051, ~0 roll). The original targets demanded the fuselage shift
  the neutral point ~3.8 m (≈2.5 MAC) forward — only reachable via the empennage overlap that has now
  been removed; such large body effects belong to a slender-body element (new backlog item).
- **`sbeam/aero/body_correction.py`** — `ratio_max` is documented as a **conditioning gauge, not a
  contamination metric**: WT2 is a post-inverse diagonal on the body rows only, so a large ratio for
  clear-of-tail (weakly-coupled) panels is benign for the lifting surfaces. `_RATIO_WARN` raised
  5 → 200 and its message reworded (the old "add body-panel area/arm" advice is counterproductive —
  bigger/closer panels lower the ratio but raise the contamination; large ratios now point to a
  slender-body element). Module docstring gains a "Geometry, the WT2 ratio, and the cruciform's
  limits" section.
- **Docs** — `docs/10_standard/05_aeroelastics.md` gains a "Geometry & limitations — keep the panels
  clear of the empennage" subsection; `docs/20_theory/01_aeroelastics_theory.md` §3.6 documents the
  key finding (a body panel's *authority to move the total moment* and its *contamination of the real
  surfaces* are the same coupling mechanism, so a clean cruciform can only supply a small increment).
  `docs/30_future/00_backlog.md` adds a **"Body aerodynamic panels (slender body)"** item (Tier 1
  NASTRAN-style slender + interference body recommended) and refines A9-c.
- **Tests** — `tests/aero/test_cessna210_body_example.py` adds `test_body_panels_clear_of_empennage`
  (the panels and their +X wakes must not reach the tail); the `ratio_max < 5` assertions in the body
  tests are replaced by `< _RATIO_WARN` with a note that the ratio is decoupled from contamination;
  the parse/roll-delta assertions track the realistic targets.

**Theory — force/moment conventions consolidated (2026-06-14)**

- New §2.9 "Force and moment conventions (summary)" in
  `docs/20_theory/01_aeroelastics_theory.md`, gathering the previously scattered conventions
  (§2.4 force integration, §2.7 rigid coefficients, §5.4 moment derivatives) into one
  reference. Pins down the three points that are easily conflated: the per-box force is along
  the **panel surface normal** (`S_kj`), **not** the global/body-z axis and **not** the
  wind-axis lift (`C_L`); each force acts at the **local box ¼-chord** (`box.force_point`),
  which is what makes sweep/taper/dihedral arms correct; and moments are taken about a
  **single aircraft reference** (`AEROS RCSID` origin ≈ CG / quarter-MAC), not each strip's
  local ¼-chord — with the hinge-axis and `MONPNT1`/`MONPNT3` exceptions noted. Documents the
  "dihedral enters twice" effect (cosΓ incidence projection plus the tilted force vector /
  side force). Documentation only; no code change. Pointer added from the top "Conventions"
  note.

**W2GJ baseline-normalwash (wg) sign convention unified (2026-06-14)**

The wg sign is now a single canonical convention across docs, tests, and code, closing a
latent inconsistency where a deck authored to the theory doc would have flown flipped aero
loads under SOL 144. Canonical sign (theory §2.4–2.5, `model/aero.py` `W2gj`): wg is a
dimensionless downwash slope Δz/Δx added directly to the assembled normalwash, so **positive
wg = washout = less lift** and a leading-edge-up built-in incidence is **negative**.

- Theory `docs/20_theory/01_aeroelastics_theory.md` §2.4/§2.5 and Eq 9 rewritten (incidence
  and twist terms now carry a minus sign); `W2gj` dataclass and `aero/integration.py`
  (`build_djk`, `build_wg`) docstrings document the sign and why it is opposite to the
  D_jk-mapped incidence sense.
- `tests/aero/test_integration.py` T2/T3 now drive the **production combination**
  (`gamma = solve(Ajj, wg)`, no local `-wg`) with nose-up incidence as a negative wg.
- New end-to-end regression `tests/integration/test_wg_sign_convention.py` pins the sign
  through the real `compute_structural_loads` / `coupling.build_fg` load path on a splined
  cantilever (positive wg → downward Tz; antisymmetric in wg; monotone in a wg sweep).

**AE1 Step F closed — V-AE1d trim acceptance re-framed to %-full-scale (2026-06-13)**

The V-AE1d SC2 acceptance gate now measures each TRIM variable against its full-scale physical
range instead of relative to its NASTRAN target, and runs live (the `xfail` is gone). A relative
tolerance was meaningless for SC2 (q=1200): its trim AoA passes through ~0 as dynamic pressure
rises, so a fixed absolute error read as an exploding percentage (the old gate saw ANGLEA "+136%"
for a 0.107° miss).

- **`tests/aero/test_ae1_fullspan.py::TestVAE1dSC2`** dropped the `@pytest.mark.xfail` and now
  asserts ANGLEA within `np.deg2rad(0.3)` (1% of the 30° AoA stall band) and ELEV within
  `np.deg2rad(0.4)` (1% of the 40° elevator throw). SC2 actual: ANGLEA 0.357% FS, ELEV 0.229% FS —
  both pass. `TestVAE1dSC1` keeps its existing live relative gate.
- The residual ~0.1° miss is a q-INVARIANT common-mode offset (same absolute error already
  accepted at SC1), not a high-q flexible defect; its optional root-cause stays tracked as MINOR
  AE8a. No HA144A bulk parameters were re-tuned.
- Suite: 801 passed, 0 xfailed (was 799 passed / 2 xfailed — the 2 SC2 relative xfails cleared).

### Added

**Step 52 (remainder) — over-determined trim + lateral rate derivatives (2026-06-14)**

Closes the two remaining Step 52 deliverables on top of the existing determined Schur trim solver.

- **Lateral / directional derivatives:** `_compute_rigid_derivs` / `_compute_restrained_derivs`
  (`sbeam/solver/sol144.py`) now emit roll/yaw moment coefficients `CMX = Mx/(S_ref·b_ref)` and
  `CMZ = Mz/(S_ref·b_ref)` (full 3-component cross-product resultant via `aero_moment_resultant`),
  yielding the damping derivatives `C_lp` (ROLL), `C_nr` (YAW) and the dihedral effect `C_lβ`
  (SIDES). The rate normalwash columns already existed in `build_djx`; this adds the moment
  recovery. Gate: `tests/aero/test_lateral_derivs.py` (V-LAT) — `|C_lp| ≈ 0.54` for the AR=8 rect
  wing, clean planar decoupling, and the ±Γ `C_lβ` sign-flip (zero on the planar deck).
- **Over-determined (redundant-control) trim:** `run_sol144_trim` dispatches to
  `_solve_trim_overdetermined` when `n_free > n_suport`. The equilibrium equality is eliminated by a
  null-space reduction `δ = δ_p + N·z`; the redundancy coordinate minimises the convex weighted-L2
  TRIMOBJ objective subject to TRIMCON inequalities and TRIMVAR bounds (SLSQP). The Schur build is
  refactored into `_build_trim_schur` + `_recover_u_a`, shared with the determined path. Gate:
  `tests/aero/test_trim_overdetermined.py` (V-C4) — `min(PITCH²)` reproduces the determined trim, a
  TRIMCON forces its bound active, and the result is initial-guess insensitive.
- **Plumbing:** `SubcaseControl.trimobj_sid` + `TRIMOBJ = sid` case-control parsing;
  `Sol144TrimResult.trim_mode`; f06 LATERAL/DIRECTIONAL DERIVATIVES block + TRIM SOLUTION mode line.
- Suite: 362 passed across `tests/aero/` + `tests/results/` + case-control parser (no regression to
  the validated longitudinal derivative column).

**Step 58 — dihedral / anhedral (±Γ) correctness gate (2026-06-14)**

The SOL 144 chain (VLM → spline → force integration → trim) is now permanently validated OUT of
the xy-plane, for both positive dihedral (Γ=+10°) and anhedral (Γ=−10°). Key finding: the
force/normal architecture was already 3-component and geometry-driven (`mesh_caero1` derives the
box normal from the z-bearing corners; `build_skj` emits `area·normal·cp`), so no production
rewrite was needed — only validation decks, a permanent gate, and a reusable moment helper.

- **`sample/val_vlm_dihedral.bdf`, `sample/val_vlm_anhedral.bdf`** — rigid-VLM rect wings canted at
  Γ=±10°; **`sample/val_dihedral_trim.bdf`** — a minimal structured symmetric dihedral wing (spar +
  SPLINE2 on a canted CID + mass + SUPORT) for a determined plunge trim out of plane.
- **`sbeam/solver/sol144.py::aero_moment_resultant`** — full 3-component aerodynamic moment
  `Σ (r_j − ref) × F_j` (roll/pitch/yaw), reusable by future monitor-point integration.
- **`tests/aero/test_dihedral.py`** (V-C-DIH, 6 tests) — geometric box normal `(0, ∓sinΓ, cosΓ)`;
  per-box `Fy/Fz = n_y/n_z` and symmetric `Fy` cancellation; rigid `CL ≈ CL_planar·cosΓ` (0.27% at
  AR=8) with dihedral≡anhedral CL; and a structured trim that closes the inertia-relief balance
  with residual `Fy`/roll/yaw ≈ 0. Guards permanently against the `(0,0,1)`-normal /
  Fz-only-resultant blind spot.

**AE11 — hinge-moment derivatives in SOL 144 (2026-06-13)**

SOL 144 now recovers, per AESURF control surface, the hinge moment about its `cid1` hinge axis —
both the trimmed value and the per-trim-variable derivatives `dHM/dδ`.

- **`sbeam/solver/sol144.py::_compute_hinge_moments`** computes
  `HM = Σ_{j∈AELIST} [(r_j − o) × F_j]·ĥ` from the box forces (rigid columns mirror
  `_compute_rigid_derivs`); results carried on the new `Sol144TrimResult.hinge_moments` field and
  printed in a **HINGE-MOMENT DERIVATIVES** block in the `.f06`.
- Validated by an independent closed-form resultant (uniform-Cp flat surface) rather than external
  NASTRAN data — `tests/aero/test_ae11_hinge.py`.

**AE1 Step C — `Q_aa` rigid-body null-space regression gate (2026-06-13)**

A permanent guard that the rigid-body modes which do not load the aero lie in the null space of
the flexible aero stiffness `Q_aa` (`Q_aa·u_rb ≈ 0`), so a future spline regression cannot
silently re-contaminate `Q_aa`. Test-only; no production code changed.

- **`tests/aero/test_spline.py::TestGlobalRigidBody`** extended with composed `Q_aa·u_rb`
  null-space assertions (built via the real `build_aero_model` → `build_qaa` chain) on three
  fixtures, each with a geometry-dependent null set: HA144A swept-planar (`{Tx,Ty,Tz,Rz}` < 1e-10,
  `Rx` bounded < 1e-3 due to BDF coordinate rounding), a math-exact planar rect (`{Tx,Ty,Tz,Rx,Rz}`
  < 1e-10), and a **new 30° dihedral fixture** with z≠0 grids and a tilted surface normal
  (`{Tx,Ty,Tz,Rx}` < 1e-10).
- Rigid pitch (and yaw on the dihedral wing, where it loads ∝ sin Γ) are asserted to LOAD as
  positive discriminators, so the gate cannot pass on a degenerate all-zero `Q_aa`.
- 18 new cases; verified to trip when a `g_slope` row is perturbed.

**V-AE3 — independent unit-Cp force/moment cross-check (2026-06-13)**

A discriminating validation gate that confirms the aerodynamic force/moment coupling path is
independently correct, closing the AE13 blind spot where every aero gate was only self-consistent
(a common scale error or factor-of-2 parity bug would pass).

- **`tests/aero/test_vae3_cross_check.py` (new)** builds the box force/moment two ways on the same
  model and asserts the totals agree to ≤1%: Path A is the SOL 144 coupling chain
  `skj @ (ajj_inv_corr @ w)` (totals via `_pitch_moment`); Path B is `solve_rigid_cl`, which
  rebuilds its own AIC and Kutta–Joukowski resultants in a separate module (`Fz = CL·S`,
  `My = CM·S·c`). Parametrised over `ha144a_fullspan_sbeam.bdf` (M=0.9) and `val_vlm_rect_ar8.bdf`
  (M=0).
- Both paths are driven with the SAME alpha-only normalwash (W2GJ baseline excluded) and the SAME
  effective Mach, so the comparison is apples-to-apples. The totals match to machine precision; a
  parity proxy (halving `f_box`) fails the gate by ~2×, confirming it discriminates.
- No new production code — reuses `_pitch_moment`, `build_djx`, and `solve_rigid_cl`.

**SOL 144 runs end-to-end from the CLI — f06 output + trimmed flight-load export (AE10 + Step 56, 2026-06-13)**

`sbeam deck.bdf` now solves a SOL 144 static aeroelastic trim deck end-to-end. Previously
`run_sol144_trim` had no production caller and the deck exited with "SOL 144 is not supported".

- **CLI dispatch (AE10).** `main.py` gained a SOL 144 branch that builds the `AeroModel` +
  `grid_index`, seeds an `AeroCache` shared across subcases (multi-Mach decks build each AIC
  once), runs `run_sol144_trim` per TRIM subcase, and writes `<stem>.f06` plus
  `<stem>.aero_loads.bdf`. `build_aero_model` rejects half-span (`SYMXZ≠0`) decks.
- **SOL 144 f06 writer (Step 56).** New `build_f06_sol144_text` / `write_f06_sol144` with
  TRIM VARIABLES, STABILITY DERIVATIVES (rigid + elastic restrained), AERODYNAMIC TOTALS
  (CL/CMY), AERODYNAMIC DIVERGENCE, and an AERODYNAMIC BOX PRESSURES AND FORCES block gated on
  the new `AEROF`/`APRES` case-control requests. The DISPLACEMENT / BAR FORCE / BAR STRESS
  blocks were extracted into shared helpers reused by SOL 101 (its output is byte-identical).
- **Trimmed flight-load export.** New `results/load_export.py` writes comma free-field
  `FORCE`/`MOMENT` bulk cards per subcase from `Sol144TrimResult.grid_loads` (`g_disp^T·q·f_box`);
  the set sums to the trimmed lift/moment (verified to 3.5e-9 on HA144A).
- **Result enrichment + divergence.** `Sol144TrimResult` gained `box_cp`, `box_forces`,
  `grid_loads`, and `q_div`. `sol144._divergence_dynamic_pressure` computes the single critical
  divergence dynamic pressure on the restrained l-set.
- **Case control.** `AEROF` / `APRES` output requests parsed onto `SubcaseControl`; stale
  `parse_case_control` docstring corrected.
- **Deferred (Step 56's own carve-outs):** maneuver-balanced (aero + inertial) load export →
  Step 53; the `DIVERG`-card q-sweep + divergence mode shape → Step 55.
- **Tests.** Full suite 792 passed, 2 xfailed: end-to-end CLI run, f06 block coverage with
  AEROF/APRES gating, FORCE/MOMENT sum-to-lift + re-parse round-trip, SOL 144 case-control.

**HA144A stability-derivative validation against ADA370433 (2026-06-13)**

Cross-checked the HA144A trim case against an independent source — the ASTROS*/ZAERO
Applications Manual (DTIC ADA370433, §3.1, Table 3.1.1) — which reproduces the MSC/NASTRAN
longitudinal derivatives.

- **New gate `tests/aero/test_ha144a_rigid_derivs.py`:** the full rigid longitudinal column
  (C_Zα, C_Mα, C_Zq, C_Mq, C_Zδe, C_Mδe) is now regression-guarded against the document's
  NASTRAN rigid values. sbeam already computed all six to 4 sig figs; only C_Zα/C_Mα had been
  gated. Suite now 799 passed, 2 xfailed.
- **AE8 targets sourced:** the document's UNRESTRAINED (mean-axis) column is recorded as
  `NASTRAN_UNRESTRAINED` in `test_ae1_restrained_derivs.py` for the open AE8 acceptance —
  previously "needs the MSC manual". Clarified that this is distinct from the MSC Table 7-1
  RESTRAINED column (5.103) that V-AE1e gates; the two must not be conflated.
- **Scope-boundary link:** `test_supersonic_trim_rejected` annotated to cite the document's
  M=1.3 / q=1151 third flight condition (out of scope for the steady subsonic VLM).

### Removed

**Half-span / symmetry (AEROS SYMXZ/SYMXY) support removed — sbeam is full-span only (2026-06-12)**

The half-span symmetry-image capability — a 1970s computational economy no longer needed —
was removed. Every lifting surface is now meshed in full.

- **VLM kernel simplified.** Removed the `parity` parameter and the XZ-mirror image logic from
  `horseshoe_influence`, `build_ajj`, `trefftz_cdi`, and `solve_rigid_cl` (vlm.py), including the
  symmetric/antisymmetric image-bound branches, the mirror trailing-vortex loop, the
  `parity == -1` CL/CY/CDi special cases, and the half-vs-full-span reference-AR doubling
  heuristic. `AeroModel.parity` and the `parity` argument of `build_aero_model` are gone.
- **AE1 Step D fixed by construction.** Removing the `sym = 2` half-span force-doubling factor
  from `run_sol144_trim` eliminates the aero/inertia parity double-count that halved the HA144A
  trim. SC1 now trims to NASTRAN Listing 7-2 within ~2% on the full-span deck.
- **SYMXZ guard + migration aid.** `build_aero_model` now raises if `AEROS SYMXZ`/`SYMXY` ≠ 0,
  pointing at the new `sbeam.aero.mirror.mirror_halfspan()` utility, which unfolds a legacy
  half-span deck (GRID/CBAR/CONM2/RBAR/RBE2/CAERO1) to full-span about the XZ plane. The AEROS
  card still *parses* SYMXZ/SYMXY (the field layout is unchanged); only solving a non-zero model
  is rejected.
- **Viewer.** Removed the Symmetric/Antisymmetric/Full-span radio from the aero tab.
- **Decks & tests.** Half-span `sample/ha144a_sbeam.bdf` and its gate `test_ae1_keff_trim.py`
  removed; `sample/ha144a_fullspan_sbeam.bdf` + `test_ae1_fullspan.py` are now the sole HA144A
  trim gate (SC1 value + SC2 sign/flexible-increment coverage folded in). All VLM tests rebuilt
  on genuine full-span geometry; the antisymmetric and parity-image unit tests and the concluded
  A1 convergence diagnostics were removed.

### Fixed

**Aero tab — rigid S&C derivative table no longer mislabels body-axis `CZ` as wind-axis `CL` (2026-06-14)**

- The viewer's "Rigid stability & control derivatives" table relabelled the vertical-force
  coefficient `CZ` → `CL` under the **Aero** naming toggle (`sbeam/viewer/aero_view.py`,
  `_DERIV_AERO_COLS`). `CZ` is the body/global-z force (summed z-component of the surface-normal
  box forces); `CL` is the wind-axis lift (⊥ to U∞), related by `CL = CZ·cosα + CX·sinα` and equal
  to `CZ` only at α≈0. The toggle applies no body→wind rotation (it only relabels — the RAW and
  Aero columns are numerically identical), and the table carries no reference incidence, so the
  `CL` label was incorrect. The Aero naming now keeps the body-axis symbol `CZ`; moments stay the
  conventional body-axis `Cl/Cm/Cn`. (The `naming="raw"` view already showed `CZ` and was correct.)
- `sbeam/viewer/app.py`: the Naming radio illustration updated to symbols that actually differ
  between modes (`Aero (α, Cm…)` ↔ `Raw (ANGLEA, CMY…)`).
- Tests: `tests/viewer/test_aero_view.py` updated to expect the `CZ` column header and cross-check
  `df.loc["α", "CZ"]`. Docs: 05_aeroelastics.md / 06_viewer.md note the body-axis `CZ` (not `CL`).

**W2GJ baseline-normalwash (`wg`) sign convention unified across all layers (2026-06-14)**

The `wg` sign was documented one way (theory doc / test T2: positive `wg` = +incidence =
*more* lift) and computed the other way in every production solver (positive `wg` = downwash
slope = *less* lift). A deck authored to the theory/test convention would have run with
silently flipped aerodynamic loads under SOL 144. The production "downwash-slope" convention
is now the single canonical one everywhere, validated end-to-end:

- **Canonical convention:** `wg` (W2GJ) is a dimensionless downwash slope Δz/Δx added directly
  to the assembled normalwash (NASTRAN W2GJ convention, *not* passed through `D_jk`). **Positive
  `wg` = local nose-down / washout → less lift; negative `wg` = leading-edge-up built-in
  incidence → more lift.** Production code (`sol144._compute_aero_forces`,
  `aero_model.compute_structural_loads`, `coupling.build_fg`, `vlm.solve_rigid_cl`,
  `maneuver_qs`) and `sample/val_wing_taper_dihedral_twist.bdf` already used this sign and are
  unchanged.
- **Docs corrected to match:** theory `01_aeroelastics_theory.md` §2.4 governing-convention
  sentence (positive `w` *reduces* lift) and Eq 9 (incidence/twist terms now enter as negative
  downwash slopes); the `w_g` nomenclature row; the `W2gj` dataclass comment
  (`sbeam/model/aero.py`); `integration.py` module/`build_djk`/`build_wg` docstrings; and the
  `05_aeroelastics.md` `build_djk` / `build_wg` / W2GJ-field reference.
- **Tests aligned to the production chain:** `test_integration.py` T2 and T3 no longer apply a
  local `-wg` negation — they solve `gamma = Ajj⁻¹ @ wg` exactly as the solvers do, with `wg`
  carrying the canonical sign (a nose-up AoA reproduced by a *negative* `wg`).
- **New end-to-end regression** (`tests/integration/test_wg_sign_convention.py`): drives the
  real production load path (`compute_structural_loads` / `build_fg`) on a splined cantilever
  and asserts positive `wg` unloads the wing, negative `wg` adds lift, total lift falls
  monotonically as `wg` sweeps negative→positive, and at α = 0 a positive `wg` produces a net
  downward load.

**Code-review follow-ups — monitor parity, divergence robustness, cleanups (2026-06-13)**

Findings from the critical design review of the SOL 144 divergence / maneuver / monitor work:

- **MONPNT1/MONPNT3 SYMXZ parity reconstruction corrected** (`results/monitor_points.py`).
  A half-span (`SYMXZ ≠ 0`) build previously doubled *all six* `[F, M]` components. Under
  symmetric loading only the symmetric components (Fx, Fz, My) double across the xz mirror;
  the antisymmetric ones (Fy, Mx, Mz) cancel. New `_apply_symmetry` applies this in the basic
  frame before the cp-frame rotation, and rejects off-centerline monitors (`|y_ref| > 1e-6`)
  on half-span models with a clear error (a full-span model is required there). The default
  full-span path (`parity = 1`) is unchanged.
- **DIVERG `NROOTS` validated at parse time** (`parser/bdf_reader.py`): `NROOTS < 1` now raises
  a descriptive error instead of being silently coerced to 1 inside `_divergence_roots`
  (`solver/sol144.py`, which now slices `roots[:nroots]` directly).
- **Cleanups:** removed the unused `n_dofs` parameter from `maneuver_qs._recover_step`, and
  corrected the `_divergence_roots` docstring (it calls `scipy.linalg.eig` directly, not
  `sol103._solve_modes_dense`).

**AE11 — D_jx YAW column + AESURF hinge geometry (2026-06-13)**

`build_djx` (`sbeam/aero/integration.py`) had two latent control/lateral-column defects, both
fixed without changing any existing trim (HA144A uses only ANGLEA/PITCH/URDD3/ELEV, and its ELEV
hinge is spanwise):

- **YAW no longer duplicates ROLL.** The YAW column is now the vertical-surface sidewash
  `−(2/bref)·(x_ctrl − x_ref)·n_y` (matching the `SIDES = −n_y` convention), which loads vertical
  fins and vanishes on horizontal/z-normal panels, instead of the copied `−(2/bref)·y_ctrl`.
- **AESURF control column uses the actual hinge axis.** The column is now `−(ĥ × n)·x̂·eff` about
  the `cid1` hinge axis `ĥ` (its y-axis), resolved via `_get_transform`. For a spanwise hinge this
  reduces *exactly* to the previous `−n_z·eff` (verified bit-identical on HA144A ELEV); only
  swept/non-spanwise hinges change. Also dropped the `eff if eff != 0.0 else 1.0` guard so an
  explicit `AESURF` `eff = 0.0` is honoured rather than silently promoted to 1.0.

**Backlog validation review — AE1 re-diagnosis corrected; R16–R22 closed (2026-06-12)**

Full validation pass over `docs/30_future/00_backlog.md` against the MSC HA144A reference
(Table 7-1 / Listing 7-2). No solver behaviour changed except the two NIT fixes below.

- **AE1 root cause re-diagnosed (CRITICAL).** The SC1/SC2 ANGLEA/ELEV trim gap is a `sym=2`
  aero/inertia parity double-count in `run_sol144_trim` (aero terms ×2 at
  sol144.py:795/822/833; inertial `M_ax` at :873–874 not doubled), **not** the flexible
  `q·Q_aa` increment. Forcing `sym=1` yields the correct trim (0.1727/0.4893 vs NASTRAN
  0.169191/0.492457) and 8000 lb lift; flexibility at q=40 is a 0.6% effect (Table 7-1),
  incapable of a 50% error. Rewrote the backlog Diagnosis, step sequence (lead = Step D
  parity fix, not Step C), Steps C/D/F/G, AE8, AE13 (V-AE1/V-AE3), and the V-AE1 acceptance.
  The actual `sym` code fix is left for a dedicated change (confirm the HA144A REFS
  convention first).
- **Full-span cross-check added (`sample/ha144a_fullspan_sbeam.bdf`).** Explicit 2× mirror of
  HA144A (both wings/canards, SYMXZ=0, fuselage mass doubled → 16000 lb, CG_x=17.18 matched).
  Ground truth with no symmetry assumption: uses a single-point ground (`SPC1 1246` at GRID 90
  + `SUPORT 35`) rather than the half-model's centreline symmetry SPCs, so symmetry EMERGES
  (antisymmetric centreline DOF = 1e-18, L/R wing tips identical). Passes the rigid-pitch
  spline check and trims to **SC1 0.1711/0.4908 (101%/100% of NASTRAN), lift 16000 lb**,
  independently confirming the parity diagnosis. It also REFINED the fix: `parity` is overloaded (it also selects the AIC
  symmetry image vortices, which are required), so the fix decouples the force-scale (`sym=1`)
  from the AIC parity — NOT simply `parity=0` (which removes the images and gives 0.302).
  Surfaced a SEPARATE, still-open flexible residual at SC2 (q=1200): corrected half (0.0049)
  and full-span (0.0032) both miss NASTRAN (0.0014) — Step G / AE8 territory, not parity.
- **Test-gate weaknesses documented:** `test_trim_lift` is non-discriminating (lift=8000 lb
  for both sym=1 and sym=2); SC2 ANGLEA passes at 140% of target under the shared
  `ATOL_ANGLEA=1e-3`. Flagged for per-target relative tolerances.
- **R21** fixed: `if spc_sid is not None:` guard before `check_spc_enforced_displacements`
  (`sbeam/solver/sol101.py:255`).
- **R22** fixed: public `build_f06_sol101_text` / `build_f06_sol103_text` aliases in
  `sbeam/results/f06_writer.py`; `sbeam/main.py` and `sbeam/viewer/app.py` import the public
  names instead of the private `_build_f06_*`.
- **R16, R17, R18, R19 removed** from the backlog (R16/R18 fixed by the prior doc
  restructure; R17/R19 misidentified — already present). New NIT **R23** logged for a
  residual `recover_bar_forces` doc-signature mismatch (`03_static_analysis.md:307`).
- **Backlog reframes** (still open, corrected): AE9 (subsonic multi-Mach; HA144A SC3 is
  supersonic/out-of-scope; add a supersonic guard, not a one-line fix), AE10 (dispatch needs
  a prebuilt AeroModel; case-control already whitelists SOL 144), AE11 (non-blocking for AE1;
  YAW latent), AE12 (PG-normal half re-diagnosed as **not a bug** — exact for n_x=0 incl.
  dihedral; DTOR/DTHZ-warning half kept), A5 (stale "case_control rejects SOL 144" claim),
  A7 (CM-convergence numbers retracted — ~50%/34% do not reproduce; ≤~1.9% measured).

**AE1 Step E — Moment-sign single-source helper + virtual-work consistency gate (2026-06-12)**

Closed the AE1 Step E increment and corrected its diagnosis. The gross pitching-moment
sign was already fixed in Step A; investigation showed the moment that drives the Schur
trim (the `g_disp` virtual-work path onto the SUPORT Ry DOF) was already sign- and
magnitude-correct, so Step E became a DRY refactor plus a permanent regression gate.

- `sbeam/solver/sol144.py`: new `_pitch_moment(f_box_vec, boxes, x_ref)` — single source
  for the nose-up-positive moment-arm convention `My = −ΣFz·(x_force − x_ref)` (¼-chord
  force point). Replaced the three hand-inlined copies in `_compute_aero_forces`,
  `_compute_rigid_derivs`, and the `run_sol144_trim` total-CM loop (latter keeps its
  `sym` parity factor at the call site). Behaviour-preserving — HA144A trim numbers are
  byte-identical (SC1 ANGLEA=0.085951, ELEV=0.244584).
- `sbeam/aero/vlm.py`: comment on `solve_rigid_cl.CM` cross-referencing the shared
  `−Σ(...)·(x−xref)` convention with `sol144._pitch_moment` (pressure form vs force form).
- `tests/aero/test_ae1_step_e_moment.py` (new): `TestStepEMomentConsistency` — for unit
  ANGLEA/ELEV on HA144A, asserts g_disp virtual-work Fz == direct Fz (1e-9), virtual-work
  moment about the SUPORT == `_pitch_moment` (1e-6 rel), and ANGLEA moment is nose-down.
  3 tests pass.
- **Re-diagnosis:** the residual SC1/SC2 ANGLEA/ELEV gap (e.g. ELEV 0.245 vs NASTRAN
  0.492) is the flexible `q·Q_aa` increment, **not** a moment-sign error (a direct rigid
  2×2 trim gives ELEV ≈ 0.795; the Schur flexible solve gives 0.245). The
  `test_ae1_keff_trim.py` value tests remain failing pending Steps C/D/G. Backlog updated:
  Step E removed, AE8 sign half marked resolved, action-plan/sequence/measured-state and
  "What not to do" notes corrected to point the ANGLEA/ELEV gap at Steps C/D/G.

**AE1 Step B — Spline kinematic correctness on swept SPLINE2 (B1–B4, 2026-06-12)**

Resolved three independent defects that together prevented `g_slope`/`g_disp` from
reproducing global basic-frame rigid-body modes on a swept SPLINE2. The HA144A wing,
under a global θ=1e-3 pitch about y, now returns uniform incidence +1.000e-3 (was
[−9.45e-02, +4.53e-02]). All 18 `TestGlobalRigidBody` (V-AE1b) tests pass; the full
non-V-AE1 suite holds at 238 passed.

- **B1 — RBAR-expanded recovery in the trim path.** Added `_expand_to_g(u_a, T,
  free_local, n_red)` to `sbeam/solver/sol144.py` and replaced the three
  direct-index scatters in `run_sol144_trim` and `_compute_restrained_derivs`
  (nominal + perturbed) with `displacements = T @ u_red`. RBAR slave DOFs now move
  with their masters before `g_slope @ displacements` is evaluated. The
  `_compute_restrained_derivs` signature changed from `(free_dofs, …, n_dofs)` to
  `(T, free_local, n_red, …)`.
- **B2 — Sample HA144A SET1 fixed to the elastic axis.**
  `sample/ha144a_sbeam.bdf` SPLINE2 1601 SET1 changed from `{99, 100, 111, 112,
  121, 122}` (fuselage centreline + RBAR-slave LE/TE stringers) to the EA-only
  `{100, 110, 120}` (wing-CBAR endpoints); SPLINE2 DTHX flipped −1 → +1 (attached)
  so torsion rides through the master Rx DOF with the corrected formula.
- **B3 — SPLINE2 SET1 collinearity validator.** `sbeam/aero/spline.py
  ::_build_spline2_block` now computes each SET1 grid's chord offset
  `Δ_i = (r_i − origin)·ŷ_spline` and raises `ValueError` when
  `max |Δ| > 5%` of the span range, naming the offending grids and their (x, y,
  s, Δ). Prevents silent Q_aa contamination from future off-EA SET1 layouts.
- **B3+ — Spline-math fix (multiplication-bending + corrected torsion).**
  `_build_spline2_block` now uses `w = −x̂[0]·(dh/ds)` for the bending /
  translation contribution (was `−(dh/ds)/x̂[0]`, self-consistent only on the
  V-AE2b along-spline-axis kinematic). Torsion uses
  `w_torsion = −ŷ[0]·x_comp·f_vals_slope` (was `x_comp·f_vals_slope`, correct
  only for unswept splines). Added matching torsion contribution to `g_disp`:
  `g_disp[3k+c] += x_comp·ζ_k·ẑ[c]·f_vals_force`. The `sweep_ok`
  gate is removed (multiplication is well-defined at `x̂[0]=0`). With the new
  formulas the attached (`DTHX=+1`) path reproduces all six basic-frame rigid-body
  modes exactly on planar wings.
- **B4 — V-AE1b gate added (`tests/aero/test_spline.py::TestGlobalRigidBody`).**
  For each of `{Tx, Ty, Tz, Rx, Ry, Rz}` applied to *every* grid (with lever-arm
  fill for rotations), asserts `g_slope·u_rb` and `g_disp·u_rb` (z-component at
  every box force_point) against analytic expectations. Tolerances: 1e-5 on
  HA144A (limited by 5-decimal coordinate input), 1e-12 on the math-exact
  rectangular fixture.
- The legacy V-AE2 swept-spline fixture was updated to the EA-only SET1 and
  `DTHX=+1` to align with the corrected spline; V-AE2a/b/c remain green as unit
  checks on the Hermite slope projection.

### Added

- **AE9 — per-TRIM Mach (multi-Mach SOL 144)** — the VLM AIC is now built at the flight
  Mach of each TRIM subcase instead of once from `AEROS.mach`. `build_aero_model` gained a
  `mach` override; a new Mach-keyed `AeroCache` (`sbeam/solver/sol144.py`) memoizes the AIC
  per Mach so the build-once pattern still holds, and `run_sol144_trim` gained an optional
  `aero_cache` argument (existing 3-arg callers are unchanged — the prebuilt model seeds the
  cache). `AEROS.mach` is the fallback when the TRIM field is unset; a genuine TRIM-vs-AEROS
  disagreement now warns. The previous *silent* M≤0.99 clamp is replaced by a **supersonic
  guard**: an effective Mach ≥ 1 raises `ValueError` (steady subsonic VLM cannot solve it) in
  `build_aero_model`, `prandtl_glauert_boxes`, and `solve_rigid_cl`. Tests:
  `tests/aero/test_ae9_mach.py` (mismatch warns, distinct-Mach distinct trim, supersonic
  rejected, cache memoization). Closes AE9.

- **AE1 Step G — analytic restrained stability derivatives (closes AE8 derivative half)** —
  `_compute_restrained_derivs` (`sbeam/solver/sol144.py`) now returns the exact analytic
  derivative from the Schur factorisation (`∂u_l/∂δ = K_ll⁻¹·C_ax_l`, then the linear
  normalwash → circulation → force chain), replacing the prior one-pass finite-difference
  hybrid (AE8). The trim is linear in each label, so the analytic columns equal the old FD
  columns to round-off; the FD machinery (`delta_perturbation`, nominal re-evaluation,
  per-column perturbed solve) is deleted. Gate `tests/aero/test_ae1_restrained_derivs.py`
  (V-AE1e, partial): rigid columns unchanged (CZα 5.071, CMα −2.871), restrained CZα 5.112
  vs NASTRAN Table 7-1 5.103 (q=40) within 1%, analytic == captured FD baseline. AE8 stays
  open for the remaining unrestrained (mean-axis) derivative set.

- **V-AE1d trim acceptance gate (AE1 Step F)** — added per-target relative-tolerance
  trim assertions to `tests/aero/test_ae1_fullspan.py`, replacing the shared absolute
  tolerance that masked SC2's high result. SC1 is gated live (ANGLEA ≤1.5%, ELEV ≤1%,
  lift ≤1% of 16000 lb); SC2 was initially gated at 1% per target and marked `xfail`.
  *(Superseded 2026-06-13 — see "AE1 Step F closed" above: the SC2 gate was re-framed to
  %-full-scale and the `xfail` dropped; AE1 Step F is now closed.)*

**Critical design review — aeroelastics, HA144A benchmark (2026-06-11)**
- Reviewed the full aeroelastic chain (`aero/`, `solver/sol144.py`) against MSC Nastran
  HA144A (Aeroelastic Analysis User's Guide Listing 7-2 / Table 7-1) and the ZAERO 9.2
  Theoretical Manual (trim Ch. 12, splines Ch. 6). Verified the VLM core (Biot–Savart
  kernel, symmetry image, Göthert PG) matches the NASTRAN rigid CZα to 4 significant
  figures once the swept lift-width defect is corrected; found 5 CRITICAL and 5 MAJOR
  defects in the integration/spline/trim layers (trim currently fails HA144A on both
  subcases and trims to −1g).
- `docs/30_future/00_backlog.md`: new "Code Review — 2026-06-11" section with findings
  AE1–AE13, measured-vs-reference table, and a 6-step correction plan with per-step
  verification targets; Phase A/B and Step 52 entries annotated with their open AE items.
- `docs/10_standard/05_aeroelastics.md`: "Known Defects" banner; corrected the false
  "skj calibrated to consume Γ" claim (AE2); documented MSC vs sbeam SPLINE2 DTHX
  semantics divergence (AE4c); swept-axis projection and Hermite slope-sign defects
  (AE4a/b); ¼-vs-¾-chord force application caveat (AE6); swept K-J lift-width caveat on
  the validated CL/CM claims (AE3); new Step 52 WIP status section for `run_sol144_trim`.
- `studies/_review_ha144a_check.py`: reproduction script — HA144A trim both subcases,
  rigid-body spline kinematics checks, force-transfer-point check, rigid-derivative
  cross-check against `solve_rigid_cl`.

**AE2 — Fixed j-set pressure unit: `ajj_inv_corr` now returns ΔCp, not Γ**
- `sbeam/aero/aero_model.py`: `build_aero_model` scales `ajj_inv_corr` rows by
  `2/chord_box` (physical boxes) immediately after the Prandtl–Glauert step, so that
  `ajj_inv_corr @ w` returns dimensionless ΔCp throughout. All downstream consumers
  (`build_fg`, `build_qaa`, `Q_ax`, `_compute_rigid_derivs`, `_compute_aero_forces`)
  are now unit-consistent with no caller changes.
- `sbeam/aero/corrections.py`: `apply_wt1` reference strip force changed from
  `Σ area·Γ` to `Σ area·2Γ/chord` (physical strip lift/q), so the WT1 correction ratio
  is computed against the correct physical reference. `apply_wt2` unchanged (WT2 target
  convention stays as VLM Γ — ratio cancellation makes it transparent).
- `sbeam/solver/sol144.py`: `run_sol144_trim` `total_cl`/`total_cm` now divide by
  `sref` (not `q·sref`) because `skj @ Cp` is force/q; `_compute_restrained_derivs`
  CZ/CMY denominators likewise drop the spurious `q`.
- `tests/aero/test_corrections.py`: 5 tests updated to assert against physical Cp
  quantities (skj-path CL round-trip, WKK force ratio, WT2 Cp output, WT1 physical
  strip-force round-trip and scaled variant).
- Verified: HA144A rigid CZα (ANGLEA) via `_compute_rigid_derivs` = 5.071, matching
  `solve_rigid_cl` CLα = 5.0709. Previously 6.339 (≈25% error). `total_cl` at SC1
  trim = −1.001; lift = −8011 lb ≈ −W (sign fixed by AE5, still open).

**AE5 + AE7 — Fixed RCSID-frame URDD transform and inertial trim columns**
- `sbeam/solver/sol144.py`: replaced `_build_urdd_load` with `_build_inertial_cols(bulk,
  all_labels, grid_index, suport_pos)` returning a full (n_g, n_labels) inertial sensitivity
  matrix M_ax (non-zero only for URDD columns). Translational URDD: `M[Tz_dof, col] = −m`
  per CONM2 and lumped CBAR half-mass. Rotational URDD: spin term `M[Ry_dof] = −I_diag`
  plus transport cross-product `F = −m·(α̂×r)` about `suport_pos`. M_ax_a (a-set) is now
  passed to both `_solve_trim_determined` and `_compute_restrained_derivs`, replacing bare
  `q·Q_ax` with `q·Q_ax + M_ax` throughout the Schur assembly.
- RCSID transform block in `run_sol144_trim` now handles partial URDD sets (e.g. only URDD3
  present without URDD1/2): assembles the full 3-vector with zeros for absent components,
  applies R_rcsid, writes back only present components. Previously required all three of
  URDD1/2/3 before applying the transform, causing the sign inversion to persist when only
  URDD3 was in `all_labels`.
- `tests/aero/test_trim_urdd.py` (new file): 10 tests — `TestUrddRcsidTransform` (2 unit),
  `TestInertialCols` (5 unit), `TestTrimSignAe5` (3 integration). V-AE3a gate:
  `total_cl > 0` for RCSID z-down 1g trim. All 10 pass; full suite 721 tests pass.

**AE4 + AE6 — Fixed SPLINE2 swept-axis kinematics and ¼-chord force point**
- `sbeam/aero/panel.py`: added `force_point` field to `AeroBox` — midpoint of the ¼-chord
  bound-vortex segment `(bound_a + bound_b) / 2`.
- `sbeam/aero/spline.py` (full rewrite of `_build_spline2_block`):
  - AE4(a): slope projection now divides by `x_hat[0]` (ZAERO §6.3: `w = −(dh/ds)/x̂₀`).
  - AE4(b): nodal-slope sign corrected: `(dh/ds)_i = −(ω·ŷ)_i`; bending g_slope gains
    `+(y_comp/x0)·dψ/ds`, bending g_disp changes to `−y_comp·ẑ·ψ(t_force)`.
  - AE4(c): `DTHX = −1.0` now correctly means "detach rotation DOF" (skip torsion
    coupling); `DTHX = 1.0` attaches; other values warn and treat as detached.
  - AE6: g_disp evaluated at `t_force = (force_point − origin)·x_hat` (¼-chord), not
    `t_slope = (colloc − origin)·x_hat` (¾-chord); g_slope unchanged at colloc.
  - `_build_attach_rows` lever arm changed from `box.colloc` to `box.force_point`.
- `sbeam/solver/sol144.py`: three `colloc[0]` → `force_point[0]` in moment arms
  (`_compute_aero_forces`, `_compute_rigid_derivs`, total CM loop).
- `tests/aero/test_spline.py`: new `TestSweptSplineRigidBody` class (V-AE2a/b/c) passing
  to 1e-12; `TestAttachRigidBodyGate.test_v_b3d_force_transfer_lever_arm` expected moment
  arm updated to use `force_point` (¼-chord at 0.25 ft, not colloc at 0.75 ft).
- All 711 tests pass.

**AE3 — Fixed Kutta-Joukowski lift-width projection for swept wings**
- `sbeam/aero/vlm.py`: `solve_rigid_cl` and `trefftz_cdi` now use the cross-flow projected
  width `sqrt(Δy² + Δz²)` as the spanwise width `dy` of each bound-vortex segment, instead
  of the 3-D Euclidean length `‖bound_b − bound_a‖`. This is required by the K-J theorem
  (F = ρ V∞ × Γ Δs; lift scales with Δy, not ‖Δs‖). The fix also corrects `chord_box`,
  `cl_section`, `CM`, `CDi`, and per-surface breakdowns, all of which derived from `dy`.
- `tests/aero/test_integration.py`: aligned inline `dy` formula to match production code.
- Verified: HA144A (Λ = 30°) rigid CLα = 5.07098 vs NASTRAN −CZα = 5.07097; CMα = −2.87093
  vs NASTRAN −2.871. Previously CLα = 5.757 (×1/cos30° = 1.155 overprediction).
  Unswept validation cases (BYU wing, AR=8 rectangle) are numerically unchanged.

**Step 51 — Trim card set parsing (AESTAT / AESURF / AELIST / TRIM / DIVERG / over-determined)**
- `sbeam/model/aero.py`: 8 new dataclasses — `Aestat`, `Aesurf`, `Aelist`, `Trim`, `Diverg`,
  `Trimvar`, `Trimobj`, `Trimcon`.
- `sbeam/model/bulk_data.py`: 8 new dict fields (`aestats`, `aesurfs`, `aelists`, `trims`,
  `divergs`, `trimvars`, `trimobjs`, `trimcons`).
- `sbeam/parser/bdf_reader.py`: 8 new handlers; dispatch branches for all new keywords;
  post-parse cross-reference validation (AESURF→AELIST, AELIST→CAERO1 box ranges, TRIM label
  refs); DOF-count diagnostic warns on fully-prescribed or over-determined-without-objective TRIM.
- `sbeam/parser/case_control.py`: `SubcaseControl` gains `trim_sid` and `diverg_sid`; parser
  handles `TRIM=` and `DIVERG=` case-control keywords; error message updated to include SOL 144.
- `docs/10_standard/02_card_reference.md`: field tables for AESTAT, AESURF, AELIST, TRIM,
  DIVERG, TRIMVAR, TRIMOBJ, TRIMCON; `TRIM=`/`DIVERG=` added to case-control keyword table.
- `docs/10_standard/05_aeroelastics.md`: updated supported-cards table; Step 51 section
  (data model, cross-reference rules, DOF-count diagnostic, over-determined trim design).

**Phase C — Aero stiffness assembly Q_aa + modal-truncation ROM (Step 50)**
- `sbeam/solver/sol144.py` new module: `run_aeroelastic_static(bulk, subcase, aero, q,
  use_rom, sol103_result)` solves `(K_aa − q·Q_aa)·u_a = q·f_g + f_struct`; recovers
  CBAR forces/stresses. Private helpers: `_build_qaa_aset` (g-set → a-set reduction via
  RBE3 + SPC, always-dense), `_solve_direct`, `_solve_rom` (modal-truncation ROM via
  `coupling.build_gaf`), `_mode_acceleration_recovery` (corrects mode-displacement with
  static flexibility residual using stored `k_aa_lu`).
- `sbeam/results/results.py`: `Sol144Result` dataclass (displacements, bar_forces,
  bar_stresses, q_aa, q, free_dofs, k_aa_lu, modal_coords, phi_free, k_hh, q_hh).
- `sbeam/parser/case_control.py`: SOL 144 added to `_SUPPORTED_SOLS`.
- `tests/aero/test_step50_qaa.py`: 13 V-C3 acceptance tests (all pass).
- `docs/10_standard/05_aeroelastics.md`: Phase C section (governing equation, coupling.py
  API, sol144.py API, Sol144Result fields, V-C3 acceptance criteria).

**Phase B — Force transfer & coupled smoke test (Step 49)**
- `compute_structural_loads(aero_model, q, alpha)` added to `sbeam/aero/aero_model.py`:
  wires the full rigid-aero → structural load path via
  `w_total = -(alpha·normal_z) + wg`, `gamma = ajj_inv_corr @ w_total`,
  `f_box = skj @ gamma`, `f_g = q * g_disp.T @ f_box`.
  Raises `ValueError` if `g_disp is None` (caller must supply `grid_index` to `build_aero_model`).
- BDF integration fixture `tests/integration/bdf/val_spline2_cantilever.bdf`:
  4-CBAR cantilever, 4-box CAERO1, SPLINE2 via CORD2R CID=1, full-span AEROS.
- `tests/integration/test_phase_b.py` (V-B2a–d): virtual-work force balance (< 1e-10),
  CL magnitude plausibility (< 2%), alpha=0 agreement with `build_fg` (< 1e-12),
  and `ValueError` guard. 194 total tests pass.

**Phase B — ATTACH rigid-body spline (Step 47)**
- `_build_attach_rows()` implemented in `sbeam/aero/spline.py`: rigid lever-arm coupling
  of a box group to a single master GRID via `ATTACH` card. Fills `g_slope`
  (`col_Rx = +1.0` torsion, `col_Ry = -1.0` pitch) and `g_disp` normal z-rows with
  lever-arm cross-product `(ω×r)_z = Rx·ry − Ry·rx`.
- ATTACH loop in `build_g_spline()` replaces Step 46 placeholder warning.
- `NotImplementedError` raised for `CID ≠ 0`; `ValueError` for unknown master GRID.
- V-B3 test class (4 tests) in `tests/aero/test_spline.py`: machine-precision rigid-body
  gate (Tz→0, Ry→-1) and force-transfer lever-arm check (Fz/Mx/My vs analytical).
  SPLINE0 zero-force and zero-slope verified alongside ATTACH. 20 total tests pass.

**Phase B — Structure ↔ Aero Splining (Steps 45–46)**
- `SET1` card parsed (Pattern B multi-continuation, same template as `SPC1`/`RBE2`);
  `Set1` dataclass added to `model/aero.py` and `BulkData`.
- `SPLINE2` card parsed (Pattern A with optional DTHX/DTHZ/USAGE continuation);
  `Spline2` dataclass with full field set including defaults (DZ=0.0, DTOR=1.0,
  DTHX=1.0, DTHZ=0.0, USAGE="BOTH"); cross-reference validation at end of
  `parse_bulk_data` (SETG → SET1, CAERO → CAERO1, SET1 grids → GRID).
- `Attach`, `Spline0`, `Spline1` stub dataclasses added; `SPLINE1` parser handler raises
  `NotImplementedError`; `ATTACH` and `SPLINE0` parse to their dataclasses (builders in Step 47).
- `BulkData` gains: `set1s`, `spline2s`, `attaches`, `spline0s`, `spline1s`.
- New module `sbeam/aero/spline.py` — `build_g_spline(bulk, boxes, grid_index)`:
  - Builds two CID-aware spline operators from SPLINE2 cards using `CubicHermiteSpline`
  - `g_slope` (n_box × 6·n_grid): maps structural g-set DOFs → per-box streamwise incidence
    for the VLM solve (consumed by `coupling.build_qaa`)
  - `g_disp` (3·n_box × 6·n_grid): maps structural g-set DOFs → per-box 3-D displacement
    for virtual-work force transfer back to structure (consumed by `coupling.build_fg`)
  - CID-aware projections via x_hat/y_hat/z_hat from CORD2R: correct for any spline axis
    orientation (standard NASTRAN SPLINE2 convention)
  - Unit-impulse Hermite approach: column-by-column fill using scipy phi_f / phi_d basis
    functions; exact for the cubic Hermite space
  - Coverage tracking: error on doubly-splined box; UserWarning on un-splined box and
    on >10% extrapolation beyond SET1 span range
- `AeroModel` gains `g_slope` and `g_disp` optional fields; `build_aero_model` accepts
  optional `grid_index` parameter and populates both operators when spline cards are present.
- 15 new tests in `tests/aero/test_spline.py`:
  - Parser round-trips and error cases for SET1 and SPLINE2
  - Operator shape validation
  - V-B1 rigid-body gate: uniform Tz → zero downwash (< 1e-12); uniform Ry → uniform
    downwash = 1.0 (< 1e-12); both verify partition-of-unity property of Hermite bases
  - Energy round-trip: `g_disp.T @ (Skj @ cp_unit)` Z-component equals total panel area

**Phase A — Prandtl–Glauert compressibility correction (A4)**
- `AEROS` card now accepts optional field 8 `MACH` (sbeam extension; default 0.0). Specifying
  a Mach number triggers the Göthert similarity correction: panel y,z coordinates are
  compressed by β = √(1−M²) before AIC assembly, and the inverted AIC is scaled by 1/β,
  giving the correct subsonic compressible pressure distribution (§2.8 of theory doc, Eq. 14).
  M = 0.0 gives bit-identical results to the incompressible solver; Mach is capped at 0.99.
- `solve_rigid_cl` and `build_aero_model` both accept `mach=` and apply the correction.
- 4 new tests in `TestPrandtlGlauert` verify identity at M=0, y-compression, CL increase
  bounded by 1/β, and the M=0.99 cap.

**Phase A — Steady VLM Aeroelastics (Steps 39–46)**
- `AEROS` card — reference geometry (`cref`, `bref`, `sref`) and symmetry flags (`symxz`,
  `symxy`); enforces CAERO1-without-AEROS validation at parse time.
- `CAERO1`, `PAERO1`, `AEFACT`, `W2GJ` cards — aerodynamic panel definition, box meshing
  (quarter-chord bound vortex / three-quarter-chord collocation), and geometric incidence input.
- `sbeam/aero/vlm.py` — steady horseshoe VLM: Biot-Savart kernel, AIC matrix assembly,
  symmetric (+1) and antisymmetric (-1) XZ-plane image vortices, `solve_rigid_cl` for
  rigid-wing CL/CM/CDi/e at a given alpha/beta; `trefftz_cdi` for Trefftz-plane induced drag
  coefficient (CDi) and Oswald span efficiency (e).
- `sbeam/aero/integration.py` — integration matrices `Skj` (force recovery), `Djk`
  (normalwash mapping), and baseline normalwash vector `w_g`.
- `sbeam/aero/corrections.py` — AIC correction tiers: diagonal box weight (Wkk), pressure
  correction (WT2), and strip force correction (WT1). LU-factored AIC inverse
  (`np.linalg.solve`) replaces prior SVD (`np.linalg.lstsq`), reducing build time approx. 25x on
  large panel models.
- `sbeam/aero/aero_model.py` — `AeroModel` container; `build_aero_model` factory.
- Sideslip angle beta: VTP/fin surfaces produce sideforce (CY) at non-zero beta; lift (CL/CM) and
  sideforce (CY) separated by surface normal in `solve_rigid_cl` result dict.
- Viewer Aero tab: 3D aerodynamic box mesh, per-panel Cp colour overlay, spanwise section-CL
  strip chart, optional corrected vs inviscid Cp overlay.
- `sample/val_vlm_rect_ar8.bdf` — rectangular AR=8 validation case.
- `sample/val_vlm_byu_wing.bdf` — AVL-validated AR-7.5 tapered/swept benchmark; CL within
  0.16%, CM within 0.25% of AVL.

**BDF cards**
- `CORD2R` — user-defined rectangular coordinate systems for grid input positions (CP),
  result output frames (CD), load directions, and CONM2 offset/inertia. Chained RID
  references supported. All internal computation remains in global CID 0.
- `GRAV` — uniform body acceleration applied to all mass-bearing DOFs; works with CBAR
  distributed mass and CONM2 point masses; combinable via LOAD card; echoed in f06 OLOAD
  output.
- `RBE2` — rigid element: all dependent DOFs (CM string) at each GM grid are set equal to
  the corresponding DOF at the independent grid GN. Displayed as solid red lines in the viewer.
- `CBUSH` — generalised spring-damper element with up to 6 independent stiffness values
  (K1–K6 via PBUSH). Grounded elements (GB blank) supported. Displayed as a spring-coil
  polyline in the viewer. CBUSH element forces recovered and written to f06 under SOL 101.
- `RBAR` — rigid bar element with full lever-arm kinematics: translations at the dependent
  end (GB) include the cross-product contribution `θ_GA × d` where `d = r_GB − r_GA`.
  Displayed as solid purple lines in the viewer.
- `CONM2` offset and inertia tensor fully verified: 3×3 inertia tensor (I11–I33), CID-frame
  offset vector (X1/X2/X3) rotated to global via `R @ r_cid`, and parallel-axis theorem
  applied in the mass matrix. GPWG and viewer geometry corrected to apply the same CID→global
  transform when computing CG position and offset line.

**Viewer**
- Case Control UI redesign: separate Executive Control and Subcases sections; SOL-dependent
  output request checkboxes (only fields relevant to the active SOL are shown); collapsed
  Advanced expander for INCLUDE path; Download BDF button with inline BDF preview; immutable
  "Loaded BDF" snapshot shown in a read-only expander when a run file is uploaded.
- GRAV load direction visualised as a scaled arrow cone at the model centroid.
- CBUSH rendered as spring-coil polyline; RBE2 as solid red lines; RBAR as solid purple lines.

**Infrastructure**
- GitHub Actions CI pipeline: `pytest` + `ruff` lint on every push and PR to `main`;
  matrix covers Python 3.9, 3.11, 3.12.
- `pytest-cov` coverage measurement with branch coverage; explicit 85% floor gate command
  for `solver/`, `assembly/`, and `parser/` modules.
- AppTest end-to-end viewer tests covering the full SOL 101 and SOL 103 render+run flows.
- `docs/10_standard/02_card_reference.md` — field-level BDF card reference for all 17 implemented bulk
  data cards and all case control keywords.

### Changed
- **Documentation reorganised** into four numbered sections under `docs/` by document type:
  `10_standard/` (code standard), `20_theory/` (theory & worked examples), `30_future/`
  (backlog, plans, design proposals), and `40_history/` (completed-development record and
  archive). Added `docs/00_INDEX.md` as the navigation entry point. The root planning files
  (`development_plan_bugs_todo.md`, `static_aero_plan.md`, `static_aero_plan_zaero_review.md`)
  moved into `docs/30_future/`; the redundant root `todo.md` was merged into the backlog and
  removed. All internal cross-references updated.

### Fixed

**Phase A fixes**
- **A2/A3 — AEROS reference geometry and moment reference point:** `solve_rigid_cl` now
  uses AEROS `sref`/`cref` for CL/CM normalisation; per-surface classification separates
  lift surfaces (contribute to CL/CM) from sideforce surfaces (contribute to CY); moment
  reference `xref` parameter added (default 0.0).
- **A9 — CM moment arm corrected from three-quarter-chord to quarter-chord:** pitching-moment
  arm changed from the three-quarter-chord collocation point to the quarter-chord bound-vortex
  location where the Kutta-Joukowski force acts. Error was mesh-dependent (bias = CL * half-box-chord /
  c_ref, vanishing as NCHORD tends to infinity). CM now matches AVL to 0.25% on the BYU AR-7.5 benchmark.
- **A1 confirmed non-defect:** VLM lift-slope deficit (A1) validated against BYU
  VortexLattice.jl (AVL-validated); sbeam tracks the peer code to a constant 0.16% offset at
  every spanwise resolution. Deficit was an artefact of comparing to lifting-line upper bounds.

**Code review fixes**
- **C-1 — SOL 103 generalised mass hard-coded:** f06 GENERALIZED MASS column was always
  written as `1.0`. Now computed as `phi^T M phi` per mode. Correct (1.0) for `norm=MASS`;
  non-trivial for `norm=MAX`. `Sol103Result.generalized_masses` field added.
- **R13 — EIGRL V1/V2 frequency bounds:** V1/V2 were parsed and stored but silently ignored.
  `solve_modes` now emits a `UserWarning`; `docs/10_standard/04_modal_analysis.md` corrected to state
  that V1/V2 filtering is not implemented; use the `ND` field to limit mode count.
- **R14 — MAT1 G derived from isotropic relationship:** G was silently stored as 0.0 when
  the G field was blank, zeroing torsional stiffness. Now derived as `G = E / (2(1+nu))` when
  G is blank and both E and nu are non-zero. Supplied G always takes precedence.
- **R15 — SPC1 multi-continuation grids:** only the first continuation line was consumed;
  grids on subsequent lines were silently dropped. Now accumulates all continuation lines using
  the same loop pattern as RBE2/RBE3.
- **R10 — RBE3 lever-arm limitation documented:** block comment added in `assembly/rbe3.py`;
  "Known limitation" paragraph added to `docs/10_standard/01_beam_model.md` directing users to RBAR for
  kinematically exact rigid connections with offset.

**Existing fixes (Phase 1 bugs)**
- **Case control UI subcase export (B1):** Per-subcase field values (LOAD, SPC, output
  flags) now read from `st.session_state` after form submission, not from the pre-submission
  dict. Eliminates stale-value export when multiple subcases are defined.
- **Multi-subcase solver (B3):** `run_sol101` and `run_sol103` previously silently used only
  the first subcase. Solvers now accept a single `SubcaseControl` argument; the viewer loops
  over all subcases and stores results as `dict[subcase_id, result]`; the results panel shows
  a Subcase selector when more than one result is present.
- **Deformed shape hover (B2):** Hover tooltip on deformed nodes now shows raw physical
  displacements (Tx, Ty, Tz) instead of scaled plot coordinates.
- **CONM2 CG in GPWG and viewer:** CG marker and offset line for CONM2 with CID not equal to 0 now
  correctly apply the CID-to-global rotation before adding the offset to the grid position.
- **CBAR zero-length guard:** `transform_matrix` raises `ValueError` when GA and GB are
  coincident, matching the existing guard for CBUSH.
- **SPC reaction recovery with body loads (GRAV):** Reactions now computed as
  `R = K[spc,:] @ u - f[spc]` so that forces applied at constrained DOFs (which contribute
  to equilibrium but produce zero displacement) are correctly included in the reaction sum.

---

## [0.1.0] — Phase 1 Complete

Initial release: SOL 101 static analysis and SOL 103 normal modes for Euler-Bernoulli beam
models in NASTRAN BDF input format.

### Added

**BDF parser**
- Free-field and fixed-field BDF line parsing.
- Bulk data cards: `GRID`, `CBAR` (with orientation vector and pin releases PA/PB), `PLOTEL`,
  `CONM2` (point mass), `PBAR`, `MAT1`, `SPC`, `SPC1`, `FORCE`, `MOMENT`, `LOAD`, `EIGRL`.
- Case control section: `SOL`, `TITLE`, `SUBCASE`, `LOAD`, `SPC`, `METHOD`, `DISPLACEMENT`,
  `SPCFORCE`, `OLOAD`, `FORCE`, `STRESS`, `BEGIN BULK`, `ENDDATA`.
- `INCLUDE` statement for separating bulk data from case control.
- `parse_bdf(filepath)` — reads a full run file (case control + bulk data via INCLUDE).
- `parse_bulk_file(filepath)` — reads a bulk-data-only `.dat` or `.bdf` file.
- Validation: duplicate GIDs, missing PIDs/GIDs, invalid DOF strings all raise `ValueError`;
  unknown cards issue a warning and are skipped.

**SOL 101 — Static Analysis**
- 12×12 Euler-Bernoulli local element stiffness matrix with coordinate transformation.
- Global stiffness assembly from all CBAR elements.
- Load vector assembly from `FORCE`, `MOMENT`, and `LOAD` combination cards.
- SPC constraint application by DOF elimination.
- Direct solve via `scipy.linalg.solve`; singular matrix raises `ValueError` identifying
  unconstrained DOFs.
- CBAR end forces/moments and stresses at PBAR recovery points C/D/E/F recovered in element
  local frame.
- SPC reaction forces recovered.
- Verified: cantilever tip deflection `PL³/3EI` < 0.1%; simply-supported mid-span deflection
  `PL³/48EI` < 0.1%; fixed-end moment `PL` < 0.1%; reactions sum to applied load < 0.1%;
  cantilever tip torque `θ_x = TL/GJ` < 0.1%.

**SOL 103 — Normal Modes**
- 12×12 consistent mass matrix per CBAR element; CONM2 point mass assembled into global
  mass matrix.
- Generalised eigenvalue solve via `scipy.linalg.eigh`; EIGRL frequency range and mode
  count limits applied.
- MASS and MAX normalisation modes.
- Verified: cantilever f₁ = `(1.875²/2π)√(EI/ρAL⁴)` < 1%; free-free first 6 modes
  < 1×10⁻⁴ Hz; simply-supported f₁ = `(π²/2πL²)√(EI/ρA)` < 1%.

**CBAR pin releases**
- PA/PB DOF release flags zero the released rows/columns in the local stiffness matrix
  before transformation, enabling pinned-end connections and simply-supported models.

**GPWG — Mass and CG**
- Total structural mass and centre of gravity computed from CBAR distributed mass (via
  consistent mass matrix diagonal) and CONM2 point masses.

**f06 output**
- SOL 101: applied load echo, nodal displacements, SPC reactions, CBAR end forces/moments,
  CBAR stresses at recovery points — NASTRAN-compatible column format.
- SOL 103: natural frequencies (Hz and rad/s), normalised mode shapes, modal mass fractions.
- Displacement and mode-shape output rotated into each grid's CD output frame.

**Streamlit viewer**
- 3D Plotly model display: GRID nodes, CBAR beam lines, PLOTEL dashed lines, RBE3 dashed
  cyan, CONM2 markers.
- Click-to-select grid/element with details panel.
- Tabbed properties tables: Grids, Elements, Properties, Materials, Loads, Constraints.
- GPWG summary panel.
- Case control form: SOL selection, TITLE, subcase LOAD/SPC assignment, METHOD (EIGRL),
  output request checkboxes; BDF export with INCLUDE.
- Run Analysis button: calls solver in-process; errors shown as banners.
- SOL 101 results: deformed shape overlay with scale factor slider; displacement, reaction,
  bar force, and stress tables.
- SOL 103 results: mode selector; animated mode shape cycling ±maximum; frequency display;
  modal mass fraction bar chart.
- Handles both bulk-data-only files and full run files on upload.

**Sample model**
- `sample/simple_beam.dat` — 10 m steel cantilever, 5 CBAR elements, SI units.

**Documentation**
- `docs/10_standard/00_program_overview.md` — developer and user guide; module structure; coding standards; testing.
- `docs/10_standard/01_beam_model.md` — BDF card reference; data model.
- `docs/10_standard/03_static_analysis.md` — SOL 101 algorithm; stiffness matrix derivation; load assembly.
- `docs/10_standard/04_modal_analysis.md` — SOL 103 algorithm; mass matrix derivation; eigenvalue solution.
- `docs/10_standard/06_viewer.md` — viewer architecture; session state; Plotly figure structure.
- `docs/20_theory/00_beam_methods.ipynb` — Euler-Bernoulli theory; stiffness and mass matrix derivations;
  coordinate transformation; eigenvalue solution.
