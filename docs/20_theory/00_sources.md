# Sources

The sources sbeam cites (process standard P1 §10.7). Bibliographic data, the
location of each copy and its PDF-to-printed page offset are in the sstandards
citation register, vendored unedited as
[`01_citation_register.md`](01_citation_register.md). This file holds keys, local
names and approved corrections only.

Cite as `[KEY]`, then section, equation and the **printed** page:
`[ROSKAM-PT5] Eq. 5.7 p. 69` (the standard's example). A source that is not in the register is
added to the register first, in sstandards. A local name mapped below is a valid
citation; existing code, tests and documents are not rewritten to keys.

**Pages in existing citations.** Citations of the MSC and ZAERO manuals written
before 2026-12-12 give the page of the PDF ("QRG p.2849", "ZUM 9.2 PDF p.511"),
not the printed page. The register states the offset of each copy. New citations
give the printed page; the conversion of the existing ones is #141.

## Keys cited

### Vendor manuals and programs

| Key | Local name, if one is kept | Used for |
|---|---|---|
| `MSC-QRG-2024-1` | *QRG*; *MSC QRG* | The layout, defaults and remarks of every MSC card and case-control command: the parser, the card reference, the deviation register |
| `MSC-AAUG-2023-1` | *AAUG*; *AAUG 2023.1* | SOL 144 formulation, trim and monitor-point output; the deviation register |
| `MSC-AAUG-2021-3` | *AAUG 2021.3* | The HA144 example decks and their printed results; the PK flutter method and MSC's interpolation of Q (`07_flutter_pk.md`) |
| `RODDEN-AAUG` | *Rodden & Johnson* | Notation of the aeroelastic theory page; mode-displacement and mode-acceleration recovery |
| `ZAERO-UM-9-2` | *ZUM*; *ZUM 9.2* | The layout of every ZAERO card sbeam reads; the deviation register |
| `ZAERO-TM-9-2` | *ZTM*; *ZAERO Theoretical Manual* | ZONA6 AIC and correction methods; the modal form of the static aeroelastic trim (Ch. 12); the rational-function fit and state space (Ch. 8, 10: `06_rational_function_fit.md`) |
| `DTIC-ADA370433` | *ADA370433* | The HA144 cases as printed in the ASTROS\*/ZAERO applications manual |
| `FLAPS-UM-2-3-4` | *Flaps manual*; *Flaps Users' Manual 2.3.4* | The flutter equation and the import and `pz` commands that fix the sign, layout and reduced frequency of the GAF export (`25_notes/matrix_gaf_export.md`) |
| `NASTRAN-93` | *COSMIC* | Card rules MSC does not print (continuation fields, CRBE3 remarks) |
| `NASTRAN-95` | *NASTRAN-95* | Benchmark decks and source read as an independent implementation |
| `PANELAERO` | *PanelAero* | Independent panel code: the wing-root interference study (AE15); the out-of-plane doublet-lattice terms and their element-by-element check (#14) |

### Reports, papers and books

| Key | Local name, if one is kept | Used for |
|---|---|---|
| `NASA-CR-145949` | *NASA-CR-145949* | Beam element formulation |
| `BISPLINGHOFF-1955` | *Bisplinghoff et al. 1955* | Closed-form divergence of the uniform wing; the Goland wing (§9.3); strip-theory aerodynamics (Ch. 5) |
| `KATZ-2001` | *Katz & Plotkin* | Vortex-lattice method |
| `WL-TR-92-3028` | *Blair* | The doublet-lattice kernel, Laschka's integral fit, the parabolic line integral and the printed 3 × 3 benchmark (`03_unsteady_aerodynamics.md`, `aero/dlm.py`) |
| `RODDEN-DLM` | *Rodden, Taylor & McIntosh* | MSC's parabolic default and quartic option of the doublet-lattice method. Design note `25_notes/dlm_rfa_flutter_gust.md` names it `RODDEN-1998`; the paper prints no year |
| `NACA-R-496` | *Theodorsen* | The lift of an oscillating section: the two-dimensional gate of the doublet-lattice matrix; Theodorsen's function as a gate of the rational-function fit |
| `NASA-CR-172232` | *Chao & Lan* | Sears' lift of a section in a sinusoidal gust (Table I): the gate of the gust column; the Padé approximant of the gust transfer function (design note `25_notes/dynamic_gust_sol146.md`) |
| `RISO-2018` | *Riso et al.* | Linear restrained trim (Sec. II.A), read beside the derivatives tutorial |
| `ZEILER-1997` | *Zeiler* | Mean-axis and inertia-relief derivation, read beside the derivatives tutorial |

### Regulations

| Key | Local name, if one is kept | Used for |
|---|---|---|
| `14CFR-23` | *FAR 23.nnn*; *14 CFR 23.nnn* | Gust and maneuver cases built by `sbeam_tools.cases` |
| `CS-23` | *CS 23.nnn* | The same; the amendment is given at the citation |

`DOT-FAA-AR-96-46` (*FAR 23 Loads User Guide*) is named only in design notes
(`docs/25_notes/`), which the register does not count as citations.

## Approved corrections

A place where the code departs from a printed source, agreed by the owner. sbeam
keeps these in [`../10_standard/12_deviation_register.md`](../10_standard/12_deviation_register.md),
which lists every known difference from MSC NASTRAN and ZAERO with its disposition.
There is no other approved correction.
