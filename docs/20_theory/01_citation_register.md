# Citation register

Every external source the repositories of the loads tool chain cite, listed
once. A theory document, a docstring or a test cites a source by its key
(process standard P1 §10.7): `[ROSKAM-PT5] Eq. 5.7 p. 69`, with the **printed**
page. The *Copy* column says where the copy is and how its PDF pages map to the
printed ones.

**Last addition:** 2026-12-25 (`NASA-CR-172232`; #20).

## Rules

- **Keys are permanent.** A key is never renamed and never reused. A new
  edition is a new key. The form is `[A-Z0-9]+(-[A-Z0-9]+)*`; each table states
  how its keys are made, and its rows are in plain character order of the key.
  Where what is recorded cannot meet a table's rule, the key is the author or
  the issuing body and a short word for the work.
- **Append-only, outside the P numbering.** A source is added here before it is
  cited anywhere. An addition is an ordinary tier-S item (an issue, a fragment,
  the close script) that updates the date above and carries no P number; in
  sstandards it is committed on the open milestone branch or on a `sources`
  branch. A correction to a row's data keeps the key.
- **Nothing from memory.** A row states what a repository or the source's own
  title page states. A field nobody has read off the source says *to record*,
  and whoever next has the copy open fills it in.
- **Copies.** `Library/…` is a path in the developer's library. `sloads
  reference/…`, `sbeam .refs/…` and `sgear reference/sources/…` are folders
  those repositories keep out of git. No absolute path and no Paperless ID.
- **A consumer** copies this file unedited to
  `docs/20_theory/01_citation_register.md` and lists the keys it cites in
  `docs/20_theory/00_sources.md`. A later copy is always a superset.
- **What has no row:** a source a repository names but has not obtained or
  cites only through another source; a source cited only in a plan, a design
  note, a review or a record; a method known by a name with no document; the
  repositories of this tool chain. `survey_2026-12-10.md` lists them.

## Books

Key: First author, then the year of the edition cited. Where no repository states the year: the initials of the title, or the edition (`-ED5`) where that tells two editions apart, else the author alone.

| Key | Source | Copy |
|---|---|---|
| `ABBOTT-TWS` | Abbott and von Doenhoff, *Theory of Wing Sections*; edition and year to record. Not NACA Report 824 (`NACA-R-824`) | Not stated |
| `ANDERSON-FA` | Anderson, *Fundamentals of Aerodynamics*; edition and year to record | Not stated |
| `ANDERSON-MCF` | Anderson, J. D., *Modern Compressible Flow*, 3rd ed., McGraw-Hill; year to record | Not stated |
| `BISPLINGHOFF-1955` | Bisplinghoff, R. L., Ashley, H., Halfman, R. L., *Aeroelasticity*, Addison-Wesley, 1955. Also cited as the Dover edition | Not stated |
| `CURREY-1988` | Currey, N. S., *Aircraft Landing Gear Design: Principles and Practices*, AIAA Education Series, 1988 | The developer's printed copy |
| `DOMMASCH-AA` | Dommasch, Sherby and Connolly, *Airplane Aerodynamics*, Pitman; edition and year to record | Not stated |
| `ETKIN-1996` | Etkin, B., Reid, L. D., *Dynamics of Flight: Stability and Control*, 3rd ed., Wiley, 1996 | `Library/aerodynamics/dynamics_of_flight_by_etkins.pdf`. PDF page = printed page + 12 |
| `HODGES-ED2` | Hodges, D. H., Pierce, G. A., *Introduction to Structural Dynamics and Aeroelasticity*, 2nd ed., Cambridge; year to record | Not stated |
| `JENKINSON` | Jenkinson; title, edition and year to record (cited as "Jenkinson ch. 3") | Not stated |
| `KATZ-2001` | Katz, J., Plotkin, A., *Low-Speed Aerodynamics*, 2nd ed., Cambridge, 2001 | Not stated |
| `LAMB-1916` | Lamb, H., *Hydrodynamics*, 4th ed., 1916. One sloads test says "Lamb's 1918 figures": the year is to check against the copy | Not stated |
| `LOMAX-1996` | Lomax, *Structural Loads Analysis for Commercial Transport Aircraft*, AIAA, 1996 | Not stated |
| `OBERT-2009` | Obert, E., *Aerodynamic Design of Transport Aircraft*, IOS Press, 2009 | Hard copy (developer) |
| `PACEJKA-2005` | Pacejka, H. B., *Tire and Vehicle Dynamics*, 2nd ed., Butterworth-Heinemann, 2005. The year is to confirm against a published copy (often catalogued 2006) | sgear `reference/sources/`, an unofficial scan of 622 page images: a working copy, not a source of record. PDF page = printed page + 2 |
| `PEERY-AS` | Peery, D. J., *Aircraft Structures*; edition and year to record | Not stated |
| `PERKINS-1949` | Perkins, C. D., Hage, R. E., *Airplane Performance, Stability and Control*, 1949; publisher to record | Not stated |
| `POPE-1951` | Pope, A., *Basic Wing and Airfoil Theory*, McGraw-Hill, 1951 | Not stated |
| `PRZEMIENIECKI-1968` | Przemieniecki, J. S., *Theory of Matrix Structural Analysis*, McGraw-Hill, 1968 | Not stated |
| `RAYMER-2006` | Raymer, *Aircraft Design: A Conceptual Approach*, 4th ed., AIAA, 2006 | Hard copy (developer); page photos in `Library/configuration/Design_Raymer/` |
| `RAYMER-ED5` | Raymer, *Aircraft Design: A Conceptual Approach*, 5th ed., AIAA; year to record | Hard copy (developer) |
| `ROSKAM-PT1` | Roskam, *Airplane Design*, Part I: Preliminary Sizing of Airplanes. DARcorporation scan (2005 file); year of the edition to record | `Library/configuration/Design_Roskam/01.PDF`, an image scan with no text layer. PDF page = printed page + 13 |
| `ROSKAM-PT2` | Roskam, *Airplane Design*, Part II: Preliminary Configuration Design and Integration of the Propulsion System. DARcorporation scan (2005 file); year of the edition to record | `Library/configuration/Design_Roskam/02.PDF`, an image scan with no text layer. PDF page = printed page + 11 |
| `ROSKAM-PT3` | Roskam, *Airplane Design*, Part III: Layout Design of Cockpit, Fuselage, Wing and Empennage. DARcorporation scan (2005 file); year of the edition to record | `Library/configuration/Design_Roskam/03.PDF`, an image scan with no text layer. PDF page = printed page + 8 |
| `ROSKAM-PT4` | Roskam, *Airplane Design*, Part IV: Layout of Landing Gear and Systems. DARcorporation scan (2005 file); year of the edition to record | `Library/configuration/Design_Roskam/04.PDF`, an image scan with no text layer. PDF page = printed page + 15 |
| `ROSKAM-PT5` | Roskam, *Airplane Design*, Part V: Component Weight Estimation. DARcorporation scan (2005 file); year of the edition to record | `Library/configuration/Design_Roskam/05.PDF`, an image scan with no text layer. PDF page = printed page + 17 for pp. 1-92, + 19 from p. 93; inserted pp. 92A and 92B are PDF 110 and 111 |
| `ROSKAM-PT6` | Roskam, *Airplane Design*, Part VI: Preliminary Calculation of Aerodynamic, Thrust and Power Characteristics. DARcorporation scan (2005 file); year of the edition to record | `Library/configuration/Design_Roskam/06.PDF`, an image scan with no text layer. PDF page = printed page + 33 |
| `ROSKAM-PT7` | Roskam, *Airplane Design*, Part VII: Determination of Stability, Control and Performance Characteristics. DARcorporation scan (2005 file); year of the edition to record | `Library/configuration/Design_Roskam/07.PDF`, an image scan with no text layer. PDF page = printed page + 20 |
| `ROSKAM-PT8` | Roskam, *Airplane Design*, Part VIII: Airplane Cost Estimation. DARcorporation scan (2005 file); year of the edition to record | `Library/configuration/Design_Roskam/08.PDF`, an image scan with no text layer. PDF page = printed page + 27 |
| `STINTON-DA` | Stinton, *The Design of the Aeroplane*; edition and year to record | Hard copy (developer) |
| `TORENBEEK-1982` | Torenbeek, *Synthesis of Subsonic Airplane Design*, 1982; publisher to record | Hard copy (developer); page photos in `Library/configuration/Design_Torenbeek/` |
| `VESTPOCKET` | "Aeronautical Vestpocket Handbook"; publisher, edition and year to record | Not stated |
| `WHITE-VFF` | White, *Viscous Fluid Flow*; edition and year to record | Not stated |
| `YOUNG-ED7` | Young, W. C., Budynas, R. G., *Roark's Formulas for Stress and Strain*, 7th ed.; publisher and year to record | Not stated |

## Reports

Key: The report's own number. A report with no number of its own is keyed by its NTRS or DTIC accession number.

| Key | Source | Copy |
|---|---|---|
| `AFWAL-TR-83-3048` | *USAF Stability and Control DATCOM*, AFWAL-TR-83-3048 (1978, revised) | sloads `reference/datcom/`. The PDF is paged by the section footers (handbook page 4.4.1-1 is PDF 1203): cite handbook pages |
| `ANC-1-1938` | ANC-1(1), "Spanwise Air Load Distribution", Army-Navy-Commerce Committee on Aircraft Requirements, 1938 | Not stated |
| `DEJARNETTE` | DeJarnette, a NASA report on NTRS; number, title and year to record | Not stated |
| `DLR-IB-AE-GO-2020-137` | Voß, A., *An Implementation of the Vortex Lattice and the Doublet Lattice Method*, DLR-IB-AE-GO-2020-137 | Not stated |
| `DOT-FAA-AR-00-14` | Bragg and Loth, DOT/FAA/AR-00/14, 2000; title to record | Not stated |
| `DOT-FAA-AR-96-46` | Miedlar, P., *User's Guide for FAR23 Loads Program*, DOT/FAA/AR-96/46, University of Dayton Research Institute (UDR-TR-96-83), March 1997 | sloads `reference/FAR23Loads_UserGuide.pdf`. sbeam cites `Library/software_manuals/FAR23_UserGuide.pdf`, taken to be the same document |
| `DTIC-ADA370433` | *ASTROS\*/ZAERO Applications Manual*, DTIC ADA370433; author and year to record | Not stated |
| `NACA-R-1154` | Milwitzky, B., Cook, F. E., *Analysis of Landing-Gear Behavior*, NACA Report 1154, 1953 (NTRS 19930092186) | Not vendored. PDF page = printed page + 5 at pp. 15-16 |
| `NACA-R-1248` | Milwitzky, B., Lindquist, D. C., Potter, D. M., *An Experimental Study of Applied Ground Loads in Landing*, NACA Report 1248, 1955 (NTRS 19930092250) | Public on NTRS; SHA-256 pinned in sgear `scripts/digitise/tr1248_fig23.py`. PDF page = printed page + 3 at p. 27 |
| `NACA-R-184` | Munk, M. M., *The Aerodynamic Forces on Airship Hulls*, NACA Report 184, 1924 (NTRS 19930091249) | `Library/aerodynamics/NACA_TR184_Munk_AirshipHulls.pdf` |
| `NACA-R-496` | Theodorsen, T., *General Theory of Aerodynamic Instability and the Mechanism of Flutter*, NACA Report 496, 1935 | Not stated |
| `NACA-R-681` | Jones, R. T., NACA Report 681, 1940; title to record | Not stated |
| `NACA-R-824` | Abbott, von Doenhoff, Stivers, "Summary of Airfoil Data", NACA Report 824, 1945 | `Library/_new-data/19930090976.pdf`. PDF page = printed page + 5 up to p. 5, + 4 at p. 71 |
| `NACA-RM-L57B21` | Cubbage, "Jet Effects on the Drag of Conical Afterbodies for Mach Numbers of 0.6 to 1.28", NACA RM L57B21, April 1957 | `Library/aerodynamics/NACA_FuselageDrag.pdf`. PDF page = printed page + 1 |
| `NACA-TM-1105` | Göthert, B., *Plane and Three-Dimensional Flow at High Subsonic Speeds (Application of the Prandtl Rule)*, NACA TM-1105, 1948 | Not stated |
| `NACA-TN-353` | Pinkerton, R. M., "Analytical Determination of the Load on a Trailing Edge Flap", NACA TN 353; year to record | Not stated |
| `NACA-TN-4110` | Smiley, R. F., Horne, W. B., *Mechanical Properties of Pneumatic Tires with Special Reference to Modern Aircraft Tires*, NACA TN-4110, 1958 (NTRS 19930084870; reissued as NASA TR R-64, 1960) | Developer's copy, 171 pp.; SHA-256 in sgear note 05 |
| `NASA-CR-145949` | NASA-CR-145949; author, title and year to record | Not stated |
| `NASA-CR-165720` | Dodge and Clark, University of Michigan, NASA CR-165720, 1981 (NTRS 19810021561); title to record | Developer's copy, filed under its grant number NSG-1494; SHA-256 in sgear note 05 |
| `NASA-CR-172232` | Chao, D.-C., Lan, C. E., *Calculation of Wing Response to Gusts and Blast Waves with Vortex Lift Effect*, NASA CR-172232, University of Kansas Center for Research, October 1983 (NTRS N83-35997) | sbeam `.refs/NASA_CR_GustResponse.pdf`. PDF page = printed page + 7 at Table I |
| `NASA-CR-2000-209921` | NASA/CR-2000-209921: Vol 1, Hiltner, McKee, La Noé, Gregorek; Vol 2, Gregorek, Dresse, La Noé; titles to record | NTRS |
| `NASA-CR-2005-213561` | Wright, NASA/CR-2005-213561; title to record | NTRS |
| `NASA-CR-2008-214255` | Wright, NASA/CR-2008-214255 (the LEWICE manual); title to record | NTRS |
| `NASA-CR-201601` | Daniels, J. N., *A Method for Landing Gear Modeling and Simulation With Experimental Validation*, NASA CR-201601, June 1996 (NTRS 19960049759) | Not vendored. PDF page = printed page + 12 at Fig. 5-11 |
| `NASA-RP-1046` | NASA RP-1046 (standard airspeed relations); author, title and year to record | Not stated |
| `NASA-SP-405` | Margason, R. J., Lamar, J. E., *Vortex-Lattice FORTRAN Program for Estimating Subsonic Aerodynamic Characteristics of Complex Planforms*, NASA SP-405, NASA Langley, 1976 | Not stated |
| `NASA-TM-105192` | Reinmann, NASA TM-105192; title and year to record | NTRS |
| `NASA-TM-107142` | Miller, Addy and Ide, NASA TM-107142, 1996; title to record. Read in abstract only | NTRS |
| `NASA-TM-1999-208901` | Ratvasky, Van Zante, Riley, NASA/TM-1999-208901; title to record | NTRS |
| `NASA-TM-1999-208902` | Ratvasky and Van Zante, NASA/TM-1999-208902; title to record | NTRS |
| `NASA-TM-2008-215453` | Ratvasky, Barnhart, Lee, *Current Methods for Modeling and Simulating Icing Effects on Aircraft Performance, Stability and Control*, NASA/TM-2008-215453 | NTRS |
| `NASA-TM-2010-216344` | Broeren et al., NASA/TM-2010-216344; title to record | NTRS |
| `NASA-TM-2011-216945` | Bidwell, NASA/TM-2011-216945; title to record | NTRS |
| `NASA-TM-20250003674` | Timko et al., NASA/TM-20250003674; title to record | NTRS |
| `NASA-TM-83556` | Olsen, Shaw and Newton, NASA TM-83556, 1984; title to record | NTRS |
| `NASA-TM-87265` | Ranaudo et al., NASA TM-87265; title and year to record | NTRS |
| `NASA-TM-X-72805` | Yager, T. J., Dreher, R. C., *Traction Characteristics of a 30 × 11.5-14.5, Type VIII, Aircraft Tire on Dry, Wet and Flooded Surfaces*, NASA TM X-72805, February 1976 (NTRS 19760011408) | Developer's copy; SHA-256 in sgear note 15 |
| `NASA-TN-D-7351` | Tanner, J. A., Dreher, R. C., *Cornering Characteristics of a 40 × 14-16 Type VII Aircraft Tire and a Comparison With Characteristics of a C40 × 14-21 Cantilever Aircraft Tire*, NASA TN D-7351, October 1973 (NTRS 19730023216) | Developer's copy; SHA-256 in sgear note 14 |
| `NASA-TP-1863` | Tanner, J. A., Stubbs, S. M., McCarty, J. L., *Static and Yawed-Rolling Mechanical Properties of Two Type VII Aircraft Tires*, NASA TP-1863, May 1981 (NTRS 19810015936) | sgear `reference/sources/NASA_TP-1863.pdf` |
| `NASA-TP-1917` | Vogler, W. A., Tanner, J. A., *Cornering Characteristics of the Nose-Gear Tire of the Space Shuttle Orbiter*, NASA TP-1917, October 1981 (NTRS 19820002557) | sgear `reference/sources/NASA_TP-1917.pdf` |
| `NASA-TP-2000-209908` | Ratvasky, Van Zante, Sim, NASA/TP-2000-209908; title to record | NTRS |
| `NASA-TP-2000-210031` | Addy, NASA/TP-2000-210031; title to record | NTRS |
| `NASA-TP-2011-216929` | NASA/TP-2011-216929, cited with `NASA-TM-2010-216344`; authors and title to record | NTRS |
| `NASA-TP-2016-218348` | NASA/TP-2016-218348, cited with `NASA-TM-2010-216344`; authors and title to record | NTRS |
| `NASA-TP-2790` | Daugherty, R. H., Stubbs, S. M., Robinson, M. P., *Cornering Characteristics of the Main-Gear Tire of the Space Shuttle Orbiter*, NASA TP-2790, March 1988 (NTRS 19880009199) | sgear `reference/sources/NASA_TR-2790.pdf` (the file name says TR; the report is TP-2790) |
| `NTRS-20170007899` | King-Steen and Ide, NTRS 20170007899; title and year to record | NTRS |
| `NTRS-20240013137` | Ratvasky, workshop slides, 2004, NTRS 20240013137; title to record | NTRS |
| `NTRS-20260003714` | Wright, AIAA Aviation 2026 presentation, NTRS 20260003714; title to record | NTRS |
| `NTSB-AAR-96-01` | NTSB/AAR-96/01 (the Roselawn accident report); title to record | Not stated |
| `USSA-1976` | *U.S. Standard Atmosphere, 1976*, NOAA-S/T 76-1562 (NTRS 19770009539), with its errata sheet | `Library/aerodynamics/US_Standard_atmos.pdf`. Printed page 19 is PDF page 35 |
| `WL-TR-92-3028` | Blair, M., *A Compilation of the Mathematics Leading to the Doublet Lattice Method*, WL-TR-92-3028, Flight Dynamics Directorate, Air Force Wright Laboratory, March 1992 (DTIC AD-A256 304) | sbeam `.refs/ADA256304_mathof_DLM.pdf`, a scan with pages missing: printed p. 101 to 138 are PDF pages 99 to 136 |

## Software, manuals and code

Key: The product, then its version.

| Key | Source | Copy |
|---|---|---|
| `AVL` | AVL; author and version to record | Not stated |
| `BYU-VORTEXLATTICE` | BYU FLOW Lab, VortexLattice.jl documentation, "Steady-State Analysis of a Wing" example, https://flow.byu.edu/VortexLattice.jl/dev/examples/ | Web |
| `DIGITAL-DATCOM` | USAF Digital DATCOM, the Fortran implementation of `AFWAL-TR-83-3048` (public domain, via PDAS): `datcom.f` and its sample output | sloads `reference/datcom/`, with `PROVENANCE.md` |
| `FAR23LOADS-BROCHURE-2023` | FAR 23 Loads product brochure, 2023; author and publisher to record | sloads `reference/FAR-23-Loads-Brochure-2023.pdf` |
| `FAST-GA` | FAST-GA, `downwash_gradient.py`; version to record | Not stated |
| `FENSAP-ICE-24-2` | *FENSAP-ICE User Manual*, v24.2, Ansys | Not stated |
| `FLAPS-UM-2-3-4` | Meyer, E. E., *Flaps Users' Manual*, v2.3.4 | `Library/software_manuals/`: `FLAPS_manual.pdf` or `Flaps_Users_Manual_2.3.4.pdf`; which is the copy of record is to settle |
| `MATHWORKS-TIRE-MF` | MathWorks, Simscape Driveline documentation, "Tire (Magic Formula)" block; version to record | Web |
| `MCMASTER-1996` | McMaster, H. C., "FAR 23 Loads", Aero Science Software, Wichita, KS, 1996 (the program's theory manual, with Appendix A, B and the `.BAS` source) | sloads `reference/FAR23Loads_Code.pdf`, 371 pp.; printed pp. 251-372 (Appendix B) are missing from the copy. Pages are cited as printed |
| `MSC-AAUG-2021-3` | *MSC Nastran 2021.3 Aeroelastic Analysis User's Guide* | sbeam `.refs/MSC_Nastran_2021.3_Aeroelastic_Analysis_User_Guide.pdf` |
| `MSC-AAUG-2023-1` | *MSC Nastran 2023.1 Aeroelastic Analysis User's Guide* | sbeam `.refs/MSC_Nastran_2023.1_Aeroelastic_Analysis_User_Guide.pdf`. PDF page = printed page + 14 |
| `MSC-PAC2002` | MSC.Software, *Using the PAC2002 Tire Model* (Adams/Tire help) | sgear `reference/sources/368689255-Pacejka-2002-WebPage.pdf` |
| `MSC-QRG-2024-1` | *MSC Nastran 2024.1 Quick Reference Guide* | sbeam `.refs/MSC_Nastran_2024.1_Quick_Reference_Guide.pdf`. PDF page = printed page + 33 |
| `NASTRAN-93` | COSMIC NASTRAN User's Manual, as `um/BULK.TXT` of NASTRAN-93, github.com/nasa/NASTRAN-93 | Web |
| `NASTRAN-95` | NASTRAN-95 source and demonstration decks, github.com/nasa/NASTRAN-95 (NOSA 1.3) | Web |
| `NX-AAUG-2014` | *NX Nastran Aeroelastic Analysis User's Guide*, 2014 | Not stated |
| `OPENVSP-3-46-0` | OpenVSP 3.46.0 with VSPAERO 7.2.2 | Not stated |
| `PANELAERO` | Voß, A. (DLR-AE), *PanelAero*, github.com/DLR-AE/PanelAero (BSD-3-Clause). Its method report is `DLR-IB-AE-GO-2020-137` | sbeam `.refs/PanelAero_DLM.py` (retrieved 2026-07-05) |
| `RODDEN-AAUG` | Rodden, W. P., Johnson, E. H., *MSC/NASTRAN Aeroelastic Analysis User's Guide*; version and year to record | Not stated |
| `YIQIANGJIZHANG-2020` | yiqiangjizhang, *Dynamic-Behaviour-Landing-Gear*, `code/main.m`, GitHub, 2020 | Web |
| `ZAERO-TM-9-2` | *ZAERO 9.2 Theoretical Manual*, 3rd ed., ZONA Technology | sbeam `.refs/ZAERO_9.2_Theo_3rd_Ed.pdf`; `Library/software_manuals/ZAERO_9.2_Theo_3rd_Ed.pdf` |
| `ZAERO-UM-9-2` | *ZAERO 9.2 User's Manual*, 3rd ed., ZONA Technology | `Library/software_manuals/ZAERO_9.2_Users_3rd_Ed.pdf` |

## Papers and lecture notes

Key: First author and year, or the paper's own number.

| Key | Source | Copy |
|---|---|---|
| `AIAA-87-0882` | Pitt, D. M., Goodman, C. E., AIAA 87-0882; title to record | Not stated |
| `BANSMER-2018` | Bansmer et al., *Atmos. Meas. Tech.* 11 (2018) pp. 3221-3249; title to record | Not stated |
| `BAUMGARTE-1972` | Baumgarte, J., "Stabilization of constraints and integrals of motion in dynamical systems", *Computer Methods in Applied Mechanics and Engineering* 1 (1972) 1-16 | Not stated |
| `BRAGG-2005` | Bragg, Broeren, Blumenthal, "Iced-airfoil aerodynamics", *Progress in Aerospace Sciences* 41 (2005) 323-362; volume and pages not confirmed | Not stated |
| `BREITFUSS-2022` | Breitfuss, ICE GENESIS public workshop slides, 2022 | Not stated |
| `DETC2016-59277` | González, F., Masarati, P., Cuadrado, J., "On the linearization of multibody dynamics formulations", Proc. ASME 2016 IDETC/CIE, paper DETC2016-59277, Charlotte, NC, 2016 | Not stated |
| `FRITSCH-1980` | Fritsch and Carlson, *SIAM J. Numer. Anal.* 17(2), 1980; title to record | Not stated |
| `FRITSCH-1984` | Fritsch and Butland, *SIAM J. Sci. Stat. Comput.* 5(2), 1984, pp. 300-304; title to record | Not stated |
| `GIESING` | Giesing, J. P., Kálmán, T. P., Rodden, W. P., the force and moment correction-matrix method; title, venue and year to record | Not stated |
| `GOLAND-1945` | Goland, 1945; title and venue to record | Not stated |
| `HARDER-1972` | Harder, R. L., Desmarais, R. N., "Interpolation Using Surface Splines", *J. Aircraft* 9(2), 1972 | Not stated |
| `HOOD-AIA` | Hood and Douglas (Boeing), *Research Needs for Appendix O Supercooled Large Drop Icing with MVD Greater Than 40 μm to Support Airframe Ice Accretion Certification: A Gap Analysis*, Aerospace Industries Association / Manufacturers Icing Certification Group white paper, 29 pp.; no date printed (PDF created 2026-03-10) | Not stated |
| `HOUGH-1973` | Hough, 1973; title and venue to record | Not stated |
| `IFTOMM-BENCHMARK` | IFToMM Technical Committee for Multibody Dynamics, *Library of Computational Benchmark Problems*, https://www.iftomm-multibody.org/benchmark/ (2015-2023) | Web |
| `LAN-1974` | Lan, 1974; title and venue to record | Not stated |
| `LAURENDEAU-2022` | Laurendeau et al., AIAA Aviation 2022; title and paper number to record | Not stated |
| `MARQUARDT-1963` | Marquardt, 1963; title and venue to record | Not stated |
| `MINAKER-2016` | Minaker, B. P., *IFToMM Benchmark Problem: Four Bar Mechanism*, University of Windsor Vehicle Dynamics and Control Research Group, 1 July 2016 | Developer's copy `report.pdf`; SHA-256 in sgear note 11 |
| `PATEK-2002` | Pátek and Holl, ICAS 2002, paper 734; title to record | Not stated |
| `POPE-1949` | Pope, A., Haney, W. R., Jr., "Spanwise Lift Distribution for Sweptback Wings", JAS, August 1949 | Not stated |
| `RATVASKY-2010` | Ratvasky, Barnhart, Lee, "Current Methods Modeling and Simulating Icing Effects on Aircraft Performance, Stability, Control", *J. Aircraft* 47(1), 2010; pages not confirmed | Not stated |
| `RISO-2018` | Riso, C. et al., "Nonlinear Aeroelastic Trim of Very Flexible Aircraft Described by Detailed Models", *J. Aircraft* 55(6), 2018 | sbeam `.refs/` |
| `RODDEN-1985` | Rodden, W. P., Love, J. R., "Equations of Motion of a Quasisteady Flight Vehicle Utilizing Restrained Static Aeroelastic Characteristics", *J. Aircraft* 22(9), 1985 | Not stated |
| `RODDEN-DLM` | Rodden, W. P., Taylor, P. F., McIntosh, S. C., Jr., "Improvements to the Doublet-Lattice Method in MSC/NASTRAN"; no year on the paper (its references run to June 1999); year and venue to record | `Library/software_manuals/IMPROVEMENTS-TO-THE-DOUBLET-LATTICE-METHOD-IN-MSC-NASTRAN.pdf`. PDF page = printed page |
| `SCHOLZ-AD` | Scholz, D., *Aircraft Design*, HAW Hamburg lecture notes, ch. 7 "Wing Design", https://www.fzt.haw-hamburg.de/pers/Scholz/HOOU/AircraftDesign_7_WingDesign.pdf | Web |
| `SCHWARZ-2024` | Schwarz et al., ICAS 2024, paper 0178; title to record | Not stated |
| `TONG-CD` | Tong, D., *Classical Dynamics*, University of Cambridge Part II Mathematical Tripos lecture notes, ch. 3, https://www.damtp.cam.ac.uk/user/tong/dynamics.html | Web (`three.pdf`) |
| `VT-AOE3134-PS2` | Virginia Tech, AOE 3134, Problem Sheet Two | Not stated |
| `WAGNER-1925` | Wagner, H., "Über die Entstehung des dynamischen Auftriebes von Tragflügeln", *ZAMM* 5(1), 1925 | Not stated |
| `YAHYAOUI-2023` | Yahyaoui, "A New Empirical Law for the Prediction of the Zero-Lift Pitching Moment Coefficient of Swept and Tapered Wings", *J. Aviation Technology and Engineering* 12:1 (2023) pp. 64-72, doi 10.7771/2159-6670.1252 | `Library/aerodynamics/empirical_pitchin_moment.pdf` |
| `ZEILER-1997` | Zeiler, T. A., *Including Aeroelastic Effects in the Calculation of X-33 Loads and Control Characteristics*, NASA/ASEE, 1997 (NTRS 19990010052) | sbeam `.refs/19990010052.pdf` |

## Regulations, advisory material and standards

Key: The part or document number. The amendment, change or date read is stated at the citation, not in the key.

| Key | Source | Copy |
|---|---|---|
| `14CFR-121` | 14 CFR Part 121 | eCFR |
| `14CFR-23` | 14 CFR Part 23. The repositories work to the numbering before Amdt 23-64 | eCFR and govinfo; transcriptions in sloads `reference/` |
| `14CFR-25` | 14 CFR Part 25 | eCFR; transcriptions in sloads `reference/` |
| `AC-120-27E` | FAA AC 120-27E, 6/10/05; title to record | Not stated |
| `AC-20-73A` | FAA AC 20-73A, 2006-08-16; title to record | Not stated |
| `AC-23-19A` | FAA AC 23-19A, *Airframe Guide for Certification of Part 23 Airplanes*; date to record | sloads `reference/AC_23-19A_engine_torque.md` (a transcription) |
| `AC-23-9` | FAA AC 23-9, *Evaluation of Flight Loads on Small Airplanes with T, V, +, or Y Empennage Configurations*, 1/27/88 (ACE-100) | sloads `reference/AC23-9_Empennage_Flight_Loads.pdf` |
| `AC-25-25A` | FAA AC 25-25A, *Performance and Handling Characteristics in Icing Conditions*, 2014-10-27 | Not stated |
| `AC-25-28` | FAA AC 25-28, 2014-10-27; title to record | Not stated |
| `AC-25-335-1A` | FAA AC 25.335-1A, Sept 29, 2000; title to record | Not stated |
| `AC-25-491-1` | FAA AC 25.491-1, *Taxi, Takeoff and Landing Roll Design Loads*, 10/30/00 | sgear `reference/sources/AC_25_491-1.pdf` (committed). sgear cites its PDF pages; the offset to printed pages is to record |
| `AC-25-7D` | FAA AC 25-7D (the flight test guide), 2018; title to record | `Library/_new-data/AC_25-7D.pdf` |
| `AD-96-09-28` | FAA AD 96-09-28 (61 FR 20646) | Not stated |
| `CAM-04` | CAM 04 (Appendix V cited); revision to record | Not stated |
| `CAM-3` | CAM 3, Rev. 6/1/58 | Not stated |
| `CAR-3` | CAR 3, as amended May 15 1956 | Not stated |
| `CS-23` | CS-23; cited only as "FAR/CS 23", amendment to record | Not stated |
| `CS-25` | EASA CS-25. Amendment 16 (2015-03-12) and the Explanatory Note to ED Decision 2015/008/R are cited | Not stated |
| `ICAO-DOC-7488` | ICAO Doc 7488 (the standard atmosphere); title and edition to record | Not stated |
| `ICAO-DOC-9157-PT2` | ICAO Doc 9157, *Aerodrome Design Manual*, Part 2, 4th ed., 2005 | Not stated |
| `ISO-80000-3` | ISO 80000-3 (standard gravity); edition to record. sloads cites "ISO 80000" | Not stated |
| `JAR-25` | JAR 25, Change 8 (the ATR 42-300 basis) | Not stated |
| `NPA-25F-219` | NPA 25F-219; title and date to record | Not stated |

## Airplane and product data

Key: The issuing body and the document.

| Key | Source | Copy |
|---|---|---|
| `AAIB-AAR-2-2000` | AAIB, Aircraft Accident Report 2/2000, Fokker F27-600 G-CHNL, 2000 | gov.uk |
| `AEROSPACEWEB-ATR42` | aerospaceweb.org, ATR 42 page (modified 2010-09-14), quoting Jane's *Civil Aircraft* 1996, which was not seen | Web |
| `AIRCRAFT-COMMERCE-49` | *Aircraft Commerce*, "ATR 42 & 72 specifications", issue 49, Dec 2006/Jan 2007 | Not in hand |
| `ATR-42-300-FACTSHEET` | ATR, *ATR 42-300* factsheet, 2020 (atr-aircraft.com, `uploads/2020/07/42-300.pdf`) | Web; the Library copy was not found on 2026-11-23 |
| `ATR-42-320-FACTSHEET` | ATR, *ATR 42-320* data sheet (atr-aircraft.com, `uploads/2020/07/42-320.pdf`) | Web |
| `ATR-42-AFM-500` | ATR, *ATR 42 Airplane Flight Manual*, "Model : 400 - 500"; revision to record | `Library/airplane_data/ATR42_72/AFM-ATR-42-500.pdf`. Section 1-03 p. 1 is PDF page 54 |
| `ATR-42-FCOM` | ATR 42-400/500 FCOM extracts, in a training compilation; revision to record | `Library/airplane_data/ATR42_72/ATR42REFRESHER.pdf`, PDF pp. 29-792 |
| `ATR-72-500-PILOT-HANDBOOK` | ATR 72-500 pilot handbook, unofficial; author and date to record | `Library/airplane_data/ATR42_72/Atr-72-500-Pilot-Handbook-Compress.pdf` |
| `ATR-72-WBM-2016` | ATR, *ATR 72-212A Weight and Balance Manual*, Rev 1.0, 2016 | `Library/airplane_data/ATR42_72/ATR72-WBM.pdf` |
| `ATR-ATA-27-29-32` | ATR ATA 27/29/32 overview course notes; author and date to record | `Library/airplane_data/ATR42_72/936063160-ATR-Overview-ATA-29-27-32.pdf` |
| `ATR-FIRST-GEN-2011` | ATR, *ATR First Generation - ATR 42-300/-320* brochure sheet, ATR DC/E Marketing, June 2011 (SKYbrary bookshelf 3693) | Web |
| `BEECH-58-POH` | Beechcraft Baron 58 POH/AFM, 58-590000-21; revision to record | Not stated |
| `BEECH-G58-SPEC-2016` | Beechcraft, *Baron G58 Specification and Description*, Feb 2016, Rev A, Textron Aviation | Not stated |
| `BLAC-ATR42-AHM` | BLAC (Bertrand Lattes Aviation Consult), *ATR 42-300 Aircraft Handling Manual*, LY-ETM (host.bglot.com/Ravnets/ATR_42_300_aircraft_handling_manual.pdf); date to record | `Library/airplane_data/ATR42_72/ATR42REFRESHER.pdf`, PDF pp. 1-28 |
| `BLUEPRINTS-F27` | the-blueprints.com, Fokker/Conair F27 three-view, of unknown provenance | Web |
| `EASA-TCDS-A036` | EASA Type Certificate Data Sheet A.036, Fokker F27, Issue 7; date to record | Not stated |
| `EASA-TCDS-A084` | EASA Type Certificate Data Sheet A.084, Issue 14, 23 February 2026 | `Library/airplane_data/ATR42_72/TCDS_ATR_EASA_A_084_Issue-14.pdf` |
| `EASA-TCDS-E065` | EASA Type Certificate Data Sheet E.065, Rolls-Royce Dart; issue to record | Not stated |
| `EASA-TCDS-IM-E-041` | EASA Type Certificate Data Sheet IM.E.041 (PW120 and PW121 ratings cited), issue 07, 20 Dec 2023 | Not stated |
| `FAA-SPEC-3A16` | FAA Aircraft Specification 3A16, Rev 82, Jan 31 2007 | Not stated |
| `GOODYEAR-DATA-2022` | Goodyear, *Aviation Data Book*, data section, 2022 (goodyearaviation.com, `Data-Section-2022.pdf`, read 2026-11-12) | Web; not pinned |
| `JANES-ATR42` | Jane's *All the World's Aircraft*, ATR 42 entry; edition to record | Not in hand |
| `NTSB-SA-533-2AA` | Excerpts from the ATR 42 AFM, NTSB docket SA-533, exhibit 2-AA | `Library/airplane_data/ATR42_72/`, a scan with no text layer |
| `PIA-ATR-B1B2-2014` | PIA Training Centre, *ATR 42-400/500/72-212A (PWC PW120) B1/B2 course notes*, Rev 0, Mar 2014 | `Library/airplane_data/ATR42_72/356548093-Atr-b1-b2-introduction-Module-12-05-2014.pdf`. PDF page = printed page + 2 |
| `SULTANOV-ATR42` | Sultanov, N., *ATR 42 Refresher* (ResearchGate 358777081); date to record | Not in the Library |
| `UIUC-AIRFOIL-USAGE` | UIUC, airfoil-usage guide (a secondary source); author and date to record | Web |

## Web pages

Key: The site and the page.

| Key | Source | Copy |
|---|---|---|
| `CORDIS-211927` | CORDIS, project 211927 (EXTICE) | Web |
| `CORDIS-824310` | CORDIS, project 824310 (ICE GENESIS) | Web |
| `MECHANICALC-FEA` | https://mechanicalc.com/reference/finite-element-analysis | Web |
| `SESAMX-BEAM-FE` | https://www.sesamx.io/blog/beam_finite_element/ | Web |
