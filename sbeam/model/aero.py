import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Optional

if TYPE_CHECKING:
    from sbeam.model.bulk_data import BulkData


@dataclass
class Aeros:
    acsid: int    # aerodynamic coordinate system (0 = basic)
    rcsid: int    # reference coordinate system for rigid body motion (0 = basic)
    cref:  float  # reference chord length
    bref:  float  # reference span
    sref:  float  # reference area
    symxz: int    # +1 = symmetric about XZ plane, -1 = antisymmetric, 0 = none
    symxy: int    # +1 = symmetric about XY plane, -1 = antisymmetric, 0 = none


@dataclass
class Aero:
    """MSC AERO: the reference data of unsteady aerodynamics ([MSC-QRG-2024-1] p. 1118).

    REFC is the reference length of the reduced frequency k = ω·REFC/(2V) (GAF
    export, #12; SOL 145 and 146).  RHOREF is the reference density of SOL 145 (#149);
    VELOCITY is the flight speed of SOL 146 (#16).  The GAF export uses neither.
    """
    acsid:    int
    velocity: Optional[float]
    refc:     float
    rhoref:   float
    symxz:    int
    symxy:    int


@dataclass
class Mkaero1:
    """MSC MKAERO1: one Mach × reduced-frequency table ([MSC-QRG-2024-1] p. 2257).

    All (m, k) combinations of one card are used (remark 2).
    """
    machs: list[float]
    ks:    list[float]


@dataclass
class Rfafit:
    """sbeam extension RFAFIT: fit the MKAERO1 table with Roger's rational functions and
    write the coefficients with the modal model (#147; ``solver/rfa.py``)."""
    nlag:  int = 4                 # number of lag roots when ``roots`` is empty
    slope: bool = True             # match the damping slope at k → 0
    ngust: int = 8                 # lag roots of the gust columns (their own states)
    roots: list[float] = field(default_factory=list)   # the user's roots βn > 0, units of k


@dataclass
class Caero1:
    eid:    int
    pid:    int          # → Paero1
    cp:     int          # coordinate system for P1/P4 (default 0)
    nspan:  int          # spanwise box divisions (0 when LSPAN used)
    nchord: int          # chordwise box divisions (0 when LCHORD used)
    lspan:  int          # AEFACT sid for span fractions (0 when NSPAN used)
    lchord: int          # AEFACT sid for chord fractions (0 when NCHORD used)
    igid:   int          # interference group; one group per deck (the parser refuses a second, #76)
    p1:     tuple[float, float, float]   # root leading-edge in CP frame
    x12:    float        # root chord length
    p4:     tuple[float, float, float]   # tip leading-edge in CP frame
    x43:    float        # tip chord length


@dataclass
class Paero1:
    pid: int             # property ID (stub — no body support in Phase A)


@dataclass
class Pstrip:
    """Decoupled strip-body panel property (sbeam extension).

    A CAERO1 whose PID points to a PSTRIP (instead of a PAERO1) is a **decoupled
    strip body panel**: it carries NO horseshoe vortex, NO trailing wake, and NO
    AIC coupling (zero off-diagonal influence to or from any other box).  Each box
    is an independent 2-D section whose load depends only on its own local incidence:

        ΔCp_box = slope_box · (α·n_z + β·n_y + Δα_box)

    ``slope0`` is the nominal per-box lift-curve slope dΔCp/dα_local.  The default
    ≈ π gives a sectional lift-curve slope of π — half the 2π flat-plate value
    ("50% normal surface"); a body fudge that cannot contaminate the lifting
    surfaces because it has no coupling to them (see sbeam.aero.strip).  The body
    correction overrides ``slope0`` per box with a STRIPK card and sets Δα_box with
    a W2GJ card so the total airplane Cm/Cn/Cl match CFD/wind tunnel.
    """
    pid:    int
    slope0: float = math.pi   # nominal per-box lift-curve slope (dΔCp/dα_local)


@dataclass
class Stripk:
    """Per-box strip lift-curve slopes for a PSTRIP panel (sbeam extension).

    Overrides the uniform PSTRIP ``slope0`` box-by-box; emitted by the strip body
    correction.  ``data`` is the per-box slope dΔCp/dα_local (signed — the
    correction may drive a box negative), ordered row-major like W2GJ/WKK, length
    nspan × nchord.  Absent → every box uses the PSTRIP ``slope0``.
    """
    sid:       int
    caero_eid: int           # which (strip) CAERO1 element this applies to
    data: list[float] = field(default_factory=list)


@dataclass
class Aefact:
    sid:  int
    data: list[float] = field(default_factory=list)   # decimal fractions (span/chord breakpoints)


@dataclass
class W2gj:
    sid:       int
    caero_eid: int           # which CAERO1 element this applies to
    # Card values in the NASTRAN W2GJ convention (MSC Aeroelastic UG Eq 2-104,
    # HA144A: W2GJ = +0.001745 rad is "+0.1 deg wing incidence"):
    #   POSITIVE data = leading-edge-up built-in incidence/camber → MORE lift
    #   NEGATIVE data = local nose-down washout                   → LESS lift
    # This is the OPPOSITE sign to sbeam's internal normalwash slope wg
    # (positive = washout); ``build_wg`` negates card data on assembly.
    # See docs/20_theory/01_aeroelastics_theory.md §2.4–2.5 (Eq 9).
    data: list[float] = field(default_factory=list)


@dataclass
class Wkk:
    sid:       int
    caero_eid: int           # which CAERO1 element this applies to
    data: list[float] = field(default_factory=list)   # per-box diagonal weights (nspan × nchord)


@dataclass
class AeroMatrix:
    """MSC's DMIJ (W2GJ) or DMIK (WKK) direct matrix input, as read (#104).

    QRG 2024.1 PDF p.1617–1619 (DMIJ), p.1623–1625 (DMIK).  ``header`` is None until the
    header entry is read (the deck is order-independent).  ``terms`` maps
    (GJ, CJ, Gi, Ci) — column grid and component, row grid and component, the grids
    being aero box IDs — to the real term Ai.  ``map_aero_matrices`` turns it into the
    native per-CAERO1 W2GJ / WKK data once every card is read.
    """
    card: str                # "DMIJ" or "DMIK"
    name: str                # "W2GJ" or "WKK"
    header: Optional[tuple[int, int, Optional[int]]] = None   # (IFO, TIN, NCOL)
    terms: dict[tuple[int, int, int, int], float] = field(default_factory=dict)


@dataclass
class Chordcp:
    """CFD/wind-tunnel steady-pressure injection (Step 54, sbeam extension).

    Supplies the per-box physical steady Cp distribution of one CAERO1 at a
    stated reference angle of attack.  At assembly the injected pressures
    replace the program-computed mean flow (the W2GJ-driven baseline) via an
    equivalent-normalwash substitution; the trim solution then perturbs about
    the injected operating point.  ``alpha_ref`` is given in DEGREES on the
    card and stored here in RADIANS.  ``mach`` (optional, 0.0 = unset) is the
    Mach the data was measured at — validation only.
    """
    sid:       int
    caero_eid: int
    alpha_ref: float          # radians (card field is degrees)
    mach:      float = 0.0    # measurement Mach; 0.0 = not stated
    data: list[float] = field(default_factory=list)  # per-box Cp, row-major (span slowest)


@dataclass
class Aecorr:
    sid:       int
    method:    str           # 'WT2' (pressure matching) — the only method supported
    caero_eid: int           # which CAERO1 element this applies to
    # Build Mach: the ratio target/reference is formed once at this Mach, in the model
    # being solved, and applied at every TRIM Mach (#72)
    mach:      float
    # Per-box target loading in circulation units on the Prandtl–Glauert-compressed
    # geometry at ``mach`` (what ``wt2_reference_cp`` returns), not physical ΔCp
    target: list[float] = field(default_factory=list)


@dataclass
class Set1:
    sid:   int
    grids: list[int] = field(default_factory=list)   # structural grid IDs


@dataclass
class Spline2:
    eid:   int    # element ID
    caero: int    # CAERO1 EID of the panel being splined
    id1:   int    # first NASTRAN box ID in the box range
    id2:   int    # last NASTRAN box ID in the box range
    setg:  int    # SET1 SID for the structural grids
    dz:    float  # linear (deflection) attachment flexibility (0 = rigid)
    dtor:  float  # torsional flexibility ratio EI/GJ (default 1.0)
    cid:   int    # CORD2R SID; the CID *y-axis* is the spline axis (MSC convention)
    dthx:  float  # bending-slope (rotation about CID x) attachment flexibility
                  # (0 = rigid, > 0 = spring, negative = not attached)
    dthy:  float  # torsion (rotation about CID y = spline axis) attachment
                  # flexibility (same convention)
    usage: str    # "FORCE", "DISP", or "BOTH" (default "BOTH")


@dataclass
class Attach:
    """Rigid attachment of box group to a single master grid (sbeam extension)."""
    eid:   int
    caero: int    # CAERO1 EID
    id1:   int    # first NASTRAN box ID
    id2:   int    # last NASTRAN box ID
    grid:  int    # master structural grid ID
    cid:   int    # coordinate system (default 0)


@dataclass
class Spline0:
    """Zero-displacement constraint — box rows in g_slope / g_disp remain zero.

    The boxes take no downwash from structural motion (``g_slope`` rows stay
    zero) and interpolate no displacement (``g_disp`` rows stay zero), but their
    aerodynamic force is injected into the structure as a rigid load at
    ``grid`` — the ``g_load`` operator (Step 64 / DEF-M1).  ``grid = 0``
    (blank field) defaults to the SUPORT grid.
    """
    eid:   int
    caero: int
    id1:   int
    id2:   int
    grid:  int = 0    # master grid carrying the injected load; 0 = default to SUPORT


@dataclass
class Spline1:
    """Harder–Desmarais infinite-plate spline (IPS) — deferred to Phase C+."""
    eid:   int
    caero: int
    id1:   int
    id2:   int
    setg:  int
    dz:    float
    cid:   int


# ---------------------------------------------------------------------------
# Static aeroelastic trim card set (Step 51 — parsing only; SOL 144 solver deferred)
# ---------------------------------------------------------------------------

@dataclass
class Aestat:
    """Rigid-body aerodynamic extra point (trim DOF label)."""
    id:    int
    label: str   # e.g. ANGLEA, PITCH, ROLL, YAW, SIDES, URDD2–URDD6


@dataclass
class Aesurf:
    """Aerodynamic control surface definition."""
    id:    int
    label: str          # user-defined surface name (e.g. AILERON)
    cid1:  int          # coordinate system for hinge line
    alid1: int          # AELIST SID for boxes on this surface
    cid2:  int   = 0    # optional second hinge CID
    alid2: int   = 0    # optional second AELIST SID (0 = unused)
    eff:   float = 1.0  # control-surface effectiveness (1.0 = full)


@dataclass
class Aelist:
    """List of aerodynamic box IDs forming a control surface."""
    sid:      int
    elements: list[int] = field(default_factory=list)   # CAERO1 box IDs


@dataclass
class Trim:
    """Static trim condition — prescribed values for a subset of trim variables.

    MSC's layout (QRG 2024.1 PDF p.2992): ``SID MACH Q LABEL1 UX1 LABEL2 UX2 AEQR`` /
    ``LABEL3 UX3 …``.  AEQR is always 1.0 (elastic trim): the parser refuses any other
    value.
    """
    sid:  int
    mach: float
    q:    float          # dynamic pressure
    vars: dict[str, float] = field(default_factory=dict)   # {label: prescribed_value}


@dataclass
class Diverg:
    """DIVERG — divergence analysis data (QRG 2024.1 p.1603)."""
    sid:    int
    nroots: int          # NROOT: number of divergence roots to output
    machs:  list[float] = field(default_factory=list)   # M1, M2, ... (fields 4+)


# ---------------------------------------------------------------------------
# sbeam-defined over-determined trim cards (ZAERO-inspired)
# ---------------------------------------------------------------------------

@dataclass
class Trimvar:
    """Per-variable bounds and initial guess for over-determined trim optimisation.

    ZAERO's layout (ZAERO 9.2 UM PDF p.511): ``IDVAR LABEL LOWER UPPER TRIMLNK DMI SYM
    INITIAL`` (#87); TRIMLNK, DMI and user-input derivatives are refused, SYM is ignored.
    """
    id:    int
    label: str    # matching AESTAT or AESURF label
    init:  float  # initial guess
    lb:    float  # lower bound
    ub:    float  # upper bound


@dataclass
class Trimobj:
    """Weighted objective function for over-determined trim."""
    sid:     int
    labels:  list[str] = field(default_factory=list)
    weights: list[float] = field(default_factory=list)   # parallel to labels


@dataclass
class Trimcon:
    """Inequality constraint for over-determined trim."""
    sid:   int
    label: str    # variable label
    sense: str    # "LE" (≤) or "GE" (≥)
    rhs:   float  # constraint right-hand side


# ---------------------------------------------------------------------------
# Monitor points (MON1) — integrated section-load output cards
# ---------------------------------------------------------------------------

@dataclass
class Aecomp:
    """Named collection of aerodynamic boxes (AELIST) or structural grids (SET1).

    Referenced by MONPNT1 (listtype 'AELIST') and MONPNT3 (listtype 'SET1').
    """
    name:     str          # component name (referenced by MONPNT*.comp)
    listtype: str          # 'AELIST' (box IDs) or 'SET1' (grid IDs)
    list_ids: list[int] = field(default_factory=list)   # AELIST SIDs or SET1 SIDs


@dataclass
class Monpnt1:
    """Aero-only integrated load monitor point (NASTRAN MONPNT1)."""
    name:  str             # 8-char monitor name
    label: str             # descriptive label
    axes:  int             # component axes (e.g. 123456)
    comp:  str             # AECOMP name (resolves to an AELIST box collection)
    cp:    int             # CID of the reference point coordinates
    x:     float           # reference point X in cp frame
    y:     float           # reference point Y in cp frame
    z:     float           # reference point Z in cp frame


@dataclass
class Monpnt3:
    """Aero + inertia + reaction integrated load monitor point (NASTRAN MONPNT3).

    Integrated over the structural grids resolved through ``comp`` (an AECOMP that
    points at one or more SET1 grid collections).
    """
    name:  str             # 8-char monitor name
    label: str             # descriptive label
    axes:  int             # component axes (e.g. 123456)
    comp:  str             # AECOMP name (resolves to a SET1 grid collection)
    cp:    int             # CID of the reference point coordinates
    x:     float           # reference point X in cp frame
    y:     float           # reference point Y in cp frame
    z:     float           # reference point Z in cp frame


@dataclass
class Monsect:
    """Section-cut running-load monitor (sbeam extension, Monitor Phase 2).

    Sweeps the MONPNT1/MONPNT3 integrand over a list of cut planes: at each
    station the load carried across the cut is the resultant of everything on
    the ``side`` side of the plane, taken about the plane's intercept with the
    reference line ``origin(cid) + s·â`` (the elastic axis when ``cid`` is the
    surface's spline CID).

    ``axis`` selects which CID axis carries the stations; the default 2 (y)
    matches the ``Spline2`` convention that the CID y-axis *is* the spline axis,
    so one CORD2R serves both cards.  ``normal`` optionally tilts the cut plane
    away from that axis (given in the ``cid`` frame, normalised on use).
    """
    name:     str                # monitor name (unique across MONPNT1/3/MONSECT)
    label:    str                # descriptive label
    comp:     str                # AECOMP name: SET1 => aero+inertia+reaction, AELIST => aero only
    cid:      int                # CORD2R (or 0) defining the cut frame
    axis:     int = 2            # station axis: 1=x, 2=y, 3=z (default y, the spline axis)
    side:     str = "POS"        # 'POS' (station coord greater) or 'NEG' (lesser)
    tol:      Optional[float] = None    # on-plane tolerance; None => auto from the station span
    stations: list[float] = field(default_factory=list)   # cut stations along axis, increasing
    normal:   Optional[tuple[float, float, float]] = None  # cut-plane normal in cid frame


def require_aeros(bulk: "BulkData") -> Aeros:
    """Return ``bulk.aeros``, raising if the deck has no AEROS card.

    Every aerodynamic operator needs the reference geometry (SREF/CREF/BREF and
    the RCSID reference point).  ``BulkData.aeros`` is ``Optional`` because a
    pure SOL 101/103 deck has no AEROS card, so aero code funnels through this
    guard instead of dereferencing ``None`` and raising a bare AttributeError.
    """
    if bulk.aeros is None:
        raise ValueError(
            "An AEROS card is required for aerodynamic analysis "
            "(reference chord/span/area and the rigid-body reference system)."
        )
    return bulk.aeros
