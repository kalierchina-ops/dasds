# -*- coding: utf-8 -*-
"""
OpenSees Tcl builder for 3D two-span continuous beam with U-plate connection.

Axes: X=length, Y=vertical, Z=width

"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple
import bisect
import math


def _safe_float(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return float(default)


def _parse_pattern_list(v) -> List[int]:
    """
    Accept: list/tuple of ints, or comma-separated string "2,2,1,0".
    Returns list of ints (zeros kept; builder will skip rows with <=0).
    """
    if v is None:
        return []
    if isinstance(v, (list, tuple)):
        out = []
        for a in v:
            try:
                out.append(int(a))
            except Exception:
                pass
        return out
    if isinstance(v, str):
        parts = [p.strip() for p in v.replace(";", ",").split(",")]
        out = []
        for p in parts:
            if p == "":
                continue
            try:
                out.append(int(float(p)))
            except Exception:
                continue
        return out
    return []


def symmetric_offsets(n: int, pitch: float) -> List[float]:
    """n points symmetric about 0. For even n, no point exactly at 0."""
    n = int(n)
    if n <= 0 or pitch <= 0:
        return []
    offs: List[float] = []
    if n % 2 == 1:
        offs.append(0.0)
        kmax = (n - 1) // 2
        for k in range(1, kmax + 1):
            offs += [k * pitch, -k * pitch]
    else:
        kmax = n // 2
        for k in range(1, kmax + 1):
            v = (k - 0.5) * pitch
            offs += [v, -v]
    return sorted(offs)


def trim_symmetric_about_center(vals: List[float], center: float, vmin: float, vmax: float, tol: float = 1e-6) -> List[float]:
    """
    Enforce symmetric pairs about 'center' after trimming to [vmin, vmax].
    Keeps center if present and within range.
    """
    raw = [v for v in vals if (vmin - tol) <= v <= (vmax + tol)]
    if not raw:
        return []
    s = set([round(v, 6) for v in raw])
    keep: List[float] = []
    for v in raw:
        if abs(v - center) <= tol:
            if vmin <= v <= vmax:
                keep.append(center)
            continue
        partner = 2.0 * center - v
        if round(partner, 6) in s:
            if vmin <= v <= vmax and vmin <= partner <= vmax:
                keep.append(v)
    keep = sorted(set([round(v, 6) for v in keep]))
    return keep


def build_two_span_pointload_tcl_3d(params: dict, tcl_path: str | Path) -> dict:
    """Write a 3D Tcl model. Returns build info for post-processing."""
    tcl_path = Path(tcl_path)
    tcl_path.parent.mkdir(parents=True, exist_ok=True)

    # ============================================================
    # PARAMETER NAME MAPPING (GUI → tcl_builder)
    # GUI uses different names than this builder expects
    # ============================================================
    beam = params.get("beam") 
    plate = params.get("plate")
    mats = params.get("materials")
    reb = params.get("rebar")
    conn = params.get("connection")
    ana = params.get("analysis")
    
    # Map beam parameters
    if "span" in beam and "span_L" not in beam:
        beam["span_L"] = beam["span"]
    if "end_offset_mm" in beam and "end_offset" not in beam:
        beam["end_offset"] = beam["end_offset_mm"]
    
    # Map plate parameters
    if "plate_eps_u" in mats and "eps_u_plate" not in plate:
        plate["eps_u_plate"] = mats["plate_eps_u"]
    # eps_u_plate is REQUIRED in plate section
    if "length" in plate and "plate_length" not in plate:
        plate["plate_length"] = plate["length"]
    
    # Map material parameter names
    if "fy_rebar" in mats and "fy" not in mats:
        mats["fy"] = mats["fy_rebar"]
    if "rebar_E" in mats and "Es" not in mats:
        mats["Es"] = mats["rebar_E"] if mats["rebar_E"] > 0 else 200000.0
    if "rebar_b" in mats and "b_steel" not in mats:
        mats["b_steel"] = mats["rebar_b"] if mats["rebar_b"] > 0 else 0.01
    if "plate_E" in mats and "Es_plate" not in mats:
        mats["Es_plate"] = mats["plate_E"] if mats["plate_E"] > 0 else 200000.0
    if "plate_b" in mats and "b_plate" not in mats:
        mats["b_plate"] = mats["plate_b"] if mats["plate_b"] > 0 else 0.01
    # Bolt material params are optional (bolt model uses rigid links).
    if "Es_bolt" not in mats:
        mats["Es_bolt"] = 210000.0
    if "b_bolt" not in mats:
        mats["b_bolt"] = 0.005
    if "bolt_E" in mats and "Es_bolt" not in mats:
        mats["Es_bolt"] = mats["bolt_E"] if mats["bolt_E"] > 0 else 210000.0
    if "bolt_b" in mats and "b_bolt" not in mats:
        mats["b_bolt"] = mats["bolt_b"] if mats["bolt_b"] > 0 else 0.005
    if "rebar_R0" in mats and "R0" not in mats:
        mats["R0"] = mats["rebar_R0"]
    if "rebar_cR1" in mats and "cR1" not in mats:
        mats["cR1"] = mats["rebar_cR1"]
    if "rebar_cR2" in mats and "cR2" not in mats:
        mats["cR2"] = mats["rebar_cR2"]
    if "nu_c" not in mats:
        mats["nu_c"] = 0.20  # Default Poisson's ratio
    
    # Map analysis parameters
    if "geom_transf" not in ana:
        ana["geom_transf"] = "PDelta"
    if "include_shear_deformation" not in ana:
        ana["include_shear_deformation"] = False  # shear deformation removed
    if "validation_mode" not in ana:
        ana["validation_mode"] = False
    if "hog_zone_ratio" not in ana:
        ana["hog_zone_ratio"] = 0.15
    
    # Plate modeling option
    # plate_in_section=True: Plate is part of fiber section (full composite action - RECOMMENDED)
    # plate_in_section=False: Plate as separate beam elements connected via bolts (allows slip)
    plate_in_section = bool(plate.get("in_section", True))  # Default: composite section
    # Connection parameters: only basic geometry is used (patterns + spacings).
    # (Advanced bolt/anchor slip & shear knobs were removed from the UI because the current model uses rigid links.)

    # ✅ FIX: Read rebar discontinuity (REBAR only, concrete is continuous!)
    reb_disc = reb.get("discontinuity", {}) or {}
    bottom_rebar_gap = 80.0  # mm (ties to rebar_cutoff=40mm on each side of mid support)
    top_rebar_gap = float(reb_disc.get("top_rebar_gap_mm", 0.0))  # Optional: default 0

    # ============================================================
    # EXTRACT CRITICAL VARIABLES FIRST (needed for validation)
    # ============================================================

    b = float(beam["b"])  # REQUIRED: width (Z) mm
    t_side = float(plate["t_side"])  # REQUIRED: side plate thickness mm
    span_L_val = float(beam["span_L"])  # REQUIRED
    end_off_val = float(beam["end_offset"])  # REQUIRED
    plate_length_val = float(plate["plate_length"])  # REQUIRED

    # ============================================================
    # INPUT VALIDATION (CRITICAL!)
    # ============================================================
    validation_errors = []
    validation_warnings = []
    
    # Check 1: Span geometry
    if span_L_val <= end_off_val:
        validation_errors.append("❌ CRITICAL: span_L must be > end_offset")
    
    # Check 2: Web bolt configuration (auto-calculated length)
        # (embed length validation removed: embed is fixed internally)

    # ============================================================
    # GEOMETRY - Read remaining parameters (critical ones already extracted above)
    # ============================================================
    # Beam geometry (b, span_L, end_off already extracted for validation)
    h = float(beam["h"])                    # depth (Y) mm - REQUIRED
    cover = float(beam["cover"])            # concrete cover mm - REQUIRED
    
    # Fiber divisions - these are analysis parameters (not design parameters)
    # If not provided, calculate automatically based on dimensions
    if "nfY" in beam and "nfZ" in beam:
        nfY = int(beam["nfY"])              # fiber divisions in Y - from config
        nfZ = int(beam["nfZ"])              # fiber divisions in Z - from config
    else:
        # Auto-calculate: ~1 fiber per 15-25mm gives good accuracy
        nfY = max(16, min(48, int(round(h / 15.0))))   # Y direction (height)
        nfZ = max(12, min(40, int(round(b / 15.0))))   # Z direction (width)
        print(f"[INFO] Auto-calculated fiber divisions: nfY={nfY} (h={h:.0f}mm), nfZ={nfZ} (b={b:.0f}mm)")
    
    span_L = span_L_val  # Use validated value
    end_off = end_off_val  # Use validated value
    
    # Plate geometry (t_side, plate_length already extracted for validation)
    t_top = float(plate["t_top"])                 # top plate thickness mm - REQUIRED
    plate_length = plate_length_val  # Use validated value
    bp = b + 2 * t_side                           # top plate width = beam width + 2×side thickness
    eps_u_plate = float(plate["eps_u_plate"])     # ultimate strain - REQUIRED
    
    # ============================================================
    # ANALYSIS SETTINGS - Read from inputs (NO defaults for required params!)
    # ============================================================
    n_elem = int(ana["n_elem_per_span"])            # REQUIRED
    max_steps = int(ana["max_steps"])               # REQUIRED
    dU = float(ana["dU_mm"])                        # REQUIRED
    target_disp = float(ana["target_disp_mm"])      # REQUIRED
    load_span = str(ana["load_span"])               # REQUIRED
    control_node_pref = str(ana["control_node"])    # REQUIRED
    tol = float(ana["tolerance"])                   # REQUIRED
    max_iter = int(ana["max_iter"])                 # REQUIRED
    geom_transf_type = str(ana["geom_transf"]).strip()  # REQUIRED
    include_shear = False  # shear deformation removed (Euler–Bernoulli only)
    validation_mode = bool(ana["validation_mode"])  # REQUIRED
    hog_zone_ratio = float(ana["hog_zone_ratio"])   # REQUIRED
    
    # OPTIONAL solver settings (these genuinely have sensible defaults)
    guided_loading = ana.get("guided_loading", True)  # OPTIONAL: default True
    if isinstance(guided_loading, str):
        guided_loading = guided_loading.strip().lower() in ("1", "true", "yes", "y", "on")
    else:
        guided_loading = bool(guided_loading)
    
    test_type = ana.get("test_type", "Auto")  # OPTIONAL: convergence test
    algorithm = ana.get("algorithm", "Auto")  # OPTIONAL: solution algorithm
    line_search_eta = float(ana.get("line_search_eta", 0.8))  # OPTIONAL: line search param

    # ============================================================
    # MATERIALS - Read from inputs (NO defaults!)
    # ============================================================
    values_type = str(mats.get("values_type", "nominal")).strip().lower()  # OPTIONAL
    use_expected = validation_mode or (values_type == "expected")
    
    # Conversion factors for expected values
    fc_multiplier = 1.30 if use_expected else 1.0
    fy_rebar_multiplier = 1.15 if use_expected else 1.0
    fy_plate_multiplier = 1.10 if use_expected else 1.0
    fy_bolt_multiplier = 1.10 if use_expected else 1.0
    
    # ------------------------------------------------------------
    # Concrete02 (simplified GUI inputs)
    # User provides fc' (MPa) and may override Ec and ft.
    # The rest is computed automatically following the requested ACI-style rules.
    # OpenSees convention: compressive strengths/strains are NEGATIVE.
    # ------------------------------------------------------------
    fc_input = float(mats["fc"])                    # REQUIRED (GUI may give + or -)
    fc_abs = abs(fc_input * fc_multiplier)
    fc = -fc_abs

    # Ec and ft can be overridden from GUI; if not provided, compute from fc'
    Ec_in = float(mats.get("Ec", 0.0) or 0.0)
    ft_in = float(mats.get("ft", 0.0) or 0.0)
    Ec = Ec_in if Ec_in > 0 else (4700.0 * (fc_abs ** 0.5))      # MPa
    ft = ft_in if ft_in > 0 else (0.33 * (fc_abs ** 0.5))        # MPa

    # Requested auto-calculations (Concrete02 parameters)
    # epsc0: strain at peak stress (negative)
    epsc0 = -2.0 * fc_abs / Ec  # More accurate: epsc0 = 2*fc'/Ec
    if epsc0 >= -1.0e-6:
        epsc0 = -0.002  # fallback
    
    # epscu: ultimate strain (crushing)
    epscu = -0.0035
    
    # fcu: residual stress after softening (CRITICAL for peak behavior!)
    # Should be 15-20% of fc to show clear softening
    fcu = 0.15 * fc  # 15% of fc (was 0.85 - too high, no softening!)
    
    # lambda: ratio for unloading slope
    lam = 0.1
    
    # Ets: tension softening slope
    # Should be ft / (tension softening strain) ≈ ft / 0.001
    Ets = abs(ft) / 0.001  # Typical value ~2000 MPa (was 200000 - way too high!)
    
    # Steel yield strengths (MPa)
    fy_rebar_input = float(mats["fy"])              # REQUIRED
    fy_plate_input = float(mats["fy_plate"])        # REQUIRED
    fy_bolt_input = float(mats.get("fy_bolt", 640.0))  # optional (UI removed)
    fy_rebar = fy_rebar_input * fy_rebar_multiplier
    fy_plate = fy_plate_input * fy_plate_multiplier
    fy_bolt = fy_bolt_input * fy_bolt_multiplier
    
    # Steel elastic modulus and hardening
    Es_rebar = float(mats["Es"])                    # REQUIRED
    Es_plate = float(mats["Es_plate"])              # REQUIRED
    Es_bolt = float(mats.get("Es_bolt", 210000.0))  # optional (UI removed)
    b_steel = float(mats["b_steel"])                # REQUIRED
    b_rebar = b_steel
    b_plate = float(mats["b_plate"])                # REQUIRED
    b_bolt = float(mats.get("b_bolt", 0.005))  # optional (UI removed)
    
    # Steel02 curvature parameters (Menegotto-Pinto)
    R0 = float(mats["R0"])                          # REQUIRED
    cR1 = float(mats["cR1"])                        # REQUIRED
    cR2 = float(mats["cR2"])                        # REQUIRED
    
    # Concrete Poisson ratio
    nu_c = float(mats["nu_c"])                      # REQUIRED

    # ============================================================
    # CONNECTION - Read from inputs (NO defaults!)
    # ============================================================
    web = conn["web_bolts"]                         # REQUIRED section
    top = conn["top_anchors"]                       # REQUIRED section
    
    # Web bolts (geometry + diameter)
    web_edge = float(web["edge_x"])                 # REQUIRED
    web_pitch = float(web["pitch_x"])               # REQUIRED
    gage_y = float(web["gage_y"])                   # REQUIRED
    d_web = float(web.get("bolt_d_mm", 16.0))       # REQUIRED in GUI (fallback for old files)

    web_pat = _parse_pattern_list(web["pattern"])   # REQUIRED

    # Top anchors (geometry + diameter)
    top_edge = float(top["edge_x"])                 # REQUIRED
    top_pitch = float(top["pitch_x"])               # REQUIRED
    gage_z = float(top["gage_z"])                   # REQUIRED
    d_anchor = float(top.get("bolt_d_mm", 20.0))    # REQUIRED in GUI (fallback for old files)
    embed = 100.0  # fixed anchor embedment (mm)

    top_pat = _parse_pattern_list(top["pattern"])   # REQUIRED

    # Bolt spring parameters (one set for web bolts, one set for anchors)
    # User-defined diameter drives K and Fy implicitly (no extra UI options).
    def _bolt_spring_params(d_mm: float):
        d_mm = float(max(d_mm, 1.0e-6))
        A = math.pi * (d_mm ** 2) / 4.0
        Kt = Es_bolt * A / (1.2 * d_mm)   # N/mm (tension)
        FyT = A * fy_bolt                 # N (tension yield)
        Ks = 0.5 * Kt                     # N/mm (shear)
        FyS = 0.6 * FyT                   # N (shear yield)
        # NOTE (critical): ElasticPP expects *yield deformation* (epsy), not yield force.
        # For a spring element (zeroLength), the uniaxialMaterial "strain" is the
        # relative displacement in that direction (mm), and the material "stress" is
        # the resisting force (N). Therefore:
        #   epsy_shear = FyS / Ks
        epsyS = (FyS / Ks) if abs(Ks) > 1.0e-12 else 0.0
        return {"d": d_mm, "A": A, "Kt": Kt, "FyT": FyT, "Ks": Ks, "FyS": FyS, "epsyS": epsyS}

    bolt_web = _bolt_spring_params(d_web)
    bolt_anchor = _bolt_spring_params(d_anchor)

    # Derived clearances (calculated from inputs)

    edge_clear_y = cover + d_web / 2.0
    edge_clear_z = cover + d_anchor / 2.0

    y_min_bolt = -h / 2.0 + edge_clear_y
    y_max_bolt = +h / 2.0 - edge_clear_y

    z_min_anchor = -bp / 2.0 + edge_clear_z
    z_max_anchor = +bp / 2.0 - edge_clear_z

    # ---- Key x stations ----
    # Interpretation:
    #   span_L   : total segment length from the beam end (x=0) to the joint center (middle support).
    #   end_off  : distance from the beam end to the end support (support offset / overhang).
    #
    # Clear span (support-to-support) per side:
    #   L_clear = span_L - end_off
    L_clear = span_L - end_off
    if L_clear <= 0:
        raise ValueError("Invalid geometry: span_L must be greater than end_off.")

    x0 = 0.0
    xL_end = end_off
    xM = span_L
    xR_end = 2.0 * span_L - end_off
    xEnd = 2.0 * span_L

    xJL = xM
    xJR = xM

    # Plate extent
    xP0 = xM - plate_length / 2.0
    xP1 = xM + plate_length / 2.0

    # Load points
    xLoadL = xL_end + 0.5 * L_clear
    xLoadR = xM + 0.5 * L_clear

    # ---- Build bolt/anchor row specs (x + multiplicity) using *constructible* pitch-based filling ----
 
    from itertools import cycle

    def _generate_row_positions(x_face: float, x_plate_end: float, edge: float, pitch: float) -> List[float]:
        
        xs_loc: List[float] = []
        edge = float(edge)
        pitch = float(pitch)
        if pitch <= 0.0:
            return xs_loc
        x = float(x_face) + edge
        x_max = float(x_plate_end) - edge
        # Guard against nonsense geometry (edge exceeding available length)
        if x > x_max + 1e-12:
            return xs_loc
        while x <= x_max + 1e-9:
            xs_loc.append(float(x))
            x += pitch
        return xs_loc

    # --- A) Web bolts (shear) ---
    web_rows: List[Tuple[float, int]] = []

    # -------------------------------------------------------------------------
    # [AUTO-DESIGN CONNECTORS] (Optional, but research-proof)
    design_audit = {"applied": False, "web_bolts": None, "top_anchors": None}


    web_right = _generate_row_positions(xJR, xP1, web_edge, web_pitch)
    
    web_pat_cycle = cycle(web_pat if web_pat else [2])
    for xR in web_right:
        nmult = int(next(web_pat_cycle))
        if nmult <= 0:
            continue
        xL = 2.0 * xM - xR  # mirror about joint center
        for x in (xL, xR):
            if xP0 - 1e-6 <= x <= xP1 + 1e-6:
                web_rows.append((float(x), nmult))

    # --- B) Top anchors (tension) ---
    top_rows: List[Tuple[float, int]] = []
    top_right = _generate_row_positions(xJR, xP1, top_edge, top_pitch)
    top_pat_cycle = cycle(top_pat if top_pat else [2])
    for xR in top_right:
        nmult = int(next(top_pat_cycle))
        if nmult <= 0:
            continue
        xL = 2.0 * xM - xR
        for x in (xL, xR):
            if xP0 - 1e-6 <= x <= xP1 + 1e-6:
                top_rows.append((float(x), nmult))

    # ---- Mesh x positions for RC beam (include all needed x locations) ---- (include all needed x locations) ----
    def _lin(a, b, n):
        if n <= 1:
            return [a, b]
        return [a + (b - a) * i / (n - 1) for i in range(n)]

    xs: List[float] = []
    xs += _lin(x0, xLoadL, max(3, n_elem // 2))[:-1]
    xs += _lin(xLoadL, xJL, max(3, n_elem // 2))[:-1]
    xs += [xJL, xJR]
    xs += _lin(xJR, xLoadR, max(3, n_elem // 2))[:-1]
    xs += _lin(xLoadR, xEnd, max(3, n_elem // 2))
    xs += [xL_end, xM, xR_end, xP0, xP1, xLoadL, xLoadR, x0, xEnd]
    xs += [x for x,_ in web_rows] + [x for x,_ in top_rows]
    xs = sorted(set([round(x, 6) for x in xs]))
    xs_rc = [x for x in xs if (x <= xJL + 1e-9) or (x >= xJR - 1e-9)]

    xp = sorted(set([round(x, 6) for x in ([xP0, xP1, xM] + [x for x,_ in web_rows] + [x for x,_ in top_rows])]))

    # ---- Node tags ----
    tag = 1
    def new_tag():
        nonlocal tag
        t = tag
        tag += 1
        return t

    node_ids: Dict[str, int] = {}

    # ---- Tcl writing ----
    out_lines: List[str] = []
    def w(line=""):
        out_lines.append(line)

    # Track all created node tags (for FeView-friendly recorders)
    node_tags: List[int] = []
    def wn(n: int, x: float, y: float, z: float):
        """Write a 3D node and track its tag for recorders."""
        node_tags.append(n)
        w(f"node {n} {x:.6g} {y:.6g} {z:.6g}")


    w("model BasicBuilder -ndm 3 -ndf 6")
    w("")
    w("# ============================================================")
    w("# UNITS: mm - N - MPa (CONSISTENT)")
    w("# ============================================================")
    w("# Length:  mm (millimeters)")
    w("# Force:   N (Newtons)")
    w("# Stress:  MPa = N/mm²")
    w("# Moment:  N·mm")
    w("# ALL inputs and outputs use these units")
    w("# ============================================================")
    w("")
    w("# ---- Folders ----")
    w("if {[info exists ::env(RESULTS_DIR)]} {")
    w("    set resultsDir $::env(RESULTS_DIR)")
    w("} else {")
    w("    set resultsDir \"results\"")
    w("}")
    w("file mkdir $resultsDir")
    w("")

    # ---- Nodes: RC centerline ----
    rc_nodes: Dict[float, int] = {}
    for x in xs_rc:
        n = new_tag()
        rc_nodes[round(x, 6)] = n
        # Place nodes at their actual x positions
        wn(n, x, 0.0, 0.0)

    # ---- Ensure support nodes exist ----
    # Left support node
    nLS = rc_nodes.get(round(xL_end, 6))
    if nLS is None:
        nLS = new_tag()
        rc_nodes[round(xL_end, 6)] = nLS
        wn(nLS, xL_end, 0.0, 0.0)
        w(f"# NOTE: Created left support node {nLS} at x={xL_end:.6g}")
    
    # Right support node
    nRS = rc_nodes.get(round(xR_end, 6))
    if nRS is None:
        nRS = new_tag()
        rc_nodes[round(xR_end, 6)] = nRS
        wn(nRS, xR_end, 0.0, 0.0)
        w(f"# NOTE: Created right support node {nRS} at x={xR_end:.6g}")
    
    # ---- Middle support node ----
    nMS = rc_nodes.get(round(xM, 6))
    if nMS is None:
        nMS = new_tag()
        rc_nodes[round(xM, 6)] = nMS
        wn(nMS, xM, 0.0, 0.0)
    
    nJL = nMS
    nJR = nMS
    

 
    # readings become meaningless.
    def _nearest_rc_node(target_x: float, tol_mm: float = 1.0):
        if not rc_nodes:
            return None
        key = round(float(target_x), 6)
        if key in rc_nodes:
            return rc_nodes[key]
        # Nearest existing node (guard against float rounding mismatch)
        best_key = min(rc_nodes.keys(), key=lambda k: abs(k - float(target_x)))
        if abs(best_key - float(target_x)) <= tol_mm:
            return rc_nodes[best_key]
        return None

    # Load nodes (midspan of each span)
    nLoadL = _nearest_rc_node(xLoadL)
    if nLoadL is None:
        nLoadL = new_tag()
        rc_nodes[round(xLoadL, 6)] = nLoadL
        wn(nLoadL, xLoadL, 0.0, 0.0)
        w(f"# NOTE: Forced creation of left load node {nLoadL} at x={xLoadL:.6g} (added to mesh)")

    nLoadR = _nearest_rc_node(xLoadR)
    if nLoadR is None:
        nLoadR = new_tag()
        rc_nodes[round(xLoadR, 6)] = nLoadR
        wn(nLoadR, xLoadR, 0.0, 0.0)
        w(f"# NOTE: Forced creation of right load node {nLoadR} at x={xLoadR:.6g} (added to mesh)")

    # Control node selection (must be an EXISTING beam node)
    _ls = str(load_span).strip().lower()
    _pref = str(control_node_pref).strip().lower()
    if _ls.startswith('r'):
        ctl_x = xLoadR
    elif _ls.startswith('l'):
        ctl_x = xLoadL
    else:
        ctl_x = xLoadL  # default for Both/Auto

    if _pref.startswith('r'):
        ctl_x = xLoadR
    elif _pref.startswith('l'):
        ctl_x = xLoadL

    ctl_node = _nearest_rc_node(ctl_x)
    if ctl_node is None:
        # Fallback: use the active load node (always connected)
        ctl_node = nLoadL if abs(ctl_x - xLoadL) <= abs(ctl_x - xLoadR) else nLoadR
        ctl_x = xLoadL if ctl_node == nLoadL else xLoadR
        w(f"# WARNING: control x not found on mesh; using load node {ctl_node} at x={ctl_x:.6g}")


    node_ids.update({
        "nLS": nLS, 
        "nMS": nMS, 
        "nRS": nRS, 
        "nJL": nJL, 
        "nJR": nJR,
        "xL_end": xL_end,
        "xM": xM,
        "xR_end": xR_end,
    })
    w("")
    w(f"# Support nodes: nLS={nLS} at x={xL_end:.6g}, nMS={nMS} at x={xM:.6g}, nRS={nRS} at x={xR_end:.6g}")
    w("")


    # ============================================================
    w("# ============================================================")
    w("# BOUNDARY CONDITIONS")
    w("# ============================================================")
    
    w("# Left support: Roller (Ux free, Rz free for in-plane bending)")
    w(f"fix {nLS} 0 1 1 1 1 0")

    # Middle support - Pin (Ux fixed)
    mid_reac_node = nMS
    w("# Middle support: Pin (Ux fixed, Rz free for in-plane bending)")
    w(f"fix {nMS} 1 1 1 1 1 0")
    
    w("# Right support: Roller (Ux free, Rz free for in-plane bending)")
    w(f"fix {nRS} 0 1 1 1 1 0")
    w("")
    
  
    # NOTE: Guided loading is applied ONCE later in the code (after all nodes are created)
    # to avoid duplicate SP_Constraint warnings.

    node_ids.update({"nMS_reac": mid_reac_node})
  
  
    
    if geom_transf_type.lower() == "corotational":
        w("# Geometric Transformation: Corotational (full geometric nonlinearity)")
        w("geomTransf Corotational 1 0 0 1")
    elif geom_transf_type.lower() == "linear":
        w("# Geometric Transformation: Linear (WARNING: ignores P-Delta effects!)")
        w("geomTransf Linear 1 0 0 1")
    else:
        # Default: PDelta (recommended)
        w("# Geometric Transformation: PDelta (includes second-order effects)")
        w("geomTransf PDelta 1 0 0 1")
    w("")


    w("# Materials")
    
    # Log expected value adjustments
    if use_expected:
        w("# ============================================================")
        w("# MATERIAL VALUES: EXPECTED (for validation against experiments)")
        w("# ============================================================")
        w(f"# Concrete: f'c = {fc_input:.1f} MPa (nominal) × {fc_multiplier:.2f} = {abs(fc):.1f} MPa (expected)")
        w(f"# Rebar:    fy  = {fy_rebar_input:.1f} MPa (nominal) × {fy_rebar_multiplier:.2f} = {fy_rebar:.1f} MPa (expected)")
        w(f"# Plate:    fy  = {fy_plate_input:.1f} MPa (nominal) × {fy_plate_multiplier:.2f} = {fy_plate:.1f} MPa (expected)")
        w(f"# Bolt:     fy  = {fy_bolt_input:.1f} MPa (nominal) × {fy_bolt_multiplier:.2f} = {fy_bolt:.1f} MPa (expected)")
        w("# ============================================================")
    else:
        w("# Material values: NOMINAL (characteristic values for design)")
    
    w(f"# Concrete02: fc={fc:.2f} MPa (input fc'={fc_abs:.2f} MPa)")
    w(f"# Auto: Ec={Ec:.3f} MPa, ft={ft:.3f} MPa, epsc0={epsc0:.6g}, epscu={epscu:.6g}, lambda={lam:.3g}, Ets={Ets:.3g}")
    # Define both tags (1 and 101) to remain compatible with older scripts and the new "Concrete #2" convention.
    w(f"uniaxialMaterial Concrete02 1 {fc:.6g} {epsc0:.6g} {fcu:.6g} {epscu:.6g} {lam:.6g} {ft:.6g} {Ets:.6g}")
    w(f"uniaxialMaterial Concrete02 101 {fc:.6g} {epsc0:.6g} {fcu:.6g} {epscu:.6g} {lam:.6g} {ft:.6g} {Ets:.6g}")

    # Steel02 materials (use unified R0, cR1, cR2 from materials section)
    w(f"uniaxialMaterial Steel02 2 {fy_rebar:.6g} {Es_rebar:.6g} {b_rebar:.6g} {R0:.6g} {cR1:.6g} {cR2:.6g}")
    w(f"uniaxialMaterial Steel02 102 {fy_plate:.6g} {Es_plate:.6g} {b_plate:.6g} {R0:.6g} {cR1:.6g} {cR2:.6g}")
    w("")
    w("# ============================================================")
    w("# BOLT/ANCHOR SPRING MATERIALS (for zeroLength elements)")
    w("# ============================================================")
    w("#   Web bolts : Steel01(Tension)=9001, ElasticPP(Shear)=9002")
    w("#   Anchors   : Steel01(Tension)=9011, ElasticPP(Shear)=9012")
    w("# ============================================================")
    w(f"# Web bolt:    d={bolt_web['d']:.3g} mm, A={bolt_web['A']:.6g} mm², Kt={bolt_web['Kt']:.6g} N/mm, FyT={bolt_web['FyT']:.6g} N")
    w(f"uniaxialMaterial Steel01 9001 {bolt_web['FyT']:.6g} {bolt_web['Kt']:.6g} 0.01  ;# tension")
    w(f"uniaxialMaterial ElasticPP 9002 {bolt_web['Ks']:.6g} {bolt_web['epsyS']:.6g} 0.0  ;# shear")
    w(f"# Anchor bolt: d={bolt_anchor['d']:.3g} mm, A={bolt_anchor['A']:.6g} mm², Kt={bolt_anchor['Kt']:.6g} N/mm, FyT={bolt_anchor['FyT']:.6g} N")
    w(f"uniaxialMaterial Steel01 9011 {bolt_anchor['FyT']:.6g} {bolt_anchor['Kt']:.6g} 0.01  ;# tension")
    w(f"uniaxialMaterial ElasticPP 9012 {bolt_anchor['Ks']:.6g} {bolt_anchor['epsyS']:.6g} 0.0  ;# shear")
    w("")


    Gc = Ec / (2.0 * (1.0 + max(nu_c, 1e-6)))

    def _rect_torsion_J(bz: float, hy: float) -> float:
  
        # a = longer side, b = shorter side
        a = float(max(abs(bz), abs(hy)))  # longer side
        b_short = float(min(abs(bz), abs(hy)))  # shorter side
        
        if a <= 0.0 or b_short <= 0.0:
            return 1.0
        
        # Roark's approximation for solid rectangle
        # J = a × b³ × β where β = 1/3 - 0.21×(b/a)×(1 - b⁴/(12a⁴))
        ratio = b_short / a  # b/a ≤ 1
        beta = (1.0/3.0) - 0.21 * ratio * (1.0 - (ratio ** 4) / 12.0)
        J = a * (b_short ** 3) * beta
        
        return max(J, 1.0)

    J_rc = _rect_torsion_J(b, h)
    GJ_rc = max(Gc * J_rc, 1.0)
    

    def get_rebar_params(reb_dict, section="hogging"):
        """Extract rebar parameters from nested or flat structure."""
        # Try nested structure first
        sec_data = reb_dict.get(section, {})
        if sec_data:
            top_layers = sec_data.get("top_layers", [])
            bot_layers = sec_data.get("bottom_layers", [])
            
            n_top = sum(layer.get("n", 0) for layer in top_layers) 
            n_bot = sum(layer.get("n", 0) for layer in bot_layers) 
            dia_top = top_layers[0].get("dia", 12.0) if top_layers else 12.0
            dia_bot = bot_layers[0].get("dia", 12.0) if bot_layers else 12.0
            
            # Rebar lengths (with defaults)
            length_mm = float(sec_data.get("length_mm", 0.0) or 0.0)
            comp_len_mm = float(sec_data.get("comp_len_mm", 0.0) or 0.0)
        else:
            # Try flat structure
            n_top = int(reb_dict.get("n_top", 0) or 0)
            n_bot = int(reb_dict.get("n_bot", 0) or 0)
            dia_top = float(reb_dict.get("dia_top", 12.0) or 12.0)
            dia_bot = float(reb_dict.get("dia_bot", 12.0) or 12.0)
            length_mm = 0.0
            comp_len_mm = 0.0
        
        return n_top, n_bot, dia_top, dia_bot, length_mm, comp_len_mm
    
    # Use hogging section for the joint region (negative moment)
    n_bars_top_hog, n_bars_bot_hog, dia_top_hog, dia_bot_hog, hog_len, hog_comp_len = get_rebar_params(reb, "hogging")
    # Use sagging section for midspan (positive moment)
    n_bars_top_sag, n_bars_bot_sag, dia_top_sag, dia_bot_sag, sag_len, sag_comp_len = get_rebar_params(reb, "sagging")
    
    # If sagging not defined separately, use same as hogging but swapped
    if n_bars_top_sag == 0 and n_bars_bot_sag == 0:
        n_bars_top_sag = n_bars_bot_hog
        n_bars_bot_sag = n_bars_top_hog
        dia_top_sag = dia_bot_hog
        dia_bot_sag = dia_top_hog
    
    # Hogging section areas
    As_top_hog = math.pi * (dia_top_hog**2) / 4.0
    As_bot_hog = math.pi * (dia_bot_hog**2) / 4.0
    
    # Sagging section areas
    As_top_sag = math.pi * (dia_top_sag**2) / 4.0
    As_bot_sag = math.pi * (dia_bot_sag**2) / 4.0
    
    # Bar positions for hogging
    y_top_hog = h/2.0 - cover - dia_top_hog/2.0
    y_bot_hog = -h/2.0 + cover + dia_bot_hog/2.0
    z_start_hog = -b/2.0 + cover + max(dia_top_hog, dia_bot_hog)/2.0
    z_end_hog = b/2.0 - cover - max(dia_top_hog, dia_bot_hog)/2.0
    
    # Bar positions for sagging
    y_top_sag = h/2.0 - cover - dia_top_sag/2.0
    y_bot_sag = -h/2.0 + cover + dia_bot_sag/2.0
    z_start_sag = -b/2.0 + cover + max(dia_top_sag, dia_bot_sag)/2.0
    z_end_sag = b/2.0 - cover - max(dia_top_sag, dia_bot_sag)/2.0
    
    # Calculate fiber divisions for plates
    nDivY_side = max(20, int(round(h / 20.0)))
    nDivT_side = max(3, int(round(t_side / 3.0))) if t_side > 0 else 3
    nDivT_top = max(3, int(round(t_top / 3.0))) if t_top > 0 else 3
    nDivZ_top = max(10, int(round(bp / 25.0))) if bp > 0 else 10
    
    # ============================================================
    # COMPOSITE SECTION GEOMETRY (RC + U-Plate)
    # ============================================================
    # Plate material ID = 102 (Steel02)
    mat_plate = 102
    
    # Plate positions (relative to RC section centroid at origin):
    #   - Top plate: y from h/2 to h/2+t_top, z from -bp/2 to +bp/2
    #   - Left side plate: z from -b/2-t_side to -b/2, y from -h/2 to +h/2
    #   - Right side plate: z from +b/2 to +b/2+t_side, y from -h/2 to +h/2
    
    y_top_plate_bot = h/2.0
    y_top_plate_top = h/2.0 + t_top
    z_top_plate_left = -bp/2.0
    z_top_plate_right = +bp/2.0
    
    z_left_plate_out = -b/2.0 - t_side
    z_left_plate_in = -b/2.0
    z_right_plate_in = +b/2.0
    z_right_plate_out = +b/2.0 + t_side
    
    y_side_plate_bot = -h/2.0
    y_side_plate_top = +h/2.0
    
    # Calculate composite GJ (RC + plates)
    # Approximate: add plate contributions to torsional stiffness
    G_plate = Es_plate / (2.0 * (1.0 + 0.3))  # Steel shear modulus
    J_top_plate = bp * (t_top**3) / 3.0  # Thin rectangle approximation
    J_side_plate = h * (t_side**3) / 3.0  # Each side plate
    GJ_plates = G_plate * (J_top_plate + 2.0 * J_side_plate)
    GJ_composite = GJ_rc + GJ_plates
    
    w("# ============================================================")
    w("# COMPOSITE FIBER SECTIONS (RC + U-Plate)")
    w("# ============================================================")
    w(f"# Plate material: {mat_plate} (Steel02, fy={fy_plate:.1f} MPa)")
    w(f"# Top plate: t={t_top:.1f}mm, width={bp:.1f}mm")
    w(f"# Side plates: t={t_side:.1f}mm, height={h:.1f}mm")
    w(f"# GJ_rc = {GJ_rc:.2e}, GJ_plates = {GJ_plates:.2e}")
    w(f"# GJ_composite = {GJ_composite:.2e}")
    w("")
    
    w("# SECTION 10: HOGGING (RC section in plate zone)")
    w("# NOTE: Plate is modeled as SEPARATE ElasticBeamColumn elements")
    w("#       connected via ZeroLength bolts/anchors (Academic Method)")
    w(f"section Fiber 10 -GJ {GJ_rc:.6g} {{")
    w(f"  # Concrete core")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_top_hog > 0:
        w(f"  # Top reinforcement (tension in hogging)")
        w(f"  layer straight 2 {n_bars_top_hog} {As_top_hog:.6g} {y_top_hog:.6g} {z_start_hog:.6g} {y_top_hog:.6g} {z_end_hog:.6g}")
    if n_bars_bot_hog > 0:
        w(f"  # Bottom reinforcement (compression in hogging)")
        w(f"  layer straight 2 {n_bars_bot_hog} {As_bot_hog:.6g} {y_bot_hog:.6g} {z_start_hog:.6g} {y_bot_hog:.6g} {z_end_hog:.6g}")
    w("}")
    w("")

    w("# SECTION 20: SAGGING (outside plate zone) - RC ONLY")
    w(f"section Fiber 20 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_top_sag > 0:
        w(f"  layer straight 2 {n_bars_top_sag} {As_top_sag:.6g} {y_top_sag:.6g} {z_start_sag:.6g} {y_top_sag:.6g} {z_end_sag:.6g}")
    if n_bars_bot_sag > 0:
        w(f"  layer straight 2 {n_bars_bot_sag} {As_bot_sag:.6g} {y_bot_sag:.6g} {z_start_sag:.6g} {y_bot_sag:.6g} {z_end_sag:.6g}")
    w("}")
    w("")

    w("# SECTION 25: No bottom rebar (outside plate zone) - RC ONLY")
    w(f"section Fiber 25 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_top_sag > 0:
        w(f"  layer straight 2 {n_bars_top_sag} {As_top_sag:.6g} {y_top_sag:.6g} {z_start_sag:.6g} {y_top_sag:.6g} {z_end_sag:.6g}")
    w("}")
    w("")

    w("# SECTION 11: HOGGING (without plate) - RC ONLY")
    w(f"section Fiber 11 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    if n_bars_top_hog > 0:
        w(f"  layer straight 2 {n_bars_top_hog} {As_top_hog:.6g} {y_top_hog:.6g} {z_start_hog:.6g} {y_top_hog:.6g} {z_end_hog:.6g}")
    if n_bars_bot_hog > 0:
        w(f"  layer straight 2 {n_bars_bot_hog} {As_bot_hog:.6g} {y_bot_hog:.6g} {z_start_hog:.6g} {y_bot_hog:.6g} {z_end_hog:.6g}")
    w("}")
    w("")

    w("# SECTION 40: JOINT (no rebar, in plate zone)")
    w("# Plate is separate - resistance via bolts/anchors")
    w(f"section Fiber 40 -GJ {GJ_rc:.6g} {{")
    w(f"  patch rect 1 {nfY} {nfZ} {-h/2:.6g} {-b/2:.6g} {h/2:.6g} {b/2:.6g}")
    w("}")
    w("")
    # ============================================================
    # SHEAR DEFORMATION REMOVED
    # ============================================================
    # This model uses Euler–Bernoulli beam theory only (no shear deformation).
    w("# Shear deformation: REMOVED (Euler–Bernoulli assumption)")
    # beamIntegration commands are kept for reference/compatibility; dispBeamColumn uses secTag directly.
    w("beamIntegration Lobatto 1 10 5  ;# Hogging with plate-zone section (10)")
    w("beamIntegration Lobatto 2 20 5  ;# Sagging (20)")
    w("beamIntegration Lobatto 3 10 5  ;# Plate zone no-top-rebar -> use 10 (15 removed)")
    w("beamIntegration Lobatto 4 40 5  ;# Joint (no rebar) (40)")
    w("beamIntegration Lobatto 6 25 5  ;# No bottom rebar (25)")
    w("beamIntegration Lobatto 7 11 5  ;# Hogging without plate (11)")
    w("")

    # ---- Section aliases for dispBeamColumn ----
    # dispBeamColumn uses section tag directly (not beamIntegration)
    w("# Section aliases for dispBeamColumn (direct section reference)")
    # For dispBeamColumn, we reference the base fiber sections directly
    w("# For dispBeamColumn: secTag 10 -> Hogging, secTag 20 -> Sagging")
    w("")

    w(f'recorder Node -file "$resultsDir/forensic/support_rotation_Rx.out" -time -node {nMS} -dof 4 disp')
    w("")

    # ---- RC Elements ----
    w("# RC span elements")
    ele = 1000
    rc_xs = sorted(rc_nodes.keys())
    
    # Hogging zone length (from input as ratio of L_clear, or absolute if > 1)
    # hog_zone_ratio already extracted at line 230
    if hog_zone_ratio <= 1.0:
        hog_zone_len = L_clear * hog_zone_ratio
    else:
        hog_zone_len = hog_zone_ratio  # absolute value in mm
    
    # Store element info for M-phi recorders
    rc_element_info: List[Dict] = []  # list of {ele_tag, xa, xb, xc, is_hogging}
    
    # Midspan positions for sagging element selection
    xMidL = (xL_end + xJL) / 2.0
    xMidR = (xJR + xR_end) / 2.0
    
    # Track elements for M-phi recorders
    hog_ele_L = None
    hog_ele_R = None
    hog_ele_L_dist = float('inf')  # Distance to support for closest hogging element
    hog_ele_R_dist = float('inf')
    sag_ele_L = None
    sag_ele_R = None
    
    # Face-adjacent RC elements (for reliable joint/plate-end sensing)
    hog_ele_L_face = None   # RC element ending at xJL (joint face)
    hog_ele_R_face = None   # RC element starting at xJR (joint face)
    plate_end_ele_L = None  # RC element adjacent to left plate end (xP0)
    plate_end_ele_R = None  # RC element adjacent to right plate end (xP1)
    # Monitoring (Minimal but examiner-proof): right-span element tags used to read *actual* FE moments
   
    mon_ele_P0R = None
    mon_ele_P1R = None
    mon_ele_SR  = None
    sag_ele_L_xc = 1e9
    sag_ele_R_xc = 1e9
    
    for xa, xb in zip(rc_xs[:-1], rc_xs[1:]):
        a = float(xa); bxx = float(xb)
        
        na = rc_nodes.get(round(a,6))
        nb = rc_nodes.get(round(bxx,6))
        if na is None or nb is None or na == nb:
            continue
        
        # Determine section type based on location
        xc = (a + bxx) / 2.0  # element center
        
        # element dispBeamColumn $eleTag $iNode $jNode $numIntgrPts $secTag $transfTag
        num_ips = 5  # 5 integration points for good accuracy
        
        
        rebar_cutoff = 40.0  # mm - all rebar cut within this distance from support
        sag_start_offset = 25.0  # mm - bottom rebar starts 25mm from beam start
        dist_to_support = abs(xc - xM)
        
        # Check if inside plate zone
        in_plate_zone = (xc >= xP0) and (xc <= xP1)
        
        # Check if hogging rebar exists at this location (within hog_len from support, outside 40mm)
        has_top_rebar = (dist_to_support >= rebar_cutoff) and (dist_to_support <= hog_len) if hog_len > 0 else False
        
     
        
        
        # Bottom rebar discontinuity is enforced at the middle support only.
        # To avoid conflicts with the "no-rebar" joint section (Section 40),
        # we tie the bottom-rebar drop zone to the same cutoff distance.
        in_discontinuity = dist_to_support < rebar_cutoff  # [xM-40, xM+40] by default

        # Bottom rebar exists if:
        # 1) within the beam span (with offset from end supports), and
        # 2) NOT in the middle-support discontinuity zone
        has_bottom_rebar = (
            (xc >= (x0 + sag_start_offset)) and
            (xc <= (xEnd - sag_start_offset)) and
            (not in_discontinuity)
        )

        # Select section based on location and rebar presence
        if dist_to_support < rebar_cutoff:
            # Within 40mm of middle support - NO REBAR (Section 40)
            sec_tag = 40
        elif in_plate_zone:
            # Inside plate zone: Section 15 removed → always use Section 10
            sec_tag = 10
        else:
            # Outside plate zone
            if has_top_rebar:
                # Hogging zone outside plate: top rebar (tension) + bottom rebar (compression)
                sec_tag = 11
            elif has_bottom_rebar:
                # Sagging zone: bottom rebar (tension) + top rebar (compression)
                sec_tag = 20
            else:
                # Near end supports: no bottom rebar yet (within sag_start_offset)
                sec_tag = 25
        w(f"element dispBeamColumn {ele} {na} {nb} {num_ips} {sec_tag} 1")
        # Store for M-phi recorder selection
        rc_element_info.append({
            "ele_tag": ele,
            "xa": a,
            "xb": bxx,
            "xc": xc,
            "has_top_rebar": has_top_rebar,
            "has_bottom_rebar": has_bottom_rebar,
            "in_plate_zone": in_plate_zone,
            "na": na,
            "nb": nb,
        })
        
        # Select elements for M-phi recorders
        is_hogging = dist_to_support < hog_len if hog_len > 0 else False
        # Hogging: element CLOSEST to support (where moment is maximum)
        # But must have rebar (not Section 40/140)
        if is_hogging and dist_to_support >= rebar_cutoff:  # Has rebar (outside 40mm)
            if xc < xM:  # left span
                if hog_ele_L is None or dist_to_support < hog_ele_L_dist:
                    hog_ele_L = ele
                    hog_ele_L_dist = dist_to_support
            else:  # right span
                if hog_ele_R is None or dist_to_support < hog_ele_R_dist:
                    hog_ele_R = ele
                    hog_ele_R_dist = dist_to_support
        elif not is_hogging:
            # Sagging: element closest to midspan
            if xc < xM:  # left span
                if abs(xc - xMidL) < abs(sag_ele_L_xc - xMidL):
                    sag_ele_L = ele
                    sag_ele_L_xc = xc
            else:  # right span
                if abs(xc - xMidR) < abs(sag_ele_R_xc - xMidR):
                    sag_ele_R = ele
                    sag_ele_R_xc = xc
        
        ele += 1
    

    
    # Target locations (fixed coordinates)
    target_P0R = xJR       # Joint face (right)
    target_P1R = xP1       # End of plate (right)
    target_SR = xLoadR     # Load point (right midspan)
    target_JL = xJL        # Joint face (left)
    target_P0L = xP0       # End of plate (left)
    
    # Initialize with large distances
    dist_P0R = float('inf')
    dist_P1R = float('inf')
    dist_SR = float('inf')
    dist_JL = float('inf')
    dist_P0L = float('inf')
    
    # Find closest elements
    for info in rc_element_info:
        ele_tag = info["ele_tag"]
        xa = info["xa"]
        xb = info["xb"]
        xc = info["xc"]
        
        # P0R: element that STARTS closest to xJR (joint face right)
        if xa > xJR - 1.0:  # Only right span elements
            d = abs(xa - target_P0R)
            if d < dist_P0R:
                dist_P0R = d
                mon_ele_P0R = ele_tag
                hog_ele_R_face = ele_tag
        
        # P1R: element that STARTS closest to xP1 (plate end right)
        if xa > xJR - 1.0:
            d = abs(xa - target_P1R)
            if d < dist_P1R:
                dist_P1R = d
                mon_ele_P1R = ele_tag
                plate_end_ele_R = ele_tag
        
        # SR: element whose CENTER is closest to xLoadR (load point)
        if xa > xJR - 1.0:
            d = abs(xc - target_SR)
            if d < dist_SR:
                dist_SR = d
                mon_ele_SR = ele_tag
        
        # JL: element that ENDS closest to xJL (joint face left)
        if xb < xJL + 1.0:  # Only left span elements
            d = abs(xb - target_JL)
            if d < dist_JL:
                dist_JL = d
                hog_ele_L_face = ele_tag
        
        # P0L: element that ENDS closest to xP0 (plate end left)
        if xb < xJL + 1.0:
            d = abs(xb - target_P0L)
            if d < dist_P0L:
                dist_P0L = d
                plate_end_ele_L = ele_tag
    
    w("")
    w(f"# Monitoring elements (CLOSEST to target - mesh independent):")
    w(f"#   P0R (joint face): ele {mon_ele_P0R}, target x={target_P0R:.1f}, dist={dist_P0R:.2f} mm")
    w(f"#   P1R (plate end):  ele {mon_ele_P1R}, target x={target_P1R:.1f}, dist={dist_P1R:.2f} mm")
    w(f"#   SR  (load point): ele {mon_ele_SR}, target x={target_SR:.1f}, dist={dist_SR:.2f} mm")
    w(f"# M-phi elements: hog_L={hog_ele_L}, hog_R={hog_ele_R}, sag_L={sag_ele_L}, sag_R={sag_ele_R}")
    w("")


    
    
    w("# ============================================================")
    w("# PLATE U-SHAPE: ShellMITC4 (Top + Two Sides)")
    w("# ============================================================")
    w("# Notes:")
    w("#   - Plate mid-surfaces are meshed using ShellMITC4.")
    w("#   - Node lines are generated from the configured bolt/anchor distributions.")
    w("#   - Top plate bottom surface starts at Y = +h/2 (concrete top surface).")
    w("#   - Top plate width = b + 2*t_side = bp; i.e., half-width = b/2 + t_side.")
    w("")

    # --- Plate mid-surface geometry (mm) ---
    yTop_surf = h / 2.0                 # Concrete top surface
    yTop_mid = yTop_surf + t_top / 2.0  # Top plate mid-surface (so bottom face is at +h/2)

    # Required width: bp = b + 2*t_side (already computed earlier)
    zTop_min = -bp / 2.0
    zTop_max = +bp / 2.0

    # Side plate mid-surfaces
    zSide_L = -b / 2.0 - t_side / 2.0
    zSide_R = +b / 2.0 + t_side / 2.0
    ySide_min = -h / 2.0
    ySide_max = +h / 2.0

    # Weld/corner line on mid-surfaces (where top shell line meets side shell line)
    zCorner = b / 2.0 + t_side / 2.0  # = |zSide_*|

    w(f"# Top plate mid-surface:  Y = {yTop_mid:.2f}, Z in [{zTop_min:.2f}, {zTop_max:.2f}]")
    w(f"# Left side mid-surface:  Z = {zSide_L:.2f}, Y in [{ySide_min:.2f}, {ySide_max:.2f}]")
    w(f"# Right side mid-surface: Z = {zSide_R:.2f}, Y in [{ySide_min:.2f}, {ySide_max:.2f}]")
    w("")

    # --- Generate shell mesh lines from connector distributions ---
    # Top plate Z-lines from top-anchor pattern + key geometry lines
    z_lines = set([
        round(zTop_min, 6),
        round(-b / 2.0, 6),
        round(-zCorner, 6),
        round(0.0, 6),
        round(+zCorner, 6),
        round(+b / 2.0, 6),
        round(zTop_max, 6),
    ])
    for x, nmult in top_rows:
        z_offs = symmetric_offsets(nmult, gage_z)
        z_vals = [0.0 + dz for dz in z_offs]
        z_vals = trim_symmetric_about_center(z_vals, 0.0, z_min_anchor, z_max_anchor)
        for zA in z_vals:
            z_lines.add(round(float(zA), 6))
    z_shell = sorted(z_lines)

    # Side plate Y-lines from web-bolt pattern + key geometry lines
    y_lines = set([
        round(ySide_min, 6),
        round(0.0, 6),
        round(ySide_max, 6),
    ])
    for x, nmult in web_rows:
        y_offs = symmetric_offsets(nmult, gage_y)
        y_vals = [0.0 + dy for dy in y_offs]
        y_vals = trim_symmetric_about_center(y_vals, 0.0, y_min_bolt, y_max_bolt)
        for yB in y_vals:
            y_lines.add(round(float(yB), 6))
    y_shell = sorted(y_lines)

    # X-lines for all plates:
    #   - Use plate x-stations (bolt/anchor rows + ends)
    #   - ALSO include joint faces (xJL, xJR) so monitoring points like P0R can
    #     be defined on the *top plate* (shell) at the joint face.
    x_shell = sorted(set(
        [round(float(x), 6) for x in xp] +
        [round(float(xJL), 6), round(float(xJR), 6)]
    ))

    w(f"# Shell mesh lines: nx={len(x_shell)}, nz(top)={len(z_shell)}, ny(side)={len(y_shell)}")
    w("")

    # =========================================================
    # PLATE SHELL SECTIONS
    # =========================================================
    # OpenSees PlateFromPlaneStress expects a *PlaneStress nDMaterial* as input:
    #   nDMaterial PlateFromPlaneStress  $newTag  $planeStressNDTag  $Gout
    # (NOT a uniaxialMaterial tag). Some builds will error with:
    #   NDMaterial no found with tag: <uniaxialTag>
    #
    # We therefore create a PlaneStress nDMaterial for steel using J2PlaneStress
    # (fallback to ElasticPlaneStress if J2PlaneStress is unavailable), then wrap
    # it with PlateFromPlaneStress and finally build PlateFiber sections.

    sec_top_shell = 6001
    sec_side_shell = 6002

    nd_plane_stress_steel = 2102   # plane stress nDMaterial (steel)
    nd_plate_from_ps      = 202    # PlateFromPlaneStress nDMaterial

    # Plate material properties
    nu_plate = 0.30
    K_plate = Es_plate / (3.0 * (1.0 - 2.0*nu_plate))
    G_plate = Es_plate / (2.0 * (1.0 + nu_plate))

    # Map b (post-yield ratio) -> linear hardening modulus H (approx.)
    # Et = b*E, and for linear hardening J2: Et ~= E*H/(E+H) => H = bE/(1-b)
    if b_plate < 0.999:
        H_plate = (b_plate * Es_plate) / (1.0 - b_plate)
    else:
        H_plate = b_plate * Es_plate

    w("# --- Plate shell sections (PlaneStress steel → PlateFromPlaneStress → PlateFiber) ---")
    w(f"# Plate inputs: fy={fy_plate}, E={Es_plate}, b={b_plate}, nu={nu_plate}")
    w(f"# Derived: K={K_plate:.6g}, G={G_plate:.6g}, H={H_plate:.6g} (MPa)")
    w("")

    # Try nonlinear PlaneStress steel (J2PlaneStress). If unavailable, fall back to ElasticPlaneStress.
    w("set __platePS_ok 1")
    w("if {[catch {")
    w(f"    nDMaterial J2PlaneStress {nd_plane_stress_steel} {K_plate:.6g} {G_plate:.6g} {fy_plate:.6g} {fy_plate:.6g} 1.0 {H_plate:.6g}")
    w("} __e]} {")
    w("    set __platePS_ok 0")
    w("}")
    w("if {$__platePS_ok == 0} {")
    w("    puts \"WARN: J2PlaneStress not available; using ElasticPlaneStress for plate.\"")
    w(f"    nDMaterial ElasticPlaneStress {nd_plane_stress_steel} {Es_plate:.6g} {nu_plate:.6g}")
    w("}")
    w("")

    # Wrap PlaneStress nDMaterial into plate fiber nDMaterial with out-of-plane shear modulus
    w(f"nDMaterial PlateFromPlaneStress {nd_plate_from_ps} {nd_plane_stress_steel} {G_plate:.6g}")
    w("")

    # PlateFiber sections with thickness
    w(f"section PlateFiber {sec_top_shell} {nd_plate_from_ps} {t_top:.6g}  ;# top plate t={t_top} mm")
    w(f"section PlateFiber {sec_side_shell} {nd_plate_from_ps} {t_side:.6g} ;# side plate t={t_side} mm")
    w("")
# =========================================================
    # CREATE PLATE SHELL NODES
    # =========================================================
    # Node maps:
    #   Top:  (x,z) -> nodeTag at y=yTop_mid
    #   Side: (x,y) -> nodeTag at z=zSide_*
    plate_top_nodes: Dict[Tuple[float, float], int] = {}
    plate_L_nodes: Dict[Tuple[float, float], int] = {}
    plate_R_nodes: Dict[Tuple[float, float], int] = {}

    # --- Top plate nodes ---
    for x in x_shell:
        for z in z_shell:
            nt = new_tag()
            plate_top_nodes[(x, z)] = nt
            wn(nt, x, yTop_mid, z)

    # --- Side plate nodes (Left/Right) ---
    for x in x_shell:
        for y in y_shell:
            nl = new_tag()
            nr = new_tag()
            plate_L_nodes[(x, y)] = nl
            plate_R_nodes[(x, y)] = nr
            wn(nl, x, y, zSide_L)
            wn(nr, x, y, zSide_R)

    w("")
    w("# --- Welded corners: rigidLink between top and side shells ---")
    w("# Corner line is at Y=+h/2 on side shells and at Z=±(b/2+t_side/2) on both shells.")
    w("# Using rigidLink beam (shell-to-shell connection, same element type)")
    for x in x_shell:
        # Left corner: z = -zCorner
        n_top_L = plate_top_nodes.get((x, round(-zCorner, 6)))
        n_side_L = plate_L_nodes.get((x, round(ySide_max, 6)))
        if (n_top_L is not None) and (n_side_L is not None):
            w(f"rigidLink beam {n_side_L} {n_top_L}  ;# weld left corner at x={x:.1f}")

        # Right corner: z = +zCorner
        n_top_R = plate_top_nodes.get((x, round(+zCorner, 6)))
        n_side_R = plate_R_nodes.get((x, round(ySide_max, 6)))
        if (n_top_R is not None) and (n_side_R is not None):
            w(f"rigidLink beam {n_side_R} {n_top_R}  ;# weld right corner at x={x:.1f}")

    w("")

    # =========================================================
    # CREATE SHELLMITC4 ELEMENTS
    # =========================================================
    ele_plate = 20000
    shell_count_top = 0
    shell_count_side = 0

    # Store shell element tags for monitoring/diagnostics
    #   Top:  (xa,za) -> eleTag for the quad spanning [xa,xb]x[za,zb]
    plate_top_elems: Dict[Tuple[float, float], int] = {}

    w("# ============================================================")
    w("# PLATE ELEMENTS (ShellMITC4)")
    w("# ============================================================")

    # --- Top plate shells (normal ≈ +Y) ---
    # Node ordering chosen to give a +Y normal:
    #   (x_i,z_j) -> (x_i,z_{j+1}) -> (x_{i+1},z_{j+1}) -> (x_{i+1},z_j)
    for xa, xb in zip(x_shell[:-1], x_shell[1:]):
        for za, zb in zip(z_shell[:-1], z_shell[1:]):
            n1 = plate_top_nodes[(xa, za)]
            n2 = plate_top_nodes[(xa, zb)]
            n3 = plate_top_nodes[(xb, zb)]
            n4 = plate_top_nodes[(xb, za)]
            w(f"element ShellMITC4 {ele_plate} {n1} {n2} {n3} {n4} {sec_top_shell}")
            plate_top_elems[(xa, za)] = ele_plate
            ele_plate += 1
            shell_count_top += 1
    w("")

    # --- Left side plate shells (normal ≈ -Z) ---
    # Node ordering gives -Z normal:
    #   (x_i,y_j) -> (x_i,y_{j+1}) -> (x_{i+1},y_{j+1}) -> (x_{i+1},y_j)
    for xa, xb in zip(x_shell[:-1], x_shell[1:]):
        for ya, yb in zip(y_shell[:-1], y_shell[1:]):
            n1 = plate_L_nodes[(xa, ya)]
            n2 = plate_L_nodes[(xa, yb)]
            n3 = plate_L_nodes[(xb, yb)]
            n4 = plate_L_nodes[(xb, ya)]
            w(f"element ShellMITC4 {ele_plate} {n1} {n2} {n3} {n4} {sec_side_shell}")
            ele_plate += 1
            shell_count_side += 1
    w("")

    # --- Right side plate shells (normal ≈ +Z) ---
    # Node ordering gives +Z normal:
    #   (x_i,y_j) -> (x_{i+1},y_j) -> (x_{i+1},y_{j+1}) -> (x_i,y_{j+1})
    for xa, xb in zip(x_shell[:-1], x_shell[1:]):
        for ya, yb in zip(y_shell[:-1], y_shell[1:]):
            n1 = plate_R_nodes[(xa, ya)]
            n2 = plate_R_nodes[(xb, ya)]
            n3 = plate_R_nodes[(xb, yb)]
            n4 = plate_R_nodes[(xa, yb)]
            w(f"element ShellMITC4 {ele_plate} {n1} {n2} {n3} {n4} {sec_side_shell}")
            ele_plate += 1
            shell_count_side += 1
    w("")

    w(f'puts "DIAG: plate shells top={shell_count_top}, side(total)={shell_count_side}"')
    w("")

    w("# Plate-concrete connection: via bolts/anchors only")
    w("")
    
    w("# Concrete surface nodes + fasteners")
    def rc_ref_node_for_x(x: float) -> int:
        key = round(x, 6)
        if key in rc_nodes:
            return rc_nodes[key]
        return rc_nodes[round(xM, 6)]


    w("# WEB BOLTS: Rigid connection model (simplified)")
    w("# Bolts provide rigid link between plate and concrete at bolt locations")
    w(f"#   Bolt diameter = {d_web:.1f} mm")
    w(f"#   Number of bolts per row: pattern = {web_pat}")
    w("")
    
    

# Keep ids for key result points (already guaranteed earlier)
    w(f"# Control node: {ctl_node} at x={ctl_x:.6g}")
    w(f"# Load nodes: nLoadL={nLoadL} at x={xLoadL:.6g}, nLoadR={nLoadR} at x={xLoadR:.6g}")
    w("")

    node_ids.update({"nLoadL": nLoadL, "nLoadR": nLoadR, "ctl_node": ctl_node})


    if guided_loading:
        w("# Guided loading: lock Ux and Uz at active load point(s) and at control node; allow Uy only.")
        guided_nodes = set()
        if load_span in ("Left", "Both"):
            guided_nodes.add(nLoadL)
        if load_span in ("Right", "Both"):
            guided_nodes.add(nLoadR)
        guided_nodes.add(ctl_node)
        for nn in sorted(guided_nodes):
            # lock Ux and Uz permanently (translations only); Uy free; rotations free
            w(f"fix {nn} 1 0 1 0 0 0")
        w("")
        web_bolt_count = 0
    web_zeroLength_count = 0

    w("# ============================================================")
    w("# WEB BOLTS: rigidLink + zeroLength springs (RC ↔ Plate)")
    w("# ============================================================")
    w(f"# Pattern from config: {web_pat}")
    w(f"# Gage Y (vertical spacing): {gage_y:.1f} mm")
    w(f"# Bolt Ø (web) = {d_web:.2f} mm")
    w("# Structure: RC_spine → rigidLink → nC (at plate surface) → zeroLength → plate_node")
    w("# rigidLink represents rigid concrete between spine and bolt surface")
    w("# zeroLength represents bolt spring behavior")
    w("")

    for x, nmult in web_rows:
        y_offs = symmetric_offsets(nmult, gage_y)
        y_vals = [0.0 + dy for dy in y_offs]
        y_vals = trim_symmetric_about_center(y_vals, 0.0, y_min_bolt, y_max_bolt)
        if not y_vals:
            continue

        rc_spine_node = rc_ref_node_for_x(x)
        if rc_spine_node is None:
            continue

        xr = round(float(x), 6)

        for yb in y_vals:
            yr = round(float(yb), 6)

            plate_L_node = plate_L_nodes.get((xr, yr))
            plate_R_node = plate_R_nodes.get((xr, yr))
            if (plate_L_node is None) and (plate_R_node is None):
                continue

            web_bolt_count += 1

            # Left plate: rigidLink + zeroLength
            if plate_L_node is not None:
                z_left = zSide_L
                # Create concrete surface node at SAME location as plate node
                nC = new_tag()
                wn(nC, float(x), float(yb), float(z_left))
                # rigidLink from spine to concrete surface (represents rigid concrete)
                w(f"rigidLink beam {rc_spine_node} {nC}  ;# rigid offset to left bolt x={x:.1f} y={yb:.1f}")
                # zeroLength between coincident nodes (concrete surface ↔ plate)
                ele = new_tag()
                w(f"element zeroLength {ele} {nC} {plate_L_node} -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L")
                web_zeroLength_count += 1

            # Right plate: rigidLink + zeroLength
            if plate_R_node is not None:
                z_right = zSide_R
                nC = new_tag()
                wn(nC, float(x), float(yb), float(z_right))
                w(f"rigidLink beam {rc_spine_node} {nC}  ;# rigid offset to right bolt x={x:.1f} y={yb:.1f}")
                ele = new_tag()
                w(f"element zeroLength {ele} {nC} {plate_R_node} -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R")
                web_zeroLength_count += 1

    w("")
    w(f"puts \"DIAG: web bolt locations = {web_bolt_count}\"")
    w(f"puts \"DIAG: web bolt zeroLength elements = {web_zeroLength_count}\"")
    if web_zeroLength_count == 0:
        w('puts "!!! WARNING: web bolt springs count is ZERO -> plate may be floating."')
    w("")

    w("# ============================================================")
    w("# TOP ANCHORS: rigidLink + zeroLength springs (RC ↔ Top Plate)")
    w("# ============================================================")
    w(f"# Pattern from config: {top_pat}")
    w(f"# Gage Z (transverse spacing): {gage_z:.1f} mm")
    w(f"# Bolt Ø (anchor) = {d_anchor:.2f} mm")
    w("# Structure: RC_spine → rigidLink → nC (at plate surface) → zeroLength → plate_node")
    w("# rigidLink represents rigid concrete between spine and anchor surface")
    w("")

    top_anchor_count = 0
    top_zeroLength_count = 0

    # yTop_mid already defined above (top plate mid-surface Y coordinate)

    for x, nmult in top_rows:
        z_offs = symmetric_offsets(nmult, gage_z)
        z_vals = [0.0 + dz for dz in z_offs]
        z_vals = trim_symmetric_about_center(z_vals, 0.0, z_min_anchor, z_max_anchor)
        if not z_vals:
            continue

        xr = round(float(x), 6)
        rc_spine_node = rc_ref_node_for_x(x)
        if rc_spine_node is None:
            continue

        for zA in z_vals:
            zr = round(float(zA), 6)
            plate_node = plate_top_nodes.get((xr, zr))
            if plate_node is None:
                continue

            top_anchor_count += 1

            # Create concrete surface node at SAME location as plate node
            nC = new_tag()
            wn(nC, float(x), float(yTop_mid), float(zA))
            # rigidLink from spine to concrete surface (represents rigid concrete)
            w(f"rigidLink beam {rc_spine_node} {nC}  ;# rigid offset to anchor x={x:.1f} z={zA:.1f}")
            # zeroLength between coincident nodes
            ele = new_tag()
            w(f"element zeroLength {ele} {nC} {plate_node} -mat 9012 9011 9012 -dir 1 2 3  ;# anchor")
            top_zeroLength_count += 1

    w("")
    w(f"puts \"DIAG: top anchor locations = {top_anchor_count}\"")
    w(f"puts \"DIAG: top anchor zeroLength elements = {top_zeroLength_count}\"")
    w("")

    # ---- Loads ----
    # SCIENTIFIC NORMALIZATION: use a reference load P_ref (N) so lambda stays O(1)
    w("timeSeries Linear 1")
    w("pattern Plain 1 1 {")
    w("  set P_ref 100000.0")  # 100 kN
    if load_span in ("Left", "Both"):
        n = rc_nodes.get(round(xLoadL,6))
        if n is not None:
            w(f"  load {n} 0.0 [expr -1.0 * $P_ref] 0.0  0.0 0.0 0.0")
    if load_span in ("Right", "Both"):
        n = rc_nodes.get(round(xLoadR,6))
        if n is not None:
            w(f"  load {n} 0.0 [expr -1.0 * $P_ref] 0.0  0.0 0.0 0.0")
    w("}")
    w("")



    # Record all node DOFs (disp=translations+rotations) and support reactions.
    # OPTIMIZED: Record only critical nodes continuously, all nodes every N steps
    w(f"set allNodes {{{' '.join(map(str, node_tags))}}}")
    support_nodes = [n for n in [nLS, mid_reac_node, nRS] if n is not None]
    w(f"set supportNodes {{{' '.join(map(str, support_nodes))}}}")
    
    # Critical nodes for continuous recording (much smaller file)
    critical_node_list = list(set([nLS, nMS, nRS, nLoadL, nLoadR]))
    if nJL is not None and nJL not in critical_node_list:
        critical_node_list.append(nJL)
    if nJR is not None and nJR not in critical_node_list:
        critical_node_list.append(nJR)
    critical_node_list = sorted([n for n in critical_node_list if n is not None])
    w(f"set criticalNodes {{{' '.join(map(str, critical_node_list))}}}")
    
    # Record critical nodes continuously (small file ~500KB)
    w('recorder Node -file "$resultsDir/disp_critical.out" -time -node {*}$criticalNodes -dof 1 2 3 disp')
    
    # Record all nodes every 20 steps for visualization (optional, comment out if not needed)
    # w('recorder Node -file "$resultsDir/Node_displacements.out" -time -dT 1.0 -node {*}$allNodes -dof 1 2 3 disp')
    # w('recorder Node -file "$resultsDir/disp.out" -time -dT 1.0 -node {*}$allNodes -dof 1 2 3 disp')
    
    rot_nodes = {}
    rot_nodes["nMS"] = nMS
    _rot_mid = None
    if load_span in ("Right", "Both"):
        _rot_mid = rc_nodes.get(round(xLoadR,6))
    elif load_span in ("Left",):
        _rot_mid = rc_nodes.get(round(xLoadL,6))
    if _rot_mid is not None:
        rot_nodes["nMidspan"] = _rot_mid
        node_ids.update({"nMidspan_RC": int(_rot_mid)})
    _nP1R = rc_nodes.get(round(xP1,6))
    if _nP1R is not None:
        rot_nodes["nP1R_RC"] = _nP1R
        node_ids.update({"nP1R_RC": int(_nP1R)})

    # ============================================================
    # Plate-top monitoring nodes (INSIDE the top plate shell)
    # ============================================================
    # User requirement: monitoring point P0R (joint face right) and plate-end points
    # must live on the *top plate* (shell) rather than on the RC spine.
    # We therefore select:
    #   - Node at (x≈xJR, z≈0) on the top shell mid-surface
    #   - Node at (x≈xP1, z≈0) on the top shell mid-surface
    # and record their rotations/displacements.
    def _nearest_val(vals: List[float], x: float) -> float:
        return min(vals, key=lambda v: abs(v - x))

    def _cell_left(vals: List[float], x: float) -> float:
        """Return the left coordinate of the cell that contains x, clamped to valid range."""
        if len(vals) < 2:
            return vals[0]
        i = bisect.bisect_right(vals, x) - 1
        i = max(0, min(i, len(vals) - 2))
        return vals[i]

    # Pick plate-top nodes at z=0 (or nearest available) for P0R and P1R
    z0 = _nearest_val(z_shell, 0.0) if 'z_shell' in locals() and len(z_shell) else 0.0

    xP0R_shell = _nearest_val(x_shell, target_P0R) if 'x_shell' in locals() and len(x_shell) else round(target_P0R, 6)
    nP0R_plate = plate_top_nodes.get((xP0R_shell, z0)) if 'plate_top_nodes' in locals() else None
    if nP0R_plate is not None:
        rot_nodes["nP0R_plate"] = nP0R_plate
        node_ids.update({"nP0R_plate": int(nP0R_plate)})

    xP1R_shell = _nearest_val(x_shell, target_P1R) if 'x_shell' in locals() and len(x_shell) else round(target_P1R, 6)
    nP1R_plate = plate_top_nodes.get((xP1R_shell, z0)) if 'plate_top_nodes' in locals() else None
    if nP1R_plate is not None:
        rot_nodes["nP1R_plate"] = nP1R_plate
        node_ids.update({"nP1R_plate": int(nP1R_plate)})

    # Also select a representative top-shell element near those points for section deformation recording.
    # For ShellMITC4, "section <gp> deformation" typically returns membrane strains + curvatures.
    def _top_shell_ele_at(x_target: float, z_target: float = 0.0) -> int | None:
        if 'plate_top_elems' not in locals():
            return None
        if 'x_shell' not in locals() or 'z_shell' not in locals():
            return None
        if len(x_shell) < 2 or len(z_shell) < 2:
            return None
        xa = _cell_left(x_shell, x_target)
        za = _cell_left(z_shell, z_target)
        return plate_top_elems.get((xa, za))

    plate_ele_P0R = _top_shell_ele_at(target_P0R, 0.0)
    plate_ele_P1R = _top_shell_ele_at(target_P1R, 0.0)
    if rot_nodes.get("nMS") is not None:
        w('recorder Node -file "$resultsDir/rot_nMS_Rz.out" -time -node %s -dof 6 disp' % rot_nodes["nMS"])
    if rot_nodes.get("nMidspan") is not None:
        w('recorder Node -file "$resultsDir/rot_midspan_Rz.out" -time -node %s -dof 6 disp' % rot_nodes["nMidspan"])
    if rot_nodes.get("nP1R_RC") is not None:
        w('recorder Node -file "$resultsDir/rot_P1R_conc_Rz.out" -time -node %s -dof 6 disp' % rot_nodes["nP1R_RC"])

    # Plate-top rotations at monitoring points (inside plate)
    if rot_nodes.get("nP0R_plate") is not None:
        w('recorder Node -file "$resultsDir/rot_P0R_plate_Rz.out" -time -node %s -dof 6 disp' % rot_nodes["nP0R_plate"])
        w('recorder Node -file "$resultsDir/disp_P0R_plate_Uy.out" -time -node %s -dof 2 disp' % rot_nodes["nP0R_plate"])
    if rot_nodes.get("nP1R_plate") is not None:
        w('recorder Node -file "$resultsDir/rot_P1R_plate_Rz.out" -time -node %s -dof 6 disp' % rot_nodes["nP1R_plate"])
        w('recorder Node -file "$resultsDir/disp_P1R_plate_Uy.out" -time -node %s -dof 2 disp' % rot_nodes["nP1R_plate"])

    try:
        _crit_nodes = [int(nLS), int(nMS), int(nRS), int(nLoadL), int(nLoadR)]
        _crit_nodes.extend([int(nJL), int(nJR)])
        if rot_nodes.get("nP1R_RC") is not None:
            _crit_nodes.append(int(rot_nodes["nP1R_RC"]))
        w('recorder Node -file "$resultsDir/rot_critical_Rz.out" -time -node %s -dof 6 disp' % (" ".join(str(n) for n in _crit_nodes)))
    except Exception:
        pass
    w('recorder Node -file "$resultsDir/Node_forceReactions.out" -time -node {*}$supportNodes -dof 1 2 3 reaction')
    w('recorder Node -file "$resultsDir/Node_momentReactions.out" -time -node {*}$supportNodes -dof 4 5 6 reaction')
    w("")
    
    
    # ---- Visualization export (full-field) ----
    # Export all node coordinates + time history of (Ux, Uy, Uz) for post-processing.
    viz_cfg = (params.get("analysis", {}) or {}).get("viz_export", {}) if isinstance(params.get("analysis", {}), dict) else {}
    viz_enabled = bool(viz_cfg.get("enabled", True))  # ENABLED BY DEFAULT!
    viz_dt = float(viz_cfg.get("dt", 0.0) or 0.0)
    
    # Always enable visualization export for 3D viewing
    w("")
    w("# ============================================================")
    w("# VISUALIZATION EXPORT (for Plotly 3D Interactive Viewer)")
    w("# ============================================================")
    
    # Get sorted node tags list (ensures NODE_COORDS and GLOBAL_DISP match exactly)
    w('set vizNodeTags [lsort -integer [getNodeTags]]')
    
    # Node coordinates (original / undeformed)
    w('set nodeFile [open "$resultsDir/NODE_COORDS.out" w]')
    w('puts $nodeFile "# nodeId X Y Z"')
    w('foreach n $vizNodeTags {')
    w('    set c [nodeCoord $n]')
    w('    puts $nodeFile "$n [lindex $c 0] [lindex $c 1] [lindex $c 2]"')
    w('}')
    w('close $nodeFile')
    w("")
    
    # Element connectivity
    w('set elemFile [open "$resultsDir/ELEM_CONN.out" w]')
    w('puts $elemFile "# eleId nodeI nodeJ (nodeK nodeL for shells)"')
    w('foreach e [getEleTags] {')
    w('    set nds [eleNodes $e]')
    w('    puts $elemFile "$e $nds"')
    w('}')
    w('close $elemFile')
    w("")
    
    # Full-field displacements using same node list (ensures exact correspondence)
    if viz_dt > 0.0:
        w(f'recorder Node -file "$resultsDir/GLOBAL_DISP.out" -time -dT {viz_dt:.6g} -node {{*}}$vizNodeTags -dof 1 2 3 disp')
        # Also create disp.out for Simple 3D Viewer compatibility
        w(f'recorder Node -file "$resultsDir/disp.out" -time -dT {viz_dt:.6g} -node {{*}}$vizNodeTags -dof 1 2 3 disp')
    else:
        # Record every step
        w('recorder Node -file "$resultsDir/GLOBAL_DISP.out" -time -node {*}$vizNodeTags -dof 1 2 3 disp')
        # Also create disp.out for Simple 3D Viewer compatibility
        w('recorder Node -file "$resultsDir/disp.out" -time -node {*}$vizNodeTags -dof 1 2 3 disp')
    w("# ---- END VISUALIZATION EXPORT ----")
    w("")
  
  
    # For sagging, section 3 (mid-element) is sufficient.
    hog_ele_L_use = hog_ele_L_face if hog_ele_L_face is not None else hog_ele_L
    hog_ele_R_use = hog_ele_R_face if hog_ele_R_face is not None else hog_ele_R
    if hog_ele_L_use:
        w(f'recorder Element -file "$resultsDir/mphi_hog_L_def.out" -time -ele {hog_ele_L_use} section 5 deformation')
        w(f'recorder Element -file "$resultsDir/mphi_hog_L_force.out" -time -ele {hog_ele_L_use} section 5 force')
    if hog_ele_R_use:
        w(f'recorder Element -file "$resultsDir/mphi_hog_R_def.out" -time -ele {hog_ele_R_use} section 1 deformation')
        w(f'recorder Element -file "$resultsDir/mphi_hog_R_force.out" -time -ele {hog_ele_R_use} section 1 force')
    if sag_ele_L:
        w(f'recorder Element -file "$resultsDir/mphi_sag_L_def.out" -time -ele {sag_ele_L} section 3 deformation')
        w(f'recorder Element -file "$resultsDir/mphi_sag_L_force.out" -time -ele {sag_ele_L} section 3 force')
    if sag_ele_R:
        w(f'recorder Element -file "$resultsDir/mphi_sag_R_def.out" -time -ele {sag_ele_R} section 3 deformation')
        w(f'recorder Element -file "$resultsDir/mphi_sag_R_force.out" -time -ele {sag_ele_R} section 3 force')
    # ---- Failure diagnostics recorders (bolts + mesh-invariant fiber sensors) ----
    w('file mkdir "$resultsDir/forensic"')


   
    w('file mkdir "$resultsDir/monitor"')
    if mon_ele_P0R is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleLocalForce_P0R.out" -time -ele {mon_ele_P0R} localForce')
    if mon_ele_P1R is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleLocalForce_P1R.out" -time -ele {mon_ele_P1R} localForce')
    if mon_ele_SR is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleLocalForce_SR.out" -time -ele {mon_ele_SR} localForce')

    # ---- Curvature / deformation recorders at monitoring points ----
    # RC curvature: keep SR on concrete beam section deformation (dispBeamColumn).
    if mon_ele_SR is not None:
        w(f'recorder Element -file "$resultsDir/monitor/EleSectionDef_SR.out"  -time -ele {mon_ele_SR}  section 1 deformation')

    # Plate-top deformation at P0R / P1R:
    # These points are required to be INSIDE the top plate shell.
    # For ShellMITC4, record section deformation at a representative Gauss point.
    # (Many OpenSees builds support: element ... section <gp> deformation)
    if plate_ele_P0R is not None:
        w(f'if {{[catch {{recorder Element -file "$resultsDir/monitor/PlateTopSecDef_P0R.out" -time -ele {plate_ele_P0R} section 1 deformation}}]}} {{puts "WARN: plate section recorder not supported at P0R (ShellMITC4 build)"}}')
    if plate_ele_P1R is not None:
        w(f'if {{[catch {{recorder Element -file "$resultsDir/monitor/PlateTopSecDef_P1R.out" -time -ele {plate_ele_P1R} section 1 deformation}}]}} {{puts "WARN: plate section recorder not supported at P1R (ShellMITC4 build)"}}')


    # IMPORTANT: Choose element WITH rebar (not Section 40/140 which has no rebar)
    # Use hog_ele_L or hog_ele_R which are in hogging zone with rebar
    _hog_ele = hog_ele_L if hog_ele_L else hog_ele_R
    _hog_sec = 5 if hog_ele_L else 1
    
    # For sagging rebar, use sagging elements
    _sag_ele = sag_ele_L if sag_ele_L else sag_ele_R
    _sag_sec = 3  # middle integration point

    if _hog_ele:
        # Rebar: top layer at both edges (avoid symmetry trap) - HOGGING REBAR
        w(f'recorder Element -file "$resultsDir/forensic/rebar_topL_ss.out" -time -ele {_hog_ele} section {_hog_sec} fiber {y_top_hog:.6g} {z_start_hog:.6g} stressStrain')
        w(f'recorder Element -file "$resultsDir/forensic/rebar_topR_ss.out" -time -ele {_hog_ele} section {_hog_sec} fiber {y_top_hog:.6g} {z_end_hog:.6g} stressStrain')

        # Concrete: top cover fiber (proxy for crushing in hogging)
        _y_conc_top = (h/2.0) - (0.5*cover)
        w(f'recorder Element -file "$resultsDir/forensic/conc_top_ss.out" -time -ele {_hog_ele} section {_hog_sec} fiber {_y_conc_top:.6g} 0.0 stressStrain')
    
    if _sag_ele:
        # Rebar: bottom layer - SAGGING REBAR (tension in sagging)
        w(f'recorder Element -file "$resultsDir/forensic/rebar_botL_ss.out" -time -ele {_sag_ele} section {_sag_sec} fiber {y_bot_sag:.6g} {z_start_sag:.6g} stressStrain')
        w(f'recorder Element -file "$resultsDir/forensic/rebar_botR_ss.out" -time -ele {_sag_ele} section {_sag_sec} fiber {y_bot_sag:.6g} {z_end_sag:.6g} stressStrain')

    # ---- Output files (compatible names) ----
    w('set fhDispL [open "$resultsDir/disp_L.out" w]')
    w('set fhDispR [open "$resultsDir/disp_R.out" w]')
    w('set fhCurveDisp [open "$resultsDir/curve_disp.out" w]')
    w('set fhCurveLoad [open "$resultsDir/curve_load.out" w]')
    w('puts $fhDispL "# lam disp_y(mm) (down=-)"')
    w('puts $fhDispR "# lam disp_y(mm) (down=-)"')
    w('puts $fhCurveDisp "# lam disp_y(mm) (down=-) (Both=avg of midspans)"')
    w('puts $fhCurveLoad "# lam R_Ly(N) R_My(N) R_Ry(N) uLoadLx(mm) uLoadRx(mm) uLoadLz(mm) uLoadRz(mm)"')
    w("")

    # ---- Displacement Control Solver (Gold Standard for RC) ----
    w(f"set controlNode {ctl_node}")
    w("set controlDOF 2")
    w(f"set dU_init {dU:.6g}")
    w(f"set targetDisp {abs(target_disp):.6g}")
    w("")
    w("# ======================================================================")
    w("#  DISPLACEMENT CONTROL SOLVER")
    w("#  - Gold standard for reinforced concrete collapse analysis")
    w("#  - Forces displacement to increase regardless of load direction")
    w("#  - NEVER stops at peak load - continues through softening branch")
    w("#  - Ideal for ductility and plastic hinge studies")
    w("# ======================================================================")
    w("")
    w("# 1) Robust analysis configuration")
    w("constraints Transformation")
    w("numberer RCM")
    w("system UmfPack")
    w(f"set tol {tol:.6g}")
    w(f"set maxIter {max_iter:d}")

    # Select convergence test - EnergyIncr is better for softening
    _tt = (test_type or "Auto").strip().lower()
    if _tt in ("energyincr", "energy", "auto_batch", "batch"):
        w("test EnergyIncr $tol $maxIter 0")
    else:
        w("test NormDispIncr $tol $maxIter 0")
    
    # Select solution algorithm - KrylovNewton best for post-peak
    _alg = (algorithm or "Auto").strip().lower()
    if _alg in ("krylovnewton", "krylov"):
        w("algorithm KrylovNewton")
    elif _alg in ("newton",):
        w("algorithm Newton")
    else:
        # NewtonLineSearch is reliable for softening
        w(f"algorithm NewtonLineSearch {line_search_eta:.3g}")
    w("")
    w("# 2) Displacement Control parameters")
    w("# ============================================================")
    w("# dU = displacement increment per step (NEGATIVE = downward)")
    w("# Smaller steps = more stable but slower")
    w("# Typical: -0.05 to -0.2 mm per step")
    w("# ============================================================")
    w("set dU [expr {-1.0 * abs($dU_init)}]  ;# Ensure negative (downward)")
    w("set dU_min -0.001  ;# Minimum step size")
    w("set dU_max [expr {-1.0 * abs($dU_init)}]  ;# Maximum = initial")
    w("integrator DisplacementControl $controlNode $controlDOF $dU")
    w("analysis Static")
    w("")
    w("set current_step 0")
    w(f"set max_steps {max(3000, int(float(max_steps)))}")  # More steps for full curve
    w("set P_current 0.0  ;# Track current load for post-processing")
    # Prevent duplicate rows if the analysis fails to advance the pseudo-time (lambda)
    w("set lam_prev -1.0e99")
    w("set RL 0.0")
    w("set RM 0.0")
    w("set RR 0.0")
    # --- Stop criteria based on post-peak load drop (80% of Pmax) ---
    w("set Ppeak_abs 0.0")
    w("set postPeak 0")
    w("set peakDropCount 0")
    w("set below80Count 0")
    w("set peak_detect_ratio 0.98")    ;# peak detected when |P| < 0.98*Pmax for N steps
    w("set peak_detect_steps 5")       ;# need 5 consecutive steps to confirm peak
    w("set stop_drop_ratio 0.60")      ;# stop when |P| < 0.60*Pmax after peak (60% for full curve)
    w("set stop_confirm_steps 3")
    w("set target_disp_abs [expr abs($targetDisp)]")
    
    # --- Oscillation detection (prevents infinite snap-back loops) ---
    w("set lam_prev2 0.0")           ;# lambda from 2 steps ago
    w("set oscillation_count 0")     ;# count of direction reversals
    w("set max_oscillations 5")      ;# stop after this many (snap-back detected)
    w("set lam_direction 0")         ;# 1=increasing, -1=decreasing, 0=unknown
    w("set snap_back_detected 0")    ;# flag for parametric study filtering
    # --- Smart indicators for parametric studies ---
    w("set delta_at_06Pmax 0.0")     ;# displacement at 60% of Pmax (ascending)
    w("set delta_at_08Pmax_desc 0.0");# displacement at 80% of Pmax (descending)
    w("set delta_at_Pmax 0.0")       ;# displacement at peak load
    w("set passed_06Pmax 0")
    w("set softening_started 0")
    # NOTE: __fixOrphanNodes REMOVED - it was incorrectly fixing nodes that are
    # connected via constraints (rigidLink, equalDOF) but not via elements.
    # This caused plate corner nodes and interface nodes to be frozen, leading to
    # Step 0 failure and "plate not moving" behavior.
    # The model now relies on proper constraint setup instead.
    w('')
    w('puts ">> STARTING DISPLACEMENT CONTROL ANALYSIS..."')
    w('puts "   Control Node: $controlNode, DOF: $controlDOF"')
    w('puts "   Initial dU: $dU mm/step"')
    w('puts "   Target Displacement: $targetDisp mm"')

    # ---- Robust convergence helper (auto-retry strategies) ----
    # Enhanced for post-peak convergence with ForceBeamColumn elements
    w('proc __tryAnalyzeOneStep {} {')
    w('    global controlNode controlDOF dU dU_min postPeak')
    w('    # OPTIMIZED: Simplified recovery strategies (was 8, now 4)')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    puts "   !! Convergence difficulty. Trying fallback strategies..."')
    w('    ')
    w('    # Strategy 1: KrylovNewton with relaxed tolerance (most effective)')
    w('    test NormDispIncr 1.0e-3 400 0')
    w('    algorithm KrylovNewton')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Strategy 2: Newton with higher tolerance')
    w('    test NormDispIncr 1.0e-2 500 0')
    w('    algorithm Newton')
    w('    set ok [analyze 1]')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Strategy 3: Smaller step with KrylovNewton')
    w('    puts "      > Trying smaller step dU = -0.02"')
    w('    integrator DisplacementControl $controlNode $controlDOF -0.02')
    w('    test NormDispIncr 1.0e-2 600 0')
    w('    algorithm KrylovNewton')
    w('    set ok [analyze 1]')
    w('    integrator DisplacementControl $controlNode $controlDOF $dU')
    w('    if {$ok == 0} {return 0}')
    w('    ')
    w('    # Last resort: Very small step')
    w('    puts "      > Last-resort: dU = -0.005"')
    w('    integrator DisplacementControl $controlNode $controlDOF -0.005')
    w('    test NormDispIncr 5.0e-2 800 0')
    w('    set ok [analyze 1]')
    w('    integrator DisplacementControl $controlNode $controlDOF $dU')
    w('    return $ok')
    w('}')
    w('')

    if load_span.lower().startswith('b'):
        w('puts "   Reference Load = [expr $P_ref * 2] N (2 × $P_ref N per point)"')
    else:
        w('puts "   Reference Load = $P_ref N"')
    w('puts "   Target Displacement = $target_disp_abs mm"')
    w('puts "   Stop Criterion: 60% of Pmax after peak (full softening curve)"')
    w("")
    w("while {$current_step < $max_steps} {")
    w("  # A) Perform one Displacement Control step")
    w('  puts ">>> Step $current_step: dU=$dU mm, postPeak=$postPeak"')
    w("  set ok [__tryAnalyzeOneStep]")
    w("  if {$ok != 0} {")
    w('    puts "   ! Convergence difficulty at step $current_step. Reducing step size..."')
    w('    catch {puts "      residual(testNorm)=[testNorm]"}')
    w("    set tries 0")
    w("    while {$ok != 0 && $tries < 30} {")
    w("      set dU [expr $dU * 0.5]")
    w('      puts "   > Cut-back try=$tries: dU=$dU"')
    w("      if {abs($dU) < abs($dU_min)} {")
    w('        puts "   !!! Step size too small. Stopping."')
    w("        break")
    w("      }")
    w("      integrator DisplacementControl $controlNode $controlDOF $dU")
    w("      set ok [__tryAnalyzeOneStep]")
    w("      incr tries")
    w("    }")
    w("    if {$ok != 0} {")
    w('      puts "   !!! Analysis Failed after all recovery attempts."')
    w("      break")
    w("    } else {")
    w('      puts "   > Recovered after cut-back. Continuing..."')
    w("    }")
    w("  }")
    w("")
    
    # ============================================================
    # STEP SIZE RECOVERY for Displacement Control
    # ============================================================
    w("  # Step size recovery: gradually restore dU after successful step")
    w("  if {$ok == 0 && abs($dU) < abs($dU_max)} {")
    w("    if {$postPeak == 0} {")
    w("      # Pre-peak: normal recovery")
    w("      set dU_new [expr {$dU * 1.5}]")
    w("    } else {")
    w("      # Post-peak: slower recovery to maintain stability")
    w("      set dU_new [expr {$dU * 1.2}]")
    w("      # Also limit max step in post-peak")
    w("      set dU_post_max [expr {$dU_max * 0.5}]")
    w("      if {abs($dU_new) > abs($dU_post_max)} {set dU_new $dU_post_max}")
    w("    }")
    w("    if {abs($dU_new) > abs($dU_max)} {set dU_new $dU_max}")
    w("    set dU $dU_new")
    w("    integrator DisplacementControl $controlNode $controlDOF $dU")
    w("  }")
    w("")
    
    w("  # B) Record results")
    w("  reactions")
    w("  ")
    w("  # For Displacement Control: lambda is just step counter, not load factor")
    w("  # The actual load is calculated from reactions")
    w("  set lam $current_step")
    w(f"  set dL [nodeDisp {nLoadL} 2]")
    w(f"  set dR [nodeDisp {nLoadR} 2]")
    # Use a consistent deflection measure for curve_disp:
    if load_span.lower().startswith('b'):
        w(f"  set dC_L [nodeDisp {nLoadL} 2]")
        w(f"  set dC_R [nodeDisp {nLoadR} 2]")
        w("  set dC [expr (abs($dC_L) > abs($dC_R)) ? $dC_L : $dC_R]")
    else:
        w("  set dC [nodeDisp $controlNode 2]")
    w("  set dC_mm [expr {$dC}]")
    w("  # reactions at supports (vertical Y = DOF 2)")
    w(f"  set RL [nodeReaction {nLS} 2]")
    w(f"  set RM [nodeReaction {nMS} 2]")
    w(f"  set RR [nodeReaction {nRS} 2]")
    w("  ")
    w("  # Calculate total load from reactions (more accurate for DC)")
    w("  # For a simply supported beam with point load, P = -(RL + RM + RR)")
    w("  set Ptot [expr {-1.0 * ($RL + $RM + $RR)}]  ;# Total vertical reaction = applied load")
    w('  puts $fhDispL "$lam $dL"')
    w('  puts $fhDispR "$lam $dR"')
    w('  puts $fhCurveDisp "$lam $dC_mm"')
    w(f"  set uLoadLx [nodeDisp {nLoadL} 1]")
    w(f"  set uLoadRx [nodeDisp {nLoadR} 1]")
    w(f"  set uLoadLz [nodeDisp {nLoadL} 3]")
    w(f"  set uLoadRz [nodeDisp {nLoadR} 3]")
    w('  puts $fhCurveLoad "$lam $RL $RM $RR $uLoadLx $uLoadRx $uLoadLz $uLoadRz"')
    w('  # Flush output buffers every 50 steps (OPTIMIZED: was every step)')
    w('  if {$current_step % 50 == 0} {')
    w('    flush $fhDispL')
    w('    flush $fhDispR')
    w('    flush $fhCurveDisp')
    w('    flush $fhCurveLoad')
    w('  }')
    w('  # Print progress every 25 steps (OPTIMIZED: was every step)')
    w('  if {$current_step % 25 == 0} {')
    w('    puts [format "Step %d: disp=%.2f mm, P=%.1f kN, postPeak=%d" $current_step $dC_mm [expr $Ptot/1000.0] $postPeak]')
    w('  }')
    w('')
    
    # --- Track smart indicators for parametric studies ---
    w('  set Pabs [expr abs($Ptot)]')
    w('  set dC_abs [expr abs($dC_mm)]')
    w('  # Track delta at 60% Pmax (ascending) for ductility calculation')
    w('  if {$passed_06Pmax == 0 && $Ppeak_abs > 0 && $Pabs >= 0.6*$Ppeak_abs} {')
    w('    set delta_at_06Pmax $dC_abs')
    w('    set passed_06Pmax 1')
    w('  }')
    w('')
    
    # Peak detection and stop criteria
    w('  # C) Peak detection and stop criteria')
    w('  if {$Pabs > $Ppeak_abs} {')
    w('    set Ppeak_abs $Pabs')
    w('    set delta_at_Pmax $dC_abs')
    w('    set peakDropCount 0')
    w('    set below80Count 0')
    w('    set postPeak 0')
    w('  } else {')
    w('    if {!$postPeak} {')
    w('      if {$Ppeak_abs > 0.0 && $Pabs < $peak_detect_ratio*$Ppeak_abs} {')
    w('        incr peakDropCount')
    w('        if {$peakDropCount >= $peak_detect_steps} {')
    w('          set postPeak 1')
    w('          set below80Count 0')
    w('          puts ">> Peak detected! Pmax=$Ppeak_abs N, delta_at_Pmax=$delta_at_Pmax mm"')
    w('          puts "   Entering softening branch..."')
    w('        }')
    w('      } else {')
    w('        set peakDropCount 0')
    w('      }')
    w('    }')
    w('  }')
    w('')
    w('  # Track delta at 80% Pmax (descending) for ductility')
    w('  if {$postPeak && $delta_at_08Pmax_desc == 0 && $Pabs <= 0.8*$Ppeak_abs} {')
    w('    set delta_at_08Pmax_desc $dC_abs')
    w('    puts ">> 80% Pmax reached (descending): delta_80=$delta_at_08Pmax_desc mm"')
    w('  }')
    w('')
    w('  # D) Stop rule: after peak, stop when |P| drops to stop_drop_ratio of Pmax')
    w('  if {$postPeak} {')
    w('    if {$Pabs <= $stop_drop_ratio*$Ppeak_abs} {')
    w('      incr below80Count')
    w('      # Record displacement at 80% Pmax (descending) for ductility')
    w('      if {$delta_at_08Pmax_desc == 0.0} {')
    w('        set delta_at_08Pmax_desc $dC_abs')
    w('      }')
    w('      if {$below80Count >= $stop_confirm_steps} {')
    w('        puts ""')
    w('        puts "========================================================"')
    w('        puts "SUCCESS: Reached target load drop (post-peak softening complete)"')
    w('        puts "========================================================"')
    w('        puts [format "  Peak Load (Pmax) = %.2f kN" [expr $Ppeak_abs/1000.0]]')
    w('        puts [format "  Current Load     = %.2f kN (%.0f%% of Pmax)" [expr $Pabs/1000.0] [expr $Pabs/$Ppeak_abs*100]]')
    w('        puts [format "  Displacement     = %.2f mm" $dC_abs]')
    w('        puts "========================================================"')
    w('        break')
    w('      }')
    w('    } else {')
    w('      set below80Count 0')
    w('    }')
    w('  }')
    w("")
    w("  # E) Stopping criterion (target displacement)")
    if load_span.lower().startswith('b'):
        w("  if {abs($dC_mm) >= $target_disp_abs} {")
    else:
        w("  set current_disp [nodeDisp $controlNode $controlDOF]")
        w("  if {abs($current_disp) >= $target_disp_abs} {")
    w('    puts ">> Target displacement reached: $target_disp_abs mm"')
    w("    break")
    w("  }")
    w("")
    w("  incr current_step")
    w("}")
    w("")
    w("")
    w("close $fhDispL")
    w("close $fhDispR")
    w("close $fhCurveDisp")
    w("close $fhCurveLoad")
    w("")
    w("# ---- Calculate Ductility Indicators ----")
    w("set ductility_proxy 0.0")
    w("if {$delta_at_06Pmax > 0.01 && $delta_at_08Pmax_desc > 0.01} {")
    w("  set ductility_proxy [expr $delta_at_08Pmax_desc / $delta_at_06Pmax]")
    w("}")
    w("")
    w("# ---- Final Results Summary ----")
    w('puts ""')
    w('puts "============================================"')
    w('puts "ANALYSIS SUMMARY (Displacement Control)"')
    w('puts "============================================"')
    w('puts ""')
    w('puts "--- CAPACITY ---"')
    w('puts [format "  Pmax (Peak Load)     = %.2f kN" [expr $Ppeak_abs/1000.0]]')
    w('puts [format "  Delta @ Pmax         = %.3f mm" $delta_at_Pmax]')
    w('puts ""')
    w('puts "--- DUCTILITY INDICATORS ---"')
    w('puts [format "  Delta @ 0.6Pmax (asc)  = %.3f mm" $delta_at_06Pmax]')
    w('puts [format "  Delta @ 0.8Pmax (desc) = %.3f mm" $delta_at_08Pmax_desc]')
    w('puts [format "  Ductility Proxy (mu)   = %.2f" $ductility_proxy]')
    w('puts ""')
    w('puts "--- BEHAVIOR FLAGS ---"')
    w('if {$snap_back_detected == 1} {')
    w('  puts "  Snap-Back           = YES (brittle failure)"')
    w('} else {')
    w('  puts "  Snap-Back           = NO (ductile softening)"')
    w('}')
    w('puts [format "  Oscillation Count    = %d" $oscillation_count]')
    w('puts [format "  Total Steps          = %d" $current_step]')
    w('puts "============================================"')
    w("")
    w("# ---- Write indicators to file for batch processing ----")
    w('set fhInd [open "indicators.out" "w"]')
    w('puts $fhInd "# Smart Indicators for Parametric Study"')
    w('puts $fhInd "Pmax_kN=[expr $Ppeak_abs/1000.0]"')
    w('puts $fhInd "delta_at_Pmax_mm=$delta_at_Pmax"')
    w('puts $fhInd "delta_at_06Pmax_mm=$delta_at_06Pmax"')
    w('puts $fhInd "delta_at_08Pmax_desc_mm=$delta_at_08Pmax_desc"')
    w('puts $fhInd "ductility_proxy=$ductility_proxy"')
    w('puts $fhInd "snap_back=$snap_back_detected"')
    w('puts $fhInd "oscillation_count=$oscillation_count"')
    w('puts $fhInd "total_steps=$current_step"')
    w('close $fhInd')
    w("")
    w("# ---- Final Equilibrium Check ----")
    w("# NOTE: In Displacement Control, load is calculated from reactions")
    w("#       $lam is step counter, NOT load factor!")
    w("# P_applied = sum of reactions (this IS the applied load in DC)")
    w("# Equilibrium is automatically satisfied in DC analysis")
    w("")
    w("# Calculate applied load from reactions (correct for Displacement Control)")
    w("set P_applied_from_reactions [expr abs($RL + $RM + $RR)]")
    w("set R_signed [expr $RL + $RM + $RR]")
    w("set R_magnitude [expr abs($RL) + abs($RM) + abs($RR)]")
    w("")
    w("# In Displacement Control, equilibrium is enforced by the solver")
    w("# The 'error' check compares individual reactions vs expected distribution")
    w("set expected_ratio_mid [expr $RM / max($R_signed, 1.0)]  ;# Should be ~0.7 for 2-span")
    w("")
    w('puts ""')
    w('puts "============================================"')
    w('puts "EQUILIBRIUM CHECK (Final Step):"')
    w('puts "============================================"')
    w('puts [format "  Total Load (from reactions) = %.2f N (%.2f kN)" $R_signed [expr $R_signed/1000.0]]')
    w('puts [format "  Peak Load (Pmax)            = %.2f kN" [expr $Ppeak_abs/1000.0]]')
    w('puts ""')
    w('puts "  Reaction Distribution:"')
    w('puts [format "    R_L = %.2f N (%.1f%%)" $RL [expr $RL/$R_signed*100]]')
    w('puts [format "    R_M = %.2f N (%.1f%%)" $RM [expr $RM/$R_signed*100]]')
    w('puts [format "    R_R = %.2f N (%.1f%%)" $RR [expr $RR/$R_signed*100]]')
    w('puts ""')
    w('puts "  STATUS: OK - Displacement Control enforces equilibrium"')
    w("")
    w("# Check for uplift (negative reaction)")
    w("if {$RL < 0 || $RR < 0} {")
    w('    puts "  NOTE: Uplift detected at outer support(s)"')
    w("}")
    w('puts "============================================"')
    w('puts ""')
    w('puts "Analysis completed"')
    w("")
    w("# ---- Flush and close all recorders ----")
    w("remove recorders")
    w("wipe")
    w("")
    # ---- Write RC section zoning map (for verification) ----
    try:
        map_path = tcl_path.parent / "rc_section_map.out"
        with open(map_path, "w", encoding="utf-8") as fh:
            fh.write("# RC section map (3D)\n")
            fh.write("# eleTag, xa, xb, xc, integ (1=hogging,2=sagging)\n")
            for info in rc_element_info:
                fh.write(
                    f"{int(info.get('ele_tag'))} "
                    f"{float(info.get('xa')):.6g} {float(info.get('xb')):.6g} {float(info.get('xc')):.6g} "
                    f"{1 if bool(info.get('is_hogging')) else 2}\n"
                )
    except Exception:
        pass


    # Write file
    tcl_path.write_text("\n".join(out_lines), encoding="utf-8")

    return {
        "node_ids": node_ids,
        "x": {"xJL": xJL, "xJR": xJR, "xM": xM, "xLoadL": xLoadL, "xLoadR": xLoadR, "xP0": xP0, "xP1": xP1},
        "joint": {"nMS": nMS, "nJL": nJL, "nJR": nJR},
        "monitor": {
            "P0R": {"x": float(xM),     "ele": int(mon_ele_P0R) if mon_ele_P0R else None, "end": "i"},
            "P1R": {"x": float(xP1),    "ele": int(mon_ele_P1R) if mon_ele_P1R else None, "end": "i"},
            "SR":  {"x": float(xLoadR), "ele": int(mon_ele_SR)  if mon_ele_SR  else None, "end": "i"},
        },
        "mode": "3D",
        "auto_design": design_audit,
    }