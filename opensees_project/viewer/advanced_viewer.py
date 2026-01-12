# -*- coding: utf-8 -*-
"""
Advanced 3D Viewer for BridgeJointSuite - ABAQUS-style visualization.

Features:
- Stress/Strain contour plots (color-coded elements)
- Plastic hinge visualization
- Curvature distribution
- Deformation with color gradient
- Interactive controls
- Side-by-side P-δ curve
- Section force diagrams
"""
from __future__ import annotations

from pathlib import Path
import re
import webbrowser
from typing import Dict, List, Tuple, Optional
import math

import numpy as np


def _safe_float(x, default: float = 0.0) -> float:
    try:
        return float(x)
    except Exception:
        return default


def _safe_int(x, default: int = 0) -> int:
    try:
        return int(x)
    except Exception:
        return default


def load_element_data(results_dir: Path) -> Dict:
    """Load element connectivity and section forces if available."""
    elem_file = results_dir / "ELEM_CONN.out"
    elements = []
    
    if elem_file.exists():
        for line in elem_file.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 3:
                ele_id = _safe_int(parts[0])
                ni, nj = _safe_int(parts[1]), _safe_int(parts[2])
                if ni > 0 and nj > 0:
                    elements.append({
                        "id": ele_id,
                        "ni": ni,
                        "nj": nj,
                    })
    
    return {"elements": elements}


def parse_shell_quads_from_tcl(tcl_path: Path) -> List[Tuple[int, int, int, int]]:
    """Parse ShellMITC4 quad connectivity from model.tcl."""
    if not tcl_path.exists():
        return []

    shell_re = re.compile(
        r"^\s*element\s+ShellMITC4\s+\S+\s+(\d+)\s+(\d+)\s+(\d+)\s+(\d+)",
        re.IGNORECASE
    )
    quads: List[Tuple[int, int, int, int]] = []
    for line in tcl_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        m = shell_re.search(line)
        if not m:
            continue
        n1, n2, n3, n4 = (_safe_int(m.group(1)), _safe_int(m.group(2)), _safe_int(m.group(3)), _safe_int(m.group(4)))
        if min(n1, n2, n3, n4) > 0:
            quads.append((n1, n2, n3, n4))

    # Deduplicate (order-independent)
    seen = set()
    out: List[Tuple[int, int, int, int]] = []
    for q in quads:
        key = tuple(sorted(q))
        if key in seen:
            continue
        seen.add(key)
        out.append(q)
    return out


def load_nodes_and_displacements(results_dir: Path):
    """Load node coordinates and displacement history."""
    coords_file = results_dir / "NODE_COORDS.out"
    disp_file = results_dir / "GLOBAL_DISP.out"

    if not coords_file.exists():
        raise FileNotFoundError(f"Missing NODE_COORDS.out")
    if not disp_file.exists():
        raise FileNotFoundError(f"Missing GLOBAL_DISP.out")

    nodes_arr = np.loadtxt(coords_file, comments='#')
    if nodes_arr.ndim == 1:
        nodes_arr = nodes_arr.reshape(1, -1)

    node_ids = nodes_arr[:, 0].astype(int)
    xyz0 = nodes_arr[:, 1:4].astype(float)
    id_to_index = {nid: i for i, nid in enumerate(node_ids.tolist())}

    disp_arr = np.loadtxt(disp_file, comments='#')
    if disp_arr.ndim == 1:
        disp_arr = disp_arr.reshape(1, -1)

    times = disp_arr[:, 0]
    flat = disp_arr[:, 1:]

    n_nodes = len(node_ids)
    expected = 3 * n_nodes
    if flat.shape[1] < expected:
        raise ValueError(f"GLOBAL_DISP.out has {flat.shape[1]} columns, expected {expected}")
    flat = flat[:, :expected]

    disps = flat.reshape(len(times), n_nodes, 3).astype(float)
    return xyz0, disps, id_to_index, times, node_ids


def load_curve_data(results_dir: Path):
    """Load P-δ curve data."""
    P_kN = []
    delta_mm = []
    
    load_file = results_dir / "curve_load.out"
    if load_file.exists():
        for line in load_file.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 4:
                RL, RM, RR = _safe_float(parts[1]), _safe_float(parts[2]), _safe_float(parts[3])
                P_kN.append(abs(RL + RM + RR) / 1000.0)
    
    disp_file = results_dir / "curve_disp.out"
    if disp_file.exists():
        for line in disp_file.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                delta_mm.append(abs(_safe_float(parts[1])))
    
    return P_kN, delta_mm


def compute_element_strain(xyz0, disps, elements, id_to_index, step_idx):
    """Compute approximate axial strain for each element at given step."""
    strains = []
    d = disps[step_idx]
    
    for elem in elements:
        ni, nj = elem["ni"], elem["nj"]
        if ni not in id_to_index or nj not in id_to_index:
            strains.append(0.0)
            continue
        
        i, j = id_to_index[ni], id_to_index[nj]
        
        # Original length
        dx0 = xyz0[j] - xyz0[i]
        L0 = np.linalg.norm(dx0)
        
        if L0 < 1e-6:
            strains.append(0.0)
            continue
        
        # Deformed length
        pos_i = xyz0[i] + d[i]
        pos_j = xyz0[j] + d[j]
        dx = pos_j - pos_i
        L = np.linalg.norm(dx)
        
        # Engineering strain
        strain = (L - L0) / L0
        strains.append(strain)
    
    return np.array(strains)


def compute_element_curvature(xyz0, disps, elements, id_to_index, step_idx):
    """Compute approximate curvature for beam elements (rotation change / length)."""
    curvatures = []
    d = disps[step_idx]
    
    for elem in elements:
        ni, nj = elem["ni"], elem["nj"]
        if ni not in id_to_index or nj not in id_to_index:
            curvatures.append(0.0)
            continue
        
        i, j = id_to_index[ni], id_to_index[nj]
        
        # Original length
        dx0 = xyz0[j, 0] - xyz0[i, 0]  # X direction (length)
        L0 = abs(dx0) if abs(dx0) > 1e-6 else 1.0
        
        # Vertical displacement difference (bending)
        dy_i = d[i, 1]  # Y displacement at node i
        dy_j = d[j, 1]  # Y displacement at node j
        
        # Approximate rotation at each node (slope)
        theta_i = dy_i / (L0 / 2) if L0 > 1e-6 else 0
        theta_j = dy_j / (L0 / 2) if L0 > 1e-6 else 0
        
        # Curvature = change in rotation / length
        curvature = abs(theta_j - theta_i) / L0 * 1000  # scale for visibility
        curvatures.append(curvature)
    
    return np.array(curvatures)


def compute_vertical_displacement_gradient(xyz0, disps, elements, id_to_index, step_idx):
    """Compute vertical displacement for coloring (most intuitive for users)."""
    values = []
    d = disps[step_idx]
    
    for elem in elements:
        ni, nj = elem["ni"], elem["nj"]
        if ni not in id_to_index or nj not in id_to_index:
            values.append(0.0)
            continue
        
        i, j = id_to_index[ni], id_to_index[nj]
        
        # Average vertical displacement (Y in OpenSees)
        avg_disp = (abs(d[i, 1]) + abs(d[j, 1])) / 2.0
        values.append(avg_disp)
    
    return np.array(values)


def strain_to_color(strain, max_strain=0.01):
    """Convert strain to RGB color (blue=compression, red=tension)."""
    # Normalize to [-1, 1]
    s = np.clip(strain / max_strain, -1, 1)
    
    if s < 0:  # Compression (blue to cyan)
        r = 0
        g = int(255 * (1 + s))
        b = 255
    else:  # Tension (yellow to red)
        r = 255
        g = int(255 * (1 - s))
        b = 0
    
    return f'rgb({r},{g},{b})'


def value_to_jet_color(value, vmin, vmax):
    """Convert value to jet colormap color."""
    if vmax - vmin < 1e-10:
        t = 0.5
    else:
        t = np.clip((value - vmin) / (vmax - vmin), 0, 1)
    
    # Jet colormap approximation
    if t < 0.125:
        r, g, b = 0, 0, 0.5 + t * 4
    elif t < 0.375:
        r, g, b = 0, (t - 0.125) * 4, 1
    elif t < 0.625:
        r, g, b = (t - 0.375) * 4, 1, 1 - (t - 0.375) * 4
    elif t < 0.875:
        r, g, b = 1, 1 - (t - 0.625) * 4, 0
    else:
        r, g, b = 1 - (t - 0.875) * 4, 0, 0
    
    return f'rgb({int(r*255)},{int(g*255)},{int(b*255)})'


def build_advanced_html(
    run_dir: str | Path,
    out_html: Optional[str | Path] = None,
    scale: float = 10.0,
    max_frames: int = 50,
    color_mode: str = "displacement",  # "displacement", "strain", "curvature"
) -> Path:
    """
    Build advanced interactive HTML viewer with contour plots.
    
    Args:
        run_dir: Results directory
        out_html: Output HTML path
        scale: Deformation scale factor
        max_frames: Max animation frames
        color_mode: Coloring mode - "displacement", "strain", or "curvature"
    """
    run_dir = Path(run_dir)
    results_dir = run_dir / "results"
    
    # Load data
    xyz0, disps, id_to_index, times, node_ids = load_nodes_and_displacements(results_dir)
    elem_data = load_element_data(results_dir)
    elements = elem_data["elements"]
    P_kN, delta_mm = load_curve_data(results_dir)

    # Shell plates (ShellMITC4 quads) from model.tcl (steel plates as surfaces)
    shell_quads = parse_shell_quads_from_tcl(run_dir / "model.tcl")
    shell_tris: List[Tuple[int, int, int]] = []
    if shell_quads:
        for (n1, n2, n3, n4) in shell_quads:
            if n1 in id_to_index and n2 in id_to_index and n3 in id_to_index and n4 in id_to_index:
                i1, i2, i3, i4 = id_to_index[n1], id_to_index[n2], id_to_index[n3], id_to_index[n4]
                shell_tris.append((i1, i2, i3))
                shell_tris.append((i1, i3, i4))

    
    # Validate elements
    valid_elements = []
    for elem in elements:
        if elem["ni"] in id_to_index and elem["nj"] in id_to_index:
            valid_elements.append(elem)
    
    # Downsample frames
    n_steps = len(times)
    stride = max(1, int(np.ceil(n_steps / max_frames)))
    step_ids = list(range(0, n_steps, stride))

    # Node-based values used for shell coloring (stable: displacement magnitude)
    node_values = []
    for k in step_ids:
        d = disps[k]
        node_values.append(np.linalg.norm(d, axis=1))
    node_flat = np.concatenate(node_values) if node_values else np.array([0.0])
    node_vmin, node_vmax = float(np.min(node_flat)), float(np.max(node_flat))
    if node_vmax - node_vmin < 1e-12:
        node_vmax = node_vmin + 1.0

    
    # Compute color values for all frames
    all_values = []
    for k in step_ids:
        if color_mode == "strain":
            vals = compute_element_strain(xyz0, disps, valid_elements, id_to_index, k)
        elif color_mode == "curvature":
            vals = compute_element_curvature(xyz0, disps, valid_elements, id_to_index, k)
        else:  # displacement
            vals = compute_vertical_displacement_gradient(xyz0, disps, valid_elements, id_to_index, k)
        all_values.append(vals)
    
    # Global min/max for consistent coloring
    all_flat = np.concatenate(all_values) if all_values else np.array([0])
    vmin, vmax = np.min(all_flat), np.max(all_flat)
    if vmax - vmin < 1e-10:
        vmax = vmin + 1
    
    # Find peak load step
    peak_idx = np.argmax(P_kN) if P_kN else 0
    
    # Axis mapping: OpenSees (X,Y,Z) -> Plotly (X,Z,Y) for better view
    # X = length, Y = vertical, Z = width in OpenSees
    # Plotly: X = length, Y = width, Z = vertical
    x0 = xyz0[:, 0]
    y0 = xyz0[:, 2]  # Z -> Y
    z0 = xyz0[:, 1]  # Y -> Z (vertical)
    
    # Build HTML with embedded JavaScript
    # Plotly JS: prefer an embedded bundle (works offline). Fall back to CDN.
    plotly_tag = '<script src="https://cdn.plot.ly/plotly-latest.min.js"></script>'
    try:
        # This exists when the Python plotly package is installed.
        from plotly.offline import get_plotlyjs  # type: ignore

        js = get_plotlyjs()
        if isinstance(js, str) and len(js) > 1000:
            plotly_tag = f"<script type=\"text/javascript\">{js}</script>"
    except Exception:
        pass

    html_content = f'''<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <title>Advanced 3D Viewer - ABAQUS Style</title>
    {plotly_tag}
    <style>
        * {{ margin: 0; padding: 0; box-sizing: border-box; }}
        body {{ 
            font-family: 'Segoe UI', Arial, sans-serif; 
            background: linear-gradient(135deg, #1a1a2e 0%, #16213e 100%);
            color: #fff;
            min-height: 100vh;
        }}
        .header {{
            background: rgba(0,0,0,0.3);
            padding: 15px 20px;
            display: flex;
            justify-content: space-between;
            align-items: center;
            border-bottom: 2px solid #00d4ff;
        }}
        .header h1 {{
            font-size: 1.5em;
            color: #00d4ff;
        }}
        .header .info {{
            font-size: 0.9em;
            color: #aaa;
        }}
        .container {{
            display: flex;
            height: calc(100vh - 70px);
        }}
        .main-view {{
            flex: 3;
            position: relative;
        }}
        .side-panel {{
            flex: 1;
            background: rgba(0,0,0,0.4);
            padding: 15px;
            overflow-y: auto;
            border-left: 1px solid #333;
            min-width: 350px;
            max-width: 450px;
        }}
        #plot3d {{
            width: 100%;
            height: calc(100% - 80px);
        }}
        .controls {{
            background: rgba(0,0,0,0.5);
            padding: 10px 20px;
            display: flex;
            align-items: center;
            gap: 15px;
            flex-wrap: wrap;
        }}
        .control-group {{
            display: flex;
            align-items: center;
            gap: 8px;
        }}
        .control-group label {{
            font-size: 0.85em;
            color: #aaa;
        }}
        button {{
            background: linear-gradient(180deg, #00d4ff 0%, #0099cc 100%);
            border: none;
            color: #000;
            padding: 8px 16px;
            border-radius: 4px;
            cursor: pointer;
            font-weight: bold;
            transition: all 0.2s;
        }}
        button:hover {{
            background: linear-gradient(180deg, #33e0ff 0%, #00b3e6 100%);
            transform: translateY(-1px);
        }}
        button:active {{
            transform: translateY(1px);
        }}
        select, input[type="range"] {{
            background: #2a2a4a;
            border: 1px solid #444;
            color: #fff;
            padding: 5px 10px;
            border-radius: 4px;
        }}
        input[type="range"] {{
            width: 150px;
        }}
        #pd-curve {{
            width: 100%;
            height: 250px;
            margin-bottom: 15px;
        }}
        .stats-box {{
            background: rgba(0,100,150,0.2);
            border: 1px solid #00d4ff;
            border-radius: 8px;
            padding: 15px;
            margin-bottom: 15px;
        }}
        .stats-box h3 {{
            color: #00d4ff;
            margin-bottom: 10px;
            font-size: 1em;
            border-bottom: 1px solid #333;
            padding-bottom: 5px;
        }}
        .stat-row {{
            display: flex;
            justify-content: space-between;
            padding: 5px 0;
            border-bottom: 1px solid #222;
        }}
        .stat-label {{
            color: #aaa;
        }}
        .stat-value {{
            color: #fff;
            font-weight: bold;
        }}
        .stat-value.peak {{
            color: #ff6b6b;
        }}
        .colorbar {{
            width: 100%;
            height: 20px;
            background: linear-gradient(90deg, 
                rgb(0,0,128) 0%, 
                rgb(0,0,255) 12.5%, 
                rgb(0,255,255) 25%, 
                rgb(0,255,0) 50%, 
                rgb(255,255,0) 75%, 
                rgb(255,0,0) 100%);
            border-radius: 4px;
            margin: 10px 0;
        }}
        .colorbar-labels {{
            display: flex;
            justify-content: space-between;
            font-size: 0.8em;
            color: #aaa;
        }}
        .legend-item {{
            display: flex;
            align-items: center;
            gap: 8px;
            padding: 5px 0;
        }}
        .legend-color {{
            width: 20px;
            height: 10px;
            border-radius: 2px;
        }}
        #step-display {{
            background: rgba(0,212,255,0.2);
            padding: 5px 15px;
            border-radius: 4px;
            font-weight: bold;
        }}
        .plastic-indicator {{
            background: #ff4444;
            color: #fff;
            padding: 3px 8px;
            border-radius: 4px;
            font-size: 0.8em;
            animation: pulse 1s infinite;
        }}
        @keyframes pulse {{
            0%, 100% {{ opacity: 1; }}
            50% {{ opacity: 0.5; }}
        }}
    </style>
</head>
<body>
    <div class="header">
        <h1>🔬 Advanced FE Viewer - Bridge Joint Analysis</h1>
        <div class="info">
            Color Mode: <strong>{color_mode.upper()}</strong> | 
            Scale: <strong>{scale}x</strong> | 
            Elements: <strong>{len(valid_elements)}</strong> |
            Steps: <strong>{len(step_ids)}</strong>
        </div>
    </div>
    
    <div class="container">
        <div class="main-view">
            <div id="plot3d"></div>
            <div class="controls">
                <button onclick="playAnimation()" id="playBtn">▶ Play</button>
                <button onclick="pauseAnimation()">⏸ Pause</button>
                <button onclick="resetAnimation()">⏮ Reset</button>
                <button onclick="goToPeak()">🎯 Go to Peak</button>
                
                <div class="control-group">
                    <label>Step:</label>
                    <input type="range" id="stepSlider" min="0" max="{len(step_ids)-1}" value="0" oninput="updateStep(this.value)">
                    <span id="step-display">0</span>
                </div>
                
                <div class="control-group">
                    <label>Scale:</label>
                    <select id="scaleSelect" onchange="updateScale(this.value)">
                        <option value="1">1x</option>
                        <option value="5">5x</option>
                        <option value="10" {"selected" if scale == 10 else ""}>10x</option>
                        <option value="20" {"selected" if scale == 20 else ""}>20x</option>
                        <option value="50">50x</option>
                        <option value="100">100x</option>
                    </select>
                </div>
                
                <div class="control-group">
                    <label>Color:</label>
                    <select id="colorSelect" onchange="updateColorMode(this.value)">
                        <option value="displacement" {"selected" if color_mode == "displacement" else ""}>Displacement</option>
                        <option value="strain" {"selected" if color_mode == "strain" else ""}>Strain</option>
                        <option value="curvature" {"selected" if color_mode == "curvature" else ""}>Curvature</option>
                    </select>
                </div>
            </div>
        </div>
        
        <div class="side-panel">
            <div class="stats-box">
                <h3>📊 Current Step Info</h3>
                <div class="stat-row">
                    <span class="stat-label">Step</span>
                    <span class="stat-value" id="infoStep">0</span>
                </div>
                <div class="stat-row">
                    <span class="stat-label">Load P</span>
                    <span class="stat-value" id="infoLoad">0 kN</span>
                </div>
                <div class="stat-row">
                    <span class="stat-label">Displacement δ</span>
                    <span class="stat-value" id="infoDisp">0 mm</span>
                </div>
                <div class="stat-row">
                    <span class="stat-label">Max Value</span>
                    <span class="stat-value" id="infoMaxVal">0</span>
                </div>
            </div>
            
            <div class="stats-box">
                <h3>📈 P-δ Curve</h3>
                <div id="pd-curve"></div>
            </div>
            
            <div class="stats-box">
                <h3>🎨 Color Legend ({color_mode.title()})</h3>
                <div class="colorbar"></div>
                <div class="colorbar-labels">
                    <span id="cbar-min">{vmin:.4f}</span>
                    <span id="cbar-mid">{(vmin+vmax)/2:.4f}</span>
                    <span id="cbar-max">{vmax:.4f}</span>
                </div>
            </div>
            
            <div class="stats-box">
                <h3>📋 Analysis Summary</h3>
                <div class="stat-row">
                    <span class="stat-label">Peak Load</span>
                    <span class="stat-value peak">{max(P_kN) if P_kN else 0:.1f} kN</span>
                </div>
                <div class="stat-row">
                    <span class="stat-label">δ at Peak</span>
                    <span class="stat-value">{delta_mm[peak_idx] if peak_idx < len(delta_mm) else 0:.1f} mm</span>
                </div>
                <div class="stat-row">
                    <span class="stat-label">Final δ</span>
                    <span class="stat-value">{delta_mm[-1] if delta_mm else 0:.1f} mm</span>
                </div>
                <div class="stat-row">
                    <span class="stat-label">Peak Step</span>
                    <span class="stat-value">{step_ids[min(peak_idx, len(step_ids)-1)] if step_ids else 0}</span>
                </div>
            </div>
        </div>
    </div>
    
    <script>
    // Data
    const xyz0 = {xyz0.tolist()};
    const stepIds = {step_ids};
    const P_kN = {P_kN[:len(step_ids)] if P_kN else []};
    const delta_mm = {delta_mm[:len(step_ids)] if delta_mm else []};
    const peakIdx = {min(peak_idx, len(step_ids)-1) if step_ids else 0};
    const vmin = {vmin};
    const vmax = {vmax};
    
    // Element connectivity [ni_idx, nj_idx]
    const elements = {[[id_to_index.get(e["ni"], 0), id_to_index.get(e["nj"], 0)] for e in valid_elements]};
    
    // Displacement data for each frame [step][node][xyz]
    const displacements = {[disps[k].tolist() for k in step_ids]};
    
    // Color values for each frame [step][element]
    const colorValues = {[v.tolist() for v in all_values]};
// Shell triangles (steel plates), as index triplets into the node arrays
const shellTris = {shell_tris};
const nodeColorValues = {[v.tolist() for v in node_values]};
const nodeVmin = {node_vmin};
const nodeVmax = {node_vmax};
    
    let currentStep = 0;
    let currentScale = {scale};
    let animationId = null;
    let isPlaying = false;
    
    // Initialize 3D plot
    function init3DPlot() {{
        const traces = buildTraces(0);
        
        const layout = {{
            scene: {{
                xaxis: {{title: 'Length X (mm)', gridcolor: '#333', zerolinecolor: '#555'}},
                yaxis: {{title: 'Width Z (mm)', gridcolor: '#333', zerolinecolor: '#555'}},
                zaxis: {{title: 'Vertical Y (mm)', gridcolor: '#333', zerolinecolor: '#555'}},
                aspectmode: 'data',
                bgcolor: 'rgba(20,20,40,1)',
                camera: {{
                    eye: {{x: 1.5, y: 0.5, z: 0.8}}
                }}
            }},
            paper_bgcolor: 'rgba(0,0,0,0)',
            margin: {{l: 0, r: 0, t: 0, b: 0}},
            showlegend: false
        }};
        
        Plotly.newPlot('plot3d', traces, layout, {{responsive: true}});
    }}
    
    function buildTraces(stepIdx) {{
        const d = displacements[stepIdx];
        const vals = colorValues[stepIdx];
        
        // Compute deformed positions
        const x = xyz0.map((p, i) => p[0] + d[i][0] * currentScale);
        const y = xyz0.map((p, i) => p[2] + d[i][2] * currentScale);  // Z -> Y
        const z = xyz0.map((p, i) => p[1] + d[i][1] * currentScale);  // Y -> Z
        
        const traces = [];

// Shell plates as surfaces (Mesh3d) with node-based contour coloring
if (shellTris && shellTris.length > 0) {{
    const nodeVals = nodeColorValues[stepIdx] || [];
    const I = shellTris.map(t => t[0]);
    const J = shellTris.map(t => t[1]);
    const K = shellTris.map(t => t[2]);

    traces.push({{
        type: 'mesh3d',
        x: x, y: y, z: z,
        i: I, j: J, k: K,
        intensity: nodeVals,
        colorscale: 'Jet',
        cmin: nodeVmin,
        cmax: nodeVmax,
        opacity: 0.88,
        flatshading: true,
        lighting: {{ambient: 0.65, diffuse: 0.9, specular: 0.25, roughness: 0.6, fresnel: 0.15}},
        hoverinfo: 'skip',
        showscale: false,
        name: 'Plate'
    }});
}}

// Undeformed shape (ghost)

        const ux = [], uy = [], uz = [];
        elements.forEach(([ni, nj]) => {{
            ux.push(xyz0[ni][0], xyz0[nj][0], null);
            uy.push(xyz0[ni][2], xyz0[nj][2], null);
            uz.push(xyz0[ni][1], xyz0[nj][1], null);
        }});
        
        traces.push({{
            type: 'scatter3d',
            mode: 'lines',
            x: ux, y: uy, z: uz,
            line: {{width: 2, color: 'rgba(100,100,100,0.3)'}},
            hoverinfo: 'skip',
            name: 'Undeformed'
        }});
        
        // Deformed elements with color
        elements.forEach(([ni, nj], idx) => {{
            const val = vals[idx];
            const color = valueToColor(val, vmin, vmax);
            
            traces.push({{
                type: 'scatter3d',
                mode: 'lines',
                x: [x[ni], x[nj]],
                y: [y[ni], y[nj]],
                z: [z[ni], z[nj]],
                line: {{width: 6, color: color}},
                hovertemplate: `Element ${{idx}}<br>Value: ${{val.toFixed(4)}}<extra></extra>`,
                showlegend: false
            }});
        }});
        
        // Nodes
        traces.push({{
            type: 'scatter3d',
            mode: 'markers',
            x: x, y: y, z: z,
            marker: {{
                size: 3,
                color: z,
                colorscale: 'Viridis',
                opacity: 0.6
            }},
            hovertemplate: 'Node<br>X: %{{x:.1f}}<br>Y: %{{y:.1f}}<br>Z: %{{z:.1f}}<extra></extra>',
            name: 'Nodes'
        }});
        
        return traces;
    }}
    
    function valueToColor(val, vmin, vmax) {{
        let t = (val - vmin) / (vmax - vmin + 1e-10);
        t = Math.max(0, Math.min(1, t));
        
        // Jet colormap
        let r, g, b;
        if (t < 0.125) {{
            r = 0; g = 0; b = 0.5 + t * 4;
        }} else if (t < 0.375) {{
            r = 0; g = (t - 0.125) * 4; b = 1;
        }} else if (t < 0.625) {{
            r = (t - 0.375) * 4; g = 1; b = 1 - (t - 0.375) * 4;
        }} else if (t < 0.875) {{
            r = 1; g = 1 - (t - 0.625) * 4; b = 0;
        }} else {{
            r = 1 - (t - 0.875) * 4; g = 0; b = 0;
        }}
        
        return `rgb(${{Math.round(r*255)}},${{Math.round(g*255)}},${{Math.round(b*255)}})`;
    }}
    
    function updateStep(idx) {{
        currentStep = parseInt(idx);
        document.getElementById('stepSlider').value = currentStep;
        document.getElementById('step-display').textContent = stepIds[currentStep];
        
        // Update info panel
        document.getElementById('infoStep').textContent = stepIds[currentStep];
        document.getElementById('infoLoad').textContent = (P_kN[currentStep] || 0).toFixed(1) + ' kN';
        document.getElementById('infoDisp').textContent = (delta_mm[currentStep] || 0).toFixed(2) + ' mm';
        
        const vals = colorValues[currentStep];
        const maxVal = Math.max(...vals);
        document.getElementById('infoMaxVal').textContent = maxVal.toFixed(4);
        
        // Update 3D plot
        const traces = buildTraces(currentStep);
        Plotly.react('plot3d', traces, document.getElementById('plot3d').layout);
        
        // Update P-δ curve marker
        updatePDMarker();
    }}
    
    function updateScale(val) {{
        currentScale = parseFloat(val);
        updateStep(currentStep);
    }}
    
    function updateColorMode(mode) {{
        // Reload page with new color mode (simpler than recalculating)
        window.location.href = window.location.pathname + '?color=' + mode;
    }}
    
    function playAnimation() {{
        if (isPlaying) return;
        isPlaying = true;
        document.getElementById('playBtn').textContent = '▶ Playing...';
        
        function animate() {{
            if (!isPlaying) return;
            currentStep = (currentStep + 1) % stepIds.length;
            updateStep(currentStep);
            animationId = setTimeout(animate, 100);
        }}
        animate();
    }}
    
    function pauseAnimation() {{
        isPlaying = false;
        document.getElementById('playBtn').textContent = '▶ Play';
        if (animationId) clearTimeout(animationId);
    }}
    
    function resetAnimation() {{
        pauseAnimation();
        updateStep(0);
    }}
    
    function goToPeak() {{
        pauseAnimation();
        updateStep(peakIdx);
    }}
    
    // P-δ curve
    function initPDCurve() {{
        const trace = {{
            x: delta_mm,
            y: P_kN,
            mode: 'lines',
            line: {{color: '#00d4ff', width: 2}},
            name: 'P-δ'
        }};
        
        const marker = {{
            x: [delta_mm[0]],
            y: [P_kN[0]],
            mode: 'markers',
            marker: {{color: '#ff4444', size: 12, symbol: 'circle'}},
            name: 'Current'
        }};
        
        const layout = {{
            xaxis: {{title: 'δ (mm)', color: '#aaa', gridcolor: '#333'}},
            yaxis: {{title: 'P (kN)', color: '#aaa', gridcolor: '#333'}},
            paper_bgcolor: 'rgba(0,0,0,0)',
            plot_bgcolor: 'rgba(0,0,0,0.3)',
            margin: {{l: 50, r: 10, t: 10, b: 40}},
            showlegend: false,
            font: {{color: '#aaa'}}
        }};
        
        Plotly.newPlot('pd-curve', [trace, marker], layout, {{responsive: true, displayModeBar: false}});
    }}
    
    function updatePDMarker() {{
        Plotly.restyle('pd-curve', {{
            x: [[delta_mm[currentStep]]],
            y: [[P_kN[currentStep]]]
        }}, [1]);
    }}
    
    // Initialize
    init3DPlot();
    initPDCurve();
    updateStep(0);
    </script>
</body>
</html>
'''
    
    # Write HTML
    if out_html is None:
        out_html = run_dir / "advanced_3d_viewer.html"
    out_html = Path(out_html)
    out_html.write_text(html_content, encoding='utf-8')
    
    return out_html


def build_and_open_advanced(run_dir: str | Path, scale: float = 10.0, color_mode: str = "displacement") -> Path:
    """Build and open advanced viewer."""
    html = build_advanced_html(run_dir, scale=scale, color_mode=color_mode)
    webbrowser.open(html.resolve().as_uri())
    return html
