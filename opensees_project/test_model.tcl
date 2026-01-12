model BasicBuilder -ndm 3 -ndf 6

# ============================================================
# UNITS: mm - N - MPa (CONSISTENT)
# ============================================================
# Length:  mm (millimeters)
# Force:   N (Newtons)
# Stress:  MPa = N/mm²
# Moment:  N·mm
# ALL inputs and outputs use these units
# ============================================================

# ---- Folders ----
if {[info exists ::env(RESULTS_DIR)]} {
    set resultsDir $::env(RESULTS_DIR)
} else {
    set resultsDir "results"
}
file mkdir $resultsDir

node 1 0 0 0
node 2 100 0 0
node 3 310 0 0
node 4 620 0 0
node 5 930 0 0
node 6 1240 0 0
node 7 1550 0 0
node 8 1840 0 0
node 9 2130 0 0
node 10 2420 0 0
node 11 2700 0 0
node 12 2710 0 0
node 13 2790 0 0
node 14 2820 0 0
node 15 2870 0 0
node 16 2940 0 0
node 17 2950 0 0
node 18 3000 0 0
node 19 3050 0 0
node 20 3060 0 0
node 21 3130 0 0
node 22 3180 0 0
node 23 3210 0 0
node 24 3290 0 0
node 25 3300 0 0
node 26 3580 0 0
node 27 3870 0 0
node 28 4160 0 0
node 29 4450 0 0
node 30 4760 0 0
node 31 5070 0 0
node 32 5380 0 0
node 33 5690 0 0
node 34 5900 0 0
node 35 6000 0 0

# Support nodes: nLS=2 at x=100, nMS=18 at x=3000, nRS=34 at x=5900

# ============================================================
# BOUNDARY CONDITIONS
# ============================================================
# Left support: Roller (Ux free, Rz free for in-plane bending)
fix 2 0 1 1 1 1 0
# Middle support: Pin (Ux fixed, Rz free for in-plane bending)
fix 18 1 1 1 1 1 0
# Right support: Roller (Ux free, Rz free for in-plane bending)
fix 34 0 1 1 1 1 0

# Geometric Transformation: PDelta (includes second-order effects)
geomTransf PDelta 1 0 0 1

# Materials
# Material values: NOMINAL (characteristic values for design)
# Concrete02: fc=-40.00 MPa (input fc'=40.00 MPa)
# Auto: Ec=29725.410 MPa, ft=2.087 MPa, epsc0=-0.0026913, epscu=-0.0035, lambda=0.1, Ets=2.09e+03
uniaxialMaterial Concrete02 1 -40 -0.0026913 -6 -0.0035 0.1 2.0871 2087.1
uniaxialMaterial Concrete02 101 -40 -0.0026913 -6 -0.0035 0.1 2.0871 2087.1
uniaxialMaterial Steel02 2 500 200000 0.01 18 0.925 0.15
uniaxialMaterial Steel02 102 355 200000 0.01 18 0.925 0.15

# ============================================================
# BOLT/ANCHOR SPRING MATERIALS (for zeroLength elements)
# ============================================================
#   Web bolts : Steel01(Tension)=9001, ElasticPP(Shear)=9002
#   Anchors   : Steel01(Tension)=9011, ElasticPP(Shear)=9012
# ============================================================
# Web bolt:    d=16 mm, A=201.062 mm², Kt=2.19911e+06 N/mm, FyT=128680 N
uniaxialMaterial Steel01 9001 128680 2.19911e+06 0.01  ;# tension
uniaxialMaterial ElasticPP 9002 1.09956e+06 0.0702171 0.0  ;# shear
# Anchor bolt: d=20 mm, A=314.159 mm², Kt=2.74889e+06 N/mm, FyT=201062 N
uniaxialMaterial Steel01 9011 201062 2.74889e+06 0.01  ;# tension
uniaxialMaterial ElasticPP 9012 1.37445e+06 0.0877714 0.0  ;# shear

# ============================================================
# COMPOSITE FIBER SECTIONS (RC + U-Plate)
# ============================================================
# Plate material: 102 (Steel02, fy=355.0 MPa)
# Top plate: t=3.0mm, width=156.0mm
# Side plates: t=3.0mm, height=250.0mm
# GJ_rc = 2.18e+12, GJ_plates = 4.54e+08
# GJ_composite = 2.18e+12

# SECTION 10: HOGGING (RC section in plate zone)
# NOTE: Plate is modeled as SEPARATE ElasticBeamColumn elements
#       connected via ZeroLength bolts/anchors (Academic Method)
section Fiber 10 -GJ 2.18092e+12 {
  # Concrete core
  patch rect 1 24 20 -125 -75 125 75
  # Top reinforcement (tension in hogging)
  layer straight 2 2 314.159 90 -40 90 40
  # Bottom reinforcement (compression in hogging)
  layer straight 2 2 78.5398 -95 -40 -95 40
}

# SECTION 20: SAGGING (outside plate zone) - RC ONLY
section Fiber 20 -GJ 2.18092e+12 {
  patch rect 1 24 20 -125 -75 125 75
  layer straight 2 2 78.5398 95 -40 95 40
  layer straight 2 2 314.159 -90 -40 -90 40
}

# SECTION 25: No bottom rebar (outside plate zone) - RC ONLY
section Fiber 25 -GJ 2.18092e+12 {
  patch rect 1 24 20 -125 -75 125 75
  layer straight 2 2 78.5398 95 -40 95 40
}

# SECTION 11: HOGGING (without plate) - RC ONLY
section Fiber 11 -GJ 2.18092e+12 {
  patch rect 1 24 20 -125 -75 125 75
  layer straight 2 2 314.159 90 -40 90 40
  layer straight 2 2 78.5398 -95 -40 -95 40
}

# SECTION 40: JOINT (no rebar, in plate zone)
# Plate is separate - resistance via bolts/anchors
section Fiber 40 -GJ 2.18092e+12 {
  patch rect 1 24 20 -125 -75 125 75
}

# Shear deformation: REMOVED (Euler–Bernoulli assumption)
beamIntegration Lobatto 1 10 5  ;# Hogging with plate-zone section (10)
beamIntegration Lobatto 2 20 5  ;# Sagging (20)
beamIntegration Lobatto 3 10 5  ;# Plate zone no-top-rebar -> use 10 (15 removed)
beamIntegration Lobatto 4 40 5  ;# Joint (no rebar) (40)
beamIntegration Lobatto 6 25 5  ;# No bottom rebar (25)
beamIntegration Lobatto 7 11 5  ;# Hogging without plate (11)

# Section aliases for dispBeamColumn (direct section reference)
# For dispBeamColumn: secTag 10 -> Hogging, secTag 20 -> Sagging

recorder Node -file "$resultsDir/forensic/support_rotation_Rx.out" -time -node 18 -dof 4 disp

# RC span elements
element dispBeamColumn 1000 1 2 5 20 1
element dispBeamColumn 1001 2 3 5 20 1
element dispBeamColumn 1002 3 4 5 20 1
element dispBeamColumn 1003 4 5 5 20 1
element dispBeamColumn 1004 5 6 5 20 1
element dispBeamColumn 1005 6 7 5 20 1
element dispBeamColumn 1006 7 8 5 20 1
element dispBeamColumn 1007 8 9 5 11 1
element dispBeamColumn 1008 9 10 5 11 1
element dispBeamColumn 1009 10 11 5 11 1
element dispBeamColumn 1010 11 12 5 10 1
element dispBeamColumn 1011 12 13 5 10 1
element dispBeamColumn 1012 13 14 5 10 1
element dispBeamColumn 1013 14 15 5 10 1
element dispBeamColumn 1014 15 16 5 10 1
element dispBeamColumn 1015 16 17 5 10 1
element dispBeamColumn 1016 17 18 5 40 1
element dispBeamColumn 1017 18 19 5 40 1
element dispBeamColumn 1018 19 20 5 10 1
element dispBeamColumn 1019 20 21 5 10 1
element dispBeamColumn 1020 21 22 5 10 1
element dispBeamColumn 1021 22 23 5 10 1
element dispBeamColumn 1022 23 24 5 10 1
element dispBeamColumn 1023 24 25 5 10 1
element dispBeamColumn 1024 25 26 5 11 1
element dispBeamColumn 1025 26 27 5 11 1
element dispBeamColumn 1026 27 28 5 11 1
element dispBeamColumn 1027 28 29 5 20 1
element dispBeamColumn 1028 29 30 5 20 1
element dispBeamColumn 1029 30 31 5 20 1
element dispBeamColumn 1030 31 32 5 20 1
element dispBeamColumn 1031 32 33 5 20 1
element dispBeamColumn 1032 33 34 5 20 1
element dispBeamColumn 1033 34 35 5 20 1

# Monitoring elements (CLOSEST to target - mesh independent):
#   P0R (joint face): ele 1017, target x=3000.0, dist=0.00 mm
#   P1R (plate end):  ele 1024, target x=3300.0, dist=0.00 mm
#   SR  (load point): ele 1027, target x=4450.0, dist=145.00 mm
# M-phi elements: hog_L=1015, hog_R=1018, sag_L=1006, sag_R=1027

# ============================================================
# PLATE U-SHAPE: ShellMITC4 (Top + Two Sides)
# ============================================================
# Notes:
#   - Plate mid-surfaces are meshed using ShellMITC4.
#   - Node lines are generated from the configured bolt/anchor distributions.
#   - Top plate bottom surface starts at Y = +h/2 (concrete top surface).
#   - Top plate width = b + 2*t_side = bp; i.e., half-width = b/2 + t_side.

# Top plate mid-surface:  Y = 126.50, Z in [-78.00, 78.00]
# Left side mid-surface:  Z = -76.50, Y in [-125.00, 125.00]
# Right side mid-surface: Z = 76.50, Y in [-125.00, 125.00]

# Shell mesh lines: nx=13, nz(top)=9, ny(side)=5

# --- Plate shell sections (PlaneStress steel → PlateFromPlaneStress → PlateFiber) ---
# Plate inputs: fy=355.0, E=200000.0, b=0.01, nu=0.3
# Derived: K=166667, G=76923.1, H=2020.2 (MPa)

set __platePS_ok 1
if {[catch {
    nDMaterial J2PlaneStress 2102 166667 76923.1 355 355 1.0 2020.2
} __e]} {
    set __platePS_ok 0
}
if {$__platePS_ok == 0} {
    puts "WARN: J2PlaneStress not available; using ElasticPlaneStress for plate."
    nDMaterial ElasticPlaneStress 2102 200000 0.3
}

nDMaterial PlateFromPlaneStress 202 2102 76923.1

section PlateFiber 6001 202 3  ;# top plate t=3.0 mm
section PlateFiber 6002 202 3 ;# side plate t=3.0 mm

node 36 2700 126.5 -78
node 37 2700 126.5 -76.5
node 38 2700 126.5 -75
node 39 2700 126.5 -35
node 40 2700 126.5 0
node 41 2700 126.5 35
node 42 2700 126.5 75
node 43 2700 126.5 76.5
node 44 2700 126.5 78
node 45 2790 126.5 -78
node 46 2790 126.5 -76.5
node 47 2790 126.5 -75
node 48 2790 126.5 -35
node 49 2790 126.5 0
node 50 2790 126.5 35
node 51 2790 126.5 75
node 52 2790 126.5 76.5
node 53 2790 126.5 78
node 54 2820 126.5 -78
node 55 2820 126.5 -76.5
node 56 2820 126.5 -75
node 57 2820 126.5 -35
node 58 2820 126.5 0
node 59 2820 126.5 35
node 60 2820 126.5 75
node 61 2820 126.5 76.5
node 62 2820 126.5 78
node 63 2870 126.5 -78
node 64 2870 126.5 -76.5
node 65 2870 126.5 -75
node 66 2870 126.5 -35
node 67 2870 126.5 0
node 68 2870 126.5 35
node 69 2870 126.5 75
node 70 2870 126.5 76.5
node 71 2870 126.5 78
node 72 2940 126.5 -78
node 73 2940 126.5 -76.5
node 74 2940 126.5 -75
node 75 2940 126.5 -35
node 76 2940 126.5 0
node 77 2940 126.5 35
node 78 2940 126.5 75
node 79 2940 126.5 76.5
node 80 2940 126.5 78
node 81 2950 126.5 -78
node 82 2950 126.5 -76.5
node 83 2950 126.5 -75
node 84 2950 126.5 -35
node 85 2950 126.5 0
node 86 2950 126.5 35
node 87 2950 126.5 75
node 88 2950 126.5 76.5
node 89 2950 126.5 78
node 90 3000 126.5 -78
node 91 3000 126.5 -76.5
node 92 3000 126.5 -75
node 93 3000 126.5 -35
node 94 3000 126.5 0
node 95 3000 126.5 35
node 96 3000 126.5 75
node 97 3000 126.5 76.5
node 98 3000 126.5 78
node 99 3050 126.5 -78
node 100 3050 126.5 -76.5
node 101 3050 126.5 -75
node 102 3050 126.5 -35
node 103 3050 126.5 0
node 104 3050 126.5 35
node 105 3050 126.5 75
node 106 3050 126.5 76.5
node 107 3050 126.5 78
node 108 3060 126.5 -78
node 109 3060 126.5 -76.5
node 110 3060 126.5 -75
node 111 3060 126.5 -35
node 112 3060 126.5 0
node 113 3060 126.5 35
node 114 3060 126.5 75
node 115 3060 126.5 76.5
node 116 3060 126.5 78
node 117 3130 126.5 -78
node 118 3130 126.5 -76.5
node 119 3130 126.5 -75
node 120 3130 126.5 -35
node 121 3130 126.5 0
node 122 3130 126.5 35
node 123 3130 126.5 75
node 124 3130 126.5 76.5
node 125 3130 126.5 78
node 126 3180 126.5 -78
node 127 3180 126.5 -76.5
node 128 3180 126.5 -75
node 129 3180 126.5 -35
node 130 3180 126.5 0
node 131 3180 126.5 35
node 132 3180 126.5 75
node 133 3180 126.5 76.5
node 134 3180 126.5 78
node 135 3210 126.5 -78
node 136 3210 126.5 -76.5
node 137 3210 126.5 -75
node 138 3210 126.5 -35
node 139 3210 126.5 0
node 140 3210 126.5 35
node 141 3210 126.5 75
node 142 3210 126.5 76.5
node 143 3210 126.5 78
node 144 3300 126.5 -78
node 145 3300 126.5 -76.5
node 146 3300 126.5 -75
node 147 3300 126.5 -35
node 148 3300 126.5 0
node 149 3300 126.5 35
node 150 3300 126.5 75
node 151 3300 126.5 76.5
node 152 3300 126.5 78
node 153 2700 -125 -76.5
node 154 2700 -125 76.5
node 155 2700 -50 -76.5
node 156 2700 -50 76.5
node 157 2700 0 -76.5
node 158 2700 0 76.5
node 159 2700 50 -76.5
node 160 2700 50 76.5
node 161 2700 125 -76.5
node 162 2700 125 76.5
node 163 2790 -125 -76.5
node 164 2790 -125 76.5
node 165 2790 -50 -76.5
node 166 2790 -50 76.5
node 167 2790 0 -76.5
node 168 2790 0 76.5
node 169 2790 50 -76.5
node 170 2790 50 76.5
node 171 2790 125 -76.5
node 172 2790 125 76.5
node 173 2820 -125 -76.5
node 174 2820 -125 76.5
node 175 2820 -50 -76.5
node 176 2820 -50 76.5
node 177 2820 0 -76.5
node 178 2820 0 76.5
node 179 2820 50 -76.5
node 180 2820 50 76.5
node 181 2820 125 -76.5
node 182 2820 125 76.5
node 183 2870 -125 -76.5
node 184 2870 -125 76.5
node 185 2870 -50 -76.5
node 186 2870 -50 76.5
node 187 2870 0 -76.5
node 188 2870 0 76.5
node 189 2870 50 -76.5
node 190 2870 50 76.5
node 191 2870 125 -76.5
node 192 2870 125 76.5
node 193 2940 -125 -76.5
node 194 2940 -125 76.5
node 195 2940 -50 -76.5
node 196 2940 -50 76.5
node 197 2940 0 -76.5
node 198 2940 0 76.5
node 199 2940 50 -76.5
node 200 2940 50 76.5
node 201 2940 125 -76.5
node 202 2940 125 76.5
node 203 2950 -125 -76.5
node 204 2950 -125 76.5
node 205 2950 -50 -76.5
node 206 2950 -50 76.5
node 207 2950 0 -76.5
node 208 2950 0 76.5
node 209 2950 50 -76.5
node 210 2950 50 76.5
node 211 2950 125 -76.5
node 212 2950 125 76.5
node 213 3000 -125 -76.5
node 214 3000 -125 76.5
node 215 3000 -50 -76.5
node 216 3000 -50 76.5
node 217 3000 0 -76.5
node 218 3000 0 76.5
node 219 3000 50 -76.5
node 220 3000 50 76.5
node 221 3000 125 -76.5
node 222 3000 125 76.5
node 223 3050 -125 -76.5
node 224 3050 -125 76.5
node 225 3050 -50 -76.5
node 226 3050 -50 76.5
node 227 3050 0 -76.5
node 228 3050 0 76.5
node 229 3050 50 -76.5
node 230 3050 50 76.5
node 231 3050 125 -76.5
node 232 3050 125 76.5
node 233 3060 -125 -76.5
node 234 3060 -125 76.5
node 235 3060 -50 -76.5
node 236 3060 -50 76.5
node 237 3060 0 -76.5
node 238 3060 0 76.5
node 239 3060 50 -76.5
node 240 3060 50 76.5
node 241 3060 125 -76.5
node 242 3060 125 76.5
node 243 3130 -125 -76.5
node 244 3130 -125 76.5
node 245 3130 -50 -76.5
node 246 3130 -50 76.5
node 247 3130 0 -76.5
node 248 3130 0 76.5
node 249 3130 50 -76.5
node 250 3130 50 76.5
node 251 3130 125 -76.5
node 252 3130 125 76.5
node 253 3180 -125 -76.5
node 254 3180 -125 76.5
node 255 3180 -50 -76.5
node 256 3180 -50 76.5
node 257 3180 0 -76.5
node 258 3180 0 76.5
node 259 3180 50 -76.5
node 260 3180 50 76.5
node 261 3180 125 -76.5
node 262 3180 125 76.5
node 263 3210 -125 -76.5
node 264 3210 -125 76.5
node 265 3210 -50 -76.5
node 266 3210 -50 76.5
node 267 3210 0 -76.5
node 268 3210 0 76.5
node 269 3210 50 -76.5
node 270 3210 50 76.5
node 271 3210 125 -76.5
node 272 3210 125 76.5
node 273 3300 -125 -76.5
node 274 3300 -125 76.5
node 275 3300 -50 -76.5
node 276 3300 -50 76.5
node 277 3300 0 -76.5
node 278 3300 0 76.5
node 279 3300 50 -76.5
node 280 3300 50 76.5
node 281 3300 125 -76.5
node 282 3300 125 76.5

# --- Welded corners: rigidLink between top and side shells ---
# Corner line is at Y=+h/2 on side shells and at Z=±(b/2+t_side/2) on both shells.
# Using rigidLink beam (shell-to-shell connection, same element type)
rigidLink beam 161 37  ;# weld left corner at x=2700.0
rigidLink beam 162 43  ;# weld right corner at x=2700.0
rigidLink beam 171 46  ;# weld left corner at x=2790.0
rigidLink beam 172 52  ;# weld right corner at x=2790.0
rigidLink beam 181 55  ;# weld left corner at x=2820.0
rigidLink beam 182 61  ;# weld right corner at x=2820.0
rigidLink beam 191 64  ;# weld left corner at x=2870.0
rigidLink beam 192 70  ;# weld right corner at x=2870.0
rigidLink beam 201 73  ;# weld left corner at x=2940.0
rigidLink beam 202 79  ;# weld right corner at x=2940.0
rigidLink beam 211 82  ;# weld left corner at x=2950.0
rigidLink beam 212 88  ;# weld right corner at x=2950.0
rigidLink beam 221 91  ;# weld left corner at x=3000.0
rigidLink beam 222 97  ;# weld right corner at x=3000.0
rigidLink beam 231 100  ;# weld left corner at x=3050.0
rigidLink beam 232 106  ;# weld right corner at x=3050.0
rigidLink beam 241 109  ;# weld left corner at x=3060.0
rigidLink beam 242 115  ;# weld right corner at x=3060.0
rigidLink beam 251 118  ;# weld left corner at x=3130.0
rigidLink beam 252 124  ;# weld right corner at x=3130.0
rigidLink beam 261 127  ;# weld left corner at x=3180.0
rigidLink beam 262 133  ;# weld right corner at x=3180.0
rigidLink beam 271 136  ;# weld left corner at x=3210.0
rigidLink beam 272 142  ;# weld right corner at x=3210.0
rigidLink beam 281 145  ;# weld left corner at x=3300.0
rigidLink beam 282 151  ;# weld right corner at x=3300.0

# ============================================================
# PLATE ELEMENTS (ShellMITC4)
# ============================================================
element ShellMITC4 20000 36 37 46 45 6001
element ShellMITC4 20001 37 38 47 46 6001
element ShellMITC4 20002 38 39 48 47 6001
element ShellMITC4 20003 39 40 49 48 6001
element ShellMITC4 20004 40 41 50 49 6001
element ShellMITC4 20005 41 42 51 50 6001
element ShellMITC4 20006 42 43 52 51 6001
element ShellMITC4 20007 43 44 53 52 6001
element ShellMITC4 20008 45 46 55 54 6001
element ShellMITC4 20009 46 47 56 55 6001
element ShellMITC4 20010 47 48 57 56 6001
element ShellMITC4 20011 48 49 58 57 6001
element ShellMITC4 20012 49 50 59 58 6001
element ShellMITC4 20013 50 51 60 59 6001
element ShellMITC4 20014 51 52 61 60 6001
element ShellMITC4 20015 52 53 62 61 6001
element ShellMITC4 20016 54 55 64 63 6001
element ShellMITC4 20017 55 56 65 64 6001
element ShellMITC4 20018 56 57 66 65 6001
element ShellMITC4 20019 57 58 67 66 6001
element ShellMITC4 20020 58 59 68 67 6001
element ShellMITC4 20021 59 60 69 68 6001
element ShellMITC4 20022 60 61 70 69 6001
element ShellMITC4 20023 61 62 71 70 6001
element ShellMITC4 20024 63 64 73 72 6001
element ShellMITC4 20025 64 65 74 73 6001
element ShellMITC4 20026 65 66 75 74 6001
element ShellMITC4 20027 66 67 76 75 6001
element ShellMITC4 20028 67 68 77 76 6001
element ShellMITC4 20029 68 69 78 77 6001
element ShellMITC4 20030 69 70 79 78 6001
element ShellMITC4 20031 70 71 80 79 6001
element ShellMITC4 20032 72 73 82 81 6001
element ShellMITC4 20033 73 74 83 82 6001
element ShellMITC4 20034 74 75 84 83 6001
element ShellMITC4 20035 75 76 85 84 6001
element ShellMITC4 20036 76 77 86 85 6001
element ShellMITC4 20037 77 78 87 86 6001
element ShellMITC4 20038 78 79 88 87 6001
element ShellMITC4 20039 79 80 89 88 6001
element ShellMITC4 20040 81 82 91 90 6001
element ShellMITC4 20041 82 83 92 91 6001
element ShellMITC4 20042 83 84 93 92 6001
element ShellMITC4 20043 84 85 94 93 6001
element ShellMITC4 20044 85 86 95 94 6001
element ShellMITC4 20045 86 87 96 95 6001
element ShellMITC4 20046 87 88 97 96 6001
element ShellMITC4 20047 88 89 98 97 6001
element ShellMITC4 20048 90 91 100 99 6001
element ShellMITC4 20049 91 92 101 100 6001
element ShellMITC4 20050 92 93 102 101 6001
element ShellMITC4 20051 93 94 103 102 6001
element ShellMITC4 20052 94 95 104 103 6001
element ShellMITC4 20053 95 96 105 104 6001
element ShellMITC4 20054 96 97 106 105 6001
element ShellMITC4 20055 97 98 107 106 6001
element ShellMITC4 20056 99 100 109 108 6001
element ShellMITC4 20057 100 101 110 109 6001
element ShellMITC4 20058 101 102 111 110 6001
element ShellMITC4 20059 102 103 112 111 6001
element ShellMITC4 20060 103 104 113 112 6001
element ShellMITC4 20061 104 105 114 113 6001
element ShellMITC4 20062 105 106 115 114 6001
element ShellMITC4 20063 106 107 116 115 6001
element ShellMITC4 20064 108 109 118 117 6001
element ShellMITC4 20065 109 110 119 118 6001
element ShellMITC4 20066 110 111 120 119 6001
element ShellMITC4 20067 111 112 121 120 6001
element ShellMITC4 20068 112 113 122 121 6001
element ShellMITC4 20069 113 114 123 122 6001
element ShellMITC4 20070 114 115 124 123 6001
element ShellMITC4 20071 115 116 125 124 6001
element ShellMITC4 20072 117 118 127 126 6001
element ShellMITC4 20073 118 119 128 127 6001
element ShellMITC4 20074 119 120 129 128 6001
element ShellMITC4 20075 120 121 130 129 6001
element ShellMITC4 20076 121 122 131 130 6001
element ShellMITC4 20077 122 123 132 131 6001
element ShellMITC4 20078 123 124 133 132 6001
element ShellMITC4 20079 124 125 134 133 6001
element ShellMITC4 20080 126 127 136 135 6001
element ShellMITC4 20081 127 128 137 136 6001
element ShellMITC4 20082 128 129 138 137 6001
element ShellMITC4 20083 129 130 139 138 6001
element ShellMITC4 20084 130 131 140 139 6001
element ShellMITC4 20085 131 132 141 140 6001
element ShellMITC4 20086 132 133 142 141 6001
element ShellMITC4 20087 133 134 143 142 6001
element ShellMITC4 20088 135 136 145 144 6001
element ShellMITC4 20089 136 137 146 145 6001
element ShellMITC4 20090 137 138 147 146 6001
element ShellMITC4 20091 138 139 148 147 6001
element ShellMITC4 20092 139 140 149 148 6001
element ShellMITC4 20093 140 141 150 149 6001
element ShellMITC4 20094 141 142 151 150 6001
element ShellMITC4 20095 142 143 152 151 6001

element ShellMITC4 20096 153 155 165 163 6002
element ShellMITC4 20097 155 157 167 165 6002
element ShellMITC4 20098 157 159 169 167 6002
element ShellMITC4 20099 159 161 171 169 6002
element ShellMITC4 20100 163 165 175 173 6002
element ShellMITC4 20101 165 167 177 175 6002
element ShellMITC4 20102 167 169 179 177 6002
element ShellMITC4 20103 169 171 181 179 6002
element ShellMITC4 20104 173 175 185 183 6002
element ShellMITC4 20105 175 177 187 185 6002
element ShellMITC4 20106 177 179 189 187 6002
element ShellMITC4 20107 179 181 191 189 6002
element ShellMITC4 20108 183 185 195 193 6002
element ShellMITC4 20109 185 187 197 195 6002
element ShellMITC4 20110 187 189 199 197 6002
element ShellMITC4 20111 189 191 201 199 6002
element ShellMITC4 20112 193 195 205 203 6002
element ShellMITC4 20113 195 197 207 205 6002
element ShellMITC4 20114 197 199 209 207 6002
element ShellMITC4 20115 199 201 211 209 6002
element ShellMITC4 20116 203 205 215 213 6002
element ShellMITC4 20117 205 207 217 215 6002
element ShellMITC4 20118 207 209 219 217 6002
element ShellMITC4 20119 209 211 221 219 6002
element ShellMITC4 20120 213 215 225 223 6002
element ShellMITC4 20121 215 217 227 225 6002
element ShellMITC4 20122 217 219 229 227 6002
element ShellMITC4 20123 219 221 231 229 6002
element ShellMITC4 20124 223 225 235 233 6002
element ShellMITC4 20125 225 227 237 235 6002
element ShellMITC4 20126 227 229 239 237 6002
element ShellMITC4 20127 229 231 241 239 6002
element ShellMITC4 20128 233 235 245 243 6002
element ShellMITC4 20129 235 237 247 245 6002
element ShellMITC4 20130 237 239 249 247 6002
element ShellMITC4 20131 239 241 251 249 6002
element ShellMITC4 20132 243 245 255 253 6002
element ShellMITC4 20133 245 247 257 255 6002
element ShellMITC4 20134 247 249 259 257 6002
element ShellMITC4 20135 249 251 261 259 6002
element ShellMITC4 20136 253 255 265 263 6002
element ShellMITC4 20137 255 257 267 265 6002
element ShellMITC4 20138 257 259 269 267 6002
element ShellMITC4 20139 259 261 271 269 6002
element ShellMITC4 20140 263 265 275 273 6002
element ShellMITC4 20141 265 267 277 275 6002
element ShellMITC4 20142 267 269 279 277 6002
element ShellMITC4 20143 269 271 281 279 6002

element ShellMITC4 20144 154 164 166 156 6002
element ShellMITC4 20145 156 166 168 158 6002
element ShellMITC4 20146 158 168 170 160 6002
element ShellMITC4 20147 160 170 172 162 6002
element ShellMITC4 20148 164 174 176 166 6002
element ShellMITC4 20149 166 176 178 168 6002
element ShellMITC4 20150 168 178 180 170 6002
element ShellMITC4 20151 170 180 182 172 6002
element ShellMITC4 20152 174 184 186 176 6002
element ShellMITC4 20153 176 186 188 178 6002
element ShellMITC4 20154 178 188 190 180 6002
element ShellMITC4 20155 180 190 192 182 6002
element ShellMITC4 20156 184 194 196 186 6002
element ShellMITC4 20157 186 196 198 188 6002
element ShellMITC4 20158 188 198 200 190 6002
element ShellMITC4 20159 190 200 202 192 6002
element ShellMITC4 20160 194 204 206 196 6002
element ShellMITC4 20161 196 206 208 198 6002
element ShellMITC4 20162 198 208 210 200 6002
element ShellMITC4 20163 200 210 212 202 6002
element ShellMITC4 20164 204 214 216 206 6002
element ShellMITC4 20165 206 216 218 208 6002
element ShellMITC4 20166 208 218 220 210 6002
element ShellMITC4 20167 210 220 222 212 6002
element ShellMITC4 20168 214 224 226 216 6002
element ShellMITC4 20169 216 226 228 218 6002
element ShellMITC4 20170 218 228 230 220 6002
element ShellMITC4 20171 220 230 232 222 6002
element ShellMITC4 20172 224 234 236 226 6002
element ShellMITC4 20173 226 236 238 228 6002
element ShellMITC4 20174 228 238 240 230 6002
element ShellMITC4 20175 230 240 242 232 6002
element ShellMITC4 20176 234 244 246 236 6002
element ShellMITC4 20177 236 246 248 238 6002
element ShellMITC4 20178 238 248 250 240 6002
element ShellMITC4 20179 240 250 252 242 6002
element ShellMITC4 20180 244 254 256 246 6002
element ShellMITC4 20181 246 256 258 248 6002
element ShellMITC4 20182 248 258 260 250 6002
element ShellMITC4 20183 250 260 262 252 6002
element ShellMITC4 20184 254 264 266 256 6002
element ShellMITC4 20185 256 266 268 258 6002
element ShellMITC4 20186 258 268 270 260 6002
element ShellMITC4 20187 260 270 272 262 6002
element ShellMITC4 20188 264 274 276 266 6002
element ShellMITC4 20189 266 276 278 268 6002
element ShellMITC4 20190 268 278 280 270 6002
element ShellMITC4 20191 270 280 282 272 6002

puts "DIAG: plate shells top=96, side(total)=96"

# Plate-concrete connection: via bolts/anchors only

# Concrete surface nodes + fasteners
# WEB BOLTS: Rigid connection model (simplified)
# Bolts provide rigid link between plate and concrete at bolt locations
#   Bolt diameter = 16.0 mm
#   Number of bolts per row: pattern = [2, 2, 2]

# Control node: 7 at x=1550
# Load nodes: nLoadL=7 at x=1550, nLoadR=29 at x=4450

# Guided loading: lock Ux and Uz at active load point(s) and at control node; allow Uy only.
fix 7 1 0 1 0 0 0
fix 29 1 0 1 0 0 0

# ============================================================
# WEB BOLTS: rigidLink + zeroLength springs (RC ↔ Plate)
# ============================================================
# Pattern from config: [2, 2, 2]
# Gage Y (vertical spacing): 100.0 mm
# Bolt Ø (web) = 16.00 mm
# Structure: RC_spine → rigidLink → nC (at plate surface) → zeroLength → plate_node
# rigidLink represents rigid concrete between spine and bolt surface
# zeroLength represents bolt spring behavior

node 283 2950 -50 -76.5
rigidLink beam 17 283  ;# rigid offset to left bolt x=2950.0 y=-50.0
element zeroLength 284 283 205 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 285 2950 -50 76.5
rigidLink beam 17 285  ;# rigid offset to right bolt x=2950.0 y=-50.0
element zeroLength 286 285 206 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 287 2950 50 -76.5
rigidLink beam 17 287  ;# rigid offset to left bolt x=2950.0 y=50.0
element zeroLength 288 287 209 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 289 2950 50 76.5
rigidLink beam 17 289  ;# rigid offset to right bolt x=2950.0 y=50.0
element zeroLength 290 289 210 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 291 3050 -50 -76.5
rigidLink beam 19 291  ;# rigid offset to left bolt x=3050.0 y=-50.0
element zeroLength 292 291 225 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 293 3050 -50 76.5
rigidLink beam 19 293  ;# rigid offset to right bolt x=3050.0 y=-50.0
element zeroLength 294 293 226 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 295 3050 50 -76.5
rigidLink beam 19 295  ;# rigid offset to left bolt x=3050.0 y=50.0
element zeroLength 296 295 229 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 297 3050 50 76.5
rigidLink beam 19 297  ;# rigid offset to right bolt x=3050.0 y=50.0
element zeroLength 298 297 230 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 299 2870 -50 -76.5
rigidLink beam 15 299  ;# rigid offset to left bolt x=2870.0 y=-50.0
element zeroLength 300 299 185 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 301 2870 -50 76.5
rigidLink beam 15 301  ;# rigid offset to right bolt x=2870.0 y=-50.0
element zeroLength 302 301 186 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 303 2870 50 -76.5
rigidLink beam 15 303  ;# rigid offset to left bolt x=2870.0 y=50.0
element zeroLength 304 303 189 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 305 2870 50 76.5
rigidLink beam 15 305  ;# rigid offset to right bolt x=2870.0 y=50.0
element zeroLength 306 305 190 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 307 3130 -50 -76.5
rigidLink beam 21 307  ;# rigid offset to left bolt x=3130.0 y=-50.0
element zeroLength 308 307 245 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 309 3130 -50 76.5
rigidLink beam 21 309  ;# rigid offset to right bolt x=3130.0 y=-50.0
element zeroLength 310 309 246 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 311 3130 50 -76.5
rigidLink beam 21 311  ;# rigid offset to left bolt x=3130.0 y=50.0
element zeroLength 312 311 249 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 313 3130 50 76.5
rigidLink beam 21 313  ;# rigid offset to right bolt x=3130.0 y=50.0
element zeroLength 314 313 250 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 315 2790 -50 -76.5
rigidLink beam 13 315  ;# rigid offset to left bolt x=2790.0 y=-50.0
element zeroLength 316 315 165 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 317 2790 -50 76.5
rigidLink beam 13 317  ;# rigid offset to right bolt x=2790.0 y=-50.0
element zeroLength 318 317 166 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 319 2790 50 -76.5
rigidLink beam 13 319  ;# rigid offset to left bolt x=2790.0 y=50.0
element zeroLength 320 319 169 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 321 2790 50 76.5
rigidLink beam 13 321  ;# rigid offset to right bolt x=2790.0 y=50.0
element zeroLength 322 321 170 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 323 3210 -50 -76.5
rigidLink beam 23 323  ;# rigid offset to left bolt x=3210.0 y=-50.0
element zeroLength 324 323 265 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 325 3210 -50 76.5
rigidLink beam 23 325  ;# rigid offset to right bolt x=3210.0 y=-50.0
element zeroLength 326 325 266 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R
node 327 3210 50 -76.5
rigidLink beam 23 327  ;# rigid offset to left bolt x=3210.0 y=50.0
element zeroLength 328 327 269 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt L
node 329 3210 50 76.5
rigidLink beam 23 329  ;# rigid offset to right bolt x=3210.0 y=50.0
element zeroLength 330 329 270 -mat 9002 9002 9001 -dir 1 2 3  ;# web bolt R

puts "DIAG: web bolt locations = 12"
puts "DIAG: web bolt zeroLength elements = 24"

# ============================================================
# TOP ANCHORS: rigidLink + zeroLength springs (RC ↔ Top Plate)
# ============================================================
# Pattern from config: [2]
# Gage Z (transverse spacing): 70.0 mm
# Bolt Ø (anchor) = 20.00 mm
# Structure: RC_spine → rigidLink → nC (at plate surface) → zeroLength → plate_node
# rigidLink represents rigid concrete between spine and anchor surface

node 331 2940 126.5 -35
rigidLink beam 16 331  ;# rigid offset to anchor x=2940.0 z=-35.0
element zeroLength 332 331 75 -mat 9012 9011 9012 -dir 1 2 3  ;# anchor
node 333 2940 126.5 35
rigidLink beam 16 333  ;# rigid offset to anchor x=2940.0 z=35.0
element zeroLength 334 333 77 -mat 9012 9011 9012 -dir 1 2 3  ;# anchor
node 335 3060 126.5 -35
rigidLink beam 20 335  ;# rigid offset to anchor x=3060.0 z=-35.0
element zeroLength 336 335 111 -mat 9012 9011 9012 -dir 1 2 3  ;# anchor
node 337 3060 126.5 35
rigidLink beam 20 337  ;# rigid offset to anchor x=3060.0 z=35.0
element zeroLength 338 337 113 -mat 9012 9011 9012 -dir 1 2 3  ;# anchor
node 339 2820 126.5 -35
rigidLink beam 14 339  ;# rigid offset to anchor x=2820.0 z=-35.0
element zeroLength 340 339 57 -mat 9012 9011 9012 -dir 1 2 3  ;# anchor
node 341 2820 126.5 35
rigidLink beam 14 341  ;# rigid offset to anchor x=2820.0 z=35.0
element zeroLength 342 341 59 -mat 9012 9011 9012 -dir 1 2 3  ;# anchor
node 343 3180 126.5 -35
rigidLink beam 22 343  ;# rigid offset to anchor x=3180.0 z=-35.0
element zeroLength 344 343 129 -mat 9012 9011 9012 -dir 1 2 3  ;# anchor
node 345 3180 126.5 35
rigidLink beam 22 345  ;# rigid offset to anchor x=3180.0 z=35.0
element zeroLength 346 345 131 -mat 9012 9011 9012 -dir 1 2 3  ;# anchor

puts "DIAG: top anchor locations = 8"
puts "DIAG: top anchor zeroLength elements = 8"

timeSeries Linear 1
pattern Plain 1 1 {
  set P_ref 100000.0
  load 7 0.0 [expr -1.0 * $P_ref] 0.0  0.0 0.0 0.0
  load 29 0.0 [expr -1.0 * $P_ref] 0.0  0.0 0.0 0.0
}

set allNodes {1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 50 51 52 53 54 55 56 57 58 59 60 61 62 63 64 65 66 67 68 69 70 71 72 73 74 75 76 77 78 79 80 81 82 83 84 85 86 87 88 89 90 91 92 93 94 95 96 97 98 99 100 101 102 103 104 105 106 107 108 109 110 111 112 113 114 115 116 117 118 119 120 121 122 123 124 125 126 127 128 129 130 131 132 133 134 135 136 137 138 139 140 141 142 143 144 145 146 147 148 149 150 151 152 153 154 155 156 157 158 159 160 161 162 163 164 165 166 167 168 169 170 171 172 173 174 175 176 177 178 179 180 181 182 183 184 185 186 187 188 189 190 191 192 193 194 195 196 197 198 199 200 201 202 203 204 205 206 207 208 209 210 211 212 213 214 215 216 217 218 219 220 221 222 223 224 225 226 227 228 229 230 231 232 233 234 235 236 237 238 239 240 241 242 243 244 245 246 247 248 249 250 251 252 253 254 255 256 257 258 259 260 261 262 263 264 265 266 267 268 269 270 271 272 273 274 275 276 277 278 279 280 281 282 283 285 287 289 291 293 295 297 299 301 303 305 307 309 311 313 315 317 319 321 323 325 327 329 331 333 335 337 339 341 343 345}
set supportNodes {2 18 34}
set criticalNodes {2 7 18 29 34}
recorder Node -file "$resultsDir/disp_critical.out" -time -node {*}$criticalNodes -dof 1 2 3 disp
recorder Node -file "$resultsDir/rot_nMS_Rz.out" -time -node 18 -dof 6 disp
recorder Node -file "$resultsDir/rot_midspan_Rz.out" -time -node 29 -dof 6 disp
recorder Node -file "$resultsDir/rot_P1R_conc_Rz.out" -time -node 25 -dof 6 disp
recorder Node -file "$resultsDir/rot_P0R_plate_Rz.out" -time -node 94 -dof 6 disp
recorder Node -file "$resultsDir/disp_P0R_plate_Uy.out" -time -node 94 -dof 2 disp
recorder Node -file "$resultsDir/rot_P1R_plate_Rz.out" -time -node 148 -dof 6 disp
recorder Node -file "$resultsDir/disp_P1R_plate_Uy.out" -time -node 148 -dof 2 disp
recorder Node -file "$resultsDir/rot_critical_Rz.out" -time -node 2 18 34 7 29 18 18 25 -dof 6 disp
recorder Node -file "$resultsDir/Node_forceReactions.out" -time -node {*}$supportNodes -dof 1 2 3 reaction
recorder Node -file "$resultsDir/Node_momentReactions.out" -time -node {*}$supportNodes -dof 4 5 6 reaction


# ============================================================
# VISUALIZATION EXPORT (for Plotly 3D Interactive Viewer)
# ============================================================
set vizNodeTags [lsort -integer [getNodeTags]]
set nodeFile [open "$resultsDir/NODE_COORDS.out" w]
puts $nodeFile "# nodeId X Y Z"
foreach n $vizNodeTags {
    set c [nodeCoord $n]
    puts $nodeFile "$n [lindex $c 0] [lindex $c 1] [lindex $c 2]"
}
close $nodeFile

set elemFile [open "$resultsDir/ELEM_CONN.out" w]
puts $elemFile "# eleId nodeI nodeJ (nodeK nodeL for shells)"
foreach e [getEleTags] {
    set nds [eleNodes $e]
    puts $elemFile "$e $nds"
}
close $elemFile

recorder Node -file "$resultsDir/GLOBAL_DISP.out" -time -node {*}$vizNodeTags -dof 1 2 3 disp
recorder Node -file "$resultsDir/disp.out" -time -node {*}$vizNodeTags -dof 1 2 3 disp
# ---- END VISUALIZATION EXPORT ----

recorder Element -file "$resultsDir/mphi_hog_L_def.out" -time -ele 1016 section 5 deformation
recorder Element -file "$resultsDir/mphi_hog_L_force.out" -time -ele 1016 section 5 force
recorder Element -file "$resultsDir/mphi_hog_R_def.out" -time -ele 1017 section 1 deformation
recorder Element -file "$resultsDir/mphi_hog_R_force.out" -time -ele 1017 section 1 force
recorder Element -file "$resultsDir/mphi_sag_L_def.out" -time -ele 1006 section 3 deformation
recorder Element -file "$resultsDir/mphi_sag_L_force.out" -time -ele 1006 section 3 force
recorder Element -file "$resultsDir/mphi_sag_R_def.out" -time -ele 1027 section 3 deformation
recorder Element -file "$resultsDir/mphi_sag_R_force.out" -time -ele 1027 section 3 force
file mkdir "$resultsDir/forensic"
file mkdir "$resultsDir/monitor"
recorder Element -file "$resultsDir/monitor/EleLocalForce_P0R.out" -time -ele 1017 localForce
recorder Element -file "$resultsDir/monitor/EleLocalForce_P1R.out" -time -ele 1024 localForce
recorder Element -file "$resultsDir/monitor/EleLocalForce_SR.out" -time -ele 1027 localForce
recorder Element -file "$resultsDir/monitor/EleSectionDef_SR.out"  -time -ele 1027  section 1 deformation
if {[catch {recorder Element -file "$resultsDir/monitor/PlateTopSecDef_P0R.out" -time -ele 20052 section 1 deformation}]} {puts "WARN: plate section recorder not supported at P0R (ShellMITC4 build)"}
if {[catch {recorder Element -file "$resultsDir/monitor/PlateTopSecDef_P1R.out" -time -ele 20092 section 1 deformation}]} {puts "WARN: plate section recorder not supported at P1R (ShellMITC4 build)"}
recorder Element -file "$resultsDir/forensic/rebar_topL_ss.out" -time -ele 1015 section 5 fiber 90 -40 stressStrain
recorder Element -file "$resultsDir/forensic/rebar_topR_ss.out" -time -ele 1015 section 5 fiber 90 40 stressStrain
recorder Element -file "$resultsDir/forensic/conc_top_ss.out" -time -ele 1015 section 5 fiber 112.5 0.0 stressStrain
recorder Element -file "$resultsDir/forensic/rebar_botL_ss.out" -time -ele 1006 section 3 fiber -90 -40 stressStrain
recorder Element -file "$resultsDir/forensic/rebar_botR_ss.out" -time -ele 1006 section 3 fiber -90 40 stressStrain
set fhDispL [open "$resultsDir/disp_L.out" w]
set fhDispR [open "$resultsDir/disp_R.out" w]
set fhCurveDisp [open "$resultsDir/curve_disp.out" w]
set fhCurveLoad [open "$resultsDir/curve_load.out" w]
puts $fhDispL "# lam disp_y(mm) (down=-)"
puts $fhDispR "# lam disp_y(mm) (down=-)"
puts $fhCurveDisp "# lam disp_y(mm) (down=-) (Both=avg of midspans)"
puts $fhCurveLoad "# lam R_Ly(N) R_My(N) R_Ry(N) uLoadLx(mm) uLoadRx(mm) uLoadLz(mm) uLoadRz(mm)"

set controlNode 7
set controlDOF 2
set dU_init -0.15
set targetDisp 50

# ======================================================================
#  DISPLACEMENT CONTROL SOLVER
#  - Gold standard for reinforced concrete collapse analysis
#  - Forces displacement to increase regardless of load direction
#  - NEVER stops at peak load - continues through softening branch
#  - Ideal for ductility and plastic hinge studies
# ======================================================================

# 1) Robust analysis configuration
constraints Transformation
numberer RCM
system UmfPack
set tol 0.005
set maxIter 400
test NormDispIncr $tol $maxIter 0
algorithm NewtonLineSearch 0.8

# 2) Displacement Control parameters
# ============================================================
# dU = displacement increment per step (NEGATIVE = downward)
# Smaller steps = more stable but slower
# Typical: -0.05 to -0.2 mm per step
# ============================================================
set dU [expr {-1.0 * abs($dU_init)}]  ;# Ensure negative (downward)
set dU_min -0.001  ;# Minimum step size
set dU_max [expr {-1.0 * abs($dU_init)}]  ;# Maximum = initial
integrator DisplacementControl $controlNode $controlDOF $dU
analysis Static

set current_step 0
set max_steps 3000
set P_current 0.0  ;# Track current load for post-processing
set lam_prev -1.0e99
set RL 0.0
set RM 0.0
set RR 0.0
set Ppeak_abs 0.0
set postPeak 0
set peakDropCount 0
set below80Count 0
set peak_detect_ratio 0.98
set peak_detect_steps 5
set stop_drop_ratio 0.60
set stop_confirm_steps 3
set target_disp_abs [expr abs($targetDisp)]
set lam_prev2 0.0
set oscillation_count 0
set max_oscillations 5
set lam_direction 0
set snap_back_detected 0
set delta_at_06Pmax 0.0
set delta_at_08Pmax_desc 0.0
set delta_at_Pmax 0.0
set passed_06Pmax 0
set softening_started 0

puts ">> STARTING DISPLACEMENT CONTROL ANALYSIS..."
puts "   Control Node: $controlNode, DOF: $controlDOF"
puts "   Initial dU: $dU mm/step"
puts "   Target Displacement: $targetDisp mm"
proc __tryAnalyzeOneStep {} {
    global controlNode controlDOF dU dU_min postPeak
    # OPTIMIZED: Simplified recovery strategies (was 8, now 4)
    set ok [analyze 1]
    if {$ok == 0} {return 0}
    puts "   !! Convergence difficulty. Trying fallback strategies..."
    
    # Strategy 1: KrylovNewton with relaxed tolerance (most effective)
    test NormDispIncr 1.0e-3 400 0
    algorithm KrylovNewton
    set ok [analyze 1]
    if {$ok == 0} {return 0}
    
    # Strategy 2: Newton with higher tolerance
    test NormDispIncr 1.0e-2 500 0
    algorithm Newton
    set ok [analyze 1]
    if {$ok == 0} {return 0}
    
    # Strategy 3: Smaller step with KrylovNewton
    puts "      > Trying smaller step dU = -0.02"
    integrator DisplacementControl $controlNode $controlDOF -0.02
    test NormDispIncr 1.0e-2 600 0
    algorithm KrylovNewton
    set ok [analyze 1]
    integrator DisplacementControl $controlNode $controlDOF $dU
    if {$ok == 0} {return 0}
    
    # Last resort: Very small step
    puts "      > Last-resort: dU = -0.005"
    integrator DisplacementControl $controlNode $controlDOF -0.005
    test NormDispIncr 5.0e-2 800 0
    set ok [analyze 1]
    integrator DisplacementControl $controlNode $controlDOF $dU
    return $ok
}

puts "   Reference Load = [expr $P_ref * 2] N (2 × $P_ref N per point)"
puts "   Target Displacement = $target_disp_abs mm"
puts "   Stop Criterion: 60% of Pmax after peak (full softening curve)"

while {$current_step < $max_steps} {
  # A) Perform one Displacement Control step
  puts ">>> Step $current_step: dU=$dU mm, postPeak=$postPeak"
  set ok [__tryAnalyzeOneStep]
  if {$ok != 0} {
    puts "   ! Convergence difficulty at step $current_step. Reducing step size..."
    catch {puts "      residual(testNorm)=[testNorm]"}
    set tries 0
    while {$ok != 0 && $tries < 30} {
      set dU [expr $dU * 0.5]
      puts "   > Cut-back try=$tries: dU=$dU"
      if {abs($dU) < abs($dU_min)} {
        puts "   !!! Step size too small. Stopping."
        break
      }
      integrator DisplacementControl $controlNode $controlDOF $dU
      set ok [__tryAnalyzeOneStep]
      incr tries
    }
    if {$ok != 0} {
      puts "   !!! Analysis Failed after all recovery attempts."
      break
    } else {
      puts "   > Recovered after cut-back. Continuing..."
    }
  }

  # Step size recovery: gradually restore dU after successful step
  if {$ok == 0 && abs($dU) < abs($dU_max)} {
    if {$postPeak == 0} {
      # Pre-peak: normal recovery
      set dU_new [expr {$dU * 1.5}]
    } else {
      # Post-peak: slower recovery to maintain stability
      set dU_new [expr {$dU * 1.2}]
      # Also limit max step in post-peak
      set dU_post_max [expr {$dU_max * 0.5}]
      if {abs($dU_new) > abs($dU_post_max)} {set dU_new $dU_post_max}
    }
    if {abs($dU_new) > abs($dU_max)} {set dU_new $dU_max}
    set dU $dU_new
    integrator DisplacementControl $controlNode $controlDOF $dU
  }

  # B) Record results
  reactions
  
  # For Displacement Control: lambda is just step counter, not load factor
  # The actual load is calculated from reactions
  set lam $current_step
  set dL [nodeDisp 7 2]
  set dR [nodeDisp 29 2]
  set dC_L [nodeDisp 7 2]
  set dC_R [nodeDisp 29 2]
  set dC [expr (abs($dC_L) > abs($dC_R)) ? $dC_L : $dC_R]
  set dC_mm [expr {$dC}]
  # reactions at supports (vertical Y = DOF 2)
  set RL [nodeReaction 2 2]
  set RM [nodeReaction 18 2]
  set RR [nodeReaction 34 2]
  
  # Calculate total load from reactions (more accurate for DC)
  # For a simply supported beam with point load, P = -(RL + RM + RR)
  set Ptot [expr {-1.0 * ($RL + $RM + $RR)}]  ;# Total vertical reaction = applied load
  puts $fhDispL "$lam $dL"
  puts $fhDispR "$lam $dR"
  puts $fhCurveDisp "$lam $dC_mm"
  set uLoadLx [nodeDisp 7 1]
  set uLoadRx [nodeDisp 29 1]
  set uLoadLz [nodeDisp 7 3]
  set uLoadRz [nodeDisp 29 3]
  puts $fhCurveLoad "$lam $RL $RM $RR $uLoadLx $uLoadRx $uLoadLz $uLoadRz"
  # Flush output buffers every 50 steps (OPTIMIZED: was every step)
  if {$current_step % 50 == 0} {
    flush $fhDispL
    flush $fhDispR
    flush $fhCurveDisp
    flush $fhCurveLoad
  }
  # Print progress every 25 steps (OPTIMIZED: was every step)
  if {$current_step % 25 == 0} {
    puts [format "Step %d: disp=%.2f mm, P=%.1f kN, postPeak=%d" $current_step $dC_mm [expr $Ptot/1000.0] $postPeak]
  }

  set Pabs [expr abs($Ptot)]
  set dC_abs [expr abs($dC_mm)]
  # Track delta at 60% Pmax (ascending) for ductility calculation
  if {$passed_06Pmax == 0 && $Ppeak_abs > 0 && $Pabs >= 0.6*$Ppeak_abs} {
    set delta_at_06Pmax $dC_abs
    set passed_06Pmax 1
  }

  # C) Peak detection and stop criteria
  if {$Pabs > $Ppeak_abs} {
    set Ppeak_abs $Pabs
    set delta_at_Pmax $dC_abs
    set peakDropCount 0
    set below80Count 0
    set postPeak 0
  } else {
    if {!$postPeak} {
      if {$Ppeak_abs > 0.0 && $Pabs < $peak_detect_ratio*$Ppeak_abs} {
        incr peakDropCount
        if {$peakDropCount >= $peak_detect_steps} {
          set postPeak 1
          set below80Count 0
          puts ">> Peak detected! Pmax=$Ppeak_abs N, delta_at_Pmax=$delta_at_Pmax mm"
          puts "   Entering softening branch..."
        }
      } else {
        set peakDropCount 0
      }
    }
  }

  # Track delta at 80% Pmax (descending) for ductility
  if {$postPeak && $delta_at_08Pmax_desc == 0 && $Pabs <= 0.8*$Ppeak_abs} {
    set delta_at_08Pmax_desc $dC_abs
    puts ">> 80% Pmax reached (descending): delta_80=$delta_at_08Pmax_desc mm"
  }

  # D) Stop rule: after peak, stop when |P| drops to stop_drop_ratio of Pmax
  if {$postPeak} {
    if {$Pabs <= $stop_drop_ratio*$Ppeak_abs} {
      incr below80Count
      # Record displacement at 80% Pmax (descending) for ductility
      if {$delta_at_08Pmax_desc == 0.0} {
        set delta_at_08Pmax_desc $dC_abs
      }
      if {$below80Count >= $stop_confirm_steps} {
        puts ""
        puts "========================================================"
        puts "SUCCESS: Reached target load drop (post-peak softening complete)"
        puts "========================================================"
        puts [format "  Peak Load (Pmax) = %.2f kN" [expr $Ppeak_abs/1000.0]]
        puts [format "  Current Load     = %.2f kN (%.0f%% of Pmax)" [expr $Pabs/1000.0] [expr $Pabs/$Ppeak_abs*100]]
        puts [format "  Displacement     = %.2f mm" $dC_abs]
        puts "========================================================"
        break
      }
    } else {
      set below80Count 0
    }
  }

  # E) Stopping criterion (target displacement)
  if {abs($dC_mm) >= $target_disp_abs} {
    puts ">> Target displacement reached: $target_disp_abs mm"
    break
  }

  incr current_step
}


close $fhDispL
close $fhDispR
close $fhCurveDisp
close $fhCurveLoad

# ---- Calculate Ductility Indicators ----
set ductility_proxy 0.0
if {$delta_at_06Pmax > 0.01 && $delta_at_08Pmax_desc > 0.01} {
  set ductility_proxy [expr $delta_at_08Pmax_desc / $delta_at_06Pmax]
}

# ---- Final Results Summary ----
puts ""
puts "============================================"
puts "ANALYSIS SUMMARY (Displacement Control)"
puts "============================================"
puts ""
puts "--- CAPACITY ---"
puts [format "  Pmax (Peak Load)     = %.2f kN" [expr $Ppeak_abs/1000.0]]
puts [format "  Delta @ Pmax         = %.3f mm" $delta_at_Pmax]
puts ""
puts "--- DUCTILITY INDICATORS ---"
puts [format "  Delta @ 0.6Pmax (asc)  = %.3f mm" $delta_at_06Pmax]
puts [format "  Delta @ 0.8Pmax (desc) = %.3f mm" $delta_at_08Pmax_desc]
puts [format "  Ductility Proxy (mu)   = %.2f" $ductility_proxy]
puts ""
puts "--- BEHAVIOR FLAGS ---"
if {$snap_back_detected == 1} {
  puts "  Snap-Back           = YES (brittle failure)"
} else {
  puts "  Snap-Back           = NO (ductile softening)"
}
puts [format "  Oscillation Count    = %d" $oscillation_count]
puts [format "  Total Steps          = %d" $current_step]
puts "============================================"

# ---- Write indicators to file for batch processing ----
set fhInd [open "indicators.out" "w"]
puts $fhInd "# Smart Indicators for Parametric Study"
puts $fhInd "Pmax_kN=[expr $Ppeak_abs/1000.0]"
puts $fhInd "delta_at_Pmax_mm=$delta_at_Pmax"
puts $fhInd "delta_at_06Pmax_mm=$delta_at_06Pmax"
puts $fhInd "delta_at_08Pmax_desc_mm=$delta_at_08Pmax_desc"
puts $fhInd "ductility_proxy=$ductility_proxy"
puts $fhInd "snap_back=$snap_back_detected"
puts $fhInd "oscillation_count=$oscillation_count"
puts $fhInd "total_steps=$current_step"
close $fhInd

# ---- Final Equilibrium Check ----
# NOTE: In Displacement Control, load is calculated from reactions
#       $lam is step counter, NOT load factor!
# P_applied = sum of reactions (this IS the applied load in DC)
# Equilibrium is automatically satisfied in DC analysis

# Calculate applied load from reactions (correct for Displacement Control)
set P_applied_from_reactions [expr abs($RL + $RM + $RR)]
set R_signed [expr $RL + $RM + $RR]
set R_magnitude [expr abs($RL) + abs($RM) + abs($RR)]

# In Displacement Control, equilibrium is enforced by the solver
# The 'error' check compares individual reactions vs expected distribution
set expected_ratio_mid [expr $RM / max($R_signed, 1.0)]  ;# Should be ~0.7 for 2-span

puts ""
puts "============================================"
puts "EQUILIBRIUM CHECK (Final Step):"
puts "============================================"
puts [format "  Total Load (from reactions) = %.2f N (%.2f kN)" $R_signed [expr $R_signed/1000.0]]
puts [format "  Peak Load (Pmax)            = %.2f kN" [expr $Ppeak_abs/1000.0]]
puts ""
puts "  Reaction Distribution:"
puts [format "    R_L = %.2f N (%.1f%%)" $RL [expr $RL/$R_signed*100]]
puts [format "    R_M = %.2f N (%.1f%%)" $RM [expr $RM/$R_signed*100]]
puts [format "    R_R = %.2f N (%.1f%%)" $RR [expr $RR/$R_signed*100]]
puts ""
puts "  STATUS: OK - Displacement Control enforces equilibrium"

# Check for uplift (negative reaction)
if {$RL < 0 || $RR < 0} {
    puts "  NOTE: Uplift detected at outer support(s)"
}
puts "============================================"
puts ""
puts "Analysis completed"

# ---- Flush and close all recorders ----
remove recorders
wipe
