"""Figures for the 3D Euler result (Mach 4.5, 15 km) straight from the SU2 output files.

Usage (from the project root):
    .venv-post/bin/python post/make_figures.py results_3d_euler_v5 figures_3d

Reads flow_p2.vtu, surface_p2.vtu, history_p1.csv and history_p2.csv in the results folder.
Optional: results_3d_euler/history_p1.csv (run on the mesh with the farfield bug) for the before/after plot.
No ParaView needed: the slice is computed by cutting every tetrahedron with the plane.
"""
import os
import re
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm

P_INF, T_INF, T0, MACH = 12112.0, 216.65, 1094.0, 4.5
Q_INF = 0.5 * 1.4 * P_INF * MACH**2          # 171 688 Pa
REF_FORCE = 4369.449                          # q_inf * S_ref (S_ref = base area, pi * 0.09^2)

RES = sys.argv[1] if len(sys.argv) > 1 else "results_3d_euler_v5"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figures_3d"
BUG = "results_3d_euler/history_p1.csv"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"figure.dpi": 150, "savefig.dpi": 200, "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False})


def read_vtu(path):
    """Minimal reader for SU2 binary 'appended' VTU files (UInt64 headers)."""
    b = open(path, "rb").read()
    s = b.index(b"<AppendedData")
    base = b.index(b"_", s) + 1
    hdr = b[:s].decode("latin1")
    out = {}
    for m in re.finditer(r'<DataArray type="(\w+)" Name="([^"]*)" NumberOfComponents= "(\d+)" offset="(\d+)"', hdr):
        t, name, nc, off = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
        dt = {"Float32": "<f4", "Float64": "<f8", "Int32": "<i4", "UInt8": "u1"}[t]
        size = int(np.frombuffer(b[base + off:base + off + 8], dtype="<u8")[0])
        a = np.frombuffer(b[base + off + 8:base + off + 8 + size], dtype=dt)
        out[name or "points"] = a.reshape(-1, nc) if nc > 1 else a
    return out


def read_history(path):
    with open(path) as f:
        head = [h.strip().strip('"') for h in f.readline().split(",")]
    data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return {h: data[:, i] for i, h in enumerate(head)}


# ---------------------------------------------------------------- slice through the axis
def slice_polygons(pts, tets, fields, phi_deg):
    """Cut tetrahedra by the plane containing the x axis at angle phi (0 deg = x-y plane).
    Returns polygons in (x, s) coordinates and the field values averaged on each polygon."""
    phi = np.radians(phi_deg)
    d = -np.sin(phi) * pts[:, 1] + np.cos(phi) * pts[:, 2]
    s = np.cos(phi) * pts[:, 1] + np.sin(phi) * pts[:, 2]
    dt = d[tets]
    cut = (dt.min(1) < 0) & (dt.max(1) > 0)
    tc = tets[cut]
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    polys, vals = [], {k: [] for k in fields}
    for t in tc:
        xs, ss, ws = [], [], []
        for i, j in edges:
            a, c = t[i], t[j]
            if (d[a] < 0) != (d[c] < 0):
                w = d[a] / (d[a] - d[c])
                xs.append(pts[a, 0] + w * (pts[c, 0] - pts[a, 0]))
                ss.append(s[a] + w * (s[c] - s[a]))
                ws.append((a, c, w))
        xs, ss = np.array(xs), np.array(ss)
        order = np.argsort(np.arctan2(ss - ss.mean(), xs - xs.mean()))
        polys.append(np.c_[xs[order], ss[order]])
        for k, f in fields.items():
            vals[k].append(np.mean([f[a] + w * (f[c] - f[a]) for a, c, w in ws]))
    return polys, {k: np.array(v) for k, v in vals.items()}


def field_figure(polys, vals, name, label, fname, norm=None, cmap="turbo", vmin=None, vmax=None,
                 extend="neither", note=None):
    views = [("Whole body", (-0.15, 2.9), (-0.55, 0.55)),
             ("Nose", (-0.02, 0.45), (-0.13, 0.13)),
             ("Base and near wake", (1.80, 2.45), (-0.26, 0.26))]
    fig = plt.figure(figsize=(12, 7.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1], hspace=0.28, wspace=0.12)
    axes = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
    for ax, (title, xl, yl) in zip(axes, views):
        pc = PolyCollection(polys, array=vals[name], cmap=cmap, norm=norm, edgecolors="face", linewidths=0.2)
        if norm is None:
            pc.set_clim(vmin, vmax)
        ax.add_collection(pc)
        ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal")
        ax.set_facecolor("#3a3a3a")              # inside of the body (no cells) shows as dark grey
        ax.set_title(title, loc="left", fontsize=10)
        ax.set_xlabel("x [m]")
    axes[0].set_ylabel("s [m]")
    cb = fig.colorbar(pc, ax=axes, shrink=0.75, extend=extend, pad=0.02)
    cb.set_label(label)
    fig.suptitle(f"{label}: Euler 3D, Mach 4.5, 15 km, slice through the axis at 45° (between the fins)",
                 x=0.02, ha="left", fontsize=11)
    if note:
        fig.text(0.02, 0.01, note, fontsize=8, color="#555")
    fig.savefig(os.path.join(OUT, fname), bbox_inches="tight")
    plt.close(fig)
    print("  wrote", fname)


print("Reading", RES)
flow = read_vtu(os.path.join(RES, "flow_p2.vtu"))
pts = flow["points"].astype(float)
tets = flow["connectivity"].reshape(-1, 4)
fields = {"Mach": flow["Mach"].astype(float),
          "p": flow["Pressure"].astype(float) / P_INF,
          "T": flow["Temperature"].astype(float)}
polys, vals = slice_polygons(pts, tets, fields, 45.0)
print(f"  slice: {len(polys)} polygons")

field_figure(polys, vals, "Mach", "Mach number", "3d-mach-slice.png", vmin=0, vmax=4.6)
field_figure(polys, vals, "p", "p / p∞", "3d-pressure-slice.png", norm=LogNorm(0.2, 13), cmap="viridis")
field_figure(polys, vals, "T", "Temperature [K]", "3d-temperature-slice.png", vmin=200, vmax=1100,
             cmap="inferno", extend="max",
             note="Values above T0 = 1 094 K at the sharp rear edges are numerical artefacts of the inviscid "
                  "slip wall at convex corners (see logbook).")

# ---------------------------------------------------------------- wall: pressure in 3D and along x
surf = read_vtu(os.path.join(RES, "surface_p2.vtu"))
sp = surf["points"].astype(float)
tri = surf["connectivity"].reshape(-1, 3)
spres = surf["Pressure"].astype(float)
cp = (spres - P_INF) / Q_INF
r = np.hypot(sp[:, 1], sp[:, 2])
theta = np.degrees(np.arctan2(sp[:, 2], sp[:, 1]))

from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402

fig = plt.figure(figsize=(13, 4.2))
ax = fig.add_axes([-0.02, -0.45, 0.92, 1.9], projection="3d")
cax = fig.add_axes([0.90, 0.2, 0.012, 0.6])
pc = Poly3DCollection(sp[tri], cmap="viridis", norm=LogNorm(0.2, 13), edgecolors="none")
pc.set_array(spres[tri].mean(1) / P_INF)
ax.add_collection3d(pc)
ax.set_xlim(0, 2); ax.set_ylim(-0.3, 0.3); ax.set_zlim(-0.3, 0.3)
ax.set_box_aspect((2, 0.6, 0.6), zoom=1.0); ax.view_init(elev=22, azim=-60); ax.set_axis_off()
cb = fig.colorbar(pc, cax=cax); cb.set_label("wall p / p∞")
fig.text(0.02, 0.92, "Wall pressure, Euler 3D, Mach 4.5", fontsize=11)
fig.savefig(os.path.join(OUT, "3d-wall-pressure-3d.png")); plt.close(fig)
print("  wrote 3d-wall-pressure-3d.png")

fig, ax = plt.subplots(figsize=(8, 4))
k = (r < 0.0905) & (np.abs(theta - 45) < 8) & (sp[:, 0] < 1.995)
o = np.argsort(sp[k, 0])
ax.plot(sp[k, 0][o], cp[k][o], ".", ms=2.5, color="#1f5aa6")
ax.axhline(0, color="#888", lw=0.8)
ax.set_xlabel("x [m]"); ax.set_ylabel("Cp")
ax.set_title("Wall pressure coefficient along the body (θ = 45°, between the fins)", loc="left", fontsize=10)
ax.annotate("tangent ogive nose", (0.12, cp[k][o][sp[k, 0][o] > 0.1][0]), xytext=(0.5, 0.15),
            arrowprops=dict(arrowstyle="->", color="#555"), fontsize=9)
fig.savefig(os.path.join(OUT, "3d-wall-cp.png"), bbox_inches="tight"); plt.close(fig)
print("  wrote 3d-wall-cp.png")

# ---------------------------------------------------------------- convergence
h1 = read_history(os.path.join(RES, "history_p1.csv"))
h2 = read_history(os.path.join(RES, "history_p2.csv"))
n1 = h1["Inner_Iter"]
it = np.r_[n1, h2["Inner_Iter"] + n1[-1] + 1]
res = np.r_[h1["rms[Rho]"], h2["rms[Rho]"]]
cd = np.r_[h1["CD"], h2["CD"]]
fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True)
a1.plot(it, res, lw=0.7, color="#1f5aa6"); a1.set_ylabel("log10 rms[ρ]")
a2.plot(it, cd, lw=1.0, color="#c0392b"); a2.set_ylabel("CD"); a2.set_xlabel("iteration")
a2.set_ylim(0, 0.2)
for a in (a1, a2):
    a.axvline(n1[-1], color="#888", ls="--", lw=0.8)
a1.text(n1[-1] + 40, res.max() - 0.3, "pass 2: 2nd order (MUSCL)", fontsize=8, color="#555")
a1.text(n1[-1] - 15, res.min() + 0.05, "pass 1: 1st order", ha="right", fontsize=8, color="#555")
a2.text(it[-1], cd[-1] + 0.008, f"CD = {cd[-1]:.4f}", ha="right", fontsize=9, color="#c0392b")
a1.set_title("Convergence: Euler 3D, two passes", loc="left", fontsize=10)
fig.savefig(os.path.join(OUT, "3d-convergence.png"), bbox_inches="tight"); plt.close(fig)
print("  wrote 3d-convergence.png")

# ---------------------------------------------------------------- before / after the farfield bug
if os.path.exists(BUG):
    hb = read_history(BUG)
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.plot(hb["Inner_Iter"], hb["CD"], color="#c0392b", lw=1.2,
            label="before: 26 082 missile triangles tagged as farfield")
    ax.plot(h1["Inner_Iter"], h1["CD"], color="#1f5aa6", lw=1.2, label="after: Abs(Boundary{}) fix (pass 1)")
    ax.axhline(0, color="#888", lw=0.8)
    ax.set_xlabel("iteration"); ax.set_ylabel("CD"); ax.legend(frameon=False, fontsize=9)
    ax.set_title("The bug: a negative drag that no solver setting could change", loc="left", fontsize=10)
    fig.savefig(os.path.join(OUT, "3d-bug-before-after.png"), bbox_inches="tight"); plt.close(fig)
    print("  wrote 3d-bug-before-after.png")

# ---------------------------------------------------------------- drag breakdown
a, b_, c = sp[tri[:, 0]], sp[tri[:, 1]], sp[tri[:, 2]]
area = 0.5 * np.cross(b_ - a, c - a)
cen = (a + b_ + c) / 3
pm = spres[tri].mean(1)
fx = -(pm - P_INF) * area[:, 0]
parts = {"nose (x < 0.4 m)": fx[cen[:, 0] < 0.4].sum(),
         "body + fins": fx[(cen[:, 0] >= 0.4) & (cen[:, 0] < 1.95)].sum(),
         "base (Euler)": fx[cen[:, 0] >= 1.95].sum()}
cd_parts = {k: v / REF_FORCE for k, v in parts.items()}
cd_base_est = (1.0 / MACH**2)                 # Cp_base ~ -1/M^2, S_base = S_ref
fig, ax = plt.subplots(figsize=(8, 3.6))
names = list(cd_parts) + ["base (estimate, Cp = -1/M²)"]
values = list(cd_parts.values()) + [cd_base_est]
colors = ["#1f5aa6", "#1f5aa6", "#b0b0b0", "#e67e22"]
ax.barh(names, values, color=colors)
for y, v in enumerate(values):
    ax.text(v + (0.003 if v >= 0 else -0.003), y, f"{v:+.3f}", va="center", ha="left" if v >= 0 else "right", fontsize=9)
ax.axvline(0, color="#888", lw=0.8); ax.invert_yaxis(); ax.set_xlabel("contribution to CD")
fore = cd_parts["nose (x < 0.4 m)"] + cd_parts["body + fins"]
ax.set_title(f"Pressure drag: forebody {fore:.3f} (simulated) + base ≈ {cd_base_est:.3f} (estimate) "
             f"≈ {fore + cd_base_est:.2f}", loc="left", fontsize=10)
ax.set_xlim(min(values) - 0.04, max(values) + 0.05)
fig.savefig(os.path.join(OUT, "3d-drag-breakdown.png"), bbox_inches="tight"); plt.close(fig)
print("  wrote 3d-drag-breakdown.png")
print(f"CD total (Euler) = {sum(cd_parts.values()):.4f} ; forebody = {fore:.4f} ; "
      f"with estimated base = {fore + cd_base_est:.3f}")
