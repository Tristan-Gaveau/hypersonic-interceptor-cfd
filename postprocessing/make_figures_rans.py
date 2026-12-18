"""Figures for the 3D RANS result (Spalart-Allmaras, mesh v6 with prism layers) and its comparison with Euler v5.

Usage (from the project root):
    .venv-post/bin/python post/make_figures_rans.py results_3d_rans_v6 results_3d_euler_v5 figures_3d

Reads flow_p2.vtu, surface_p2.vtu and history_p*.csv in both result folders. The RANS volume mesh mixes prisms and
tetrahedra: each prism is split into 3 tetrahedra for the slice (good enough for plotting).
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

P_INF, T0, MACH = 12112.0, 1094.0, 4.5
Q_INF = 0.5 * 1.4 * P_INF * MACH**2          # 171 688 Pa
REF_FORCE = 4369.449                          # q_inf * S_ref (S_ref = pi * 0.09^2)
RANS = sys.argv[1] if len(sys.argv) > 1 else "results_3d_rans_v6"
EULER = sys.argv[2] if len(sys.argv) > 2 else "results_3d_euler_v5"
OUT = sys.argv[3] if len(sys.argv) > 3 else "figures_3d"
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"figure.dpi": 150, "savefig.dpi": 200, "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False})
C_EULER, C_RANS = "#9aa5b1", "#1f5aa6"


def read_vtu(path, names=None):
    """Minimal reader for SU2 binary 'appended' VTU files (UInt64 headers)."""
    b = open(path, "rb").read()
    s = b.index(b"<AppendedData")
    base = b.index(b"_", s) + 1
    hdr = b[:s].decode("latin1")
    out = {}
    for m in re.finditer(r'<DataArray type="(\w+)" Name="([^"]*)" NumberOfComponents= "(\d+)" offset="(\d+)"', hdr):
        t, name, nc, off = m.group(1), m.group(2) or "points", int(m.group(3)), int(m.group(4))
        if names is not None and name not in names:
            continue
        dt = {"Float32": "<f4", "Float64": "<f8", "Int32": "<i4", "UInt8": "u1"}[t]
        size = int(np.frombuffer(b[base + off:base + off + 8], dtype="<u8")[0])
        a = np.frombuffer(b[base + off + 8:base + off + 8 + size], dtype=dt)
        out[name] = a.reshape(-1, nc) if nc > 1 else a
    return out


def read_history(path):
    with open(path) as f:
        head = [h.strip().strip('"') for h in f.readline().split(",")]
    data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return {h: data[:, i] for i, h in enumerate(head)}


def to_tets(v):
    """Tetrahedra of a VTU volume: tets kept, prisms (VTK type 13) split into 3 tets."""
    conn, off, typ = v["connectivity"].astype(np.int64), v["offsets"].astype(np.int64), v["types"]
    start = np.r_[0, off[:-1]]
    tets = [conn[start[typ == 10][:, None] + np.arange(4)]]
    pr = conn[start[typ == 13][:, None] + np.arange(6)]
    for q in ((0, 1, 2, 3), (1, 2, 3, 4), (2, 3, 4, 5)):
        tets.append(pr[:, q])
    return np.concatenate(tets)


def slice_polygons(pts, tets, fields, phi_deg=45.0, xlim=(-0.2, 3.0), rmax=0.7):
    """Cut tetrahedra by the plane containing the x axis at angle phi. Polygons in (x, s) and averaged values."""
    phi = np.radians(phi_deg)
    d = -np.sin(phi) * pts[:, 1] + np.cos(phi) * pts[:, 2]
    s = np.cos(phi) * pts[:, 1] + np.sin(phi) * pts[:, 2]
    keep = (pts[:, 0] > xlim[0]) & (pts[:, 0] < xlim[1]) & (np.abs(s) < rmax)
    dt = d[tets]
    tc = tets[(dt.min(1) < 0) & (dt.max(1) > 0) & keep[tets].any(1)]
    edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    a = np.concatenate([tc[:, i] for i, j in edges], axis=0).reshape(6, -1).T
    c = np.concatenate([tc[:, j] for i, j in edges], axis=0).reshape(6, -1).T
    cross = (d[a] < 0) != (d[c] < 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = np.where(cross, d[a] / (d[a] - d[c]), 0.0)
    X = pts[a, 0] + w * (pts[c, 0] - pts[a, 0])
    S = s[a] + w * (s[c] - s[a])
    polys, vals = [], {k: [] for k in fields}
    fv = {k: f[a] + w * (f[c] - f[a]) for k, f in fields.items()}
    for n in range(len(tc)):
        m = cross[n]
        xs, ss = X[n, m], S[n, m]
        order = np.argsort(np.arctan2(ss - ss.mean(), xs - xs.mean()))
        polys.append(np.c_[xs[order], ss[order]])
        for k in fields:
            vals[k].append(fv[k][n, m].mean())
    return polys, {k: np.array(v) for k, v in vals.items()}


def drag_parts(surf, rans):
    sp = surf["points"].astype(float)
    tri = surf["connectivity"].reshape(-1, 3)
    a, b, c = sp[tri[:, 0]], sp[tri[:, 1]], sp[tri[:, 2]]
    av = 0.5 * np.cross(b - a, c - a)
    A = np.linalg.norm(av, axis=1)
    cen = (a + b + c) / 3
    p = surf["Pressure"].astype(float)[tri].mean(1)
    fp = -(p - P_INF) * av[:, 0]
    ff = (surf["Skin_Friction_Coefficient"].astype(float).reshape(-1, 3)[tri].mean(1)[:, 0] * Q_INF * A
          if rans else np.zeros(len(A)))
    base = (cen[:, 0] > 1.999) & (np.abs(av[:, 0]) / A > 0.9)
    nose = cen[:, 0] < 0.4
    body = ~nose & ~base
    out = {"nose (pressure)": fp[nose].sum(), "body + fins (pressure)": fp[body].sum(),
           "base (pressure)": fp[base].sum(), "skin friction": ff.sum()}
    pb = (p[base] * A[base]).sum() / A[base].sum()
    return {k: v / REF_FORCE for k, v in out.items()}, pb


# ---------------------------------------------------------------- read
print("Reading", RANS, "and", EULER)
fr = read_vtu(os.path.join(RANS, "flow_p2.vtu"), {"points", "connectivity", "offsets", "types", "Mach", "Pressure",
                                                  "Temperature"})
fe = read_vtu(os.path.join(EULER, "flow_p2.vtu"), {"points", "connectivity", "Mach", "Pressure", "Temperature"})
sl = {}
for key, f, tets in (("rans", fr, to_tets(fr)), ("euler", fe, fe["connectivity"].reshape(-1, 4).astype(np.int64))):
    pts = f["points"].astype(float)
    sl[key] = slice_polygons(pts, tets, {"Mach": f["Mach"].astype(float), "p": f["Pressure"].astype(float) / P_INF,
                                         "T": f["Temperature"].astype(float)})
    print(f"  slice {key}: {len(sl[key][0])} polygons")
sr = read_vtu(os.path.join(RANS, "surface_p2.vtu"))
se = read_vtu(os.path.join(EULER, "surface_p2.vtu"))
dr, pb_r = drag_parts(sr, True)
de, pb_e = drag_parts(se, False)


def panel(ax, key, field, title, xl, yl, **kw):
    polys, vals = sl[key]
    pc = PolyCollection(polys, array=vals[field], edgecolors="face", linewidths=0.2, **kw)
    ax.add_collection(pc)
    ax.set_xlim(*xl); ax.set_ylim(*yl); ax.set_aspect("equal")
    ax.set_facecolor("#3a3a3a")
    ax.set_title(title, loc="left", fontsize=10)
    return pc


# ---------------------------------------------------------------- 1. base flow: Euler vs RANS
fig, axes = plt.subplots(2, 2, figsize=(12, 8.2), gridspec_kw={"hspace": 0.25, "wspace": 0.08})
xl, yl = (1.80, 2.60), (-0.27, 0.27)
for col, (key, name) in enumerate((("euler", "Euler (mesh v5)"), ("rans", "RANS Spalart-Allmaras (mesh v6)"))):
    pm = panel(axes[0, col], key, "Mach", f"Mach, {name}", xl, yl, cmap="turbo", clim=(0, 4.6))
    pp = panel(axes[1, col], key, "p", f"p / p∞, {name}", xl, yl, cmap="viridis", norm=LogNorm(0.05, 3))
for ax in axes[1]:
    ax.set_xlabel("x [m]")
fig.colorbar(pm, ax=axes[0], shrink=0.85, pad=0.02, label="Mach")
fig.colorbar(pp, ax=axes[1], shrink=0.85, pad=0.02, label="p / p∞ (log)")
fig.suptitle(f"Base and near wake, slice at 45° between the fins. Mean base pressure: Euler {pb_e / P_INF:.2f} p∞ "
             f"(corrupted by sharp-edge artefacts), RANS {pb_r / P_INF:.3f} p∞", x=0.02, ha="left", fontsize=11)
fig.savefig(os.path.join(OUT, "3d-rans-base-comparison.png"), bbox_inches="tight"); plt.close(fig)
print("  wrote 3d-rans-base-comparison.png")

# ---------------------------------------------------------------- 2. Mach and temperature, whole body (RANS)
for field, label, fname, kw in (("Mach", "Mach number", "3d-rans-mach-slice.png", dict(cmap="turbo", clim=(0, 4.6))),
                                ("T", "Temperature [K]", "3d-rans-temperature-slice.png",
                                 dict(cmap="inferno", clim=(200, 1100)))):
    fig = plt.figure(figsize=(12, 7.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1], hspace=0.28, wspace=0.12)
    axs = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
    for ax, (title, xl_, yl_) in zip(axs, [("Whole body", (-0.15, 2.9), (-0.55, 0.55)),
                                          ("Nose", (-0.02, 0.45), (-0.13, 0.13)),
                                          ("Base and near wake", (1.80, 2.45), (-0.26, 0.26))]):
        pc = panel(ax, "rans", field, title, xl_, yl_, **kw)
        ax.set_xlabel("x [m]")
    fig.colorbar(pc, ax=axs, shrink=0.75, pad=0.02, label=label, extend="max" if field == "T" else "neither")
    fig.suptitle(f"{label}: RANS Spalart-Allmaras 3D, Mach 4.5, 15 km, slice through the axis at 45° (between the fins)",
                 x=0.02, ha="left", fontsize=11)
    if field == "T":
        fig.text(0.02, 0.01, "Adiabatic wall. The hot boundary layer (about 900 K) is visible along the body. Values above "
                 "T0 = 1 094 K at the nose tip and fin leading edges are under-resolved stagnation points (see logbook).",
                 fontsize=8, color="#555")
    fig.savefig(os.path.join(OUT, fname), bbox_inches="tight"); plt.close(fig)
    print("  wrote", fname)

# ---------------------------------------------------------------- 3. drag breakdown, Euler vs RANS
names = list(dr)
colors = ["#1f5aa6", "#4f8fd6", "#e67e22", "#2ca02c"]
fig, ax = plt.subplots(figsize=(9, 3.4))
for y, (label, d) in enumerate((("Euler v5", de), ("RANS v6", dr))):
    left_pos, left_neg = 0.0, 0.0
    for name, col in zip(names, colors):
        v = d[name]
        if v >= 0:
            ax.barh(y, v, left=left_pos, color=col, label=name if y == 1 else None, edgecolor="white")
            if v > 0.012:
                ax.text(left_pos + v / 2, y, f"{v:.3f}", ha="center", va="center", color="white", fontsize=8)
            left_pos += v
        else:
            ax.barh(y, v, left=left_neg, color=col, edgecolor="white", hatch="//")
            left_neg += v
    ax.text(left_pos + 0.004, y, f"CD = {sum(d.values()):.3f}", va="center", fontsize=10, fontweight="bold")
ax.set_yticks([0, 1], ["Euler v5", "RANS v6"])
ax.axvline(0, color="#888", lw=0.8)
ax.invert_yaxis()
ax.set_xlim(-0.04, 0.36)
ax.set_xlabel("contribution to CD (S_ref = base area)")
ax.legend(frameon=False, fontsize=8, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.28))
ax.set_title("Drag breakdown. Euler: no friction, base corrupted by sharp-edge artefacts (hatched: negative body "
             "contribution). RANS: base and friction simulated", loc="left", fontsize=9)
fig.savefig(os.path.join(OUT, "3d-rans-drag-comparison.png"), bbox_inches="tight"); plt.close(fig)
print("  wrote 3d-rans-drag-comparison.png")

# ---------------------------------------------------------------- 4. wall distributions along x (between the fins)
def wall_line(s, rans):
    P = s["points"].astype(float)
    r, th = np.hypot(P[:, 1], P[:, 2]), np.degrees(np.arctan2(P[:, 2], P[:, 1]))
    m = (np.abs(th - 45) < 6) & (r < 0.0905) & (P[:, 0] < 1.999)
    o = np.argsort(P[m, 0])
    x = P[m, 0][o]
    cp = ((s["Pressure"].astype(float) - P_INF) / Q_INF)[m][o]
    T = s["Temperature"].astype(float)[m][o]
    cf = s["Skin_Friction_Coefficient"].astype(float).reshape(-1, 3)[m][o][:, 0] if rans else None
    return x, cp, T, cf


xr, cpr, Tr, cfr = wall_line(sr, True)
xe, cpe, Te, _ = wall_line(se, False)
fig, axs = plt.subplots(3, 1, figsize=(9, 8), sharex=True, gridspec_kw={"hspace": 0.12})
axs[0].plot(xe, cpe, ".", ms=2, color=C_EULER, label="Euler v5")
axs[0].plot(xr, cpr, ".", ms=2, color=C_RANS, label="RANS v6")
axs[0].set_ylabel("Cp"); axs[0].legend(frameon=False, markerscale=5)
axs[0].set_ylim(-0.1, 0.8)
axs[1].plot(xr, cfr * 1e3, ".", ms=2, color=C_RANS)
axs[1].set_ylabel("Cf_x × 1000"); axs[1].set_ylim(0, 6)
axs[2].plot(xe, Te, ".", ms=2, color=C_EULER)
axs[2].plot(xr, Tr, ".", ms=2, color=C_RANS)
axs[2].axhline(T0, color="#c0392b", lw=1, ls="--")
axs[2].text(1.98, T0 + 15, "T0 = 1 094 K", color="#c0392b", ha="right", fontsize=9)
axs[2].set_ylabel("wall T [K]"); axs[2].set_ylim(150, 1300); axs[2].set_xlabel("x [m]")
axs[0].set_title("Wall values along the body, between the fins (45°). Euler: inviscid slip wall (no boundary layer); "
                 "RANS: adiabatic no-slip wall", loc="left", fontsize=9)
fig.savefig(os.path.join(OUT, "3d-rans-wall.png"), bbox_inches="tight"); plt.close(fig)
print("  wrote 3d-rans-wall.png")

# ---------------------------------------------------------------- 5. convergence
h1, h2 = read_history(os.path.join(RANS, "history_p1.csv")), read_history(os.path.join(RANS, "history_p2.csv"))
n1 = len(h1["Inner_Iter"])
it = np.r_[h1["Inner_Iter"], h2["Inner_Iter"] + n1]
fig, axs = plt.subplots(2, 1, figsize=(9, 5.6), sharex=True, gridspec_kw={"hspace": 0.1})
axs[0].plot(it, np.r_[h1["rms[Rho]"], h2["rms[Rho]"]], color=C_RANS, lw=1)
axs[0].set_ylabel("log10 rms[ρ]")
axs[1].plot(it, np.r_[h1["CD"], h2["CD"]], color=C_RANS, lw=1.2)
axs[1].set_ylim(0.2, 0.4); axs[1].set_ylabel("CD"); axs[1].set_xlabel("iteration")
axs[1].axhline(h2["CD"][-1], color="#e67e22", lw=0.8, ls="--")
axs[1].text(it[-1], h2["CD"][-1] + 0.006, f"CD = {h2['CD'][-1]:.4f}", color="#e67e22", ha="right", fontsize=9)
ax2 = axs[0].twinx()
ax2.plot(it, np.r_[h1["Avg CFL"], h2["Avg CFL"]], color="#bbbbbb", lw=0.8)
ax2.set_ylabel("average CFL", color="#999"); ax2.spines["top"].set_visible(False)
for ax in axs:
    ax.axvline(n1, color="#888", lw=0.8, ls=":")
axs[0].text(n1 + 10, axs[0].get_ylim()[1] - 0.2, "pass 2 (2nd order)", fontsize=8, va="top")
axs[0].set_title(f"RANS convergence: pass 1 (1st order) to 10⁻⁶ in {n1} iterations, pass 2 stopped after "
                 f"{len(h2['CD'])} iterations (CFL collapsed, CD steady)", loc="left", fontsize=9)
fig.savefig(os.path.join(OUT, "3d-rans-convergence.png"), bbox_inches="tight"); plt.close(fig)
print("  wrote 3d-rans-convergence.png")

print("CD parts RANS :", {k: round(v, 4) for k, v in dr.items()}, "total", round(sum(dr.values()), 4))
print("CD parts Euler:", {k: round(v, 4) for k, v in de.items()}, "total", round(sum(de.values()), 4))
print(f"base pressure: RANS {pb_r:.0f} Pa ({pb_r / P_INF:.3f} p_inf), Euler {pb_e:.0f} Pa")
