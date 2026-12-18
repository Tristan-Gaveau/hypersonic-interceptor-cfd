"""Video of the flow start-up around the interceptor (unsteady 3D Euler, impulsive start at Mach 4.5).

Usage (from the project root):
    .venv-post/bin/python post/make_startup_video.py results_3d_unsteady_v5 figures_3d

Reads every flow_NNNNN.vtu of the dual-time-stepping run (one file per 10 us step) and the history file.
Layout: the 45 deg plane through the axis (symmetry plane between the fins).
Upper half = numerical schlieren |grad rho|/rho_inf (log scale, shows the shocks and expansions),
lower half = p/p_inf (diverging log scale centred on the freestream); bottom strip = drag coefficient versus time.
The slice geometry (crossed edges, barycentric weights on the image grid) is computed once: the mesh is fixed,
so each frame only re-interpolates the field values.
"""
import glob
import os
import re
import subprocess
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import animation
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from scipy.ndimage import gaussian_filter
from scipy.spatial import Delaunay
import imageio_ffmpeg

P_INF, RHO_INF, V_INF, DT_PHYS = 12112.0, 0.1948, 1328.0, 1.0e-5
RES = sys.argv[1] if len(sys.argv) > 1 else "results_3d_unsteady_v5"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figures_3d"
NAME = "3d-flow-startup"
FFMPEG = imageio_ffmpeg.get_ffmpeg_exe()
plt.rcParams["animation.ffmpeg_path"] = FFMPEG
os.makedirs(OUT, exist_ok=True)
EDGES = np.array([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
BODY_GREY, BG = "#3a3a3a", "#0e1117"
SCHLIEREN = LinearSegmentedColormap.from_list("schlieren", [BG, "#3b4a66", "#9fb3d1", "#ffffff"])
SCHLIEREN.set_under(BG)
SCHLIEREN.set_bad(BG)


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


files = sorted(glob.glob(os.path.join(RES, "flow_[0-9]*.vtu")))
print(len(files), "time steps")

# ------------------------------------------------------------------ slice geometry, computed once
first = read_vtu(files[0])
P = first["points"].astype(float)
tets = first["connectivity"].reshape(-1, 4)
phi = np.radians(45.0)
d = -np.sin(phi) * P[:, 1] + np.cos(phi) * P[:, 2]
s = np.cos(phi) * P[:, 1] + np.sin(phi) * P[:, 2]
dt_ = d[tets]
t = tets[(dt_.min(1) < 0) & (dt_.max(1) > 0)]
a, c = t[:, EDGES[:, 0]].ravel(), t[:, EDGES[:, 1]].ravel()
cross = (d[a] < 0) != (d[c] < 0)
a, c = a[cross], c[cross]
key = np.unique(np.sort(np.c_[a, c], axis=1), axis=0, return_index=True)[1]
a, c = a[key], c[key]
w = d[a] / (d[a] - d[c])
lerp = lambda f: f[a] + w * (f[c] - f[a])
XS = np.c_[lerp(P[:, 0]), lerp(s)]
del first, P, tets, dt_, t

X0, X1, S0, S1 = -0.30, 3.70, -0.80, 0.80
NX, NS = 1600, 320                                  # half-height grids (upper: Mach, lower: pressure)
gx = np.linspace(X0, X1, NX)
gs_up, gs_lo = np.linspace(0, S1, NS), np.linspace(S0, 0, NS)
tri = Delaunay(XS)


def bary(GX, GS):
    q = np.c_[GX.ravel(), GS.ravel()]
    simp = tri.find_simplex(q)
    T = tri.transform[simp]
    b2 = np.einsum("nij,nj->ni", T[:, :2], q - T[:, 2])
    B = np.c_[b2, 1 - b2.sum(1)]
    V = tri.simplices[simp]
    B[simp < 0] = np.nan
    return V, B


GXu, GSu = np.meshgrid(gx, gs_up)
GXl, GSl = np.meshgrid(gx, gs_lo)
Vu, Bu = bary(GXu, GSu)
Vl, Bl = bary(GXl, GSl)
on_grid = lambda f, V, B: (f[V] * B).sum(1).reshape(NS, NX)

# body profile in the 45 deg plane, from the wall file (radius between the fins)
sf = sorted(glob.glob(os.path.join(RES, "surface_[0-9]*.vtu")))[-1]
SP = read_vtu(sf, {"points"})["points"].astype(float)
sr = np.hypot(SP[:, 1], SP[:, 2])
sth = np.degrees(np.arctan2(SP[:, 2], SP[:, 1]))
kb = ((np.abs(sth - 45) < 4) | (np.abs(sth + 135) < 4)) & (sr < 0.1)
xb = np.linspace(0, 2.0, 401)
rb = np.maximum.accumulate(np.array([sr[kb & (np.abs(SP[:, 0] - x) < 0.006)].max(initial=0.0) for x in xb]))
mask_u = (GXu >= 0) & (GXu <= 2.0) & (np.abs(GSu) <= np.interp(GXu, xb, rb) + 1e-3)
mask_l = (GXl >= 0) & (GXl <= 2.0) & (np.abs(GSl) <= np.interp(GXl, xb, rb) + 1e-3)

# ------------------------------------------------------------------ history (CD per time step)
H = np.genfromtxt(os.path.join(RES, "history_unsteady.csv"), delimiter=",", skip_header=1)
it_h, cd_h = H[:, 0].astype(int), H[:, 13]
t_h = (it_h + 1) * DT_PHYS * 1e3                     # ms, the solution of step n is at t = (n+1) dt

# ------------------------------------------------------------------ figure
fig = plt.figure(figsize=(16, 9), dpi=100, facecolor=BG)
ax = fig.add_axes([0.045, 0.30, 0.85, 0.60])
axc = fig.add_axes([0.075, 0.07, 0.82, 0.15])
cb1 = fig.add_axes([0.915, 0.615, 0.012, 0.27])
cb2 = fig.add_axes([0.915, 0.315, 0.012, 0.27])
for x_ in (ax, axc):
    x_.set_facecolor(BG)
    x_.tick_params(colors="#bbbbbb", labelsize=10)
    for sp in x_.spines.values():
        sp.set_color("#555555")

blank = np.zeros((NS, NX))
im_m = ax.imshow(np.ma.masked_all((NS, NX)), extent=(X0, X1, 0, S1), origin="lower", cmap=SCHLIEREN,
                 norm=LogNorm(1.0, 60.0), interpolation="bilinear", aspect="auto")
im_p = ax.imshow(np.ma.masked_all((NS, NX)), extent=(X0, X1, S0, 0), origin="lower", cmap="RdBu_r",
                 norm=LogNorm(1 / 3.5, 3.5), interpolation="bilinear", aspect="auto")
ax.fill_between(xb, -np.interp(xb, xb, rb), np.interp(xb, xb, rb), color=BODY_GREY, zorder=3, lw=0)
ax.axhline(0, color="#ffffff", lw=0.5, alpha=0.35, zorder=4)
ax.set_xlim(X0, X1)
ax.set_ylim(S0, S1)
ax.set_aspect("equal")
ax.set_xlabel("x [m]", color="#bbbbbb")
ax.text(X1 - 0.03, S1 - 0.05, "numerical schlieren  |∇ρ| / ρ$_\\infty$", color="w", ha="right", va="top", fontsize=13, zorder=5)
ax.text(X1 - 0.03, S0 + 0.05, "pressure  p / p$_\\infty$", color="k", ha="right", va="bottom", fontsize=13, zorder=5)
c1 = fig.colorbar(im_m, cax=cb1, ticks=[1, 3, 10, 30])
c1.ax.set_yticklabels(["1", "3", "10", "30"])
c2 = fig.colorbar(im_p, cax=cb2, ticks=[0.3, 0.5, 1, 2, 3])
c2.ax.set_yticklabels(["0.3", "0.5", "1", "2", "3"])
for cb in (c1, c2):
    cb.ax.minorticks_off()
    cb.ax.tick_params(colors="#bbbbbb", labelsize=10)
    cb.outline.set_edgecolor("#555555")
c1.set_label("|∇ρ| / ρ$_\\infty$  [1/m]", color="#bbbbbb")
c2.set_label("p / p$_\\infty$", color="#bbbbbb")

axc.plot(t_h, cd_h, color="#555555", lw=1.2)
line_cd, = axc.plot([], [], color="#4fc3f7", lw=2.0)
dot_cd, = axc.plot([], [], "o", color="#4fc3f7", ms=6)
axc.axhline(0.12446, color="#ffb74d", lw=0.8, ls="--")
axc.text(t_h[-1], 0.12446 + 0.012, "steady solution 0.1245", color="#ffb74d", ha="right", fontsize=10)
axc.set_xlim(0, t_h[-1])
axc.set_ylim(-0.17, 0.17)
axc.set_xlabel("physical time [ms]", color="#bbbbbb")
axc.set_ylabel("pressure CD", color="#bbbbbb")

fig.text(0.035, 0.955, "Mach 4.5 at 15 km: impulsive start, the flow establishes around the interceptor",
         color="w", fontsize=19, va="center")
fig.text(0.035, 0.918, "SU2 unsteady 3D Euler (dual time stepping, dt = 10 µs), plane between the fins",
         color="#aaaaaa", fontsize=12.5, va="center")
clock = fig.text(0.895, 0.955, "", color="w", fontsize=18, ha="right", va="center", family="monospace")
travel = fig.text(0.895, 0.918, "", color="#aaaaaa", fontsize=12.5, ha="right", va="center")

SIGMA = 3.0                                          # pixels (2.5 mm each)
HOLD = 50                                            # frames on the final state
frames = list(range(len(files))) + [len(files) - 1] * HOLD


def draw(i):
    f = read_vtu(files[i], {"Density", "Pressure"})
    r = lerp(f["Density"].astype(float)) / RHO_INF
    p = lerp(f["Pressure"].astype(float)) / P_INF
    gr = on_grid(r, Vu, Bu)
    ok = np.isfinite(gr) & ~mask_u                  # smooth first: the raw gradient is constant per mesh triangle
    gr = gaussian_filter(np.where(ok, gr, 0.0), SIGMA) / np.maximum(gaussian_filter(ok * 1.0, SIGMA), 1e-6)
    gy, gx_ = np.gradient(gr, gs_up[1] - gs_up[0], gx[1] - gx[0])
    gm = np.hypot(gx_, gy)
    gp = on_grid(p, Vl, Bl)
    gm[mask_u] = np.nan
    gp[mask_l] = np.nan
    im_m.set_data(np.ma.masked_invalid(gm))
    im_p.set_data(np.ma.masked_invalid(gp))
    tm = (i + 1) * DT_PHYS * 1e3
    k = it_h <= i
    line_cd.set_data(t_h[k], cd_h[k])
    dot_cd.set_data([t_h[k][-1]], [cd_h[k][-1]])
    clock.set_text(f"t = {tm:5.2f} ms")
    travel.set_text(f"freestream air has travelled {V_INF * tm * 1e-3:4.2f} m")


mp4 = os.path.join(OUT, NAME + ".mp4")
gif = os.path.join(OUT, NAME + ".gif")
writer = animation.FFMpegWriter(fps=25, bitrate=7000, extra_args=["-pix_fmt", "yuv420p", "-vcodec", "libx264"])
last = None
with writer.saving(fig, mp4, dpi=100):
    for n, i in enumerate(frames):
        if i != last:
            draw(i)
            last = i
        writer.grab_frame(facecolor=BG)
        if n % 25 == 0:
            print("frame", n, "/", len(frames), flush=True)

vf = "fps=12.5,scale=800:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96[p];[b][p]paletteuse=dither=bayer:bayer_scale=4"
subprocess.run([FFMPEG, "-y", "-loglevel", "error", "-i", mp4, "-vf", vf, "-loop", "0", gif], check=True)
print(f"wrote {mp4} ({os.path.getsize(mp4) / 1e6:.1f} MB) and {gif} ({os.path.getsize(gif) / 1e6:.1f} MB)")

# still frames for checking
for i in (0, 4, 20, 60, 120, len(files) - 1):
    draw(i)
    fig.savefig(os.path.join(OUT, f"{NAME}_t{i:03d}.png"), facecolor=BG)
