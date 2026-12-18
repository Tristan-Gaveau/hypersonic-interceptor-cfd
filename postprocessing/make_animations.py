"""Animations of the steady 3D Euler solution (Mach 4.5, 15 km), for the README (GIF) and LinkedIn (MP4).

Usage (from the project root):
    .venv-post/bin/python post/make_animations.py results_3d_euler_v5 figures_3d

1. flow-particles : tracer particles carried by the computed velocity field, in the 45° plane through the axis
                    (a symmetry plane between the fins, so the particles never leave it).
2. section-sweep  : a cross-section plane x = const travelling from the nose to the wake, coloured by p/p_inf.

The flow itself is steady: the motion shows the particles following the computed streamlines, in slow motion.
Needs numpy, scipy, matplotlib and imageio-ffmpeg (for the ffmpeg binary).
"""
import os
import re
import subprocess
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import animation
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LogNorm
from scipy.interpolate import LinearNDInterpolator, RegularGridInterpolator
import imageio_ffmpeg

P_INF, V_INF = 12112.0, 1328.0
RES = sys.argv[1] if len(sys.argv) > 1 else "results_3d_euler_v5"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figures_3d"
FFMPEG = imageio_ffmpeg.get_ffmpeg_exe()
plt.rcParams["animation.ffmpeg_path"] = FFMPEG
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(1)
EDGES = np.array([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
BODY_GREY, BG = "#2b2b2b", "#0e1117"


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


def plane_cut(d, tets):
    """Edges of the tetrahedra crossed by the plane d = 0. Returns (tet ids, edge mask (n,6), a, c, w)."""
    dt = d[tets]
    cut = np.where((dt.min(1) < 0) & (dt.max(1) > 0))[0]
    t = tets[cut]
    a, c = t[:, EDGES[:, 0]], t[:, EDGES[:, 1]]
    da, dc = d[a], d[c]
    cross = (da < 0) != (dc < 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = np.where(cross, da / (da - dc), 0.0)
    return cut, cross, a, c, w


def to_mp4_and_gif(anim, name, fps, gif_width=800, gif_fps=12):
    mp4 = os.path.join(OUT, name + ".mp4")
    gif = os.path.join(OUT, name + ".gif")
    anim.save(mp4, writer=animation.FFMpegWriter(fps=fps, bitrate=6000,
                                                 extra_args=["-pix_fmt", "yuv420p", "-vcodec", "libx264"]))
    vf = f"fps={gif_fps},scale={gif_width}:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96[p];[b][p]paletteuse=dither=bayer:bayer_scale=4"
    subprocess.run([FFMPEG, "-y", "-loglevel", "error", "-i", mp4, "-vf", vf, "-loop", "0", gif], check=True)
    print(f"  wrote {mp4} ({os.path.getsize(mp4) / 1e6:.1f} MB) and {gif} ({os.path.getsize(gif) / 1e6:.1f} MB)")


print("Reading", RES)
flow = read_vtu(os.path.join(RES, "flow_p2.vtu"))
P = flow["points"].astype(float)
tets = flow["connectivity"].reshape(-1, 4)
rho = flow["Density"].astype(float)
U = flow["Momentum"].astype(float) / rho[:, None]
MACH = flow["Mach"].astype(float)
PRES = flow["Pressure"].astype(float) / P_INF

surf = read_vtu(os.path.join(RES, "surface_p2.vtu"))
SP = surf["points"].astype(float)
STRI = surf["connectivity"].reshape(-1, 3)

# =========================================================== 1. particles in the 45° plane
print("Animation 1: particles")
phi = np.radians(45.0)
d = -np.sin(phi) * P[:, 1] + np.cos(phi) * P[:, 2]
s = np.cos(phi) * P[:, 1] + np.sin(phi) * P[:, 2]
us = np.cos(phi) * U[:, 1] + np.sin(phi) * U[:, 2]
cut, cross, a, c, w = plane_cut(d, tets)
a, c, w = a[cross], c[cross], w[cross]
key = np.unique(np.sort(np.c_[a, c], axis=1), axis=0, return_index=True)[1]   # each crossed edge once
a, c, w = a[key], c[key], w[key]
lerp = lambda f: f[a] + w * (f[c] - f[a])
XS = np.c_[lerp(P[:, 0]), lerp(s)]
interp = LinearNDInterpolator(XS, np.c_[lerp(U[:, 0]), lerp(us), lerp(MACH)])

# body radius profile between the fins (theta = 45° and -135°)
sr = np.hypot(SP[:, 1], SP[:, 2])
sth = np.degrees(np.arctan2(SP[:, 2], SP[:, 1]))
kb = ((np.abs(sth - 45) < 4) | (np.abs(sth + 135) < 4)) & (sr < 0.1)
xb = np.linspace(0, 2.0, 401)
rb = np.array([sr[kb & (np.abs(SP[:, 0] - x) < 0.006)].max(initial=0.0) for x in xb])
rb = np.maximum.accumulate(rb)        # the body radius never decreases along x (fills empty bins)
inside = lambda x, y: (x >= 0) & (x <= 2.0) & (np.abs(y) <= np.interp(x, xb, rb) + 1e-3)

X0, X1, S0, S1 = -0.12, 2.85, -0.36, 0.36
gx, gs = np.linspace(X0, X1, 1500), np.linspace(S0, S1, 380)
GX, GS = np.meshgrid(gx, gs)
G = interp(GX, GS)
body = inside(GX, GS)
G[body] = np.nan
mach_img = np.ma.masked_invalid(G[..., 2])
ux = np.nan_to_num(G[..., 0]); uy = np.nan_to_num(G[..., 1])
fu = RegularGridInterpolator((gs, gx), ux, bounds_error=False, fill_value=V_INF)
fv = RegularGridInterpolator((gs, gx), uy, bounds_error=False, fill_value=0.0)

N, FRAMES, FPS, TRAIL = 1500, 300, 30, 7
DT = 0.012 / V_INF                    # a freestream particle moves 12 mm per frame
life_max = 260


def spawn(n, anywhere=False):
    x = rng.uniform(X0, X1, n) if anywhere else rng.uniform(X0, X0 + 0.05, n)
    y = np.where(rng.random(n) < 0.6, rng.uniform(-0.16, 0.16, n), rng.uniform(S0, S1, n))
    return x, y


px, py = spawn(N, anywhere=True)
age = rng.integers(0, life_max, N)
ok = ~inside(px, py)
while (~ok).any():
    px[~ok], py[~ok] = spawn((~ok).sum(), anywhere=True); ok = ~inside(px, py)
hist = [np.c_[px, py]] * TRAIL

fig = plt.figure(figsize=(12.8, 3.9), facecolor=BG)
ax = fig.add_axes([0.0, 0.0, 1.0, 0.86])
ax.set_facecolor(BODY_GREY)
im = ax.imshow(mach_img, extent=(X0, X1, S0, S1), origin="lower", cmap="turbo", vmin=0, vmax=4.6,
               interpolation="bilinear", aspect="equal")
ax.set_xlim(X0, X1); ax.set_ylim(S0, S1); ax.axis("off")
streaks = LineCollection([], colors="white", linewidths=0.9, alpha=0.75)
ax.add_collection(streaks)
heads = ax.scatter([], [], s=2.5, c="white", lw=0)
cax = fig.add_axes([0.80, 0.91, 0.17, 0.03])
cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_label("Mach", color="w", fontsize=9)
cb.ax.tick_params(colors="w", labelsize=8)
fig.text(0.015, 0.935, "Mach 4.5 at 15 km: flow around an interceptor (SU2, 3D Euler)", color="w", fontsize=13)
fig.text(0.015, 0.885, f"Tracer particles in the computed velocity field, plane between the fins. "
                       f"Slow motion: 1 s of video = {FPS * DT * 1e3:.2f} ms of flight.", color="#bbbbbb", fontsize=9)


def step(frame):
    global px, py, age, hist
    for _ in range(2):                 # RK2, two sub-steps per frame
        h = DT / 2
        q = np.c_[py, px]
        kx, ky = fu(q), fv(q)
        mx, my = px + 0.5 * h * kx, py + 0.5 * h * ky
        q = np.c_[my, mx]
        px, py = px + h * fu(q), py + h * fv(q)
    age += 1
    dead = (px > X1) | (py < S0) | (py > S1) | inside(px, py) | (age > life_max)
    n = dead.sum()
    if n:
        px[dead], py[dead] = spawn(n)
        age[dead] = 0
        for hh in hist:
            hh[dead] = np.c_[px[dead], py[dead]]
    hist = hist[1:] + [np.c_[px, py]]
    streaks.set_segments(np.stack(hist, axis=1))
    heads.set_offsets(hist[-1])
    return streaks, heads


for _ in range(140):                   # warm-up so the first frame already looks established
    step(0)
anim = animation.FuncAnimation(fig, step, frames=FRAMES, interval=1000 / FPS, blit=False)
to_mp4_and_gif(anim, "3d-flow-particles", FPS)
plt.close(fig)

# =========================================================== 2. cross-section sweep
print("Animation 2: section sweep")
xs_frames = np.r_[np.linspace(-0.04, 0.45, 70), np.linspace(0.45, 2.0, 90)[1:], np.linspace(2.0, 2.7, 45)[1:]]
fig = plt.figure(figsize=(9.6, 5.4), facecolor=BG)
ax = fig.add_axes([0.03, 0.04, 0.55, 0.82]); ax.set_facecolor(BODY_GREY)
ax2 = fig.add_axes([0.62, 0.55, 0.36, 0.25]); ax2.set_facecolor(BG)
cax = fig.add_axes([0.64, 0.30, 0.32, 0.03])
norm = LogNorm(0.3, 6)
pc = PolyCollection([], cmap="viridis", norm=norm, edgecolors="none", antialiased=False)
ax.add_collection(pc)
ax.set_xlim(-0.42, 0.42); ax.set_ylim(-0.42, 0.42); ax.set_aspect("equal"); ax.axis("off")
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="viridis"), cax=cax, orientation="horizontal")
cb.set_ticks([0.3, 0.5, 1, 2, 4, 6]); cb.set_ticklabels(["0.3", "0.5", "1", "2", "4", "6"]); cb.ax.minorticks_off()
cb.set_label("p / p∞", color="w"); cb.ax.tick_params(colors="w", labelsize=8)
# side view silhouette with the moving plane
side = np.abs(SP[:, 2]) < 0.004
ax2.scatter(SP[side, 0], SP[side, 1], s=0.3, c="#9aa0a6", lw=0)
ax2.set_xlim(-0.1, 2.75); ax2.set_ylim(-0.25, 0.25); ax2.set_aspect("equal"); ax2.axis("off")
line = ax2.axvline(0, color="#ff6b35", lw=2)
label = fig.text(0.62, 0.84, "", color="w", fontsize=11)
fig.text(0.03, 0.92, "Mach 4.5 interceptor: cross-sections from nose to wake (SU2, 3D Euler)", color="w", fontsize=13)
fig.text(0.62, 0.20, "Ring = conical shock from the nose\nCross = 4 fins, seen end-on\n"
                     "Dark centre behind the base = low-pressure wake", color="#bbbbbb", fontsize=9, va="top")


def section(i):
    x0 = xs_frames[i]
    cut, cross, a, c, w = plane_cut(P[:, 0] - x0, tets)
    y = P[a, 1] + w * (P[c, 1] - P[a, 1]); z = P[a, 2] + w * (P[c, 2] - P[a, 2])
    v = PRES[a] + w * (PRES[c] - PRES[a])
    y[~cross] = np.nan; z[~cross] = np.nan; v[~cross] = np.nan
    cy, cz = np.nanmean(y, 1, keepdims=True), np.nanmean(z, 1, keepdims=True)
    ang = np.where(cross, np.arctan2(z - cz, y - cy), np.inf)
    o = np.argsort(ang, axis=1)
    y, z = np.take_along_axis(y, o, 1), np.take_along_axis(z, o, 1)
    nv = cross.sum(1)
    polys = [np.c_[y[j, :k], z[j, :k]] for j, k in enumerate(nv)]
    pc.set_verts(polys); pc.set_array(np.nanmean(v, 1))
    line.set_xdata([x0, x0])
    label.set_text(f"x = {x0:5.2f} m")
    return pc, line, label


anim = animation.FuncAnimation(fig, section, frames=len(xs_frames), interval=1000 / 20)
to_mp4_and_gif(anim, "3d-section-sweep", 20, gif_width=760, gif_fps=12)
plt.close(fig)
