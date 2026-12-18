"""Mesh v6: mesh v5 + prism layers on the missile wall, for RANS (Spalart-Allmaras, wall resolved, y+ ~ 1-2).

Usage (from mesh/, with the venv that has gmsh, numpy, scipy):
    ../.venv-post/bin/python aster-3d-v6-bl.py            -> mesh_3d_v6.su2 (+ mesh_3d_v6.msh for checks)

Steps
1. Surface mesh of v5 (aster-3d-v5.geo, OpenCASCADE), saved with all elements and reloaded as a discrete model.
2. Prism layers extruded from the wall mesh (gmsh.model.geo.extrudeBoundaryLayer) with our own normals (bl_normals.py):
   - the normals averaged by Gmsh lie almost flat at the corners where a strake or fin root meets its leading or
     trailing edge -> inverted prisms. Angle-weighted normals corrected so that every adjacent face is "seen" fix that;
   - the layer is thinned near the plate roots (concave 90 deg corners, columns would cross) and on the
     sub-millimetre CAD faces of the base rim; the normals are smoothed there (x > 1.95 m).
3. Tetrahedra between the top of the layer and the farfield, with the v5 size fields.
"""
import os
import sys
import time

import numpy as np
from scipy.spatial import cKDTree
import gmsh

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bl_normals as nm  # noqa: E402

# ---------------------------------------------------------------- parameters
H1 = 3.0e-6          # first cell height [m]: y+ ~ 1.7 with u_tau ~ 42 m/s, nu ~ 7.3e-5 m2/s (flat-plate estimate)
GROWTH = 1.25
NLAYERS = 30         # total 9.7 mm, last layer 1.9 mm. Fits in RAM with the MPI build of SU2 (12.4 GB was 4 serial copies)
SMIN, RAMP = 0.10, 0.05   # thickness x0.1 at the plate roots, back to x1 at 5 cm from them
EDGE_MAX = 3e-3      # on wall edges shorter than this, total thickness <= edge length (floor 0.03)
NSMOOTH = 30         # smoothing passes of the normals near the base (x > 1.95 m)
OUT = "mesh_3d_v6"

t_start = time.time()
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 1)
gmsh.option.setNumber("General.Verbosity", 3)
gmsh.option.setNumber("Geometry.Tolerance", 1e-12)          # thinned first cells are ~1e-7 m: avoid merging their nodes
gmsh.option.setNumber("Geometry.ToleranceBoolean", 1e-12)

# ---------------------------------------------------------------- 1. surface mesh of v5
gmsh.open("aster-3d-v5.geo")
gmsh.model.mesh.generate(2)
gmsh.option.setNumber("Mesh.SaveAll", 1)
gmsh.write("_v6_surface.msh")
gmsh.clear()
gmsh.option.setNumber("Geometry.Tolerance", 1e-12)
gmsh.merge("_v6_surface.msh")
os.remove("_v6_surface.msh")
gmsh.option.setNumber("Mesh.SaveAll", 0)

phys = {gmsh.model.getPhysicalName(d, t): (d, t) for d, t in gmsh.model.getPhysicalGroups()}
wall = [int(s) for s in gmsh.model.getEntitiesForPhysicalGroup(*phys["wall"])]
far = [int(s) for s in gmsh.model.getEntitiesForPhysicalGroup(*phys["farfield"])]
gmsh.model.removePhysicalGroups()
gmsh.model.removeEntities(gmsh.model.getEntities(3))
print(f"wall surfaces {len(wall)}, farfield surfaces {len(far)}")

# ---------------------------------------------------------------- 2. prism layers
heights = np.cumsum(H1 * GROWTH ** np.arange(NLAYERS))
print(f"layers {NLAYERS}: first {H1 * 1e6:.1f} um, last {H1 * GROWTH ** (NLAYERS - 1) * 1e3:.2f} mm, "
      f"total {heights[-1] * 1e3:.2f} mm")

nt, nc, _ = gmsh.model.mesh.getNodes()
X = np.zeros((int(nt.max()) + 1, 3))
X[nt.astype(np.int64)] = nc.reshape(-1, 3)
tris, ent = nm.wall_triangles(gmsh, wall)
nodes, normals, worst = nm.robust_normals(X, tris, ent, nm.make_ref(X, tris, ent), n_smooth=NSMOOTH,
                                          smooth_mask=lambda P: P[:, 0] > 1.95)
print(f"normals: min over nodes of n.n_face = {worst.min():.3f}")

P = X[nodes]
r, th = np.hypot(P[:, 1], P[:, 2]), np.arctan2(P[:, 2], P[:, 1])
d_plane = np.min([np.abs(r * np.sin(th - a)) for a in np.radians([0, 90, 180, 270])], axis=0)
root = (r < 0.0905) & (d_plane < 0.004) & (P[:, 0] > 0.44) & (P[:, 0] < 2.001)
d_root, _ = cKDTree(P[root]).query(P)
scale = SMIN + (1 - SMIN) * np.clip(d_root / RAMP, 0, 1) ** 1.5
emin = np.full(X.shape[0], np.inf)
for i, j in ((0, 1), (1, 2), (2, 0)):
    L = np.linalg.norm(X[tris[:, i]] - X[tris[:, j]], axis=1)
    np.minimum.at(emin, tris[:, i], L)
    np.minimum.at(emin, tris[:, j], L)
cap = np.where(emin[nodes] < EDGE_MAX, np.clip(emin[nodes] / heights[-1], 0.03, 1.0), 1.0)
scale = np.minimum(scale, cap)
print(f"thinned nodes: {(scale < 0.99).sum()} of {len(nodes)} (plate roots {root.sum()}, short edges {(cap < 1).sum()})")

view = gmsh.view.add("bl_normals")
gmsh.view.addHomogeneousModelData(view, 0, gmsh.model.getCurrent(), "NodeData", nodes,
                                  (normals * scale[:, None]).ravel(), numComponents=3)
gmsh.option.setNumber("Geometry.ExtrudeReturnLateralEntities", 0)
ext = gmsh.model.geo.extrudeBoundaryLayer([(2, s) for s in wall], [1] * NLAYERS, list(heights), True, False,
                                          gmsh.view.getIndex(view))
tops = [t for d, t in ext if d == 2]
bl_vols = [t for d, t in ext if d == 3]

# ---------------------------------------------------------------- 3. outer tetrahedral volume
loop_far = gmsh.model.geo.addSurfaceLoop(far)
loop_top = gmsh.model.geo.addSurfaceLoop(tops)
v_out = gmsh.model.geo.addVolume([loop_far, loop_top])
gmsh.model.geo.synchronize()
# (the view must stay alive until the mesh is generated: Gmsh reads it while extruding)

gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
f = gmsh.model.mesh.field
f.add("Distance", 1); f.setNumbers(1, "SurfacesList", tops); f.setNumber(1, "Sampling", 100)
f.add("Threshold", 2); f.setNumber(2, "InField", 1)
f.setNumber(2, "SizeMin", 0.012); f.setNumber(2, "SizeMax", 0.22)
f.setNumber(2, "DistMin", 0.015); f.setNumber(2, "DistMax", 0.5)
f.add("Ball", 3)
for k, v in (("Radius", 0.04), ("VIn", 0.0025), ("VOut", 0.22), ("XCenter", 0), ("YCenter", 0), ("ZCenter", 0)):
    f.setNumber(3, k, v)
f.add("Box", 5)
for k, v in (("VIn", 0.020), ("VOut", 0.22), ("XMin", 1.95), ("XMax", 3.5), ("YMin", -0.3), ("YMax", 0.3),
             ("ZMin", -0.3), ("ZMax", 0.3), ("Thickness", 0.3)):
    f.setNumber(5, k, v)
rim = [t for d, t in gmsh.model.getEntitiesInBoundingBox(1.98, -0.2, -0.2, 2.015, 0.2, 0.2, 1)]
f.add("Distance", 6); f.setNumbers(6, "CurvesList", rim); f.setNumber(6, "Sampling", 200)
f.add("Threshold", 7); f.setNumber(7, "InField", 6)
f.setNumber(7, "SizeMin", 0.002); f.setNumber(7, "SizeMax", 0.22)
f.setNumber(7, "DistMin", 0.002); f.setNumber(7, "DistMax", 0.04)
f.add("Min", 4); f.setNumbers(4, "FieldsList", [2, 3, 5, 7])
f.setAsBackgroundMesh(4)

gmsh.model.mesh.generate(3)

gmsh.model.addPhysicalGroup(2, wall, name="wall")
gmsh.model.addPhysicalGroup(2, far, name="farfield")
gmsh.model.addPhysicalGroup(3, bl_vols + [v_out], name="fluid")

# ---------------------------------------------------------------- checks and output
nn = len(gmsh.model.mesh.getNodes()[0])
print(f"nodes: {nn}")
ok = True
for ty, et in zip(*gmsh.model.mesh.getElements(3)[:2]):
    name = gmsh.model.mesh.getElementProperties(ty)[0]
    q = np.array(gmsh.model.mesh.getElementQualities(et, "minSJ"))
    print(f"{name:12s} {len(et):9d}  minSJ min {q.min():.4f}  n<0: {(q < 0).sum()}  n<0.01: {(q < 0.01).sum()}")
    ok &= bool(q.min() > 0)
print("ALL ELEMENTS VALID" if ok else "INVALID ELEMENTS: do not use this mesh")
gmsh.write(OUT + ".msh")
gmsh.write(OUT + ".su2")
print(f"wrote {OUT}.su2 and {OUT}.msh in {time.time() - t_start:.0f} s")
gmsh.finalize()
