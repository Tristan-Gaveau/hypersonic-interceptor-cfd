"""Robust extrusion normals for the prism layers of mesh v6 (used by aster-3d-v6-bl.py).

angle-weighted vertex normals, oriented outward by ray casting, Laplacian smoothing (optional, masked),
then corrected until every adjacent wall face is "seen" (n . n_face >= target)."""
import numpy as np


def wall_triangles(gmsh, wall):
    tris, ent = [], []
    for s in wall:
        types, _, en = gmsh.model.mesh.getElements(2, s)
        for t, n in zip(types, en):
            if t == 2:
                tri = n.reshape(-1, 3).astype(np.int64)
                tris.append(tri)
                ent.append(np.full(len(tri), s))
    return np.concatenate(tris), np.concatenate(ent)


def robust_normals(X, tris, ent, ref_point_out, n_iter=200, target=0.35, n_smooth=0, smooth_mask=None):
    """X: node coords indexed by tag. ref_point_out(c, n) -> +1/-1 orientation per entity from a reference.
    Returns dict node_tag -> unit normal."""
    a, b, c = X[tris[:, 0]], X[tris[:, 1]], X[tris[:, 2]]
    fn = np.cross(b - a, c - a)
    fn /= np.linalg.norm(fn, axis=1)[:, None]
    # orientation per entity: majority vote against the reference outward direction
    sign_face = ref_point_out((a + b + c) / 3, fn)
    for s in np.unique(ent):
        m = ent == s
        fn[m] *= 1.0 if np.mean(sign_face[m]) >= 0 else -1.0
    # angle-weighted vertex normals
    nodes = np.unique(tris)
    idx = -np.ones(X.shape[0], np.int64)
    idx[nodes] = np.arange(len(nodes))
    N = np.zeros((len(nodes), 3))
    for k in range(3):
        p, q, r = X[tris[:, k]], X[tris[:, (k + 1) % 3]], X[tris[:, (k + 2) % 3]]
        u, v = q - p, r - p
        ang = np.arccos(np.clip((u * v).sum(1) / np.linalg.norm(u, axis=1) / np.linalg.norm(v, axis=1), -1, 1))
        np.add.at(N, idx[tris[:, k]], fn * ang[:, None])
    N /= np.linalg.norm(N, axis=1)[:, None]
    # visibility correction: push n until n . nf >= target for every adjacent face
    rows = np.concatenate([idx[tris[:, k]] for k in range(3)])
    fns = np.concatenate([fn, fn, fn])
    ei = np.concatenate([idx[tris[:, k]] for k in range(3)])
    ej = np.concatenate([idx[tris[:, (k + 1) % 3]] for k in range(3)])
    sm = np.ones(len(nodes), bool) if smooth_mask is None else smooth_mask(X[nodes])

    def visibility(N):
        for _ in range(n_iter):
            dot = (N[rows] * fns).sum(1)
            deficit = np.clip(target - dot, 0, None)
            if deficit.max() < 1e-4:
                break
            push = np.zeros_like(N)
            np.add.at(push, rows, fns * deficit[:, None])
            N += 0.5 * push
            N /= np.linalg.norm(N, axis=1)[:, None]
        return N

    for _ in range(n_smooth):      # Laplacian smoothing of the directions, then visibility again
        N = visibility(N)
        acc = np.zeros_like(N)
        np.add.at(acc, ei, N[ej]); np.add.at(acc, ej, N[ei])
        acc /= np.linalg.norm(acc, axis=1)[:, None]
        N[sm] = 0.5 * N[sm] + 0.5 * acc[sm]
        N /= np.linalg.norm(N, axis=1)[:, None]
    N = visibility(N)
    dot = (N[rows] * fns).sum(1)
    worst = np.full(len(nodes), 1.0)
    np.minimum.at(worst, rows, dot)
    return nodes, N, worst


def inside_closed(P, A, B, C, rng=np.random.default_rng(0)):
    """Ray-casting inside test of points P against a closed triangle mesh (A, B, C vertex arrays)."""
    d = rng.normal(size=3); d /= np.linalg.norm(d)
    e1, e2 = B - A, C - A
    h = np.cross(d, e2)
    det = (e1 * h).sum(1)
    ok = np.abs(det) > 1e-14
    inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
    out = np.zeros(len(P), bool)
    for i, p in enumerate(P):
        s = p - A
        u = (s * h).sum(1) * inv
        q = np.cross(s, e1)
        v = (q * d).sum(1) * inv   # q . d
        t = (e2 * q).sum(1) * inv
        hit = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0)
        out[i] = hit.sum() % 2 == 1
    return out


def make_ref(X, tris, ent, eps=5e-4, per_entity=15):
    A, B, C = X[tris[:, 0]], X[tris[:, 1]], X[tris[:, 2]]

    def ref(cent, fn):
        sign = np.zeros(len(cent))
        rng = np.random.default_rng(1)
        for s in np.unique(ent):
            ii = np.where(ent == s)[0]
            pick = rng.choice(ii, size=min(per_entity, len(ii)), replace=False)
            ins = inside_closed(cent[pick] + eps * fn[pick], A, B, C)
            sign[ii] = -1.0 if ins.mean() > 0.5 else 1.0
        return sign
    return ref
