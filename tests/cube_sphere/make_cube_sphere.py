#!/usr/bin/env python3
"""Cube in a spherical far field, written as an enGrid Blender export (.begc).

  make_cube_sphere.py [OUT.begc] [--side a] [--radius R] [--n-cube N] [--n-lat M] [--n-lon K] [--one-patch]

The cube (side a, centred at the origin, axis aligned) is the wall: twelve sharp 90-degree edges and eight corners.
Its six faces are six parts cube_xm .. cube_zp (one boundary code each, so the surface mesher keeps the edges as
patch boundaries); with --one-patch the whole cube is one part "cube" and every edge is a feature inside a patch.
The far field is a sphere of radius R, tessellated as a latitude/longitude grid with fan caps at the poles.
Face indices in a .begc are global across the file (engrid-begc-degenerate-faces.md); the reader numbers the
boundary codes in alphabetical part order.
"""
import argparse, numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("out", nargs="?", default="cube_sphere.begc")
ap.add_argument("--side", type=float, default=1.0)
ap.add_argument("--radius", type=float, default=5.0)
ap.add_argument("--n-cube", type=int, default=10, help="segments per cube edge")
ap.add_argument("--n-lat", type=int, default=24, help="latitude bands of the sphere")
ap.add_argument("--n-lon", type=int, default=48, help="longitude segments of the sphere")
ap.add_argument("--one-patch", action="store_true", help="the cube as one part (edges are in-patch features)")
a = ap.parse_args()

h = 0.5 * a.side
N = a.n_cube
parts = []   # (name, points (n,3), faces list of index lists) -- indices local to the part

# cube faces: (name, origin corner, u direction, v direction); u x v points outward, the triangles are wound the
# other way round: the normals must point out of the fluid, i.e. INTO the cube. The batch driver orients each closed
# shell consistently and flips everything only if the total enclosed volume is negative, so an inner shell has to be
# inward in the file (the sphere_box.begc export has its sphere at -0.52, its box at +600).
axes = {
    "cube_xm": (np.array([-h, -h, -h]), np.array([0, 0, 1]), np.array([0, 1, 0])),
    "cube_xp": (np.array([ h, -h, -h]), np.array([0, 1, 0]), np.array([0, 0, 1])),
    "cube_ym": (np.array([-h, -h, -h]), np.array([1, 0, 0]), np.array([0, 0, 1])),
    "cube_yp": (np.array([-h,  h, -h]), np.array([0, 0, 1]), np.array([1, 0, 0])),
    "cube_zm": (np.array([-h, -h, -h]), np.array([0, 1, 0]), np.array([1, 0, 0])),
    "cube_zp": (np.array([-h, -h,  h]), np.array([1, 0, 0]), np.array([0, 1, 0])),
}
cube_pts, cube_faces = [], []
for name, (o, u, v) in axes.items():
    pts = np.array([o + a.side * (i / N) * u + a.side * (j / N) * v for i in range(N + 1) for j in range(N + 1)])
    faces = []
    for i in range(N):
        for j in range(N):
            p00, p01 = i * (N + 1) + j, i * (N + 1) + j + 1
            p10, p11 = (i + 1) * (N + 1) + j, (i + 1) * (N + 1) + j + 1
            faces.append([p00, p11, p10])
            faces.append([p00, p01, p11])
    if a.one_patch:
        n0 = len(cube_pts)
        cube_pts += list(pts)
        cube_faces += [[k + n0 for k in f] for f in faces]
    else:
        parts.append((name, pts, faces))
if a.one_patch:
    parts.append(("cube", np.array(cube_pts), cube_faces))

# sphere: latitude rings between the poles, fans at the poles; normals point outward (away from the fluid: the
# batch driver re-orients every part consistently from the enclosed volume)
R, M, K = a.radius, a.n_lat, a.n_lon
theta = np.linspace(0, np.pi, M + 1)[1:-1]          # rings without the poles
phi = np.linspace(0, 2 * np.pi, K, endpoint=False)
ring = np.array([[R * np.sin(t) * np.cos(p), R * np.sin(t) * np.sin(p), R * np.cos(t)] for t in theta for p in phi])
pts = np.vstack([ring, [[0, 0, R]], [[0, 0, -R]]])
north, south = len(ring), len(ring) + 1
faces = []
for j in range(K):                                   # north cap
    faces.append([north, j, (j + 1) % K])
for i in range(len(theta) - 1):
    for j in range(K):
        a0, a1 = i * K + j, i * K + (j + 1) % K
        b0, b1 = (i + 1) * K + j, (i + 1) * K + (j + 1) % K
        faces.append([a0, b1, a1])
        faces.append([a0, b0, b1])
last = (len(theta) - 1) * K
for j in range(K):                                   # south cap
    faces.append([south, last + (j + 1) % K, last + j])
parts.append(("farfield", pts, faces))

parts.sort(key=lambda p: p[0])
with open(a.out, "w") as f:
    f.write(f"{len(parts)}\n")
    for name, _, _ in parts:
        f.write(f"{name}\n")
    offset = 0
    for name, p, fc in parts:
        f.write(f"{len(p)} {len(fc)}\n")
        for q in p:
            f.write(f"{q[0]:.9g} {q[1]:.9g} {q[2]:.9g}\n")
        for face in fc:
            f.write(" ".join([str(len(face))] + [str(k + offset) for k in face]) + "\n")
        offset += len(p)
n_pts = sum(len(p) for _, p, _ in parts); n_fc = sum(len(fc) for _, _, fc in parts)
print(f"{a.out}: {len(parts)} parts ({', '.join(n for n, _, _ in parts)}), {n_pts} points, {n_fc} faces; "
      f"cube side {a.side}, sphere radius {R}")
