#!/usr/bin/env python3
"""Pipe with a constriction, written as an enGrid Blender export (.begc): parts inlet, outlet, wall.

  make_pipe.py [OUT.begc] [--radius R] [--throat r] [--length L] [--width w] [--n-azimuth N] [--n-axial M]

Radius profile r(x) = R - (R - r_throat) * 0.5*(1 + cos(pi*x/w)) for |x| < w, else R; the pipe runs from
x = -L/2 to +L/2 with the throat at x = 0. The wall is a body of revolution about x, the ends are flat discs
triangulated as fans. Face indices in a .begc are global (engrid-begc-degenerate-faces.md).
"""
import sys, argparse, numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("out", nargs="?", default="pipe_constriction.begc")
ap.add_argument("--radius", type=float, default=1.0)
ap.add_argument("--throat", type=float, default=0.35)
ap.add_argument("--length", type=float, default=8.0)
ap.add_argument("--width", type=float, default=1.5, help="half-length of the constriction")
ap.add_argument("--n-azimuth", type=int, default=96)
ap.add_argument("--n-axial", type=int, default=240)
ap.add_argument("--closed", action="store_true", help="the end discs belong to the wall: a closed cavity, no adjacent patches")
a = ap.parse_args()

R, rt, L, w, N, M = a.radius, a.throat, a.length, a.width, a.n_azimuth, a.n_axial

def radius(x):
    x = np.asarray(x, float)
    r = np.full_like(x, R)
    m = np.abs(x) < w
    r[m] = R - (R - rt) * 0.5 * (1 + np.cos(np.pi * x[m] / w))
    return r

# axial stations: denser in the constriction so the tessellation follows the curvature
xs = np.linspace(-L/2, L/2, M + 1)
rs = radius(xs)
phi = np.linspace(0, 2*np.pi, N, endpoint=False)

parts = []   # (name, points (n,3), faces list of index lists) -- indices local to the part

# wall: ring i = station i, node (i, j) -> i*N + j
pts = np.array([[x, r*np.cos(p), r*np.sin(p)] for x, r in zip(xs, rs) for p in phi])
faces = []
for i in range(M):
    for j in range(N):
        a0, a1 = i*N + j, i*N + (j+1) % N
        b0, b1 = (i+1)*N + j, (i+1)*N + (j+1) % N
        faces.append([a0, b0, b1])
        faces.append([a0, b1, a1])
parts.append(("wall", pts, faces))

# end discs: fan around the axis point; the rim nodes duplicate the wall's ring nodes (the reader merges by position)
for name, i_st in (("inlet", 0), ("outlet", M)):
    x, r = xs[i_st], rs[i_st]
    rim = np.array([[x, r*np.cos(p), r*np.sin(p)] for p in phi])
    pts_d = np.vstack([rim, [[x, 0.0, 0.0]]])
    c = N
    faces_d = [[j, (j+1) % N, c] for j in range(N)]
    parts.append((name, pts_d, faces_d))

# a closed pipe: the end discs join the wall part (one part name -> one boundary code)
if a.closed:
    merged = {}
    for name, p, fc in parts:
        name = "wall"
        if name not in merged:
            merged[name] = [np.zeros((0, 3)), []]
        n0 = len(merged[name][0])
        merged[name][0] = np.vstack([merged[name][0], p])
        merged[name][1] += [[k + n0 for k in f] for f in fc]
    parts = [(n, v[0], v[1]) for n, v in merged.items()]

# write (parts sorted by name: the reader numbers boundary codes alphabetically)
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
print(f"{a.out}: {len(parts)} parts, {n_pts} points, {n_fc} faces; R {R}, throat {rt}, L {L}, constriction half-length {w}")
