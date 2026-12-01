#!/usr/bin/env python3
"""Two stages touching cap on cap and a fin buried in the first, written as a Wavefront OBJ: the regression case of
the repair stage (engrid --batch ... --repair).

  make_touching.py [OUT.obj] [--segments N] [--rotate DEG]

S1 is a cylinder of radius 1 from x = -2 to 0, S2 a cylinder of radius 1 from x = 0 to 1 whose polygon is rotated by
half a segment against S1's (--rotate), so the two caps at x = 0 coincide as planes but share no node and their rims
cross each other by the sagitta (4.8 mm at 32 segments): a touching pair the stitch has to merge, as the stage
interfaces of a launcher exported stage by stage. The fin is a box 0.2 thick, 0.6 long and 0.5 high whose root sits
0.1 inside S1's wall: an overlap the exact union joins to S1 (thick enough for the classical prism layer of the
regression settings; a 0.05 fin folded the layer top at its tip, TetGen refused the self-intersection). Every object is a
closed shell of its own; S1's caps and S2's caps are 32-gons (polygons, the reader fans them).
"""
import argparse, math

ap = argparse.ArgumentParser()
ap.add_argument("out", nargs="?", default="touching.obj")
ap.add_argument("--segments", type=int, default=32)
ap.add_argument("--rotate", type=float, default=None, help="rotation of S2's polygon in degrees (default half a segment)")
a = ap.parse_args()
N = a.segments
rot = (180.0/N) if a.rotate is None else a.rotate

verts = []
objects = []   # (name, [face index lists, 1-based into verts])

def cylinder(name, x0, x1, r, phase_deg):
    base = len(verts)
    ring0, ring1 = [], []
    for i in range(N):
        phi = math.radians(phase_deg) + 2*math.pi*i/N
        y, z = r*math.cos(phi), r*math.sin(phi)
        verts.append((x0, y, z)); ring0.append(base + 2*i + 1)
        verts.append((x1, y, z)); ring1.append(base + 2*i + 2)
    faces = []
    for i in range(N):
        j = (i + 1) % N
        # wall quad, wound so that the normal points outward (+r): from ring0 to ring1 along +x
        faces.append([ring0[i], ring0[j], ring1[j], ring1[i]])
    faces.append(list(reversed(ring0)))   # cap at x0: normal -x
    faces.append(ring1)                   # cap at x1: normal +x
    objects.append((name, faces))

def box(name, xa, xb, ya, yb, za, zb):
    base = len(verts)
    corners = [(xa, ya, za), (xb, ya, za), (xb, yb, za), (xa, yb, za), (xa, ya, zb), (xb, ya, zb), (xb, yb, zb), (xa, yb, zb)]
    for c in corners:
        verts.append(c)
    q = lambda *k: [base + i + 1 for i in k]
    faces = [q(0, 3, 2, 1), q(4, 5, 6, 7), q(0, 1, 5, 4), q(1, 2, 6, 5), q(2, 3, 7, 6), q(3, 0, 4, 7)]
    objects.append((name, faces))

cylinder("S1", -2.0, 0.0, 1.0, 0.0)
cylinder("S2",  0.0, 1.0, 1.0, rot)
box("fin", -1.5, -0.9, -0.1, 0.1, 0.9, 1.4)   # the root 0.1 inside S1's wall (inradius 0.9952 at 32 segments)

with open(a.out, "w") as f:
    f.write("# tests/repair/make_touching.py: two touching stages and a buried fin (enGrid repair stage regression)\n")
    for v in verts:
        f.write("v %.9g %.9g %.9g\n" % v)
    for name, faces in objects:
        f.write("o %s\n" % name)
        for face in faces:
            f.write("f " + " ".join(str(i) for i in face) + "\n")
print("%s: %d vertices, %d faces, %d objects" % (a.out, len(verts), sum(len(fc) for _, fc in objects), len(objects)))
