#!/usr/bin/env python3
"""Writes box3.msh: a 100 m box in three regions along x (limits at 45 and 55 m), gmsh format 2.2.
Surface ids: 1 bottom, 2 top, 3 y=0, 4 x=100, 5 y=100, 6 x=0."""
import itertools
import numpy as np

XS = [0.0, 15.0, 30.0, 45.0, 50.0, 55.0, 70.0, 85.0, 100.0]
YS = [0.0, 25.0, 50.0, 75.0, 100.0]
ZS = [0.0, 25.0, 50.0, 75.0, 100.0]
LIMITS = (45.0, 55.0)
OUT = 'box3.msh'

nx, ny, nz = len(XS), len(YS), len(ZS)
def nid(i, j, k): return i * ny * nz + j * nz + k
pts = np.array([[x, y, z] for x in XS for y in YS for z in ZS])

tets = []
for i in range(nx - 1):
    for j in range(ny - 1):
        for k in range(nz - 1):
            for perm in itertools.permutations(range(3)):
                c = [i, j, k]; path = [nid(*c)]
                for ax in perm:
                    c[ax] += 1; path.append(nid(*c))
                a, b, cc, d = (pts[n] for n in path)
                if np.dot(np.cross(b - a, cc - a), d - a) < 0: path[2], path[3] = path[3], path[2]
                tets.append(path)
tets = np.array(tets)
vol = np.einsum('ij,ij->i', np.cross(pts[tets[:, 1]] - pts[tets[:, 0]], pts[tets[:, 2]] - pts[tets[:, 0]]), pts[tets[:, 3]] - pts[tets[:, 0]]) / 6.0
assert vol.min() > 0 and abs(vol.sum() - 1.0e6) < 1e-6, 'the tetrahedra do not fill the box'
xc = pts[tets][:, :, 0].mean(axis=1)
region = np.where(xc < LIMITS[0], 1, np.where(xc < LIMITS[1], 2, 3))
assert all(pts[t][:, 0].min() >= lo - 1e-9 and pts[t][:, 0].max() <= hi + 1e-9 for t, lo, hi in
           [(t, *((0, 45), (45, 55), (55, 100))[r - 1]) for t, r in zip(tets, region)]), 'a tetrahedron crosses a region limit'

faces = {}
for t in tets:
    for f in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
        tri = tuple(t[list(f)]); opp = [n for n in t if n not in tri][0]
        faces.setdefault(tuple(sorted(tri)), []).append((tri, opp))
tris = []
for key, lst in faces.items():
    if len(lst) != 1: continue
    tri, opp = lst[0]; p = pts[list(tri)]
    n = np.cross(p[1] - p[0], p[2] - p[0])
    if np.dot(n, pts[opp] - p[0]) > 0: tri = (tri[0], tri[2], tri[1])
    c = p.mean(axis=0)
    sid = (1 if abs(c[2]) < 1e-9 else 2 if abs(c[2] - 100) < 1e-9 else 3 if abs(c[1]) < 1e-9 else
           4 if abs(c[0] - 100) < 1e-9 else 5 if abs(c[1] - 100) < 1e-9 else 6 if abs(c[0]) < 1e-9 else 0)
    assert sid > 0, 'an outer face is not on a side of the box'
    tris.append((sid, tri))
area = sum(0.5 * np.linalg.norm(np.cross(pts[t[1]] - pts[t[0]], pts[t[2]] - pts[t[0]])) for _, t in tris)
assert abs(area - 6.0e4) < 1e-6, 'the outer faces do not cover the box'

with open(OUT, 'w') as f:
    f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n%d\n' % len(pts))
    for n, p in enumerate(pts): f.write('%d %.10g %.10g %.10g\n' % (n + 1, p[0], p[1], p[2]))
    f.write('$EndNodes\n$Elements\n%d\n' % (len(tris) + len(tets)))
    e = 0
    for sid, t in sorted(tris):
        e += 1; f.write('%d 2 2 %d %d %d %d %d\n' % (e, sid, sid, t[0] + 1, t[1] + 1, t[2] + 1))
    for t, r in zip(tets, region):
        e += 1; f.write('%d 4 2 %d %d %d %d %d %d\n' % (e, r, r, t[0] + 1, t[1] + 1, t[2] + 1, t[3] + 1))
    f.write('$EndElements\n')
print('%s: %d nodes, %d triangles on the sides, %d tetrahedra (regions 1, 2, 3: %s)' % (OUT, len(pts), len(tris), len(tets), [int((region == r).sum()) for r in (1, 2, 3)]))
