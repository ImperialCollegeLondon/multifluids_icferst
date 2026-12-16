#!/usr/bin/env python3
"""Stored fluid per dump for the four runs: Q = sum_e w_e * integral_e(p), with w = phi*c_r (rock runs)
or phi*A (fluid runs, density = A*p + B). Reports the largest change of Q across an adapt, across a plain
time step and across the first step, relative to the storage of the box times the initial pressure step.
"""
import glob
import re

import numpy as np

if not hasattr(np, "bool"):
    np.bool = bool

# same numbers as in the mpml files
X_LIMITS = (45.0, 55.0)
POROSITY = {"rock": (0.3, 0.05, 0.3), "fluid": (0.3, 0.01, 0.3)}
ROCK_COMPRESSIBILITY = (1.0e-8, 1.0e-10, 1.0e-8)
COEFFICIENT_A = 1.0e-5
PRESSURE_STEP = 1.0e5
RUNS = {
    "rock": ("z_storage_rock", "rock"),
    "rock_disabled": ("z_storage_rock_disabled", "rock"),
    "fluid": ("z_storage_fluid", "fluid"),
    "fluid_disabled": ("z_storage_fluid_disabled", "fluid"),
}


def element_weights(centre_x, kind):
    region = np.where(centre_x < X_LIMITS[0], 0, np.where(centre_x < X_LIMITS[1], 1, 2))
    phi = np.asarray(POROSITY[kind])[region]
    if kind == "rock":
        return phi * np.asarray(ROCK_COMPRESSIBILITY)[region]
    return phi * COEFFICIENT_A


def stored(points, tets, pressure, kind):
    a = points[tets[:, 0]]
    vol = np.abs(np.einsum("ij,ij->i", np.cross(points[tets[:, 1]] - a, points[tets[:, 2]] - a), points[tets[:, 3]] - a)) / 6.0
    w = element_weights(points[tets][:, :, 0].mean(axis=1), kind)
    q = np.sum(w * vol * pressure[tets].mean(axis=1))
    return q, np.sum(w * vol) * PRESSURE_STEP


def _tet_connectivity(g):
    from vtk.util.numpy_support import vtk_to_numpy
    ncells = g.GetNumberOfCells()
    ca = g.GetCells()
    if hasattr(ca, "GetConnectivityArray"):
        return vtk_to_numpy(ca.GetConnectivityArray()).reshape(ncells, 4)
    conn = np.empty((ncells, 4), dtype=np.int64)
    for i in range(ncells):
        ids = g.GetCell(i).GetPointIds()
        conn[i] = [ids.GetId(0), ids.GetId(1), ids.GetId(2), ids.GetId(3)]
    return conn


def read_dump(path):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    r = vtk.vtkXMLUnstructuredGridReader()
    r.SetFileName(path)
    r.Update()
    g = r.GetOutput()
    pd = g.GetPointData()
    names = [pd.GetArrayName(i) for i in range(pd.GetNumberOfArrays())]
    pname = [n for n in names if n.endswith("::Pressure") or n == "Pressure"]
    if not pname:
        raise RuntimeError("no Pressure in %s (arrays: %s)" % (path, names))
    pts = vtk_to_numpy(g.GetPoints().GetData()).astype(float)
    pres = vtk_to_numpy(pd.GetArray(pname[0])).astype(float).ravel()
    return pts, _tet_connectivity(g), pres


def family(prefix, kind):
    """Ledger of one run. The first pair of dumps is kept apart: the fields are set again after the first adapt."""
    vtus = sorted(glob.glob(prefix + "_[0-9]*.vtu"), key=lambda f: int(re.search(r"_(\d+)\.vtu$", f).group(1)))
    out = {"adapt": 0.0, "step": 0.0, "first": 0.0, "total": 0.0, "dumps": len(vtus), "adapts": 0, "nodes": [], "pairs": []}
    prev = first = None
    for k, fp in enumerate(vtus):
        pts, tets, pres = read_dump(fp)
        q, scale = stored(pts, tets, pres, kind)
        if first is None:
            first = q
        if prev is not None:
            change = (q - prev[1]) / scale
            out["pairs"].append((k, prev[0], len(pts), change))
            if k == 1:
                out["first"] = abs(change)
            elif len(pts) != prev[0]:
                out["adapt"] = max(out["adapt"], abs(change))
                out["adapts"] += 1
            else:
                out["step"] = max(out["step"], abs(change))
        prev = (len(pts), q)
        out["nodes"].append(len(pts))
        out["total"] = abs(q - first) / scale
    return out


def all_ledgers():
    return {key: family(prefix, kind) for key, (prefix, kind) in RUNS.items()}


if __name__ == "__main__":
    ledgers = all_ledgers()
    print("%-16s %6s %7s %12s %12s %12s %12s" % ("run", "dumps", "adapts", "adapt", "step", "first pair", "total"))
    for key, led in ledgers.items():
        print("%-16s %6d %7d %12.3e %12.3e %12.3e %12.3e" % (key, led["dumps"], led["adapts"], led["adapt"], led["step"],
                                                           led["first"], led["total"]))
    print()
    print("Every pair of consecutive dumps: change of Q / SCALE. A star marks a change of mesh.")
    keys = list(ledgers)
    print("%5s" % "dump" + "".join("%26s" % k for k in keys))
    npairs = max([len(ledgers[k]["pairs"]) for k in keys] + [0])
    for i in range(npairs):
        line = "%5d" % (i + 1)
        for k in keys:
            pr = ledgers[k]["pairs"]
            if i < len(pr):
                _, n0, n1, ch = pr[i]
                line += "%12.3e %6d->%-5d%s" % (ch, n0, n1, "*" if n0 != n1 else " ")
            else:
                line += "%26s" % "-"
        print(line)
