"""Ring-plane carbohydrate-aromatic screen (centroid <= 4.5 A, plane normals within 40 deg) for deposited structures."""
from __future__ import annotations

import itertools

import gemmi
import numpy as np

RING = ["C1", "C2", "C3", "C4", "C5", "O5"]; AROM = {"PHE": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"], "TYR": ["CG", "CD1", "CD2", "CE1", "CE2", "CZ"], "TRP": ["CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"]}
# hexopyranose components with C1-C5/O5 ring atoms
SUG = {"GAL", "GLA", "BGC", "GLC", "MAN", "BMA", "NAG", "NDG", "A2G", "NGA", "FUC", "FUL", "AMG", "MMA", "MBG", "XYS", "RAM", "ARA", "B6D", "A2G", "GCS", "SGN", "NAA"}
def plane(pts):
    c = pts.mean(0); u, s, vt = np.linalg.svd(pts - c); return c, vt[2]
def count_chpi(cif):
    st = gemmi.read_structure(str(cif)); m = st[0]
    sug = []
    for ch in m:
        for r in ch:
            if r.name in SUG:
                a = [r.find_atom(n, "*") for n in RING]       # "*": first conformer; "\0" missed atoms that exist only as altloc A/B (3UJO, 3UL2, 2BQP)
                if all(a): sug.append(plane(np.array([[x.pos.x, x.pos.y, x.pos.z] for x in a])))
    ar = []
    for ch in m:
        for r in ch:
            if r.name in AROM:
                a = [r.find_atom(n, "*") for n in AROM[r.name]]
                if all(a): ar.append(plane(np.array([[x.pos.x, x.pos.y, x.pos.z] for x in a])))
    n = 0
    for (c1, n1), (c2, n2) in itertools.product(sug, ar):
        d = np.linalg.norm(c1 - c2)
        ang = np.degrees(np.arccos(min(1, abs(float(n1 @ n2)))))
        if d <= 4.5 and ang <= 40: n += 1
    return len(sug), n
