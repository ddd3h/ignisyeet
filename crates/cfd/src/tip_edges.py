# SPDX-License-Identifier: GPL-3.0-or-later
# IgnisYeet fin-tip edge refinement of the RANS mesh of a CAD B-rep (generated into the mesh directory next to
# mesh_step.py and imported by it when params.json has `tip_refine`; tip_edges.rs decides which faces are fin tip faces).
#
# apply() runs after the size field of mesh_step.py and before the surface mesh:
#   * the faces of the meshed domain that are the selected tip faces of the prepared shape (or their halves after the cut
#     at y = 0) are found by their plane: a planar face whose normal is parallel to that of a selected face, whose centre of
#     mass lies in the plane of that face and inside its bounding box;
#   * their boundary curves get the size `size` (Distance + Threshold field, `sampling` points per curve), growing by
#     `growth` per unit of distance up to the far-field size: the grading of the wall size field of mesh_step.py; the
#     background size is the minimum of it and the field of mesh_step.py;
#   * the smallest size of the mesh is lowered to just below `size`, and a size callback lifts every size back to
#     min_size outside the bounding boxes of the tip faces (widened by the distance over which the tip field is below
#     min_size) and on the curves and surfaces whose curvature alone asks for less than min_size (a leading-edge arc), so
#     the curvature refinement and everything away from the tips are those of the unrefined mesh.
# restore() removes the field and the callback and restores the smallest size before the prism layer is built.
# The faces and curves found are written to tip_edges.json next to params.json.
import json
import os
import sys

import numpy as np
import gmsh

STATE = {}
# Field ids of the tip field: mesh_step.py uses 1 to 5 (wall distance and threshold 1, 2; fin faces 3, 4; their minimum 5).
DISTANCE, THRESHOLD, MINIMUM = 23, 24, 22


def match(p, faces, face_plane):
    """The faces of `faces` (tags of the meshed domain) that lie on a selected tip face of p["tip_refine"]."""
    tol = 1e-4 * p["length"]
    sel = p["tip_refine"]["faces"]
    out = []
    for t in faces:
        planar, n = face_plane(t)
        if not planar:
            continue
        c = np.asarray(gmsh.model.occ.getCenterOfMass(2, t), float)
        for s in sel:
            ns = np.asarray(s["normal"], float)
            ns /= np.linalg.norm(ns)
            b = np.asarray(s["bbox"], float)
            if abs(float(n @ ns)) >= 1.0 - 1e-6 and abs(float((c - np.asarray(s["point"], float)) @ ns)) <= tol and (c >= b[:3] - tol).all() and (c <= b[3:] + tol).all():
                out.append(t)
                break
    return out


def apply(p, faces, face_plane):
    tr = p["tip_refine"]
    ht, hmin, hmax, grow = tr["size"], p["min_size"], p["max_size"], p["growth"]
    tips = match(p, faces, face_plane)
    curves = []
    for t in tips:
        for _, c in gmsh.model.getBoundary([(2, t)], oriented=False, combined=False):
            if abs(c) not in curves:
                curves.append(abs(c))
    length = float(sum(gmsh.model.occ.getMass(1, c) for c in curves))
    out = os.path.join(os.path.dirname(os.path.abspath(sys.argv[1])), "tip_edges.json")
    json.dump({"size": ht, "faces": [int(t) for t in tips], "curves": [int(c) for c in curves], "curve_length": length}, open(out, "w"), indent=1)
    if not curves:
        print("fin tips: none of the %d tip faces of the shape is in the meshed domain; no refinement" % len(tr["faces"]))
        return
    f = gmsh.model.mesh.field
    f.add("Distance", DISTANCE)
    f.setNumbers(DISTANCE, "CurvesList", curves)
    f.setNumber(DISTANCE, "Sampling", int(tr["sampling"]))
    f.add("Threshold", THRESHOLD)
    f.setNumber(THRESHOLD, "InField", DISTANCE)
    f.setNumber(THRESHOLD, "SizeMin", ht)
    f.setNumber(THRESHOLD, "SizeMax", hmax)
    f.setNumber(THRESHOLD, "DistMin", 0.0)
    f.setNumber(THRESHOLD, "DistMax", (hmax - ht) / (grow - 1.0))
    # The background of mesh_step.py: the wall field 2, or the minimum 5 of it and the fin field.
    cur = 5 if 5 in f.list() else 2
    f.add("Min", MINIMUM)
    f.setNumbers(MINIMUM, "FieldsList", [cur, THRESHOLD])
    f.setAsBackgroundMesh(MINIMUM)
    floor = min(0.999 * ht, hmin)
    gmsh.option.setNumber("Mesh.MeshSizeMin", floor)
    # Beyond this distance from the tip curves the tip field is above min_size and the floor of the unrefined mesh holds.
    reach = max(hmin - ht, 0.0) / (grow - 1.0) + 1e-4 * p["length"]
    boxes = []
    for t in tips:
        b = gmsh.model.getBoundingBox(2, t)
        boxes.append((b[0] - reach, b[1] - reach, b[2] - reach, b[3] + reach, b[4] + reach, b[5] + reach))
    curved = curved_entities(boxes, p["curvature_elements"], hmin)

    def size(dim, tag, x, y, z, lc):
        if (dim, tag) not in curved:
            for b in boxes:
                if b[0] <= x <= b[3] and b[1] <= y <= b[4] and b[2] <= z <= b[5]:
                    return max(lc, floor)
        return max(lc, hmin)

    gmsh.model.mesh.setSizeCallback(size)
    STATE["min_size"] = hmin
    info = json.load(open(out))
    info["curved"] = sorted([list(e) for e in curved])
    json.dump(info, open(out, "w"), indent=1)
    print("fin tips: %d tip faces of the shape, faces %s of the meshed domain, %d boundary curves (%.4g m) at %.6g m, growing by %.3g per unit of distance; min_size %.4g m kept on the curvature-refined entities %s"
          % (len(tr["faces"]), tips, len(curves), length, ht, grow - 1.0, hmin, sorted(curved)))


def curved_entities(boxes, elements, hmin):
    """Curves and surfaces reaching into one of `boxes` whose curvature alone asks for elements below `hmin` (radius of
    curvature below elements x hmin / 2 pi; a leading-edge arc, the end of a tip face on it): they keep the smallest size of
    the unrefined mesh, so the curvature refinement there is that of the unrefined mesh."""
    if not elements:
        return set()
    kmax = 2.0 * np.pi / (float(elements) * hmin)
    out = set()
    for dim in (1, 2):
        for _, t in gmsh.model.getEntities(dim):
            b = gmsh.model.getBoundingBox(dim, t)
            if not any(b[0] <= z[3] and b[3] >= z[0] and b[1] <= z[4] and b[4] >= z[1] and b[2] <= z[5] and b[5] >= z[2] for z in boxes):
                continue
            lo, hi = gmsh.model.getParametrizationBounds(dim, t)
            if dim == 1:
                k = np.abs(np.asarray(gmsh.model.getCurvature(1, t, list(np.linspace(lo[0], hi[0], 33))), float))
            else:
                uv = []
                for a in np.linspace(0.0, 1.0, 9):
                    for c in np.linspace(0.0, 1.0, 9):
                        uv += [lo[0] + a * (hi[0] - lo[0]), lo[1] + c * (hi[1] - lo[1])]
                pc = gmsh.model.getPrincipalCurvatures(t, uv)
                k = np.abs(np.concatenate([np.asarray(pc[0], float), np.asarray(pc[1], float)]))
            k = k[np.isfinite(k)]
            if len(k) and k.max() > kmax:
                out.add((dim, t))
    return out


def restore():
    """Back to the state of mesh_step.py before the prism layer and the tetrahedra are built."""
    if not STATE:
        return
    gmsh.model.mesh.removeSizeCallback()
    for fid in (MINIMUM, THRESHOLD, DISTANCE):
        if fid in gmsh.model.mesh.field.list():
            gmsh.model.mesh.field.remove(fid)
    gmsh.option.setNumber("Mesh.MeshSizeMin", STATE["min_size"])
