# SPDX-License-Identifier: GPL-3.0-or-later
# IgnisYeet near-wake refinement of the RANS mesh (generated into the mesh directory next to bl_layer.py and imported by it
# when params.json has `wake`; wake_box.rs decides the box and the cap of the target size).
#
# apply() adds a MathEval field to the size field of the tetrahedra (and of the y = 0 symmetry-plane surface mesh, which is
# meshed before the volume and would otherwise constrain the cells next to the plane) and makes it the background field:
#   size = min(F_base, cap + grow * d),
# d = distance in the (x, r) plane (r = sqrt(y^2 + z^2)) to the box x0 <= x <= x1, r <= radius. Inside the box the target
# size is at most `cap` (gmsh makes tetrahedra about 1.27 times the target size); outside it the limit rises by `grow` per
# unit of distance (the growth of the size field of the mesh) until the size field F_base of the mesh is smaller.
# Everything else of the mesh (wall, prism layer, far field) is the mesh without it.


def expr(wk, base):
    """MathEval expression of the size: `base` is the id of the size field of the mesh (Threshold or Min)."""
    ex = "max(0, max(%r-x, x-%r))" % (wk["x0"], wk["x1"])
    er = "max(0, sqrt(y^2+z^2)-%r)" % wk["radius"]
    return "min(F%d, %r + %r*sqrt((%s)^2 + (%s)^2))" % (base, wk["cap"], wk["grow"], ex, er)


def apply(f, wk, base, field):
    """Adds the field `field` (an id no other field of the model uses) over the field `base` and makes it the background."""
    f.add("MathEval", field)
    f.setString(field, "F", expr(wk, base))
    f.setAsBackgroundMesh(field)
