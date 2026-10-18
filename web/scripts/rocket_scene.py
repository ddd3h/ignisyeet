# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Render the frames of the turning rocket of the top page (examples/sample_rocket.stl, Blender, Cycles on the CPU).

Run in Blender's Python (scripts/make_rocket_gif.sh does this and encodes the frames):

    blender -b -P rocket_scene.py -- --stl examples/sample_rocket.stl --out frames \\
        [--frames 90] [--only 0,22,45] [--roll 360] [--sway 26] [--width 1120 --height 448 --samples 96]

The rocket rolls about its own axis (--roll degrees per loop) while it swings slowly to the left and right
(--sway degrees of amplitude), so the silhouette stays wide. --frames frames make one loop that closes on itself;
--only renders just those frame indices. Frame files are <out>/frame_<index>.png.
"""

import argparse
import math
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Vector

sys.path.insert(0, str(Path(sys.argv[sys.argv.index("-P") + 1] if "-P" in sys.argv else __file__).resolve().parent))
import rocket_flow as rf  # noqa: E402  (next to this script)

# ---- arguments (after "--") ----
argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
ap = argparse.ArgumentParser()
ap.add_argument("--stl", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--frames", type=int, default=90, help="frames of one loop")
ap.add_argument("--only", default="", help="render only these frame indices (comma separated)")
ap.add_argument("--roll", type=float, default=360.0, help="rotation about the rocket's axis per loop, degrees")
ap.add_argument("--sway", type=float, default=26.0, help="amplitude of the slow left-right swing, degrees")
ap.add_argument("--floor", type=int, default=0)
ap.add_argument("--flow", type=int, default=1, help="draw the made-up airflow (rocket_flow.py)")
ap.add_argument("--flow-cycles", type=int, default=10, help="how many dash periods the flow patterns move in one loop")
ap.add_argument("--width", type=int, default=960)
ap.add_argument("--height", type=int, default=400)
ap.add_argument("--samples", type=int, default=64)
ap.add_argument("--tilt", type=float, default=11.0, help="nose-up angle of the rocket in degrees")
ap.add_argument("--elevation", type=float, default=0.55, help="camera height in metres")
args = ap.parse_args(argv)

BG = (0.012, 0.013, 0.016)          # the dark of the website's terminal window
ORANGE = (0.80, 0.16, 0.025)        # brand orange (linear)
WHITE = (0.80, 0.80, 0.78)
GRAPHITE = (0.025, 0.026, 0.03)

# ---- scene ----
bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
scene.render.engine = "CYCLES"
scene.cycles.device = "CPU"
scene.cycles.samples = args.samples
scene.cycles.use_denoising = True
scene.render.resolution_x = args.width
scene.render.resolution_y = args.height
scene.render.resolution_percentage = 100
scene.render.image_settings.file_format = "PNG"
scene.view_settings.view_transform = "Standard"
scene.view_settings.look = "None"

world = bpy.data.worlds.new("world")
scene.world = world
world.use_nodes = True
wn = world.node_tree.nodes
wl = world.node_tree.links
bg = wn["Background"]
bg.inputs["Strength"].default_value = 1.0
aspect = args.width / args.height
wcoord = wn.new("ShaderNodeTexCoord")
wsep = wn.new("ShaderNodeSeparateXYZ")
wl.new(wcoord.outputs["Window"], wsep.inputs["Vector"])
wx = wn.new("ShaderNodeMath")
wx.operation = "MULTIPLY"
wl.new(wsep.outputs["X"], wx.inputs[0])
wx.inputs[1].default_value = aspect
wcomb = wn.new("ShaderNodeCombineXYZ")
wl.new(wx.outputs["Value"], wcomb.inputs["X"])
wl.new(wsep.outputs["Y"], wcomb.inputs["Y"])
wdist = wn.new("ShaderNodeVectorMath")
wdist.operation = "DISTANCE"
wl.new(wcomb.outputs["Vector"], wdist.inputs[0])
wdist.inputs[1].default_value = (0.30 * aspect, 0.42, 0.0)   # behind the tail of the rocket
wramp = wn.new("ShaderNodeValToRGB")
wl.new(wdist.outputs["Value"], wramp.inputs["Fac"])
wramp.color_ramp.elements[0].position = 0.0
wramp.color_ramp.elements[0].color = (0.040, 0.014, 0.006, 1.0)
wramp.color_ramp.elements[1].position = 1.05
wramp.color_ramp.elements[1].color = (*BG, 1.0)
wcam = wn.new("ShaderNodeLightPath")
wmix = wn.new("ShaderNodeMixRGB")
wl.new(wcam.outputs["Is Camera Ray"], wmix.inputs["Fac"])
wmix.inputs["Color1"].default_value = (*BG, 1.0)
wl.new(wramp.outputs["Color"], wmix.inputs["Color2"])
wl.new(wmix.outputs["Color"], bg.inputs["Color"])

# ---- the rocket ----
bpy.ops.wm.stl_import(filepath=args.stl)
rocket = bpy.context.selected_objects[0]
rocket.name = "rocket"
# Centre of the body on the origin (STL: nose at z = 0, tail at z = -1500 mm), millimetres to metres.
rocket.data.transform(Matrix.Translation((0.0, 0.0, 750.0)))
rocket.scale = (0.001, 0.001, 0.001)
bpy.context.view_layer.objects.active = rocket
bpy.ops.object.shade_smooth_by_angle(angle=math.radians(32))

# yaw (swing, about the vertical) -> tilt (+z nose to +x, nose up) -> roll (about the rocket's own axis) -> rocket
yaw = bpy.data.objects.new("yaw", None)
tilt = bpy.data.objects.new("tilt", None)
roll = bpy.data.objects.new("roll", None)
for o in (yaw, tilt, roll):
    scene.collection.objects.link(o)
tilt.parent = yaw
roll.parent = tilt
rocket.parent = roll
tilt.rotation_euler = (0.0, math.radians(90.0 - args.tilt), 0.0)

mat = bpy.data.materials.new("paint")
mat.use_nodes = True
nt = mat.node_tree
nodes, links = nt.nodes, nt.links
bsdf = nodes["Principled BSDF"]
bsdf.inputs["Metallic"].default_value = 0.0
bsdf.inputs["Roughness"].default_value = 0.34
bsdf.inputs["Coat Weight"].default_value = 1.0
bsdf.inputs["Coat Roughness"].default_value = 0.04
coord = nodes.new("ShaderNodeTexCoord")
sep = nodes.new("ShaderNodeSeparateXYZ")
links.new(coord.outputs["Object"], sep.inputs["Vector"])


def math_node(op, a=None, b=None, src_a=None, src_b=None):
    n = nodes.new("ShaderNodeMath")
    n.operation = op
    if src_a is not None:
        links.new(src_a, n.inputs[0])
    elif a is not None:
        n.inputs[0].default_value = a
    if src_b is not None:
        links.new(src_b, n.inputs[1])
    elif b is not None:
        n.inputs[1].default_value = b
    return n.outputs["Value"]


def mix(fac, a, b):
    n = nodes.new("ShaderNodeMixRGB")
    n.blend_type = "MIX"
    links.new(fac, n.inputs["Fac"])
    n.inputs["Color1"].default_value = (*a, 1.0) if isinstance(a, tuple) else (0, 0, 0, 1)
    if not isinstance(a, tuple):
        links.new(a, n.inputs["Color1"])
    n.inputs["Color2"].default_value = (*b, 1.0)
    return n.outputs["Color"]


x, y, z = sep.outputs["X"], sep.outputs["Y"], sep.outputs["Z"]
r = math_node("SQRT", src_a=math_node("ADD", src_a=math_node("MULTIPLY", src_a=x, src_b=x), src_b=math_node("MULTIPLY", src_a=y, src_b=y)))
# Local z' runs from +750 (nose) to -750 (tail), in millimetres.
nose = math_node("GREATER_THAN", src_a=z, b=470.0)
fins = math_node("MULTIPLY", src_a=math_node("GREATER_THAN", src_a=r, b=53.0), src_b=math_node("LESS_THAN", src_a=z, b=-590.0))
ring = math_node("MULTIPLY", src_a=math_node("GREATER_THAN", src_a=z, b=-40.0), src_b=math_node("LESS_THAN", src_a=z, b=40.0))
ring2 = math_node("MULTIPLY", src_a=math_node("GREATER_THAN", src_a=z, b=-420.0), src_b=math_node("LESS_THAN", src_a=z, b=-380.0))
color = mix(nose, WHITE, ORANGE)
color = mix(fins, color, ORANGE)
color = mix(math_node("ADD", src_a=ring, src_b=ring2), color, GRAPHITE)
links.new(color, bsdf.inputs["Base Color"])
rocket.data.materials.append(mat)


# ---- studio: soft boxes seen only in the reflections ----
def softbox(name, loc, size, rot, rgb, strength):
    bpy.ops.mesh.primitive_plane_add(size=1.0, location=loc, rotation=rot)
    o = bpy.context.active_object
    o.name = name
    o.scale = (size[0], size[1], 1.0)
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    mt = m.node_tree
    for n in list(mt.nodes):
        mt.nodes.remove(n)
    em = mt.nodes.new("ShaderNodeEmission")
    em.inputs["Color"].default_value = (*rgb, 1.0)
    em.inputs["Strength"].default_value = strength
    out = mt.nodes.new("ShaderNodeOutputMaterial")
    mt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    o.data.materials.append(m)
    o.visible_camera = False
    return o


softbox("top", (-0.6, -1.0, 2.8), (4.2, 0.9), (0.0, 0.0, 0.0), (1.0, 0.98, 0.95), 16.0)
softbox("left", (-3.6, -1.6, 0.8), (0.8, 3.2), (math.radians(90), 0.0, math.radians(-60)), (1.0, 0.93, 0.85), 10.0)
softbox("rim", (3.4, 2.8, 1.0), (1.2, 3.0), (math.radians(90), 0.0, math.radians(135)), (1.0, 0.45, 0.16), 22.0)
softbox("rim2", (-3.0, 3.2, 0.6), (1.0, 3.0), (math.radians(90), 0.0, math.radians(45)), (0.35, 0.55, 1.0), 14.0)
softbox("front", (0.0, -4.5, 0.5), (3.0, 0.9), (math.radians(90), 0.0, 0.0), (1.0, 1.0, 1.0), 0.9)

# ---- airflow: made-up streamlines (rocket_flow.py) as glowing dashes, turning with the rocket ----
FLOW_AZIMUTHS = [math.radians(60.0 * k) for k in range(6)]    # between the fins (at 45 deg and its multiples of 90)
FLOW_RADII = [0.066, 0.092, 0.13, 0.19, 0.28]
FLOW_PERIOD = 0.45          # length of one dash period, in metres of free stream
FLOW_GAIN = 7.0             # colour change per unit of speed relative to the free stream
flow_shift_nodes = []


def flow_mesh(name, tube_radius, strength):
    """One mesh holding every line as a thin tube; point attributes tau (travel time) and spd (speed)."""
    a, r, spd, tau, phi = rf.streamlines(np.array(FLOW_RADII))
    sel = slice(None, None, 2)
    a, r, spd, tau, phi = a[:, sel], r[:, sel], spd[:, sel], tau[:, sel], phi[:, sel]
    sides = 5
    verts, faces, att_tau, att_spd = [], [], [], []
    base = 0
    for az0 in FLOW_AZIMUTHS:
        for i in range(len(FLOW_RADII)):
            ang = az0 + phi[i]
            # rocket frame: nose at z = +0.75 m, tail at -0.75 m, the air moves towards -z
            pts = np.column_stack([r[i] * np.cos(ang), r[i] * np.sin(ang), 0.75 - a[i]])
            t = np.gradient(pts, axis=0)
            t /= np.linalg.norm(t, axis=1)[:, None]
            nrm = np.cross(t, np.array([1.0, 0.0, 0.0]))
            nrm /= np.linalg.norm(nrm, axis=1)[:, None]
            bin_ = np.cross(t, nrm)
            th = np.linspace(0.0, 2.0 * np.pi, sides, endpoint=False)
            ring = (np.cos(th)[None, :, None] * nrm[:, None, :] + np.sin(th)[None, :, None] * bin_[:, None, :]) * tube_radius
            verts.append((pts[:, None, :] + ring).reshape(-1, 3))
            n = pts.shape[0]
            j = np.arange(n - 1)[:, None]
            k = np.arange(sides)[None, :]
            q = np.stack([base + j * sides + k, base + j * sides + (k + 1) % sides,
                          base + (j + 1) * sides + (k + 1) % sides, base + (j + 1) * sides + k], axis=-1)
            faces.append(q.reshape(-1, 4))
            att_tau.append(np.repeat(tau[i], sides))
            att_spd.append(np.repeat(spd[i], sides))
            base += n * sides
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(np.concatenate(verts).tolist(), [], np.concatenate(faces).tolist())
    for key, values in (("tau", att_tau), ("spd", att_spd)):
        attr = mesh.attributes.new(name=key, type="FLOAT", domain="POINT")
        attr.data.foreach_set("value", np.concatenate(values).astype(np.float32))
    obj = bpy.data.objects.new(name, mesh)
    scene.collection.objects.link(obj)
    obj.parent = roll
    obj.visible_shadow = False
    obj.data.materials.append(flow_material(name, strength))
    return obj


def flow_material(name, strength):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    mt = m.node_tree
    for n in list(mt.nodes):
        mt.nodes.remove(n)
    nn, ll = mt.nodes, mt.links
    tau_n = nn.new("ShaderNodeAttribute")
    tau_n.attribute_name = "tau"
    spd_n = nn.new("ShaderNodeAttribute")
    spd_n.attribute_name = "spd"
    shift = nn.new("ShaderNodeValue")
    flow_shift_nodes.append(shift)
    sub = nn.new("ShaderNodeMath")
    sub.operation = "SUBTRACT"
    ll.new(tau_n.outputs["Fac"], sub.inputs[0])
    ll.new(shift.outputs[0], sub.inputs[1])
    div = nn.new("ShaderNodeMath")
    div.operation = "DIVIDE"
    ll.new(sub.outputs[0], div.inputs[0])
    div.inputs[1].default_value = FLOW_PERIOD
    fract = nn.new("ShaderNodeMath")
    fract.operation = "FRACT"
    ll.new(div.outputs[0], fract.inputs[0])
    dash = nn.new("ShaderNodeValToRGB")          # a comet: fades in over the dash, ends sharply at its head
    ll.new(fract.outputs[0], dash.inputs["Fac"])
    dash.color_ramp.interpolation = "LINEAR"
    dash.color_ramp.elements[0].position = 0.0
    dash.color_ramp.elements[0].color = (0, 0, 0, 1)
    dash.color_ramp.elements[1].position = 0.52
    dash.color_ramp.elements[1].color = (0, 0, 0, 1)
    e = dash.color_ramp.elements.new(0.96)
    e.color = (1, 1, 1, 1)
    e = dash.color_ramp.elements.new(0.985)
    e.color = (0, 0, 0, 1)
    sep = nn.new("ShaderNodeSeparateColor")
    ll.new(dash.outputs["Color"], sep.inputs["Color"])
    lvl = nn.new("ShaderNodeMath")                # a faint line between the dashes, a bright dash
    lvl.operation = "MULTIPLY_ADD"
    ll.new(sep.outputs["Red"], lvl.inputs[0])
    lvl.inputs[1].default_value = 0.9
    lvl.inputs[2].default_value = 0.10
    gain = nn.new("ShaderNodeMath")
    gain.operation = "MULTIPLY_ADD"
    ll.new(spd_n.outputs["Fac"], gain.inputs[0])
    gain.inputs[1].default_value = FLOW_GAIN
    gain.inputs[2].default_value = 0.5 - FLOW_GAIN
    clamp = nn.new("ShaderNodeClamp")
    ll.new(gain.outputs[0], clamp.inputs["Value"])
    cmap = nn.new("ShaderNodeValToRGB")            # slow: violet, free stream: cyan, fast: yellow to orange
    ll.new(clamp.outputs["Result"], cmap.inputs["Fac"])
    stops = [(0.0, (0.20, 0.06, 0.45)), (0.30, (0.10, 0.30, 0.95)), (0.50, (0.10, 0.80, 0.95)),
             (0.72, (0.98, 0.85, 0.20)), (1.0, (0.98, 0.25, 0.05))]
    cmap.color_ramp.elements[0].position, cmap.color_ramp.elements[0].color = stops[0][0], (*stops[0][1], 1)
    cmap.color_ramp.elements[1].position, cmap.color_ramp.elements[1].color = stops[-1][0], (*stops[-1][1], 1)
    for pos, col in stops[1:-1]:
        el = cmap.color_ramp.elements.new(pos)
        el.color = (*col, 1)
    em = nn.new("ShaderNodeEmission")
    ll.new(cmap.outputs["Color"], em.inputs["Color"])
    mul = nn.new("ShaderNodeMath")
    mul.operation = "MULTIPLY"
    ll.new(lvl.outputs[0], mul.inputs[0])
    mul.inputs[1].default_value = strength
    ll.new(mul.outputs[0], em.inputs["Strength"])
    tr = nn.new("ShaderNodeBsdfTransparent")
    add = nn.new("ShaderNodeAddShader")
    ll.new(tr.outputs["BSDF"], add.inputs[0])
    ll.new(em.outputs["Emission"], add.inputs[1])
    out = nn.new("ShaderNodeOutputMaterial")
    ll.new(add.outputs["Shader"], out.inputs["Surface"])
    return m


if args.flow:
    scene.cycles.transparent_max_bounces = 32
    flow_mesh("flow", 0.0020, 1.6)
    flow_mesh("flow_halo", 0.0075, 0.10)

# ---- floor: a dark glossy plane that only shows reflections of the rocket and the soft boxes ----
if args.floor:
    bpy.ops.mesh.primitive_plane_add(size=60.0, location=(0.0, 0.0, -0.62))
    fl = bpy.context.active_object
    fm = bpy.data.materials.new("floor")
    fm.use_nodes = True
    fb = fm.node_tree.nodes["Principled BSDF"]
    fb.inputs["Base Color"].default_value = (0.004, 0.004, 0.005, 1.0)
    fb.inputs["Roughness"].default_value = 0.16
    fl.data.materials.append(fm)

# ---- camera ----
cam_data = bpy.data.cameras.new("cam")
cam_data.lens = 75.0
cam = bpy.data.objects.new("cam", cam_data)
scene.collection.objects.link(cam)
cam.location = (0.0, -4.3, args.elevation)
target = bpy.data.objects.new("target", None)
scene.collection.objects.link(target)
target.location = (0.0, 0.0, 0.0)
tc = cam.constraints.new("TRACK_TO")
tc.target = target
tc.track_axis = "TRACK_NEGATIVE_Z"
tc.up_axis = "UP_Y"
scene.camera = cam

# ---- render ----
out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)
indices = [int(i) for i in args.only.split(",")] if args.only else list(range(args.frames))
for n, i in enumerate(indices):
    t = i / args.frames
    yaw.rotation_euler = (0.0, 0.0, math.radians(args.sway * math.sin(2.0 * math.pi * t)))
    roll.rotation_euler = (0.0, 0.0, math.radians(args.roll * t))
    for node in flow_shift_nodes:
        node.outputs[0].default_value = t * args.flow_cycles * FLOW_PERIOD
    scene.render.filepath = str(out / f"frame_{i:03d}.png")
    bpy.ops.render.render(write_still=True)
    print(f"rendered {n + 1}/{len(indices)} frame={i}", flush=True)
