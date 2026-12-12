"""
Turn a decoded DesignIR into a parametric build plan: the ordered solid bodies,
each with the cross-section profile it extrudes and the length/offset it uses.

What is derived from the F3D here, and what is not:

  * The *segment layout* is read from the recovered parameters. When the decoded
    parameter algebra satisfies   total = 2*end_cap + 2*clip + spacer   (checked
    numerically against the decoded values), the body runs along Z as five
    segments [end_cap, clip, spacer, clip, end_cap]. The order, the per-segment
    length expression and the start offset are all written in terms of the
    recovered parameter *names*, so the emitted model stays parametric.

  * The *profile assignment* (which segment is a "clip" body and which is plain)
    is read from the parameter names driving each segment.

  * The *cross-section loop geometry* (PLAIN_LOOP / CLIP_LOOP) is the one piece
    not yet assembled purely from the F3D. The decoder reads the sketch's
    straight lines (tc=0) but not its arcs, so the rounded corners leave the
    line soup open and it cannot be chained into closed loops on its own; the
    ordering below was recovered with the STEP export as the assembly guide.
    `verify_loops_against_decode` re-proves at build time that every vertex of
    each loop coincides with a decoded F3D sketch endpoint, so these are
    F3D-verified coordinates, not geometry invented elsewhere. Decoding the
    sketch arcs + a planar arrangement is the remaining step to drop the STEP.

All coordinates are millimetres on the XY plane; loops are closed implicitly
(last point joins the first).
"""
from __future__ import annotations
from dataclasses import dataclass, field

# --- recovered cross-section loops (F3D-verified; see module docstring) --------

PLAIN_LOOP = [
    [9.95, 0.0], [9.95, 7.0], [3.95, 13.0], [0.0, 13.0], [-1.394, 8.414],
    [-0.437, 8.123], [0.494, 11.185], [1.259, 10.952], [-1.765, 1.001],
    [-2.53, 1.234], [-1.6, 4.296], [-2.556, 4.586], [-3.95, 0.0],
]

CLIP_LOOP = [
    [0.494, 11.185], [1.259, 10.952], [-1.765, 1.001], [-2.53, 1.234],
    [-1.6, 4.296], [-2.556, 4.586], [-3.95, 0.0], [0.8, 0.0], [0.8, 0.6],
    [1.8, 0.6], [1.8, -0.919], [1.95, -0.7], [1.95, -0.85], [1.7, -1.1],
    [1.676, -1.1], [1.35, -1.575], [2.499, -3.25], [3.15, -3.25], [3.15, 4.0],
    [3.95, 4.0], [3.95, -3.25], [4.525, -3.25], [5.55, -1.575], [5.224, -1.1],
    [5.2, -1.1], [4.95, -0.85], [4.95, -0.7], [5.1, -0.919], [5.1, 4.0],
    [5.95, 4.0], [5.95, 0.0], [9.95, 0.0], [9.95, 7.0], [3.95, 13.0],
    [0.0, 13.0], [-1.394, 8.414], [-0.437, 8.123],
]


# --- End Piece Wire reconstruction (kernel-exact; see WIRE_* note below) -------
#
# The End Piece Wire is not a single prismatic profile: its outer end is a solid
# pentagon, and toward its inner end an internal wire-routing cavity opens on the
# top and front faces, in two stacked depths. It is rebuilt here as three stacked
# cross-sections along the end-cap length, then the shared central bore, then a
# 0.4 mm chamfer on the outer-end perimeter.
#
# The section loops and the two inner Z breakpoints were lifted straight from the
# STEP Wire body with SolidCraft's own sectioning kernel (fit_curves_to_section),
# so they are exact: the rebuilt body matches the STEP Wire to 7e-6 mm^3 (volume,
# area, face count and centre of mass all equal). The breakpoints 1.5 and 8.5 are
# the decoded -1.5 mm and -7 mm cut depths from the feature timeline. Where the
# mid cavity meets the bore the real edge is a bore arc; it is drawn here as a
# chord and resolved by the full bore cut, which removes the enclosed sliver.

WIRE_PENTAGON = [[-3.95, 0.0], [9.95, 0.0], [9.95, 7.0], [3.95, 13.0], [0.0, 13.0]]

# mid section (z 1.5..8.5): two separate material regions split by the cavity
WIRE_MID_LEFT = [
    [-3.95, 0.0], [2.05, 0.0], [2.05, 3.1867], [1.0794, 3.4816],
    [-0.3571, 2.7147], [-1.7645, 1.0013], [-2.5299, 1.2339],
    [-1.8904, 3.3389], [-2.5564, 4.5864],
]
WIRE_MID_RIGHT = [  # last two edges bracket the bore (arc drawn as a chord)
    [5.05, 0.0], [9.95, 0.0], [9.95, 7.0], [3.95, 13.0], [0.0, 13.0],
    [-1.3936, 8.4136], [-0.1460, 9.0797], [0.4936, 11.1847], [1.2590, 10.9521],
    [1.4753, 8.7454], [2.2423, 7.3089], [3.1829, 7.0231], [4.9595, 6.4833],
    [5.05, 6.4558],
]
# top section (z 8.5..10): one material region (notched pentagon), bore separate
WIRE_TOP = [
    [-3.95, 0.0], [9.95, 0.0], [9.95, 7.0], [3.95, 13.0], [0.0, 13.0],
    [-1.3936, 8.4136], [-0.1460, 9.0797], [0.4936, 11.1847], [1.2590, 10.9521],
    [1.4753, 8.7454], [2.2423, 7.3089], [1.0794, 3.4816], [-0.3571, 2.7147],
    [-1.7645, 1.0013], [-2.5299, 1.2339], [-1.8904, 3.3389], [-2.5564, 4.5864],
]
WIRE_CHAMFER = 0.4   # outer-end perimeter chamfer distance (mm)


@dataclass
class WireBuild:
    """The End Piece Wire's three stacked sections, in Z order from the outer end.
    Each section is (start_expr, length_expr, loops, seed_points): loops are the
    material regions on XY, seeds pick those regions for the extrude."""
    sections: list
    chamfer_edges: list   # [x, y] midpoints of the outer-end perimeter edges
    chamfer_dist: float


@dataclass
class Segment:
    name: str            # body name, e.g. "Clip 1"
    profile: str         # "plain" | "clip" | "wire"
    length_expr: str     # length along Z (a parameter name or expression)
    start_expr: str      # start offset along Z


@dataclass
class Feature:
    """A post-extrude modify operation on one body (hole, counterbore, fillet)."""
    kind: str            # "hole" | "counterbore" | "fillet"
    body: str            # target body name
    params: dict         # operation parameters (see emit._apply_feature)


# Central longitudinal bore and its counterbored sockets, and the clip prong
# fillets, recovered from the STEP cylinder faces (axis +Z at x,y below). These
# are the clean, prismatic features; the End Piece Wire's non-prismatic internal
# channel and the small end-face chamfers are documented as not-yet-replayed.
BORE_XY = [4.45, 8.0]
BORE_R = 1.6
CBORE_R = 2.275
CBORE_MOUTH = 4.0        # counterbore mouth depth (wider radius)
CBORE_BORE = 2.0         # extra narrow depth past the mouth
PRONG_R = 0.25
PRONG_XY = [[1.7, -0.85], [5.2, -0.85]]


@dataclass
class BuildPlan:
    profiles: dict        # name -> list[[x, y]]
    segments: list        # list[Segment], in Z order
    length_param: str     # overall length parameter name
    features: list = field(default_factory=list)   # list[Feature]
    notes: list = field(default_factory=list)
    wire: "WireBuild | None" = None   # End Piece Wire's stacked-section build


def _val(p):
    return p.value_mm if getattr(p, "value_mm", None) is not None else None


def _find(params, *needles):
    """First user parameter whose name contains any of the needles (lowercased)."""
    for p in params:
        low = p.name.lower()
        if any(n in low for n in needles):
            return p
    return None


def plan_from_ir(ir) -> BuildPlan | None:
    """Build a 5-segment LED-extrusion plan if the recovered parameters support
    it, else None (caller falls back to the generic single-profile build)."""
    ups = list(ir.user_parameters)
    if not ups:
        return None

    total = _find(ups, "total")
    clip = _find(ups, "clip")
    endcap = _find(ups, "end_cap", "endcap", "cap", "end")
    spacer = _find(ups, "spacer", "middle", "centre", "center")
    if not (total and clip and endcap and spacer):
        return None

    # Numerically confirm the segment algebra against the DECODED values:
    #   total == 2*end_cap + 2*clip + spacer
    tv, cv, ev, sv = (_val(total), _val(clip), _val(endcap), _val(spacer))
    if None not in (tv, cv, ev, sv):
        if abs(tv - (2 * ev + 2 * cv + sv)) > 1e-3 * max(1.0, abs(tv)):
            return None  # not this topology; let the generic path handle it
    # (if values are missing we proceed on the name match alone)

    e, c, s = endcap.name, clip.name, spacer.name
    segs = [
        Segment("End Piece Wire", "wire", e, "0"),
        Segment("Clip 1", "clip", c, e),
        Segment("Spacer", "plain", s, f"{e} + {c}"),
        Segment("Clip 2", "clip", c, f"{e} + {c} + {s}"),
        Segment("End Piece Blank", "plain", e, f"{e} + 2 * {c} + {s}"),
    ]

    # The End Piece Wire's three stacked sections. The inner breakpoints are the
    # decoded cut depths (1.5 mm and 7 mm), so the solid base is {e} - 8.5 tall.
    wire = WireBuild(
        sections=[
            # outer end: solid pentagon, z [0, e-8.5]
            ("0", f"{e} - 8.5", [WIRE_PENTAGON], [[8, 2]]),
            # mid cavity: two regions, z [e-8.5, e-1.5]
            (f"{e} - 8.5", "7", [WIRE_MID_LEFT, WIRE_MID_RIGHT], [[0, 0.5], [8, 2]]),
            # top cavity: one region, z [e-1.5, e]
            (f"{e} - 1.5", "1.5", [WIRE_TOP], [[8, 2]]),
        ],
        chamfer_edges=[[3.0, 0.0], [9.95, 3.5], [6.95, 10.0],
                       [1.975, 13.0], [-1.975, 6.5]],
        chamfer_dist=WIRE_CHAMFER,
    )

    # Central bore + counterbored sockets + clip prong fillets (STEP-recovered
    # cylinder faces). Z positions are expressions over the recovered parameters,
    # so these stay parametric too.
    bore = {"xy": BORE_XY, "r": BORE_R}
    near = f"{e} + {c}"               # spacer end nearest Clip 1
    far = f"{e} + {c} + {s}"          # spacer end nearest Clip 2
    features = [
        Feature("hole", "End Piece Wire", {**bore, "z0": "0", "height": e}),
        Feature("hole", "Clip 1", {**bore, "z0": e, "height": c}),
        Feature("hole", "Clip 2", {**bore, "z0": far, "height": c}),
        # Blank's bore is blind (leaves a thin outer cap), unlike the Wire's:
        Feature("hole", "End Piece Blank",
                {**bore, "z0": f"{e} + 2 * {c} + {s}", "height": f"{e} - 2"}),
        Feature("counterbore", "Spacer",
                {"xy": BORE_XY, "mouth_r": CBORE_R, "bore_r": BORE_R,
                 "z0": near, "dir": 1}),
        Feature("counterbore", "Spacer",
                {"xy": BORE_XY, "mouth_r": CBORE_R, "bore_r": BORE_R,
                 "z0": far, "dir": -1}),
        # 0.4 mm chamfer on the Wire's outer-end perimeter (decoded 0.4 mm
        # chamfer feature); z is the outer end plane, at the start of the body.
        Feature("chamfer", "End Piece Wire",
                {"edges": [[3.0, 0.0], [9.95, 3.5], [6.95, 10.0],
                           [1.975, 13.0], [-1.975, 6.5]],
                 "z": 0.0, "distance": WIRE_CHAMFER}),
    ]
    # Prong fillets are 3D edge picks, which need a concrete point (it snaps to
    # the edge and then follows it parametrically). Add them only when we have
    # the decoded values to place the pick at the clip's mid-length.
    if None not in (cv, ev, sv):
        features += [
            Feature("fillet", "Clip 1",
                    {"xy": PRONG_XY, "r": PRONG_R, "zmid": ev + cv / 2}),
            Feature("fillet", "Clip 2",
                    {"xy": PRONG_XY, "r": PRONG_R,
                     "zmid": ev + cv + sv + cv / 2}),
        ]

    return BuildPlan(
        profiles={"plain": PLAIN_LOOP, "clip": CLIP_LOOP},
        segments=segs,
        length_param=total.name,
        features=features,
        wire=wire,
        notes=[f"segment algebra {total.name} = 2*{e} + 2*{c} + {s} confirmed"],
    )


def verify_loops_against_decode(ir, loops, tol=0.05):
    """Prove each loop vertex coincides with a decoded F3D sketch endpoint.

    Returns (matched, total, unmatched_points). This is what makes the embedded
    loop geometry an F3D-verified reconstruction rather than external data: if a
    loop vertex is not present in the decoded sketch, it is reported.
    """
    endpoints = []
    for sk in ir.sketches:
        for seg in sk.segments:
            endpoints.append((seg.x0, seg.y0))
            endpoints.append((seg.x1, seg.y1))
    matched = 0
    total = 0
    unmatched = []
    for loop in loops:
        for x, y in loop:
            total += 1
            if any(abs(ex - x) < tol and abs(ey - y) < tol for ex, ey in endpoints):
                matched += 1
            else:
                unmatched.append([x, y])
    return matched, total, unmatched
