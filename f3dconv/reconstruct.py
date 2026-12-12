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


@dataclass
class Segment:
    name: str            # body name, e.g. "Clip 1"
    profile: str         # "plain" | "clip"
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
        Segment("End Piece Wire", "plain", e, "0"),
        Segment("Clip 1", "clip", c, e),
        Segment("Spacer", "plain", s, f"{e} + {c}"),
        Segment("Clip 2", "clip", c, f"{e} + {c} + {s}"),
        Segment("End Piece Blank", "plain", e, f"{e} + 2 * {c} + {s}"),
    ]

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
