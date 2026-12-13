"""ASM (SAB) spline-surface decoding and its STEP output."""
from f3dconv import sab, stepout


def _model():
    m = sab.Model.__new__(sab.Model)
    m.scale = 10.0
    m.records = []
    return m


def test_bs3_surface_layout():
    # nubs du dv (closures, singularities) nku nkv, knots with
    # multiplicities, then the poles along u for each v, then the fit
    # tolerance: an extruded cubic, 4 x 2 poles
    row0 = [(0.0, 0.0, 0.0), (1.0, 0.0, 1.0), (2.0, 0.0, 1.0), (3.0, 0.0, 0.0)]
    row1 = [(x, 1.0, z) for x, _, z in row0]
    t = [("id", "nubs"), 3, 1, 0, 0, 0, 0, 2, 2, 0.0, 3, 1.0, 3, 0.0, 1, 0.5, 1]
    for p in row0 + row1:
        t += list(p)
    t += [0.0, "}"]
    du, dv, uk, vk, poles, weights = _model()._bs3_surface(t, 0)
    assert (du, dv) == (3, 1)
    assert uk == [0.0] * 4 + [1.0] * 4 and vk == [0.0, 0.0, 0.5, 0.5]
    # poles[i][j]: i along u, j along v; scaled cm -> mm
    assert len(poles) == 4 and len(poles[0]) == 2
    assert poles[1][0] == (10.0, 0.0, 10.0) and poles[1][1] == (10.0, 10.0, 10.0)
    assert weights is None


def test_bs3_surface_rejects_a_curve():
    # a B-spline curve (nubs degree closure nknots knot mult ...) is not a
    # surface
    t = [("id", "nubs"), 3, 0, 2, 0.0, 3, 1.0, 3] + [0.0] * 12 + [0.0]
    assert _model()._bs3_surface(t, 0) is None


def test_step_spline_surface():
    s = sab.Surface("spline")
    s.du, s.dv = 1, 1
    s.uknots, s.vknots = [0.0, 0.0, 1.0, 1.0], [0.0, 0.0, 1.0, 1.0]
    s.poles = [[(0, 0, 0), (0, 1, 0)], [(1, 0, 0), (1, 1, 0)]]
    s.weights = None
    b = stepout._Body(stepout._W(), None, None)
    ref, flip = b.surface(s)
    text = "\n".join(b.w.lines)
    assert "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((" in text and not flip
    assert "(2,2),(2,2),(0.,1.0),(0.,1.0)" in text


def test_bs3_surface_rational():
    # nurbs carries the rational directions after the degrees
    # (an end knot's multiplicity is the degree)
    t = [("id", "nurbs"), 1, 1, ("id", "both"), 0, 0, 0, 0, 2, 2,
         0.0, 1, 1.0, 1, 0.0, 1, 1.0, 1]
    for p in [(0.0, 0.0, 0.0, 1.0), (1.0, 0.0, 0.0, 0.5), (0.0, 1.0, 0.0, 1.0),
              (1.0, 1.0, 0.0, 0.5)]:
        t += list(p)
    t += [0.0]
    du, dv, uk, vk, poles, weights = _model()._bs3_surface(t, 0)
    assert (du, dv) == (1, 1) and len(poles) == 2 and len(poles[0]) == 2
    assert weights == [[1.0, 1.0], [0.5, 0.5]]
