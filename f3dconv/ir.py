"""Intermediate representation: what we recover from an F3D, kernel-neutral."""
from __future__ import annotations
from dataclasses import dataclass, field, asdict
import json

CM_TO_MM = 10.0  # Fusion internal length unit is centimetre


@dataclass
class UserParameter:
    name: str
    entity_id: int
    value_mm: float | None = None       # decoded value if available
    expression: str | None = None
    is_user: bool = False               # True for named params, False for auto d<N>


@dataclass
class SketchPoint:
    x_mm: float
    y_mm: float


@dataclass
class LineSeg:
    x0: float
    y0: float
    x1: float
    y1: float
    construction: bool = False


@dataclass
class Sketch:
    index: int
    points: list[SketchPoint] = field(default_factory=list)
    segments: list[LineSeg] = field(default_factory=list)
    x_dir: tuple[float, float, float] = (1.0, 0.0, 0.0)
    y_dir: tuple[float, float, float] = (0.0, 1.0, 0.0)
    origin_mm: tuple[float, float, float] = (0.0, 0.0, 0.0)
    plane_name: str = "XY"
    x_range: tuple[float, float] | None = None
    y_range: tuple[float, float] | None = None


@dataclass
class FeatureExtent:
    tag: str                 # e.g. AlongDistance
    expression: str          # e.g. "led_spacer_length / 2"
    offset: int = 0


@dataclass
class TimelineFeature:
    """One decoded feature in the recipe timeline, in stream order."""
    index: int
    type: str                           # extrude | chamfer | mirror | work_plane
    params: dict = field(default_factory=dict)   # tag -> value string
    sketch_ref: int | None = None       # owning sketch id (extrudes)
    offset: int = 0


@dataclass
class DesignIR:
    source: str
    doc_type: str = ""
    units: str = "mm"
    unit_systems: list[str] = field(default_factory=list)
    component_name: str = ""
    feature_census: dict[str, int] = field(default_factory=dict)
    parameters: list[UserParameter] = field(default_factory=list)
    catalog: dict[str, int] = field(default_factory=dict)   # type -> entity count
    body_count: int = 0
    sketches: list[Sketch] = field(default_factory=list)
    extents: list[FeatureExtent] = field(default_factory=list)
    timeline: list[TimelineFeature] = field(default_factory=list)
    brep_files: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def user_parameters(self) -> list[UserParameter]:
        return [p for p in self.parameters if p.is_user]

    def to_json(self, indent=2) -> str:
        return json.dumps(asdict(self), indent=indent, default=lambda o: list(o))

    def coverage(self) -> dict:
        return {
            "parameters_total": len(self.parameters),
            "parameters_with_expression": sum(1 for p in self.parameters if p.expression),
            "user_parameters": len(self.user_parameters),
            "feature_extents": len(self.extents),
            "timeline_features": len(self.timeline),
            "feature_census": self.feature_census,
            "catalog_types": len(self.catalog),
            "bodies": self.body_count,
            "sketches_with_geometry": sum(1 for s in self.sketches if s.points or s.segments),
            "sketch_points_recovered": sum(len(s.points) for s in self.sketches),
            "line_segments_decoded": sum(len(s.segments) for s in self.sketches),
            "brep_files": len(self.brep_files),
        }
