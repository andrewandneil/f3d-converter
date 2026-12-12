"""Command-line interface for the F3D -> SolidCraft converter."""
from __future__ import annotations
import argparse
import json
import sys

from .decode import decode_f3d


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="f3dconv",
        description="Reverse-engineer an Autodesk Fusion .f3d and convert it to a "
                    "parametric SolidCraft .sc document.")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_in = sub.add_parser("inspect", help="decode an .f3d and print recovered structure")
    p_in.add_argument("f3d")
    p_in.add_argument("--json", action="store_true", help="dump the full IR as JSON")

    p_cv = sub.add_parser("convert", help="decode an .f3d and emit a parametric .sc")
    p_cv.add_argument("f3d")
    p_cv.add_argument("-o", "--out", required=True, help="output .sc path")
    p_cv.add_argument("--no-sketches", action="store_true",
                      help="do not emit recovered sketch geometry")

    args = ap.parse_args(argv)

    ir = decode_f3d(args.f3d)

    if args.cmd == "inspect":
        if args.json:
            print(ir.to_json())
            return 0
        print(f"source        : {ir.source}")
        print(f"doc type      : {ir.doc_type}")
        print(f"component      : {ir.component_name}")
        print(f"unit systems  : {', '.join(ir.unit_systems)}")
        print(f"feature census: {ir.feature_census}")
        if ir.timeline:
            print(f"timeline       : {len(ir.timeline)} features (recipe order)")
            for f in ir.timeline:
                ps = ", ".join(f"{k}={v}" for k, v in f.params.items())
                sk = f" sketch={f.sketch_ref}" if f.sketch_ref else ""
                print(f"    {f.index + 1:2d}. {f.type:<10}{sk}  {ps}")
        print(f"bodies         : {ir.body_count}")
        print(f"brep blobs     : {len(ir.brep_files)}")
        print(f"parameters     : {len(ir.parameters)} "
              f"({len(ir.user_parameters)} named user params)")
        for p in ir.user_parameters:
            print(f"    - {p.name}")
        print(f"entity catalog : {ir.catalog}")
        print("coverage       :", json.dumps(ir.coverage()))
        for n in ir.notes:
            print(f"note: {n}")
        return 0

    if args.cmd == "convert":
        from .emit import build_document
        rep = build_document(ir, args.out, draw_sketches=not args.no_sketches)
        print(json.dumps(rep, indent=2))
        print(f"\nWrote parametric SolidCraft document: {args.out}")
        print("Recovered:", json.dumps(ir.coverage()))
        return 0

    return 1


if __name__ == "__main__":
    sys.exit(main())
