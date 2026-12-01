#!/usr/bin/env python3
"""Exact first inverse-Serre-shift purity for a rational (3,4,6) cut.

The nine injective--projective Hom complexes verify Ext^0 = Ext^1 = 0.
This gives one nonempty open condition. It does not verify higher iterates.
No file is changed unless --output is supplied.
"""
import argparse
import json
from pathlib import Path

import sympy as s
from verify_minimal_auxiliaries_346 import (
    RELATION_COLUMNS, cochain, injectives, projectives, quotient_columns,
)


def main():
    rel = s.Matrix(RELATION_COLUMNS)
    mu = quotient_columns(rel)
    tests = {}
    for i, inj in enumerate(injectives(mu)):
        for j, proj in enumerate(projectives(mu)):
            key = f"I{i}_to_P{j}"
            tests[key] = cochain(inj, proj, rel)
            assert tests[key]["ext_dimensions"][:2] == [0, 0]
    result = {
        "status": "PASS",
        "scope": (
            "First inverse-Serre-shift purity at the explicit relation matrix; "
            "openness yields a nonempty open condition. "
            "No higher-iterate purity is asserted."
        ),
        "tests": tests,
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    rendered = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(rendered, encoding="utf-8")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
