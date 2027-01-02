"""Full-row-identity comparison of the two independent A-12 transcriptions (S10-S13).

Row identity = the identifier fields of the SPEC (element / isotope / beam + fragment / energy); every other
field present in BOTH readings is compared exactly (strings and numbers as parsed JSON); fields present in one
reading only are listed, never compared; null cells are not compared.  Exit 0 only on AGREE.  Not a clinical claim.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
SOURCES = ("S10", "S11", "S12", "S13")
ID_FIELDS = ("element", "isotope", "beam", "fragment", "E_per_A_MeV", "E_MeV_per_nucleon", "target")


def rows(d: dict[str, Any]) -> dict[tuple[Any, ...], dict[str, Any]]:
    out: dict[tuple[Any, ...], dict[str, Any]] = {}
    for tname, tv in d["tables"].items():
        for r in tv.get("rows", []) if isinstance(tv, dict) else tv:
            key = (tname,) + tuple((f, r.get(f)) for f in ID_FIELDS if f in r)
            if key in out:
                raise ValueError(f"duplicate row identity {key!r}")
            out[key] = r
    return out


def main() -> int:
    result: dict[str, Any] = {"schema": "ionmc-v3009-b2-transcription-identity-1", "sources": {}}
    agree = True
    for s in SOURCES:
        a = json.loads((HERE / "reader-A" / f"{s}.json").read_text())
        b = json.loads((HERE / "reader-B" / f"{s}.json").read_text())
        ra, rb = rows(a), rows(b)
        only_a = sorted(str(k) for k in ra if k not in rb)
        only_b = sorted(str(k) for k in rb if k not in ra)
        mism: list[dict[str, Any]] = []
        fields_a_only: set[str] = set()
        fields_b_only: set[str] = set()
        n_cmp = 0
        for k in ra:
            if k not in rb:
                continue
            xa, xb = ra[k], rb[k]
            fields_a_only |= set(xa) - set(xb)
            fields_b_only |= set(xb) - set(xa)
            for f in sorted(set(xa) & set(xb)):
                if xa[f] is None or xb[f] is None:
                    continue
                n_cmp += 1
                if xa[f] != xb[f]:
                    mism.append({"row": str(k), "field": f, "a": xa[f], "b": xb[f]})
        ok = not (only_a or only_b or mism)
        agree &= ok
        result["sources"][s] = {
            "identity_rows_a": len(ra),
            "identity_rows_b": len(rb),
            "cells_compared": n_cmp,
            "only_a": only_a,
            "only_b": only_b,
            "fields_only_in_a": sorted(fields_a_only),
            "fields_only_in_b": sorted(fields_b_only),
            "value_mismatches": mism,
            "pdf_sha256_equal": a["pdf_sha256"] == b["pdf_sha256"],
            "result": "AGREE" if ok and a["pdf_sha256"] == b["pdf_sha256"] else "DISAGREE",
        }
        agree &= a["pdf_sha256"] == b["pdf_sha256"]
    result["result"] = "AGREE" if agree else "DISAGREE"
    result["not_a_clinical_claim"] = True
    (HERE / "identity-result.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({s: (v["result"], v["cells_compared"]) for s, v in result["sources"].items()}))
    return 0 if agree else 1


if __name__ == "__main__":
    sys.exit(main())
