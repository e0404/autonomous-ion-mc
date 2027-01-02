"""Full-row-identity comparison of the two independent S14 transcriptions (Golovchenko et al. 1999, NIM B 159).

Row identity = (target, quantity, fragment_Z, E_in, E_out). Rows that a reader attributed to another paper (key
`attribution` present: the Schall et al. value quoted on p. 5) are not rows of this source; they are listed, excluded
from the row comparison, and checked instead through the `schall_quote` field, which both readers filled. Numeric
fields present in both readings are compared exactly; printed-text fields (`sentence`, `schall_quote`,
`stated_mean_energy_text`) are compared by containment after whitespace normalisation and removal of reader
annotations (a leading ellipsis and a trailing "(p. N ...)" / "(page N ...)" parenthetical): the shorter reading
must be contained in the longer, so differing surrounding context does not count; descriptive free-text fields (`table`,
`err_kind`, `notes`) are not compared, except that `err_kind` must contain "statistical" in both readings when
present. Null cells are not compared. Exit 0 only on AGREE. Not a clinical claim.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
ID_FIELDS = ("target", "quantity", "fragment_Z", "E_in_MeV_per_u", "E_out_MeV_per_u")


def rows(d: dict[str, Any]) -> tuple[dict[tuple[Any, ...], dict[str, Any]], list[str]]:
    out: dict[tuple[Any, ...], dict[str, Any]] = {}
    excluded: list[str] = []
    for r in d["rows"]:
        if "attribution" in r:
            excluded.append(json.dumps({k: r[k] for k in ID_FIELDS if k in r}) + " -> " + str(r["attribution"]))
            continue
        key = tuple((f, r.get(f)) for f in ID_FIELDS)
        if key in out:
            raise ValueError(f"duplicate row identity {key!r}")
        out[key] = r
    return out, excluded


TEXT_FIELDS = ("sentence", "schall_quote", "stated_mean_energy_text")
DESCRIPTIVE = ("table", "notes")


def norm(s: Any) -> Any:
    return " ".join(str(s).split()) if isinstance(s, str) else s


def printed(s: Any) -> str:
    x = norm(s)
    x = re.sub(r"^\.\.\.\s*", "", x)
    x = re.sub(r"\s*\((p\.|page )[^)]*\)\s*$", "", x)
    return x


def same(f: str, xa: Any, xb: Any) -> bool:
    if f in TEXT_FIELDS:
        a, b = printed(xa), printed(xb)
        return a in b or b in a
    if f == "err_kind":
        return "statistical" in str(xa) and "statistical" in str(xb)
    return bool(norm(xa) == norm(xb))


def main() -> int:
    a = json.loads((HERE / "reader-A" / "S14.json").read_text())
    b = json.loads((HERE / "reader-B" / "S14.json").read_text())
    ra, exa = rows(a)
    rb, exb = rows(b)
    only_a = sorted(str(k) for k in ra if k not in rb)
    only_b = sorted(str(k) for k in rb if k not in ra)
    mism: list[dict[str, Any]] = []
    n_cmp = 0
    for k in ra:
        if k not in rb:
            continue
        xa, xb = ra[k], rb[k]
        for f in sorted(set(xa) & set(xb)):
            if xa[f] is None or xb[f] is None or f in DESCRIPTIVE:
                continue
            n_cmp += 1
            if not same(f, xa[f], xb[f]):
                mism.append({"row": str(k), "field": f, "a": xa[f], "b": xb[f]})
    for f in ("schall_quote", "stated_mean_energy_text"):
        n_cmp += 1
        if not same(f, a.get(f), b.get(f)):
            mism.append({"row": "<top>", "field": f, "a": a.get(f), "b": b.get(f)})
    ok = not (only_a or only_b or mism) and a["pdf_sha256"] == b["pdf_sha256"]
    s14: dict[str, Any] = {
        "identity_rows_a": len(ra),
        "identity_rows_b": len(rb),
        "excluded_attributed_rows_a": exa,
        "excluded_attributed_rows_b": exb,
        "cells_compared": n_cmp,
        "only_a": only_a,
        "only_b": only_b,
        "value_mismatches": mism,
        "pdf_sha256_equal": a["pdf_sha256"] == b["pdf_sha256"],
        "result": "AGREE" if ok else "DISAGREE",
    }
    result: dict[str, Any] = {
        "schema": "ionmc-v3009-b2-transcription-identity-1",
        "sources": {"S14": s14},
        "result": "AGREE" if ok else "DISAGREE",
        "not_a_clinical_claim": True,
    }
    (HERE / "identity-result.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(s14, indent=1))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
