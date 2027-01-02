"""A-14 C9 identity check of the two blind E1 transcriptions (reader A vs reader B).

Usage: python3 -I compare_e1.py <reader-A/E1.json> <reader-B/E1.json> <identity-result.json>
Exit 0 and verdict AGREE only when the consumed-id sets, per-subentry metadata (reaction, units,
quantity, target, species, declared_rows) and every row (full identity: subentry, target, species,
quantity, angle_deg, e_mev_u; fields value, unc, e_err_mev_u, angle_unc_deg as floats AND as the
printed strings) are identical, and the row counts equal the declared counts of A-14 clarification 1 (c).
Not a clinical claim.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import sys

SCHEMA = "ionmc-v3009-b2-e1-identity-1"
E1_SCHEMA = "ionmc-v3009-b2-exfor-transcription-1"
CONSUMED = {
    "O2170177": 1418, "O2170178": 889, "O2170179": 629, "O2170181": 657,
    "O2170194": 1233, "O2170195": 654, "O2170196": 412, "O2170198": 387,
    "O2170228": 1408, "O2170229": 874, "O2170230": 614, "O2170232": 639,
    "O2170092": 20, "O2170093": 20, "O2170094": 20, "O2170096": 20,
    "O2170109": 20, "O2170110": 20, "O2170111": 20, "O2170113": 20,
    "O2170143": 20, "O2170144": 20, "O2170145": 20, "O2170147": 20,
}
META = ("reaction", "units", "quantity", "projectile", "target", "species", "declared_rows")
FLOATS = ("value", "unc", "e_err_mev_u", "angle_unc_deg")
TEXTS = ("angle_text", "e_text", "e_err_text", "value_text", "unc_text")


def _sha(path: str) -> str:
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def _rows(doc: dict) -> dict[tuple, dict]:
    out: dict[tuple, dict] = {}
    for t in doc["tables"]:
        for r in t["rows"]:
            key = (t["subentry"], t["target"], t["species"], t["quantity"], r["angle_deg"], r["e_mev_u"])
            if key in out:
                raise SystemExit(f"duplicate row identity {key} in reader {doc.get('reader')}")
            out[key] = r
    return out


def main(argv: list[str]) -> int:
    pa, pb, pout = argv[1:4]
    with open(pa, encoding="utf-8") as fh:
        a = json.load(fh)
    with open(pb, encoding="utf-8") as fh:
        b = json.load(fh)
    problems: list[str] = []
    for d, name in ((a, "A"), (b, "B")):
        if d.get("schema") != E1_SCHEMA or d.get("entry") != "O2170":
            problems.append(f"reader {name}: schema/entry")
        if d.get("reader") != name:
            problems.append(f"reader {name}: reader field is {d.get('reader')!r}")
        if not isinstance(d.get("worker_attestation"), dict):
            problems.append(f"reader {name}: no worker attestation")
        if any("source" in json.dumps(d)[i:i + 8] for i in [0]) and '"source"' in json.dumps(d):
            problems.append(f"reader {name}: a key named source")
    ta = {t["subentry"]: t for t in a["tables"]}
    tb = {t["subentry"]: t for t in b["tables"]}
    if set(ta) != set(CONSUMED):
        problems.append(f"reader A subentries != consumed list: {sorted(set(ta) ^ set(CONSUMED))}")
    if set(tb) != set(CONSUMED):
        problems.append(f"reader B subentries != consumed list: {sorted(set(tb) ^ set(CONSUMED))}")
    meta_mismatch = []
    for s in sorted(set(ta) & set(tb)):
        for k in META:
            if ta[s].get(k) != tb[s].get(k):
                meta_mismatch.append((s, k))
        for d, name in ((ta[s], "A"), (tb[s], "B")):
            if len(d["rows"]) != CONSUMED.get(s) or d.get("declared_rows") != CONSUMED.get(s):
                problems.append(f"reader {name} {s}: rows {len(d['rows'])} declared {d.get('declared_rows')} expected {CONSUMED.get(s)}")
    if a.get("acquisition_sha256") != b.get("acquisition_sha256"):
        problems.append("acquisition sha256 differs")
    ra, rb = _rows(a), _rows(b)
    only_a = sorted(set(ra) - set(rb), key=repr)
    only_b = sorted(set(rb) - set(ra), key=repr)
    mism = []
    for k in sorted(set(ra) & set(rb), key=repr):
        x, y = ra[k], rb[k]
        for f in FLOATS + TEXTS:
            if x.get(f) != y.get(f):
                mism.append({"identity": list(k), "field": f, "A": x.get(f), "B": y.get(f)})
    verdict = "AGREE" if not (problems or meta_mismatch or only_a or only_b or mism) else "DISAGREE"
    res = {
        "schema": SCHEMA,
        "utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "reader_a_sha256": _sha(pa),
        "reader_b_sha256": _sha(pb),
        "rows_a": len(ra),
        "rows_b": len(rb),
        "only_in_a": [list(k) for k in only_a[:50]],
        "only_in_b": [list(k) for k in only_b[:50]],
        "n_only_in_a": len(only_a),
        "n_only_in_b": len(only_b),
        "mismatches": mism[:50],
        "n_mismatches": len(mism),
        "metadata_mismatches": meta_mismatch,
        "problems": problems,
        "verdict": verdict,
        "not_a_clinical_claim": True,
    }
    with open(pout, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2, sort_keys=True)
        fh.write("\n")
    print(verdict, "rows", len(ra), len(rb), "only_a", len(only_a), "only_b", len(only_b), "mismatches", len(mism), "problems", len(problems), "meta", len(meta_mismatch))
    return 0 if verdict == "AGREE" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
