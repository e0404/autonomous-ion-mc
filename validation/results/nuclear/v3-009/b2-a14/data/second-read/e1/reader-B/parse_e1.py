#!/usr/bin/env python3
"""Blind parser (reader B) for EXFOR O2170 consumed subentries -> E1.json.

Standard library only. Run: python3 -I parse_e1.py (cwd = this directory).
Non-listed subentries are skipped by record keywords only; their contents
are never decoded. Any rule violation -> exit 2, no E1.json written.
"""
import datetime
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
X4 = os.path.join(HERE, "O2170.x4")
OUT = os.path.join(HERE, "E1.json")
EXPECTED_SHA = "2d4f9e2060e1ec086f05cb71ea73b4876b4dc3cbbfadec799cdf3598e96b1256"
READER = "B"
MODEL = "claude-opus-5-5"

DADE = {"177": "6-C-12", "178": "6-C-12", "179": "6-C-12", "181": "6-C-12",
        "194": "1-H-1", "195": "1-H-1", "196": "1-H-1", "198": "1-H-1",
        "228": "8-O-0", "229": "8-O-0", "230": "8-O-0", "232": "8-O-0"}
DA = {"092": "6-C-12", "093": "6-C-12", "094": "6-C-12", "096": "6-C-12",
      "109": "1-H-1", "110": "1-H-1", "111": "1-H-1", "113": "1-H-1",
      "143": "8-O-0", "144": "8-O-0", "145": "8-O-0", "147": "8-O-0"}
TARGETS = {"6-C-12": "12C", "1-H-1": "H", "8-O-0": "O"}
SPECIES = {"1-H-1": "p", "1-H-2": "d", "1-H-3": "t", "2-HE-4": "4He"}
DADE_FIELDS = ["ANG", "E", "E-ERR", "DATA", "DATA-ERR"]
DA_FIELDS = ["ANG", "DATA", "DATA-ERR"]
UNITS_DADE = {"ANG": "ADEG", "E": "MEV/A", "E-ERR": "MEV/A",
              "DATA": "B/SR/MEVA", "DATA-ERR": "B/SR/MEVA"}
UNITS_DA = {"ANG": "ADEG", "DATA": "B/SR", "DATA-ERR": "B/SR"}
REACTION_RE = re.compile(
    r"^\((6-C-12|1-H-1|8-O-0)\((6-C-12),X\)(1-H-1|1-H-2|1-H-3|2-HE-4),,(DA|DA/DE)\)$")
NUM_RE = re.compile(r"^([+-]?(?:\d+\.?\d*|\.\d+))(?:([eE][+-]?\d+)|([+-]\d+))?$")
ATTR = ("EXFOR entry O2170 (IAEA-NDS exfor_master, CC-BY-4.0), compiled 2016-10-17, "
        "revised 2017-02-01; J. Dudouet et al., Phys. Rev. C 88 (2013) 024606; "
        "renormalization Phys. Rev. C 89 (2014) 064615")


class Refuse(Exception):
    pass


def field(line, k):
    """1-based fixed 11-char field k from the 66-column content."""
    content = line[:66].ljust(66)
    return content[11 * (k - 1):11 * k]


def kw(line):
    return line[:66].ljust(66)[:11].strip()


def intfield(line, k, what):
    s = field(line, k).strip()
    if not re.fullmatch(r"\d+", s):
        raise Refuse("bad integer %s in %r" % (what, line))
    return int(s)


def parse_num(raw, ctx):
    s = raw.strip()
    if s == "":
        raise Refuse("blank numeric field (%s)" % ctx)
    m = NUM_RE.match(s)
    if not m:
        raise Refuse("unparseable numeric field %r (%s)" % (s, ctx))
    mant, eexp, iexp = m.groups()
    if eexp is not None:
        v = float(mant + eexp)
    elif iexp is not None:
        v = float(mant + "e" + iexp)
    else:
        v = float(mant)
    return v, s


def parse_bib(lines, i, sid):
    """lines[i] is the BIB record. Returns (dict kw->[text lines], order, next index)."""
    nkeys = intfield(lines[i], 2, "BIB nkeys")
    nlines = intfield(lines[i], 3, "BIB nlines")
    i += 1
    keys = {}
    order = []
    cur = None
    count = 0
    while True:
        if i >= len(lines):
            raise Refuse("%s: missing ENDBIB" % sid)
        ln = lines[i]
        if kw(ln) == "ENDBIB":
            break
        content = ln[:66].ljust(66)
        key = content[:10].strip()
        if content[10] != " ":
            raise Refuse("%s: column 11 not blank in BIB line %r" % (sid, ln))
        text = content[11:].rstrip()
        if key:
            if key in keys:
                raise Refuse("%s: duplicate BIB keyword %s" % (sid, key))
            keys[key] = [text]
            order.append(key)
            cur = key
        else:
            if cur is None:
                raise Refuse("%s: continuation before first keyword" % sid)
            keys[cur].append(text)
        count += 1
        i += 1
    endn = intfield(lines[i], 2, "ENDBIB count")
    if count != nlines or endn != nlines or len(order) != nkeys:
        raise Refuse("%s: BIB counts mismatch (lines %d, BIB %d, ENDBIB %d, keys %d/%d)"
                     % (sid, count, nlines, endn, len(order), nkeys))
    return keys, i + 1


def parse_table(lines, i, sid, block, endkw, nfields, nrows_declared, end_expected):
    """lines[i] is the field-name line. Returns (names, units, rows(raw fields), next index)."""
    if i + 1 >= len(lines):
        raise Refuse("%s: truncated %s" % (sid, block))
    names = [field(lines[i], k).strip() for k in range(1, nfields + 1)]
    units = [field(lines[i + 1], k).strip() for k in range(1, nfields + 1)]
    for ln in (lines[i], lines[i + 1]):
        if ln[:66].ljust(66)[11 * nfields:].strip():
            raise Refuse("%s: extra header fields beyond nfields in %s" % (sid, block))
    if any(n == "" for n in names) or any(u == "" for u in units):
        raise Refuse("%s: missing field name/unit in %s" % (sid, block))
    i += 2
    rows = []
    while True:
        if i >= len(lines):
            raise Refuse("%s: missing %s" % (sid, endkw))
        ln = lines[i]
        if kw(ln) == endkw:
            break
        content = ln[:66].ljust(66)
        if content[11 * nfields:].strip():
            raise Refuse("%s: content beyond nfields in %s row %r" % (sid, block, ln))
        rows.append([field(ln, k) for k in range(1, nfields + 1)])
        i += 1
    endn = intfield(lines[i], 2, endkw + " count")
    if len(rows) != nrows_declared or endn != end_expected:
        raise Refuse("%s: %s counts mismatch (rows %d declared %d, %s %d expected %d)"
                     % (sid, block, len(rows), nrows_declared, endkw, endn, end_expected))
    return names, units, rows, i + 1


def parse_header(lines, i):
    sid = "O2170001"
    i += 1
    if kw(lines[i]) != "BIB":
        raise Refuse("001: no BIB")
    keys, i = parse_bib(lines, i, sid)
    quotes = {}
    for k in ("ERR-ANALYS", "REFERENCE", "HISTORY"):
        if k not in keys:
            raise Refuse("001: missing %s" % k)
        quotes[k] = keys[k]
    if kw(lines[i]) != "COMMON":
        raise Refuse("001: no COMMON")
    nf = intfield(lines[i], 2, "COMMON nfields")
    nl = intfield(lines[i], 3, "COMMON nlines")
    names, units, rows, i = parse_table(lines, i + 1, sid, "COMMON", "ENDCOMMON",
                                        nf, nl - 2, nl)
    if names != ["EN"] or units != ["MEV/A"] or len(rows) != 1 or rows[0][0].strip() != "95.":
        raise Refuse("001: unexpected COMMON content")
    parse_num(rows[0][0], "001 COMMON EN")
    if kw(lines[i]) != "ENDSUBENT":
        raise Refuse("001: expected ENDSUBENT after COMMON")
    return quotes, "95.", i + 1


def parse_data_subent(lines, i, nnn):
    sid = "O2170" + nnn
    is_dade = nnn in DADE
    exp_target = DADE[nnn] if is_dade else DA[nnn]
    i += 1
    if kw(lines[i]) != "BIB":
        raise Refuse("%s: no BIB" % sid)
    keys, i = parse_bib(lines, i, sid)
    if "REACTION" not in keys:
        raise Refuse("%s: no REACTION" % sid)
    if len(keys["REACTION"]) != 1:
        raise Refuse("%s: REACTION has continuation lines (unexpected)" % sid)
    reaction = keys["REACTION"][0].strip()
    m = REACTION_RE.match(reaction)
    if not m:
        raise Refuse("%s: unrecognised REACTION %r" % (sid, reaction))
    tgt, proj, prod, quant = m.groups()
    if tgt != exp_target:
        raise Refuse("%s: target %s != expected %s" % (sid, tgt, exp_target))
    if (quant == "DA/DE") != is_dade:
        raise Refuse("%s: quantity %s unexpected" % (sid, quant))
    if kw(lines[i]) == "COMMON":
        raise Refuse("%s: listed subentry has its own COMMON" % sid)
    if kw(lines[i]) != "NOCOMMON":
        raise Refuse("%s: expected NOCOMMON" % sid)
    i += 1
    if kw(lines[i]) != "DATA":
        raise Refuse("%s: expected DATA" % sid)
    nf = intfield(lines[i], 2, "DATA nfields")
    nr = intfield(lines[i], 3, "DATA nrows")
    exp_fields = DADE_FIELDS if is_dade else DA_FIELDS
    exp_units = UNITS_DADE if is_dade else UNITS_DA
    if nf != len(exp_fields):
        raise Refuse("%s: nfields %d unexpected" % (sid, nf))
    names, units, raw_rows, i = parse_table(lines, i + 1, sid, "DATA", "ENDDATA",
                                            nf, nr, nr + 2)
    if names != exp_fields:
        raise Refuse("%s: field names %r unexpected" % (sid, names))
    for n, u in zip(names, units):
        if exp_units[n] != u:
            raise Refuse("%s: unit %r for %s refused" % (sid, u, n))
    if kw(lines[i]) != "ENDSUBENT":
        raise Refuse("%s: expected ENDSUBENT" % sid)
    rows = []
    for r_i, raw in enumerate(raw_rows):
        vals = {}
        for n, f in zip(names, raw):
            vals[n] = parse_num(f, "%s row %d field %s" % (sid, r_i + 1, n))
        row = {
            "angle_deg": vals["ANG"][0],
            "angle_unc_deg": None,
            "e_mev_u": vals["E"][0] if is_dade else None,
            "e_err_mev_u": vals["E-ERR"][0] if is_dade else None,
            "value": vals["DATA"][0],
            "unc": vals["DATA-ERR"][0],
            "angle_text": vals["ANG"][1],
            "e_text": vals["E"][1] if is_dade else None,
            "e_err_text": vals["E-ERR"][1] if is_dade else None,
            "value_text": vals["DATA"][1],
            "unc_text": vals["DATA-ERR"][1],
        }
        rows.append(row)
    table = {
        "subentry": sid,
        "reaction": reaction,
        "units": dict(zip(names, units)),
        "quantity": "d2sigma_dOmega_dE" if is_dade else "dsigma_dOmega",
        "projectile": "12C" if proj == "6-C-12" else None,
        "target": TARGETS[tgt],
        "species": SPECIES[prod],
        "declared_rows": nr,
        "rows": rows,
    }
    if table["projectile"] is None:
        raise Refuse("%s: projectile refused" % sid)
    return table, i + 1


def main():
    with open(X4, "rb") as fh:
        raw = fh.read()
    sha = hashlib.sha256(raw).hexdigest()
    if sha != EXPECTED_SHA:
        raise Refuse("sha256 mismatch: %s" % sha)
    text = raw.decode("ascii")
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    lines = [ln.rstrip("\r") for ln in lines]

    if kw(lines[0]) != "ENTRY" or field(lines[0], 2).strip() != "O2170":
        raise Refuse("bad ENTRY record")
    entry_dates = [field(lines[0], k).strip() for k in (3, 4, 5)]

    wanted = set(DADE) | set(DA)
    tables = {}
    header = None
    i = 1
    ended = False
    while i < len(lines):
        k = kw(lines[i])
        if k == "ENDENTRY":
            ended = True
            i += 1
            break
        if k == "NOSUBENT":
            i += 1
            continue
        if k != "SUBENT":
            raise Refuse("unexpected record at entry level, line %d" % (i + 1))
        sid = field(lines[i], 2).strip()
        if not re.fullmatch(r"O2170\d{3}", sid):
            raise Refuse("bad SUBENT id at line %d" % (i + 1))
        nnn = sid[5:]
        if nnn == "001":
            if header is not None:
                raise Refuse("duplicate 001")
            header = parse_header(lines, i)
            i = header[2]
        elif nnn in wanted:
            if nnn in tables:
                raise Refuse("duplicate %s" % sid)
            tables[nnn], i = parse_data_subent(lines, i, nnn)
        else:
            # Skip without decoding: look only at record keywords.
            i += 1
            while i < len(lines) and kw(lines[i]) != "ENDSUBENT":
                i += 1
            if i >= len(lines):
                raise Refuse("unterminated skipped subentry")
            i += 1
    if not ended or header is None:
        raise Refuse("missing ENDENTRY or subentry 001")
    missing = sorted(wanted - set(tables))
    if missing:
        raise Refuse("listed subentries missing: %s" % missing)

    with open(os.path.abspath(__file__), "rb") as fh:
        parser_sha = hashlib.sha256(fh.read()).hexdigest()

    out = {
        "schema": "ionmc-v3009-b2-exfor-transcription-1",
        "entry": "O2170",
        "entry_dates": entry_dates,
        "acquisition_id": "baefd4e715874a499a964fb124dc1d53",
        "acquisition_sha256": sha,
        "role": "evaluation",
        "licence": "CC-BY-4.0",
        "attribution": ATTR,
        "citation": ATTR,
        "energy_definition": {"paper_mev_u": 94.6, "paper_unc_mev_u": 0.09,
                              "common_en_mev_a": header[1]},
        "header_quotes": header[0],
        "reader": READER,
        "parser_file": "parse_e1.py",
        "parser_sha256": parser_sha,
        "worker_attestation": {
            "paths_read": [
                os.path.join(HERE, "parser-brief.md"),
                os.path.join(HERE, "format-note.md"),
                X4,
                os.path.abspath(__file__),
            ],
            "statement": ("No file under validation/results/ and no scratch file was opened; "
                          "only the files of this directory were read."),
            "model": MODEL,
            "utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        },
        "second_read": None,
        "status": "parsed",
        "not_a_clinical_claim": True,
        "tables": [tables[k] for k in sorted(tables)],
    }

    def no_source(o):
        if isinstance(o, dict):
            if "source" in o:
                raise Refuse("key 'source' present")
            for v in o.values():
                no_source(v)
        elif isinstance(o, list):
            for v in o:
                no_source(v)
    no_source(out)

    payload = json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False,
                         allow_nan=False) + "\n"
    tmp = OUT + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(payload)
    os.replace(tmp, OUT)
    for t in out["tables"]:
        print("%s %s rows=%d declared=%d" % (t["subentry"], t["reaction"],
                                             len(t["rows"]), t["declared_rows"]))


if __name__ == "__main__":
    try:
        main()
    except Refuse as e:
        sys.stderr.write("REFUSED: %s\n" % e)
        sys.exit(2)
