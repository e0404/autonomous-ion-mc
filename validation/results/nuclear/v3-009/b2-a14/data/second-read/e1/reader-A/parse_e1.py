"""Blind parser for EXFOR O2170 consumed subentries -> E1.json (stdlib only)."""
import hashlib, json, os, re, sys, datetime

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "O2170.x4")
OUT = os.path.join(HERE, "E1.json")
EXPECT_SHA = "2d4f9e2060e1ec086f05cb71ea73b4876b4dc3cbbfadec799cdf3598e96b1256"
ATTR = ("EXFOR entry O2170 (IAEA-NDS exfor_master, CC-BY-4.0), compiled 2016-10-17, "
        "revised 2017-02-01; J. Dudouet et al., Phys. Rev. C 88 (2013) 024606; "
        "renormalization Phys. Rev. C 89 (2014) 064615")

GROUPS = [
    ("DA/DE", "6-C-12", "12C", [177, 178, 179, 181]),
    ("DA/DE", "1-H-1", "H", [194, 195, 196, 198]),
    ("DA/DE", "8-O-0", "O", [228, 229, 230, 232]),
    ("DA", "6-C-12", "12C", [92, 93, 94, 96]),
    ("DA", "1-H-1", "H", [109, 110, 111, 113]),
    ("DA", "8-O-0", "O", [143, 144, 145, 147]),
]
SPECIES = {"1-H-1": "p", "1-H-2": "d", "1-H-3": "t", "2-HE-4": "4He"}
NUM = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+|[+-]\d+)?$")
REACT = re.compile(r"^\((6-C-12|1-H-1|8-O-0)\(6-C-12,X\)(1-H-1|1-H-2|1-H-3|2-HE-4),,(DA|DA/DE)\)$")


def refuse(msg):
    sys.stderr.write("REFUSED: %s\n" % msg)
    sys.exit(2)


def num(field, what):
    s = field.strip()
    if not s or not NUM.match(s):
        refuse("unparseable numeric field %r in %s" % (field, what))
    m = re.match(r"^([+-]?(?:\d+\.?\d*|\.\d+))([eE][+-]?\d+|[+-]\d+)?$", s)
    mant, ex = m.group(1), m.group(2)
    if ex and ex[0] in "+-":
        ex = "e" + ex
    return float(mant + (ex or "")), s


def rows_of(lines, i, nf, nr, what):
    """Parse a DATA/COMMON-style block starting after its keyword record."""
    names = [lines[i][11 * k:11 * (k + 1)].strip() for k in range(nf)]
    if len(lines[i].rstrip()) > 11 * nf or any(not n for n in names):
        refuse("field-name count mismatch in %s" % what)
    units = [lines[i + 1][11 * k:11 * (k + 1)].strip() for k in range(nf)]
    if len(lines[i + 1].rstrip()) > 11 * nf or any(not u for u in units):
        refuse("unit count mismatch in %s" % what)
    out = []
    for r in range(nr):
        ln = lines[i + 2 + r][:66].ljust(11 * nf)
        out.append([num(ln[11 * k:11 * (k + 1)], what) for k in range(nf)])
    return names, units, out


def main():
    with open(SRC, "rb") as fh:
        raw = fh.read()
    sha = hashlib.sha256(raw).hexdigest()
    if sha != EXPECT_SHA:
        refuse("sha256 mismatch %s" % sha)
    lines = raw.decode("ascii").split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    lines = [l.rstrip("\r") for l in lines]

    # locate subentry boundaries by record keywords only
    starts = {}
    entry_line = None
    cur = None
    for idx, l in enumerate(lines):
        if l.startswith("ENTRY ") and entry_line is None:
            entry_line = l
        elif l.startswith("SUBENT "):
            sid = l[6:].split()[0]
            if sid in starts:
                refuse("duplicate subentry %s" % sid)
            cur = sid
            starts[sid] = [idx, None]
        elif l.startswith("ENDSUBENT") and cur is not None:
            starts[cur][1] = idx
            cur = None
    if entry_line is None:
        refuse("no ENTRY record")
    dates = entry_line[11:].split()[1:4]
    if len(dates) != 3 or not all(len(d) == 8 and d.isdigit() for d in dates):
        refuse("bad ENTRY dates")

    def block(sid):
        if sid not in starts or starts[sid][1] is None:
            refuse("subentry %s missing/unclosed" % sid)
        return lines[starts[sid][0]:starts[sid][1] + 1]

    # ---- header, subentry 001
    h = block("O2170001")
    bi = next(i for i, l in enumerate(h) if l.startswith("BIB "))
    nkeys, nl = [int(x) for x in h[bi].split()[1:3]]
    eb = next(i for i, l in enumerate(h) if l.startswith("ENDBIB"))
    if eb - bi - 1 != nl or int(h[eb].split()[1]) != nl:
        refuse("001 ENDBIB count mismatch")
    quotes = {"ERR-ANALYS": [], "REFERENCE": [], "HISTORY": []}
    kw = None
    nk = 0
    for l in h[bi + 1:eb]:
        k = l[:10].strip()
        if k:
            kw = k
            nk += 1
        if kw in quotes:
            quotes[kw].append(l[11:66].rstrip())
    if nk != nkeys:
        refuse("001 BIB keyword count mismatch")
    for k, v in quotes.items():
        if not v:
            refuse("missing header keyword %s" % k)
    ci = next(i for i, l in enumerate(h) if l.startswith("COMMON "))
    cnf, cnl = [int(x) for x in h[ci].split()[1:3]]
    ce = next(i for i, l in enumerate(h) if l.startswith("ENDCOMMON"))
    if cnf != 1 or cnl != 3 or ce - ci - 1 != cnl or int(h[ce].split()[1]) != cnl:
        refuse("001 COMMON structure unexpected")
    cn = [h[ci + 1][:11].strip()]
    cu = [h[ci + 2][:11].strip()]
    cv = h[ci + 3][:11].strip()
    if cn != ["EN"] or cu != ["MEV/A"] or cv != "95.":
        refuse("001 COMMON content unexpected")
    num(cv, "001 COMMON")

    # ---- tables
    tables = []
    for qty, tgt_code, tgt, ids in GROUPS:
        for n in ids:
            sid = "O2170%03d" % n
            b = block(sid)
            if any(l.startswith("COMMON ") for l in b):
                refuse("%s has its own COMMON" % sid)
            if not any(l.startswith("NOCOMMON") for l in b):
                refuse("%s lacks NOCOMMON" % sid)
            bi = next(i for i, l in enumerate(b) if l.startswith("BIB "))
            nkeys, nl = [int(x) for x in b[bi].split()[1:3]]
            eb = next(i for i, l in enumerate(b) if l.startswith("ENDBIB"))
            if eb - bi - 1 != nl or int(b[eb].split()[1]) != nl:
                refuse("%s ENDBIB count mismatch" % sid)
            if sum(1 for l in b[bi + 1:eb] if l[:10].strip()) != nkeys:
                refuse("%s BIB keyword count mismatch" % sid)
            reacts = [l for l in b[bi + 1:eb] if l.startswith("REACTION")]
            if len(reacts) != 1:
                refuse("%s REACTION count" % sid)
            reaction = reacts[0][11:66].rstrip()
            m = REACT.match(reaction)
            if not m:
                refuse("%s unexpected reaction %r" % (sid, reaction))
            if m.group(1) != tgt_code or m.group(3) != qty:
                refuse("%s reaction target/quantity mismatch" % sid)
            di = next(i for i, l in enumerate(b) if l.startswith("DATA "))
            nf, nr = [int(x) for x in b[di].split()[1:3]]
            ed = next(i for i, l in enumerate(b) if l.startswith("ENDDATA"))
            if ed - di - 3 != nr:
                refuse("%s DATA row count mismatch" % sid)
            if int(b[ed].split()[1]) != nr + 2:
                refuse("%s ENDDATA count mismatch" % sid)
            names, units, vals = rows_of(b, di + 1, nf, nr, sid)
            if qty == "DA/DE":
                want = ["ANG", "E", "E-ERR", "DATA", "DATA-ERR"]
                wu = ["ADEG", "MEV/A", "MEV/A", "B/SR/MEVA", "B/SR/MEVA"]
            else:
                want = ["ANG", "DATA", "DATA-ERR"]
                wu = ["ADEG", "B/SR", "B/SR"]
            if names != want or units != wu:
                refuse("%s field names/units unexpected" % sid)
            rows = []
            for v in vals:
                if qty == "DA/DE":
                    (a, at), (e, et), (ee, eet), (d, dt), (u, ut) = v
                    rows.append(dict(angle_deg=a, angle_unc_deg=None, e_mev_u=e, e_err_mev_u=ee,
                                     value=d, unc=u, angle_text=at, e_text=et, e_err_text=eet,
                                     value_text=dt, unc_text=ut))
                else:
                    (a, at), (d, dt), (u, ut) = v
                    rows.append(dict(angle_deg=a, angle_unc_deg=None, e_mev_u=None, e_err_mev_u=None,
                                     value=d, unc=u, angle_text=at, e_text=None, e_err_text=None,
                                     value_text=dt, unc_text=ut))
            tables.append(dict(
                subentry=sid, reaction=reaction, units=dict(zip(names, units)),
                quantity="d2sigma_dOmega_dE" if qty == "DA/DE" else "dsigma_dOmega",
                projectile="12C", target=tgt, species=SPECIES[m.group(2)],
                declared_rows=nr, rows=rows))
    tables.sort(key=lambda t: t["subentry"])

    with open(os.path.join(HERE, "parse_e1.py"), "rb") as fh:
        psha = hashlib.sha256(fh.read()).hexdigest()
    out = {
        "schema": "ionmc-v3009-b2-exfor-transcription-1",
        "entry": "O2170",
        "entry_dates": dates,
        "acquisition_id": "baefd4e715874a499a964fb124dc1d53",
        "acquisition_sha256": sha,
        "role": "evaluation",
        "licence": "CC-BY-4.0",
        "attribution": ATTR,
        "citation": ATTR,
        "energy_definition": {"paper_mev_u": 94.6, "paper_unc_mev_u": 0.09, "common_en_mev_a": "95."},
        "header_quotes": quotes,
        "reader": "A",
        "parser_file": "parse_e1.py",
        "parser_sha256": psha,
        "worker_attestation": {
            "paths_read": [os.path.join(HERE, n) for n in
                           ("parser-brief.md", "format-note.md", "O2170.x4", "parse_e1.py")],
            "statement": "No file under validation/results/ and no scratch file was opened; only the files of this directory were read.",
            "model": "claude-sonnet-5-5",
            "utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        },
        "second_read": None,
        "status": "parsed",
        "not_a_clinical_claim": True,
        "tables": tables,
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True, ensure_ascii=False)
        fh.write("\n")
    for t in tables:
        print(t["subentry"], len(t["rows"]))


main()
