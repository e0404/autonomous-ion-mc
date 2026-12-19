"""Row-identity comparison of reader A vs reader B (REVIEW-450a34a7 finding 1)."""
import json
import sys
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
QMAP = {'sigma_production_angle_integrated': 'sigma_prod_angle_integrated', 'dsigma_dOmega_0deg': 'dsigma_dOmega',
        'sigma_frag_ratio_to_sigma_cc': 'ratio_sigma_He_over_sigma_cc'}
EXCLUDE_B = {('S2', 'VII')}
def label(s: str, tab: str, r: dict[str, Any], reader: str) -> tuple[Any, ...]:
    if s == 'S1':
        return (r.get('species'), None if r.get('angle_deg') is None else float(r['angle_deg']))
    if s == 'S2':
        if tab == 'V':
            v = r.get('z_frag') if reader == 'A' else str(r.get('fragment')).replace('Z=', '')
            return ('Z', str(v))
        return ('frag', r.get('fragment'))
    if s == 'S3':
        if tab == 'III':
            return ('sigma_cc',)
        cat = r.get('category_text') if reader == 'A' else r.get('z_eff_category_as_printed')
        cat = str(cat).replace('Zeff ', '').strip()
        return (cat, float(r['acceptance_half_angle_deg']))
    if s == 'S4':
        if tab == 'VII':
            z = r.get('z_frag_text') if (reader == 'A' and r.get('z_frag') is None) else (r.get('z_frag') if reader == 'A' else r.get('z_frag_as_printed'))
            return ('Z', str(z))
        if tab == 'XI':
            return ('cat', str(r.get('category_text') if reader == 'A' else r.get('z_frag_as_printed')))
        return ('row', json.dumps({k: v for k, v in r.items() if k in ('energy_target_centre_mev_u',)}, sort_keys=True))
    raise ValueError(f'unknown source {s}')
def rows(d: dict[str, Any], s: str, reader: str) -> dict[tuple[Any, ...], tuple[float, float | None]]:
    out: dict[tuple[Any, ...], tuple[float, float | None]] = {}
    for t in d['tables']:
        if (s, t['table']) in EXCLUDE_B: continue
        for r in t['rows']:
            if r.get('value') is None: continue
            q = r.get('quantity'); q = QMAP.get(q, q)
            key = (t['table'], r.get('projectile'), r.get('target'), None if r.get('energy_mev_u') is None else float(r['energy_mev_u']), q) + label(s, t['table'], r, reader)
            assert key not in out, ('DUPLICATE IDENTITY', reader, s, key)
            out[key] = (round(float(r['value']), 12), None if r.get('unc') is None else round(float(r['unc']), 12))
    return out
result: dict[str, dict[str, int]] = {}
for s in ['S1', 'S2', 'S3', 'S4']:
    A = rows(json.load(open(HERE / 'reader-A' / f'{s}.json')), s, 'A'); B = rows(json.load(open(HERE / 'reader-B' / f'{s}.json')), s, 'B')
    only_a = sorted(set(A) - set(B), key=str); only_b = sorted(set(B) - set(A), key=str)
    diff = sorted(k for k in set(A) & set(B) if A[k] != B[k])
    print(s, 'rows A', len(A), 'B', len(B), 'onlyA', len(only_a), 'onlyB', len(only_b), 'value diffs', len(diff))
    for k in (only_a[:5] + only_b[:5] + diff[:5]): print('   ', k, A.get(k), B.get(k))
    result[s] = {'identity_rows_a': len(A), 'identity_rows_b': len(B), 'only_a': len(only_a), 'only_b': len(only_b), 'value_mismatches': len(diff)}
(HERE / 'identity-result.json').write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
ok = all(v['only_a'] == 0 and v['only_b'] == 0 and v['value_mismatches'] == 0 for v in result.values())
print('IDENTITY RESULT', 'AGREE' if ok else 'DISAGREE'); sys.exit(0 if ok else 1)
