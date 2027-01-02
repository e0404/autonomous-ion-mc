# V3-009 grading report (generated; not a clinical claim)

## CONS-5 (digest 9b4e5c4121ed): FAIL

23 of 25 units with counters violate the bounds; without counters: ['tdfulln-C', 'tdfulln-O']

| counter | max fraction | unit | bound |
|---|---|---|---|
| fragment_above_domain | 0.0835 | att-C | 0.0001 |
| fragment_above_domain_energy_fraction | 0.009696 | att-C | 0.0001 |
| fragment_untabulated | 0 | att-C | 0.0001 |
| generation_cap_overflow | 0.023 | lat-O | 0.001 |
| partition_failure | 0.03167 | case5 | 0.0001 |
| secondary_proton_above_250 | 1.673 | att-C | n/a |

## THIN-He (digest c97dec219fd1): FAIL

| point | ionmc | TOPAS | rel | tol | verdict |
|---|---|---|---|---|---|
| Z = 1 | 0.05744 | 0.1357 | 0.5766 | 0.35 | False |

Control thinctl-He: fails (as required)
every other TOPAS-graded row: evidence failed closed (CONS-5)

## CONS-5 campaign 2 (digest 60e940fdec03): PASS

0 of 31 units with counters violate the bounds; without counters: ['tdfulln-C', 'tdfulln-O']

## main-c2 (digest 78cb58b48c60): 10 cases, 17 controls

| row | ion | verdict | cases | evidence class |
|---|---|---|---|---|
| build_z | C | FAIL | {'3': False, '4': False} | blind |
| build_z | He | FAIL | {'1': False, '2': False} | blind |
| build_z | O | FAIL | {'5': False, '6': False, '7': False} | blind |
| dist | C | FAIL | {'3': False, '4': False} | blind |
| dist | He | FAIL | {'1': True, '2': False} | blind |
| dist | O | FAIL | {'5': False, '6': False, '7': False} | blind |
| lat_frag | C | FAIL | {'3': False, '4': False} | blind |
| lat_frag | He | PASS | {'1': True, '2': True} | blind |
| lat_frag | O | FAIL | {'5': False, '6': False, '7': False} | blind |
| td_full_n | C | PASS | {'3': True, '4': True} | blind |
| td_full_n | He | PASS | {'1': True, '2': True} | blind |
| td_full_n | O | FAIL | {'5': True, '6': True, '7': False} | blind |
| thin | C | FAIL | {'12': False} | blind |
| thin | He | FAIL | {'11': False} | blind |
| thin | O | FAIL | {'13': False} | blind |

CONS-5: PASS; stop flags: []; invalid controls: []


## heldout-c2 (digest 7ea087b73e89): 3 cases, controls inherited from main-c2.json (digest-bound)

| row | ion | verdict | cases | evidence class |
|---|---|---|---|---|
| build_z | C | FAIL | {'9': False} | blind |
| build_z | He | FAIL | {'8': False} | blind |
| build_z | O | FAIL | {'10': False} | blind |
| dist | C | FAIL | {'9': False} | blind |
| dist | He | FAIL | {'8': False} | blind |
| dist | O | FAIL | {'10': False} | blind |
| lat_frag | C | FAIL | {'9': False} | blind |
| lat_frag | He | PASS | {'8': True} | blind |
| lat_frag | O | FAIL | {'10': False} | blind |
| td_full_n | C | PASS | {'9': True} | SEEN-REFERENCE (not blind evidence) |
| td_full_n | He | PASS | {'8': True} | SEEN-REFERENCE (not blind evidence) |
| td_full_n | O | PASS | {'10': True} | SEEN-REFERENCE (not blind evidence) |

CONS-5: PASS; stop flags: []; invalid controls: []


## blind-c2 (digest 4df07e7bbe39): 6 cases, controls inherited from main-c2.json (digest-bound)

| row | ion | verdict | cases | evidence class |
|---|---|---|---|---|
| build_z | C | FAIL | {'17': False} | blind |
| build_z | He | FAIL | {'16': False} | blind |
| build_z | O | FAIL | {'18': False} | blind |
| dist | C | FAIL | {'17': False} | blind |
| dist | He | PASS | {'16': True} | blind |
| dist | O | FAIL | {'18': False} | blind |
| lat_frag | C | FAIL | {'17': False} | blind |
| lat_frag | He | PASS | {'16': True} | blind |
| lat_frag | O | FAIL | {'18': False} | blind |
| td_full_n | C | PASS | {'17': True} | blind |
| td_full_n | He | PASS | {'16': True} | blind |
| td_full_n | O | FAIL | {'18': False} | blind |
| thin | C | FAIL | {'20': False} | blind |
| thin | He | FAIL | {'19': False} | blind |
| thin | O | FAIL | {'21': False} | blind |
| thin_pa | C | FAIL | {'20': False} | blind |
| thin_pa | He | FAIL | {'19': False} | blind |
| thin_pa | O | FAIL | {'21': False} | blind |
| thin_pv | C | FAIL | {'20': False} | blind |
| thin_pv | He | FAIL | {'19': False} | blind |
| thin_pv | O | FAIL | {'21': False} | blind |

CONS-5: PASS; stop flags: []; invalid controls: []

- case 19 THIN-PV reading B
- case 20 THIN-PV reading C
- case 21 THIN-PV reading C
