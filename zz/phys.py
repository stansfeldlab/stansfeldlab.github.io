import json,collections,re
R=[json.loads(l) for l in open('art/physiological-assignments.jsonl') if l.strip()]
C=collections.defaultdict(collections.Counter); org=collections.defaultdict(collections.Counter)
for r in R:
    if r['preset'] or r.get('draft_preset'): continue
    ev=[e for e in r['evidence'] if 'reason' in e]
    if not ev: C['no evidence'][r['reason']]+=1; continue
    lin={x for e in ev for x in e.get('lineage') or []}
    k='Archaea' if 'Archaea' in lin else 'Viruses' if 'Viruses' in lin else 'Bacteria' if 'Bacteria' in lin and 'Eukaryota' not in lin else 'Metazoa' if 'Metazoa' in lin else 'other Eukaryota' if 'Eukaryota' in lin else '?'
    ls={re.sub(r'\s+',' ',l) for e in ev for l in e.get('locations') or [] if 'membrane' in l.lower()} or {'(none)'}
    for l in ls: C[k][l]+=1
    C[k]['TOTAL']+=1
    for o in {(e.get('organism') or '?').split(' (')[0] for e in ev}: org[k][o]+=1
    if any('thylakoid' in l.lower() for l in ls): org['thylakoid '+k][sorted((e.get('organism') or '?').split(' (')[0] for e in ev)[0]]+=1
for k in C: print('RR',k,C[k].most_common(26))
for k in org: print('RR org',k,org[k].most_common(22))
