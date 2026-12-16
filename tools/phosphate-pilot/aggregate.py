#!/usr/bin/env python3
"""Pool the per-entry phosphate pilot results (eval.json files) into a markdown summary and a JSON file.

Usage: aggregate.py SUMMARY.json eval.json [eval.json ...]   (markdown on stdout)
"""
import json
import statistics as st
import sys

SCORES = ('memprod', 'deformed', 'flat')


def med(v):
    v = [x for x in v if x is not None]
    return round(st.median(v), 3) if v else None


def main(out, *paths):
    runs = [json.load(open(p)) for p in paths if not p.endswith('sites.json')]
    sites = [json.load(open(p)) for p in paths if p.endswith('sites.json')]
    ok = [r for r in runs if 'residues' in r]
    print('### Phosphate pilot: MemPrO/MemPrOD against MemProtMD simulations\n')
    print(f'{len(runs)} entries evaluated, {len(ok)} with residues matching the simulation.\n')
    print('**Residues touching a phosphate** (fraction of frames ≥ 0.5): median over entries\n')
    print('| Score | Spearman | AUROC | Precision at k | Best AUROC in |')
    print('|---|---|---|---|---|')
    best = {s: 0 for s in SCORES}
    for r in ok:
        aucs = {s: r['residues'][s]['auroc'] for s in SCORES if r['residues'][s]['auroc'] is not None}
        if aucs:
            best[max(aucs, key=aucs.get)] += 1
    summary = {'entries': len(runs), 'matched': len(ok), 'residues': {}, 'heights': {}}
    for s in SCORES:
        row = {k: med([r['residues'][s][k] for r in ok]) for k in ('spearman', 'auroc', 'precision_at_k')}
        row['best_in'] = best[s]
        summary['residues'][s] = row
        print(f"| {s} | {row['spearman']} | {row['auroc']} | {row['precision_at_k']} | {row['best_in']} entries |")

    h = [r['heights'] for r in runs if r.get('heights', {}).get('frames')]
    print('\n**Heights of simulated phosphates within 10 Å of the protein** (RMSE, Å): median over entries\n')
    print('| | Deformed (MemPrOD) | Flat | Entries where deformed is closer |')
    print('|---|---|---|---|')
    for kind, label in (('abs', 'Absolute'), ('rel', 'Relative to each leaflet\'s far field')):
        d = [x[kind + '_deformed'] for x in h if x[kind + '_deformed'] is not None]
        f = [x[kind + '_flat'] for x in h if x[kind + '_flat'] is not None]
        wins = sum(1 for x in h if x[kind + '_deformed'] is not None and x[kind + '_deformed'] < x[kind + '_flat'])
        summary['heights'][kind] = {'deformed': med(d), 'flat': med(f), 'deformed_closer': wins, 'entries': len(d)}
        print(f'| {label} | {med(d)} | {med(f)} | {wins} of {len(d)} |')
    tilt = [t for x in h for t in x['tilt_deg']]
    far = [abs(e) for x in h for e in x['far_field_error']]
    summary['heights'].update({'median_tilt_deg': med(tilt), 'median_far_field_error': med(far),
                               'annular_phosphates': sum(x['n_annular'] for x in h)})
    print(f'\nSimulated bilayer against MemPrO\'s plane: median tilt {med(tilt)}°, median far-field height error '
          f'{med(far)} Å ({len(h)} entries, {summary["heights"]["annular_phosphates"]} annular phosphates).\n')

    st_ok = [x for x in sites if x.get('total', {}).get('annular_phosphates')]
    if st_ok:
        rec = [x['total']['recall'] for x in st_ok]
        rnd = [x['total']['random_recall'] for x in st_ok]
        better = sum(a > b for a, b in zip(rec, rnd))
        sig = sum(1 for x in st_ok for v in x['leaflets'].values() if v.get('p_random_ge') is not None and v['p_random_ge'] < 0.05)
        nleaf = sum(1 for x in st_ok for v in x['leaflets'].values() if v.get('p_random_ge') is not None)
        n_sites = sum(x['total']['sites'] for x in st_ok)
        n_ann = sum(x['total']['annular_phosphates'] for x in st_ok)
        pooled = sum(x['total']['recall'] * x['total']['annular_phosphates'] for x in st_ok) / n_ann
        pooled_r = sum(x['total']['random_recall'] * x['total']['annular_phosphates'] for x in st_ok) / n_ann
        summary['sites'] = {'entries': len(st_ok), 'median_recall': med(rec), 'median_random_recall': med(rnd),
                            'pooled_recall': round(pooled, 3), 'pooled_random_recall': round(pooled_r, 3),
                            'entries_better_than_random': better, 'leaflets_p_lt_0.05': sig, 'leaflets': nleaf}
        print('**Residue-based phosphate sites** (simulated phosphates 4–12 Å from the protein within 4 Å of a '
              'predicted site)\n')
        print('| | Predicted sites | Random sites (same number and packing) |')
        print('|---|---|---|')
        print(f'| Median recall over entries | {med(rec)} | {med(rnd)} |')
        print(f'| Pooled recall ({n_ann} phosphates, {n_sites} sites) | {round(pooled, 3)} | {round(pooled_r, 3)} |')
        print(f'\nBetter than random in {better} of {len(st_ok)} entries; {sig} of {nleaf} leaflets at p < 0.05 '
              f'against 200 random draws.\n')
    by_site = {x['id']: x for x in sites}
    print('| ID | Residues | Contacts | AUROC MemPrOD / deformed / flat | Height RMSE deformed / flat (Å) | Site recall / random | Problems |')
    print('|---|---|---|---|---|---|---|')
    for r in sorted(runs, key=lambda r: r['id']):
        res, hh = r.get('residues'), r.get('heights', {})
        auc = ' / '.join(str(res[s]['auroc']) for s in SCORES) if res else '–'
        ht = f"{hh.get('abs_deformed')} / {hh.get('abs_flat')}" if hh.get('frames') else '–'
        t = by_site.get(r['id'], {}).get('total', {})
        sr = f"{t['recall']} / {t['random_recall']}" if t.get('annular_phosphates') else '–'
        print(f"| {r['id'].upper()} | {res['residues'] if res else '–'} | {res['contacts'] if res else '–'} | {auc} | {ht} | {sr} | "
              f"{'; '.join(r.get('problems', []))[:120] or '–'} |")
    json.dump(summary, open(out, 'w'), indent=1)


if __name__ == '__main__':
    main(sys.argv[1], *sys.argv[2:])
