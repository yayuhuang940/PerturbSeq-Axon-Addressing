#!/usr/bin/env python3
"""Build the fMOST source-group x projection-class x target-area prior from the 10-target workbook.

Corrected sheet mapping:
  sheet 5 = 5a_SCPN/PT   -> SCPN
  sheet 6 = 5b_CPN/IT    -> CPN_like
  sheet 7 = 5c_CThPN/CT  -> CThPN
(An earlier local script used sheets 6/7/8, which shifted every class label by one.)

Outputs: data/fmost/source_group_class_target_prior_long.csv and ..._top.csv
"""
import argparse, collections, csv, os
import openpyxl

GROUPS = {
    'Frontal_ORB_Insula': ['ACAd','ACAv','AId','AIp','AIv','FRP','ILA','MOs','ORBl','ORBm','ORBvl','PL','GU'],
    'SSp_SSs': ['SSp-bfd','SSp-ll','SSp-m','SSp-n','SSp-tr','SSp-ul','SSp-un','SSs'],
    'VIS': ['VISa','VISal','VISam','VISl','VISli','VISp','VISpl','VISpm','VISpor','VISrl'],
    'AUD': ['AUDd','AUDp','AUDpo','AUDv'],
    'MOp': ['MOp'],
    'Assoc_Limbic': ['ECT','PERI','RSPagl','RSPd','RSPv','TEa','VISC'],
}
# fMOST reports CP-I/CP-C (and AId-I/AId-C) identically because the fMOST data have no side labels.
FAMILY = {'ACB-I':'ACB-I','BLA-I':'BLA-I','ECT-I':'ECT-I','RSP-I':'RSP-I','VTA-I':'VTA-I','LHA-I':'LHA-I','CP-I':'CP','CP-C':'CP','AId-I':'AId','AId-C':'AId'}
EQUIV = {'CP':'CP-I;CP-C (fMOST merged)','AId':'AId-I;AId-C (fMOST merged)'}
TARGETS = ['ACB-I','BLA-I','ECT-I','RSP-I','VTA-I','LHA-I','CP-I','AId-I']

def build(workbook, outdir):
    os.makedirs(outdir, exist_ok=True)
    wb = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    long, top = [], []
    for si, cls in [(5, 'SCPN'), (6, 'CPN_like'), (7, 'CThPN')]:
        ws = wb.worksheets[si]
        rows = list(ws.iter_rows(values_only=True))
        # locate by the first target row instead of the (localized) header label
        first_data = next(i for i, r in enumerate(rows) if r and r[0] and str(r[0]).strip() == 'ACB-I')
        hi = first_data - 1
        hdr = [str(x) for x in rows[hi][2:]]
        tdata = {}
        for r in rows[hi + 1:]:
            if r and r[0] and str(r[0]) in TARGETS:
                tdata[str(r[0])] = {hdr[j]: (r[2 + j] or 0) for j in range(len(hdr))}
        assert set(TARGETS).issubset(tdata), (si, cls, sorted(tdata))
        for g, areas in GROUPS.items():
            fam_counts = collections.Counter()
            for t in TARGETS:
                fam = FAMILY[t]
                fam_counts[fam] += sum(tdata[t].get(a, 0) or 0 for a in areas)
            total = sum(fam_counts.values())
            for rank, (fam, n) in enumerate(sorted(fam_counts.items(), key=lambda kv: (-kv[1], kv[0])), 1):
                long.append({'source_group': g, 'class_coarse': cls, 'target_area': fam, 'fMOST_n': int(n),
                             'weight_of_10target_count': round(n / total, 6) if total else 0, 'rank': rank,
                             'spider_targets_equivalent': EQUIV.get(fam, fam)})
            order = sorted(fam_counts.items(), key=lambda kv: (-kv[1], kv[0]))
            top.append({'source_group': g, 'class_coarse': cls, 'n_target_count_total': total,
                        'target_prior_top1': order[0][0], 'target_prior_top3': ';'.join(k for k, v in order[:3]),
                        'target_prior_weight_top1': round(order[0][1] / total, 6) if total else 0,
                        'target_prior_all': ';'.join(f'{k}:{v/total:.3f}' for k, v in order) if total else ''})
    with open(os.path.join(outdir, 'source_group_class_target_prior_long.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(long[0].keys())); w.writeheader(); w.writerows(long)
    with open(os.path.join(outdir, 'source_group_class_target_prior_top.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(top[0].keys())); w.writeheader(); w.writerows(top)
    wb.close()
    print(f'wrote {len(long)} long rows, {len(top)} top rows -> {outdir}')

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--workbook', default=r'F:\2.实验结果\1.Perturb Gene Screening\Develop 3 cortex\10靶点×源皮层×细胞类群×发育类群_矩阵_SCPN.xlsx')
    ap.add_argument('--outdir', default=os.path.join(os.path.dirname(__file__), '..', '..', 'data', 'fmost'))
    a = ap.parse_args(); build(a.workbook, os.path.abspath(a.outdir))
