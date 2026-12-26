"""Combine diagnostic and donor results and summarize the exploratory contrasts."""
import numpy as np
import pandas as pd
from rebuild import OUT, ROUTES, check, confirm

TABLES = OUT.parent / 'tables'


def read(name):
    return pd.read_csv(OUT / name, sep='\t', keep_default_na=False, na_values=[''])


def write(name, frame):
    frame.to_csv(TABLES / (name + '.tsv'), sep='\t', index=False)


def donors():
    retina = read('retina_support.tsv')
    ref = OUT.parent / 'reference/source_link.tsv'
    confirm([ref])
    linked = retina.merge(pd.read_csv(ref, sep='\t'), left_on='donor', right_on='donor_id', validate='1:1')
    check(len(linked) == len(retina) == 17 and linked.source_retina.is_unique
          and (linked.source_age == linked.age).all()
          and (linked.source_sex == linked.reported_sex).all()
          and (linked.source_cells_post_QC == linked.cell_or_nucleus_count).all(), 'source linkage')
    e = retina[retina.eligible & retina.condition.isin(['Healthy', 'wAMD'])].sort_values(['condition', 'donor'])
    design = pd.DataFrame({'donor_id': e.donor, 'Intercept': 1,
                           'Disease (wAMD)': e.condition.eq('wAMD').astype(int),
                           'Reported sex (female)': e.reported_sex.eq('F').astype(int)})
    x = design.iloc[:, 1:].values
    check(np.linalg.matrix_rank(x) == 2 and np.array_equal(x[:, 1], x[:, 2]), 'retinal design')
    write('retinal_design', design)
    write('retinal_strata', pd.crosstab(e.condition, e.reported_sex).reindex(columns=['M', 'F'], fill_value=0)
          .rename(columns={'M':'Male','F':'Female'}).rename_axis('group').reset_index())
    ch = read('choroid_support.tsv')
    eligible = ch[ch.condition.isin(['control', 'nAMD']) & ch.eligible]
    write('eligible_donors', pd.crosstab(eligible.route, eligible.condition).loc[ROUTES].reset_index())
    return ch


def models():
    fits, hits, den = [], [], []
    for route in ['retina', *ROUTES]:
        for plan in read('fits/' + route + '_plan.tsv').itertuples():
            row = [route, plan.threshold, plan.n_ref, plan.n_case]
            if plan.fit.startswith('not_fitted'):
                fits.append(row + [None]*5 + [plan.fit, plan.donors])
                continue
            f = read('fits/' + plan.fit + '.tsv.gz')
            sig = f[f.padj < .05]
            counts = [len(f), f.pvalue.count(), f.padj.count(), len(sig)]
            fits.append(row + counts + ['; '.join(sig.feature), plan.fit, plan.donors])
            if plan.threshold != 20:
                continue
            n = read('nuclear_diagnostic.tsv.gz' if route == 'retina' else route + '_diagnostic_all.tsv.gz')
            joint = n.merge(f, on='feature', validate='1:1', how='left', indicator='match')
            check(sum(joint.match == 'both') == len(f), 'missing feature')
            joint.to_csv(TABLES / f'features_{route}.tsv.gz', sep='\t', index=False,
                         compression={'method':'gzip','mtime':0})
            den.append([route, len(n), sum(n.q < .05), *counts])
            if route != 'retina':
                for v in sig.itertuples():
                    hits.append([route, v.feature, v.log2FoldChange, v.lfcSE, v.pvalue, v.padj, plan.n_ref, plan.n_case])
    write('thresholds', pd.DataFrame(fits, columns='route minimum control case prefiltered finite_P finite_adjusted_P discoveries features model donors'.split()))
    write('families', pd.DataFrame(den, columns='comparison diagnostic_features diagnostic_q_below_05 donor_prefilter donor_P donor_adjusted_P donor_q_below_05'.split()))
    coefs = pd.DataFrame(hits, columns='route gene estimate SE P FDR nControl nAMD'.split())
    write('primary', coefs)
    matched = read('choriocapillaris_diagnostic_selected.tsv.gz')
    matched.to_csv(TABLES / 'capillary_same_donors.tsv.gz', sep='\t', index=False)
    combined = pd.concat([read('choriocapillaris_diagnostic_all.tsv.gz').assign(scope='All control and case cells'),
                          matched.assign(scope='Eligible donors only')])
    write('capillary_comparison', combined.groupby('scope').agg(case_cells=('n_case','first'),
          control_cells=('n_ref','first'), features=('q','size'), signals=('q', lambda v: sum(v < .05))).reset_index())
    return coefs


def omissions(ch, coefs):
    raw = read('choroid_counts.tsv.gz').set_index('feature')
    contrasts = read('omission_targets.tsv')
    support, summary = [], []
    for v in coefs.itertuples():
        for unit in ch[(ch.route == v.route) & ch.eligible].itertuples():
            total = int(raw[unit.unit].sum())
            count = int(raw.at[v.gene, unit.unit])
            support.append([v.route,v.gene,unit.donor,unit.condition,unit.cells,count,total,np.log2(1+1e6*count/total)])
        t = contrasts[contrasts.gene.eq(v.gene)]
        delta = t.effect_log2CPM_difference
        drop = delta[t.dropped_donor != 'none']
        one = delta[t.n_case_donors == 1]
        summary.append([v.gene,v.route,drop.min(),delta[t.dropped_donor == 'none'].item(),drop.max(),one.min(),one.max()])
    write('donor_counts', pd.DataFrame(support, columns='route gene donor group cells gene_count library_total log2_CPM_plus_1'.split()))
    write('omission_ranges', pd.DataFrame(summary, columns='gene route min_lodo full_effect max_lodo case_endpoint_low case_endpoint_high'.split()))


if __name__ == '__main__':
    TABLES.mkdir(exist_ok=True)
    omissions(donors(), models())
