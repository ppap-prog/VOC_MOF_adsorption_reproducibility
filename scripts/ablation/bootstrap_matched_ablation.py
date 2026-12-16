"""Resample the same conservative families across all guests and representations."""
from pathlib import Path
import numpy as np
import pandas as pd
V = ['hcho', 'benzene', 'toluene']
main = 'generalized_metal_chemistry'
allsets = [main, 'geometry_connectivity', 'chemistry_connectivity']
C = 'conservative_family_block'
n = 20000
saved = []
for (cohort, file) in [('matched_128', 'full_cohort_ablation_predictions.csv'), ('uncertainty_screen_117', 'uncertainty_screen_predictions.csv')]:
    p = pd.read_csv(file).query('cohort==@cohort')
    b = p[C].nunique()
    rng = np.random.default_rng(20261213)
    w = rng.multinomial(b, np.full(b, 1 / b), size=n)
    assert w.shape == (20000, b)
    w = np.vstack([np.ones(b, dtype=int), w])
    out = {}
    for g in V:
        for key in allsets:
            d = p[(p.VOC == g) & (p.feature_set == key)]
            stats = d.assign(total=1, ysq=d.y ** 2, sse=(d.y - d.yhat) ** 2).groupby(C, sort=True)[['total', 'y', 'ysq', 'sse']].sum()
            assert b == len(stats)
            (N, S, Q, RSS) = (w @ stats.values).T
            out[g, key] = 1 - RSS / (Q - S ** 2 / N)
        out[g, 'chemistry_removal_loss'] = out[g, main] - out[g, 'geometry_connectivity']
        out[g, 'geometry_removal_loss'] = out[g, main] - out[g, 'chemistry_connectivity']
        out[g, 'loss_contrast'] = out[g, 'chemistry_removal_loss'] - out[g, 'geometry_removal_loss']
    for g in ['benzene', 'toluene']:
        for key in [main, 'chemistry_removal_loss', 'geometry_removal_loss', 'loss_contrast']:
            out[g + ' minus hcho', key] = out[g, key] - out['hcho', key]
    for ((g, measure), val) in out.items():
        saved.append([cohort, b, g, measure, val[0], *np.quantile(val[1:], [0.025, 0.975])])
df = pd.DataFrame(saved, columns=['cohort', 'n_blocks', 'VOC', 'statistic', 'estimate', 'p025', 'p975'])
df.to_csv('matched_ablation_bootstrap_intervals.csv', index=False)
print(df.query("statistic in ['chemistry_removal_loss','geometry_removal_loss','loss_contrast']").round(4).to_string(index=False))
