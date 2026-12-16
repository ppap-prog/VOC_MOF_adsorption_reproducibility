"""Fit conservative family folds for the uncertainty-screen analyses."""
from pathlib import Path
import pandas as pd, numpy as np, json, sys, sklearn
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.metrics import r2_score
from scipy.stats import spearmanr
root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
r = root / 'data/modeling'
key = ['canonical_mof_id', 'VOC']
df = pd.read_csv(r / 'integrated_model_table.csv').merge(pd.read_csv(r / 'conservative_family_folds.csv'), on=key, validate='1:1').sort_values(key).reset_index(drop=True)
assert df.groupby('conservative_family_block').fold.nunique().max() == 1
feat = json.loads((r / 'feature_sets.json').read_text())
pred = pd.concat([pd.read_csv(r / 'descriptor_enrichment_oof_predictions.csv'), pd.read_csv(r / 'oof_predictions.csv')]).drop_duplicates(key + ['feature_set'])
dic = pd.read_csv(r / 'feature_dictionary.csv').set_index('feature')
common = df.groupby('canonical_mof_id').VOC.transform('nunique') == 3
summary = []
predlist = []
print(sklearn.__version__, len(df), common.sum())
bad = (df.uptake_mol_kg >= 1) & (df.uptake_mol_kg_err > 0.1 * df.uptake_mol_kg)
for (cohort, sub) in [('uncertainty_screen_117', df[common & ~df.canonical_mof_id.isin(df.canonical_mof_id[bad])]), ('uncertainty_screen_by_record', df[~bad])]:
    for (fset, lst) in list(feat.items()) + [('geometry_connectivity', [c for c in feat['generalized_metal_chemistry'] if dic.loc[c, 'group'] != 'chemistry']), ('chemistry_connectivity', [c for c in feat['generalized_metal_chemistry'] if dic.loc[c, 'group'] != 'geometry']), ('chemistry_only', [c for c in feat['generalized_metal_chemistry'] if dic.loc[c, 'group'] == 'chemistry'])]:
        for (v, x) in sub.groupby('VOC'):
            if fset in ['base', 'charge_augmented', 'chemistry_only'] or (cohort == 'uncertainty_screen_by_record' and fset != 'generalized_metal_chemistry'):
                continue
            y = x.uptake_mol_kg
            oof = pd.Series(index=x.index, dtype=float)
            for fold in range(1, 6):
                train = x.fold != fold
                a = x.loc[train, lst]
                b = x.loc[~train, lst]
                med = a.median()
                model = ExtraTreesRegressor(n_estimators=800, criterion='poisson', random_state=42, max_features=1.0, min_samples_leaf=1, bootstrap=False, n_jobs=1)
                oof.loc[~train] = model.fit(a.fillna(med), y[train]).predict(b.fillna(med))
            out = x[key + ['fold', 'conservative_family_block']].assign(y=y, yhat=oof, feature_set=fset, cohort=cohort)
            predlist.append(out)
            ref = out.merge(pred, on=key + ['feature_set', 'fold'])
            delta = (ref.yhat - ref.y_pred).abs().max() if len(ref) and cohort == 'full_cohort' else None
            result = [cohort, fset, len(lst), v, len(y), r2_score(y, oof), np.mean(abs(y - oof)), spearmanr(y, oof).statistic, delta]
            print(*result, flush=True)
            summary.append(result)
            pd.DataFrame(summary, columns=['cohort', 'feature_set', 'n_features', 'VOC', 'n', 'R2', 'MAE', 'rho', 'max_prediction_difference']).to_csv('uncertainty_screen_metrics.csv', index=False)
            pd.concat(predlist).to_csv('uncertainty_screen_predictions.csv', index=False)
