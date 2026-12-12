"""Fit guest-specific ExtraTrees models on the supplied conservative folds."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.metrics import mean_absolute_error, r2_score, root_mean_squared_error

from compute_oof_shap import attribute_held_out
from prepare_model_data import DATA, KEY, load_analysis

PARAMETERS = dict(
    n_estimators=800, criterion="poisson", random_state=42,
    max_features=1.0, min_samples_leaf=1, bootstrap=False, n_jobs=-1,
)
TARGET = "uptake_mol_kg"
GROUP = "conservative_family_block"
CONDITIONAL_CHARGE = {
    "mean_O_charge": "has_O_atoms", "std_O_charge": "has_O_atoms",
    "mean_N_charge": "has_N_atoms", "std_N_charge": "has_N_atoms",
}


def matrices(train, test, features):
    x_train, x_test = train[features].copy(), test[features].copy()
    for feature, present in CONDITIONAL_CHARGE.items():
        if feature not in features:
            continue
        if not all(frame[feature].isna().eq(frame[present].eq(0)).all()
                   for frame in (train, test)):
            raise ValueError(f"Unexpected missingness for {feature}")
        median = x_train[feature].median()
        x_train[feature] = x_train[feature].fillna(median)
        x_test[feature] = x_test[feature].fillna(median)
    if not all(np.isfinite(matrix.to_numpy()).all() for matrix in (x_train, x_test)):
        raise ValueError("Non-finite entries in a training or test matrix.")
    return x_train, x_test


def run(data, output, representation, compute_shap):
    frame, sets, dictionary = load_analysis(data)
    features = sets[representation]
    groups = dictionary.loc[features, "group"].to_numpy()
    predictions, attribution, metrics = [], [], []
    for voc, cohort in frame.groupby("VOC", sort=True):
        for fold in range(1, 6):
            test = cohort[cohort.fold.eq(fold)]
            train = cohort[cohort.fold.ne(fold)]
            assert set(test[GROUP]).isdisjoint(train[GROUP])
            x_train, x_test = matrices(train, test, features)
            estimator = ExtraTreesRegressor(**PARAMETERS).fit(x_train, train[TARGET])
            y_pred = estimator.predict(x_test)
            keys = test[KEY + [GROUP, "fold", TARGET]].rename(
                columns={GROUP: "family_block_conservative", TARGET: "y_true"}
            ).reset_index(drop=True)
            predictions.append(keys.assign(
                feature_set=representation, y_pred=y_pred, residual=keys.y_true - y_pred
            ))
            if compute_shap:
                phi, base = attribute_held_out(estimator, x_test)
                np.testing.assert_allclose(base + phi.sum(axis=1), y_pred, atol=1e-8, rtol=0)
                long = keys.loc[keys.index.repeat(len(features))].reset_index(drop=True)
                attribution.append(long.assign(
                    feature=np.tile(features, len(test)), feature_group=np.tile(groups, len(test)),
                    feature_value_used=x_test.to_numpy().ravel(), signed_SHAP=phi.ravel(),
                    base_value=np.repeat(base, len(features)),
                ))
        all_oof = pd.concat(predictions[-5:], ignore_index=True)
        y, yp = all_oof.y_true, all_oof.y_pred
        metrics.append(dict(
            VOC=voc, n_samples=len(y), R2=r2_score(y, yp),
            MAE=mean_absolute_error(y, yp), RMSE=root_mean_squared_error(y, yp),
            Spearman=spearmanr(y, yp).statistic,
        ))
    output.mkdir(parents=True, exist_ok=True)
    pd.concat(predictions, ignore_index=True).sort_values(KEY).to_csv(
        output / "oof_predictions.csv", index=False
    )
    if compute_shap:
        pd.concat(attribution, ignore_index=True).to_csv(output / "oof_shap_values.csv", index=False)
    pd.DataFrame(metrics).to_csv(output / "model_metrics.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--representation", default="generalized_metal_chemistry",
                        choices=["base", "generalized_metal_chemistry", "charge_augmented"])
    parser.add_argument("--with-shap", action="store_true", help="Save held-out Tree SHAP values.")
    args = parser.parse_args()
    run(args.data, args.output, args.representation, args.with_shap)


if __name__ == "__main__":
    main()
