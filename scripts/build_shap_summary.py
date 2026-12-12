"""Aggregate held-out SHAP attribution by guest, feature and descriptor group."""

import argparse
from pathlib import Path

import pandas as pd

from prepare_model_data import DATA


def summarize(frame):
    shares, rankings = [], []
    for voc, selected in frame.groupby("VOC"):
        folds = [("all", selected), *selected.groupby("fold")]
        for fold, subset in folds:
            feature_means = (
                subset.assign(abs_shap=subset.signed_SHAP.abs())
                .groupby(["feature", "feature_group"], as_index=False).abs_shap.mean()
            )
            sums = feature_means.groupby("feature_group").abs_shap.sum()
            n_records = subset.canonical_mof_id.nunique()
            for group, weight in sums.items():
                shares.append(dict(VOC=voc, fold=fold, feature_group=group,
                                   mean_abs_SHAP=weight, group_fraction=weight / sums.sum(),
                                   n_samples=n_records))
            if fold == "all":
                order = feature_means.sort_values(["abs_shap", "feature"], ascending=[False, True])
                rankings.append(order.assign(VOC=voc, rank=range(1, len(order) + 1)))
    return pd.DataFrame(shares), pd.concat(rankings, ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DATA / "oof_shap_values.csv")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    shares, ranks = summarize(pd.read_csv(args.input))
    args.output.mkdir(parents=True, exist_ok=True)
    shares.to_csv(args.output / "shap_group_attribution.csv", index=False)
    ranks.to_csv(args.output / "shap_rankings.csv", index=False)


if __name__ == "__main__":
    main()
