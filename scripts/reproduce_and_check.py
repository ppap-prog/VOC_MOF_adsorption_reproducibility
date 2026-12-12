"""Reproduce the primary predictions and Tree SHAP values and compare them to the release."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from build_shap_summary import summarize
from prepare_model_data import DATA, KEY, load_analysis
from run_family_blocked_models import run

PRIMARY = "generalized_metal_chemistry"
PUBLISHED_SHARES = {("hcho", "chemistry"): 69.2, ("benzene", "geometry"): 74.7,
                    ("toluene", "geometry"): 76.5}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_dataset(data):
    frame, sets, _ = load_analysis(data)
    require(len(frame) == 400, "Expected 400 model records.")
    require(frame.canonical_mof_id.nunique() == 141, "Expected 141 MOFs.")
    triplets = frame.groupby("canonical_mof_id").VOC.agg(set)
    require(sum(guests == {"hcho", "benzene", "toluene"} for guests in triplets) == 128,
            "Expected 128 complete triplets.")
    require(frame.conservative_family_block.nunique() == 113, "Expected 113 family blocks.")
    require(set(frame.fold) == set(range(1, 6)), "Expected five held-out folds.")
    require(len(sets[PRIMARY]) == 36, "Expected 36 primary features.")
    print("Model data verified: 400 records, 141 MOFs, 128 complete triplets, 113 blocks.")


def paired_tables(reference, reproduced, key, expected_rows):
    def ordered(path):
        return pd.read_csv(path, float_precision="round_trip").set_index(
            key, verify_integrity=True
        ).sort_index()

    original, actual = ordered(reference), ordered(reproduced)
    require(len(original) == len(actual) == expected_rows and original.index.equals(actual.index),
            f"Expected {expected_rows} matching keys in {reference.name}.")
    return original, actual


def compare_column(original, actual, column):
    a = original[column].to_numpy()
    b = actual[column].to_numpy()
    require(np.isfinite(a).all() and np.isfinite(b).all(), f"Non-finite values in {column}.")
    return float(np.max(np.abs(a - b)))


def check_shares(data, actual):
    original = pd.read_csv(data / "shap_group_attribution.csv", dtype={"fold": str})
    actual = actual.assign(fold=actual.fold.astype(str))
    keys = ["VOC", "fold", "feature_group"]
    original = original.set_index(keys, verify_integrity=True).sort_index()
    actual = actual.set_index(keys, verify_integrity=True).sort_index()
    require(original.index.equals(actual.index), "SHAP group attribution keys differ.")
    require(compare_column(original, actual, "group_fraction") <= 1e-10,
            "SHAP group attribution differs from the release.")
    for (guest, group), expected in PUBLISHED_SHARES.items():
        percentage = round(100 * actual.loc[(guest, "all", group), "group_fraction"], 1)
        require(percentage == expected, f"{guest} {group} differs from {expected:.1f}%.")
        print(f"{guest.upper() if guest == 'hcho' else guest} {group}: {percentage:.1f}%")


def check_outputs(data, output):
    pred = "oof_predictions.csv"
    shap = "oof_shap_values.csv"
    original, prediction = paired_tables(data / pred, output / pred, KEY, 400)
    for field in ("fold", "family_block_conservative", "feature_set"):
        require(original[field].equals(prediction[field]), f"Prediction {field} differs.")
    max_prediction = compare_column(original, prediction, "y_pred")
    original, actual = paired_tables(data / shap, output / shap, KEY + ["feature"], 14400)
    for field in ("fold", "family_block_conservative", "feature_group"):
        require(original[field].equals(actual[field]), f"SHAP {field} differs.")
    max_shap = compare_column(original, actual, "signed_SHAP")
    max_base = compare_column(original, actual, "base_value")
    offsets = actual.groupby(level=KEY).base_value
    require(offsets.nunique().eq(1).all(), "SHAP base values vary within the same record.")
    reconstructed = offsets.first() + actual.groupby(level=KEY).signed_SHAP.sum()
    max_reconstruction = float((reconstructed - prediction.y_pred).abs().max())
    margins = (
        ("Prediction difference", max_prediction, 1e-12),
        ("SHAP difference", max_shap, 1e-10),
        ("Base-value difference", max_base, 1e-10),
        ("SHAP reconstruction error", max_reconstruction, 1e-8),
    )
    for label, error, ceiling in margins:
        print(f"{label}: {error:.16g} (limit {ceiling:.0e})")
    for label, error, ceiling in margins:
        require(error <= ceiling, f"{label} exceeded its tolerance.")
    shares, _ = summarize(actual.reset_index())
    check_shares(data, shares)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    check_dataset(args.data)
    with TemporaryDirectory(prefix="voc-mof-reproduction-") as directory:
        output = Path(directory)
        run(args.data, output, PRIMARY, compute_shap=True)
        check_outputs(args.data, output)
    print("Reproduction check passed.")


if __name__ == "__main__":
    main()
