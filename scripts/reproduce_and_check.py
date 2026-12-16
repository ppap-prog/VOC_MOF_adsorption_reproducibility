"""Verify predictions, SHAP attribution, ablation, bootstrap intervals and coordinate distances."""

import argparse
import os
import subprocess
import sys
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


def check_ablation(data, output):
    scripts = Path(__file__).resolve().parent
    folder = output / "ablation"
    subprocess.run([sys.executable, str(scripts / "ablation/reproduce_grouped_ablation.py"),
                    "--out", str(folder)], check=True)
    frame, sets, dictionary = load_analysis(data)
    groups = dictionary.loc[sets[PRIMARY], "group"]
    counts = [sum(groups != "chemistry"), sum(groups != "geometry"),
              len(sets["base"]), len(sets[PRIMARY]), len(sets["charge_augmented"])]
    require(counts == [17, 25, 28, 36, 49], "Descriptor definitions differ.")
    guests = ["hcho", "benzene", "toluene"]
    models = ["geometry_connectivity", "chemistry_connectivity", "base", PRIMARY, "charge_augmented"]
    scores = pd.read_csv(folder / "descriptor_representation_metrics.csv")
    pd.testing.assert_frame_equal(scores, pd.read_csv(
        data.parent / "figures/Figure4/Figure4b_descriptor_representation_metrics.csv"),
        atol=1e-8, rtol=1e-8)
    require(len(scores) == 15, "Expected five representations for each of three guests.")
    for row in scores.itertuples():
        require(row.n_features == counts[models.index(row.feature_set)]
                and row.n == [140, 130, 130][guests.index(row.VOC)], "Unexpected sample or feature count.")
    expected = [[-.205987, .598173, .652080], [.253403, .155135, .250305],
                [-.010490, .548657, .651117], [.177635, .547122, .658340],
                [.358859, .535559, .642798]]
    observed = scores.pivot(index="feature_set", columns="VOC", values="R2").loc[models, guests]
    np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-6)
    print("Figure 4b verified for all 15 model–guest combinations.")

    flags = frame[(frame.uptake_mol_kg >= 1) & (frame.uptake_mol_kg_err > .1 * frame.uptake_mol_kg)]
    status = pd.read_csv(data / "ablation/uncertainty_screen_record_status.csv")
    cols = KEY + ["uptake_mol_kg", "uptake_mol_kg_err"]
    pd.testing.assert_frame_equal(flags[cols].sort_values(KEY).reset_index(drop=True),
                                  status[cols].sort_values(KEY).reset_index(drop=True))
    np.testing.assert_allclose(status.relative_error, status.uptake_mol_kg_err / status.uptake_mol_kg)
    ids = frame.groupby("canonical_mof_id").VOC.nunique()
    members = set(ids[ids == 3].index)
    intervals = pd.read_csv(folder / "matched_ablation_bootstrap_intervals.csv")
    for cohort, size, blocks, file in [
            ("matched_128", 128, 102, "full_cohort_ablation_predictions.csv"),
            ("uncertainty_screen_117", 117, 94, "uncertainty_screen_predictions.csv")]:
        if size == 117:
            members -= set(flags.canonical_mof_id)
        predictions = pd.read_csv(folder / file)
        subset = predictions[predictions.cohort == cohort]
        require(set(subset.canonical_mof_id) == members and len(members) == size
                and subset.conservative_family_block.nunique() == blocks, "Cohort membership differs.")
        panel = intervals[(intervals.cohort == cohort) & intervals.VOC.isin(guests)]
        require(len(panel) == 18 and panel.n_blocks.eq(blocks).all(), "Bootstrap group mismatch.")
        pd.testing.assert_frame_equal(panel.reset_index(drop=True), pd.read_csv(
            data.parent / "figures/FigureS2" / f"FigureS2_{cohort}.csv"), rtol=1e-8, atol=1e-8)
        print(f"{cohort} verified with {blocks} family blocks and 20,000 paired resamples.")

    # Generate the publication tables from the newly fitted models and intervals.
    env = dict(os.environ, FIGURE_OUTPUT=str(output), ABLATION_DATA=str(folder))
    for number in ("S2", "5", "4"):
        subprocess.run([sys.executable, str(scripts / f"figures/make_figure{number}.py")],
                       env=env, check=True)
    tables = sorted((data.parent / "tables").glob("TableS9*.csv"))
    require(len(tables) == 3, "Table S9 needs three parts.")
    for f in tables:
        table = pd.read_csv(f)
        require(table.shape == (15 if f.name.startswith("TableS9A") else 3, 7), f.name)
        pd.testing.assert_frame_equal(table, pd.read_csv(output / f.name), rtol=1e-8, atol=1e-8)
    for relative in ("Figure4/Figure4c_sample_level_shap_group_shares.csv",
                     "Figure5/Figure5_local_environment_sources.csv", "Figure5/Figure5_local_distances.csv"):
        path = data.parent / "figures" / relative
        pd.testing.assert_frame_equal(pd.read_csv(path), pd.read_csv(output / path.name),
                                      rtol=1e-8, atol=1e-8)
    distances = pd.read_csv(output / "Figure5_local_environment_sources.csv")
    np.testing.assert_allclose(distances.calculated_distance_A,
                               [2.460171, 7.701524, 4.135352, 5.718473], rtol=0, atol=.02)
    print("Table S9, Figure S2, Figure 4c and optimized Figure 5 contacts verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    args = parser.parse_args()
    check_dataset(args.data)
    with TemporaryDirectory(prefix="voc-mof-reproduction-") as directory:
        output = Path(directory)
        run(args.data, output, PRIMARY, compute_shap=True)
        check_outputs(args.data, output)
        check_ablation(args.data.resolve(), output)
    print("Reproduction check passed.")


if __name__ == "__main__":
    main()
