"""Assemble the analysis matrix from the released features, targets and folds."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data" / "modeling"
KEY = ["canonical_mof_id", "VOC"]


def load_analysis(data=DATA):
    table = pd.read_csv(data / "integrated_model_table.csv")
    folds = pd.read_csv(data / "conservative_family_folds.csv")
    sets = json.loads((data / "feature_sets.json").read_text())
    dictionary = pd.read_csv(data / "feature_dictionary.csv").set_index("feature")
    frame = table.merge(folds, on=KEY, how="outer", validate="one_to_one", indicator=True)
    if not frame["_merge"].eq("both").all():
        raise ValueError("Targets and folds have different framework–guest keys.")
    if not frame.groupby("conservative_family_block")["fold"].nunique().eq(1).all():
        raise ValueError("A family appears in more than one test fold.")
    if not np.isfinite(frame[sets["generalized_metal_chemistry"]].to_numpy()).all():
        raise ValueError("The primary feature matrix contains non-finite entries.")
    for ordered_features in sets.values():
        if not set(ordered_features).issubset(dictionary.index):
            raise ValueError("The feature dictionary and representation definitions disagree.")
    return frame.drop(columns="_merge").sort_values(KEY).reset_index(drop=True), sets, dictionary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, help="Optional path for the merged matrix.")
    args = parser.parse_args()
    frame, sets, _ = load_analysis(args.data)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(args.output, index=False)
    print(f"{len(frame)} records, {frame.canonical_mof_id.nunique()} MOFs")
    print({name: len(features) for name, features in sets.items()})


if __name__ == "__main__":
    main()
