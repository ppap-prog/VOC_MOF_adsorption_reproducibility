"""Reproduce grouped descriptor ablation and paired family-block bootstrap intervals."""
from pathlib import Path
import argparse
import os
import subprocess
import sys
import pandas as pd

SCRIPTS = Path(__file__).resolve().parent
ROOT = SCRIPTS.parents[1]
REF = ROOT / "data/modeling/ablation"
MAIN = "generalized_metal_chemistry"


def run(script, output):
    print(f"Running {script}", flush=True)
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONUTF8="1",
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    subprocess.run([sys.executable, "-u", str(SCRIPTS / script), str(ROOT)],
                   cwd=output, env=env, check=True)


def summarize(folder):
    metrics = pd.concat([pd.read_csv(folder / f) for f in
                         ("full_cohort_ablation_metrics.csv", "uncertainty_screen_metrics.csv")])
    metrics = metrics.set_index(["cohort", "VOC", "feature_set"])
    rows = []
    for cohort in ("full_cohort", "matched_128", "uncertainty_screen_117"):
        for voc in ("hcho", "benzene", "toluene"):
            s = metrics.loc[(cohort, voc, MAIN), :]
            r = float(s.R2)
            a = float(metrics.loc[(cohort, voc, "geometry_connectivity"), "R2"])
            b = float(metrics.loc[(cohort, voc, "chemistry_connectivity"), "R2"])
            rows.append([cohort, voc, int(s.n), r, a, b, r-a, r-b])
    df = pd.DataFrame(rows, columns=["cohort", "VOC", "n", "R2_full36",
                      "R2_no_chem17", "R2_no_geom25", "loss_chem", "loss_geom"])
    df.to_csv(folder / "grouped_ablation_summary.csv", index=False)
    print(df.round(4).to_string(index=False))
    labels = {"geometry_connectivity": "Geometry + connectivity",
              "chemistry_connectivity": "Chemistry + connectivity",
              "base": "Base", MAIN: "Base + metal",
              "charge_augmented": "Base + metal + charge"}
    rows = []
    for key, label in labels.items():
        for guest in ("hcho", "benzene", "toluene"):
            s = metrics.loc[("full_cohort", guest, key), :]
            rows.append([label, key, int(s.n_features), guest, int(s.n),
                         s.R2, s.MAE, s.rho])
    pd.DataFrame(rows, columns=["label", "feature_set", "n_features", "VOC",
                                "n", "R2", "MAE", "rho"]).to_csv(
        folder / "descriptor_representation_metrics.csv", index=False)


def compare(folder):
    for name in ("full_cohort_ablation_predictions", "uncertainty_screen_predictions", "full_cohort_ablation_metrics",
                 "uncertainty_screen_metrics", "matched_ablation_bootstrap_intervals", "descriptor_representation_metrics", "grouped_ablation_summary"):
        a, b = [pd.read_csv(p / (name + ".csv")) for p in (folder, REF)]
        pd.testing.assert_frame_equal(a, b, check_exact=False, atol=1e-8,
                                      rtol=1e-8, check_dtype=False)
        print("Verified:", name, len(a), "rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-reference", action="store_true",
                        help="Use the saved predictions and metrics, skipping training.")
    parser.add_argument("--out", type=Path, help="New output directory")
    args = parser.parse_args()
    output = args.out or Path("reproduced/ablation")
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    print("Output:", output, flush=True)
    if args.from_reference:
        import shutil
        for name in ("full_cohort_ablation_metrics", "uncertainty_screen_metrics", "full_cohort_ablation_predictions", "uncertainty_screen_predictions"):
            shutil.copyfile(REF / (name + ".csv"), output / (name + ".csv"))
    else:
        run("run_full_cohort_ablation.py", output)
        run("run_uncertainty_screen.py", output)
    run("bootstrap_matched_ablation.py", output)
    summarize(output)
    compare(output)


if __name__ == "__main__":
    main()
