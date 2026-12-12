"""Draw standalone data panels from the released figure source tables."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data" / "figures"
GUESTS = {"hcho": "HCHO", "benzene": "Benzene", "toluene": "Toluene"}
GUEST_COLORS = dict(hcho="#C57F89", benzene="#719FAF", toluene="#6B9F94")
GROUP_COLORS = dict(geometry="#94ABBD", chemistry="#D8A7B3", connectivity="#D4D9DA")
CATEGORY = {"aromatic-VOC-selective": "#719FAF", "HCHO-selective": "#C57F89",
            "mixed": "#A69AB7", "low-uptake": "#A8AAAA"}
ACCESS = {"small_and_large_accessible": "o", "isolated_large_probe_pocket": "^",
          "small_accessible_large_restricted": "s"}
UPTAKE = "Uptake (mmol g⁻¹)"


def data(number):
    return pd.read_csv(DATA / f"Figure{number}_source_data.csv", keep_default_na=False)


def figure2():
    table = data(2)
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(10, 6), layout="constrained")
    for (guest, heading), ax in zip(GUESTS.items(), axes):
        field = f"{'HCHO' if guest == 'hcho' else guest}_uptake_100Pa_mmol_g"
        for y, row in table.iterrows():
            ax.scatter(row[field], y, c=CATEGORY[row.mechanism_class],
                       marker=ACCESS.get(row.accessibility_class, "D"), s=21)
        ax.set_title(heading)
        ax.set_xscale("symlog", linthresh=table.Figure2B_linthresh_mmol_g.iloc[0])
        ax.set_xlabel(UPTAKE)
    axes[0].set_yticks(range(len(table)), table.mof_id)
    axes[0].invert_yaxis()
    return fig


def landscape(expanded=False):
    table = data("S1" if expanded else 3)
    fig, ax = plt.subplots(figsize=(7.2, 5.6), layout="constrained")
    kwargs = (("HCHO_uptake_mmol_g", "mean_aromatic_uptake_mmol_g", "preference_category")
              if expanded else ("HCHO_uptake", "aromatic_average_uptake", "mechanism_class"))
    x, y, category = kwargs
    threshold = 1.2234e-6 if expanded else table.symlog_linthresh_mmol_g.iloc[0]
    max_y = max(table[x].max(), table[y].max()) * 1.22
    guides = np.geomspace(threshold / 100, max_y, 240)
    ax.plot(guides, guides * 5, ls="--", color="#9b9b9b", lw=0.8)
    ax.plot(guides, guides / 5, ls=":", color="#9b9b9b", lw=0.8)
    for name, color in CATEGORY.items():
        selected = table[table[category].eq(name)]
        if expanded:
            ax.scatter(selected[x], selected[y], c=color, s=25, alpha=0.74, label=name)
        else:
            for i, (geometry, subgroup) in enumerate(selected.groupby("accessibility_class")):
                ax.scatter(subgroup[x], subgroup[y], c=color, s=33,
                           marker=ACCESS.get(geometry, "D"), label=name if i == 0 else None)
    if not expanded:
        for row in table[table.representative_label_clean.eq(True)].itertuples():
            ax.annotate(row.mof_id.upper(), (row.HCHO_uptake, row.aromatic_average_uptake),
                        xytext=(4, 4), textcoords="offset points", fontsize=8)
    ax.set(xscale="symlog", yscale="symlog", xlim=(-threshold / 3, max_y),
           ylim=(-threshold / 3, max_y), xlabel="HCHO uptake (mmol g⁻¹)",
           ylabel="Mean aromatic uptake (mmol g⁻¹)")
    ax.set_xscale("symlog", linthresh=threshold)
    ax.set_yscale("symlog", linthresh=threshold)
    ax.legend(frameon=False, fontsize=8, loc="best")
    return fig


def figure4():
    def read(name):
        return pd.read_csv(DATA / "Figure4_source_data" / f"Figure4_{name}.csv")
    predictions = read("predictions")
    metrics = read("nested_metrics")
    attributions = read("shap_group_attribution")
    selected = read("selected_features")
    fig = plt.figure(figsize=(15, 10), layout="constrained")
    grid = fig.add_gridspec(3, 6, height_ratios=(1.15, 0.85, 1.2))
    for i, (guest, heading) in enumerate(GUESTS.items()):
        ax = fig.add_subplot(grid[0, 2*i:2*i+2])
        cohort = predictions[predictions.VOC.eq(guest)]
        held = cohort[cohort.record_type.eq("held_out_point")]
        guide = cohort[cohort.record_type.eq("equality_guide")].iloc[0]
        label = cohort[cohort.record_type.eq("metric_annotation")].display_text.iloc[0]
        ax.plot([guide.x_min, guide.x_max], [guide.y_min, guide.y_max], ls="--", color="gray")
        ax.scatter(held.x, held.y, s=18, color=GUEST_COLORS[guest], alpha=0.78)
        ax.text(0.05, 0.95, label.replace(r"\n", "\n"), va="top", transform=ax.transAxes)
        ax.set(xlabel="GCMC uptake (mmol g⁻¹)", ylabel="OOF uptake (mmol g⁻¹)", title=heading)
        rank_ax = fig.add_subplot(grid[2, 2*i:2*i+2])
        feature = selected[selected.VOC.eq(guest)].sort_values("rank_display", ascending=False)
        rank_ax.barh(feature.display_text, feature.mean_abs_shap,
                     color=feature.feature_group.map(GROUP_COLORS))
        rank_ax.set(title=heading, xlabel="Mean |OOF-SHAP| (mmol g⁻¹)")
        rank_ax.tick_params(axis="y", labelsize=8)
    ax = fig.add_subplot(grid[1, :3])
    for guest, sample in metrics.groupby("VOC"):
        ax.plot(sample.descriptor_level, sample.R2, "o-", label=GUESTS[guest],
                color=GUEST_COLORS[guest])
    ax.set_xticks(["A", "B", "C"], ["Base", "+ Metal chemistry", "+ Charge statistics"])
    ax.set_ylabel("OOF R²")
    ax.legend(frameon=False, fontsize=8)
    ax = fig.add_subplot(grid[1, 3:])
    left = np.zeros(3)
    for group, color in GROUP_COLORS.items():
        vals = attributions[attributions.feature_group.eq(group)].set_index("VOC")
        share = vals.loc[list(GUESTS), "group_fraction"].to_numpy()
        ax.barh(list(GUESTS.values()), share, left=left, color=color, label=group.capitalize())
        left += share
    ax.set_xlabel("Share of mean |OOF-SHAP|")
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    return fig


def figure5():
    table = data(5)
    fig, axes = plt.subplots(1, 3, figsize=(11, 4), layout="constrained")
    for ax, material in zip(axes, ("DITJOH", "EBIZUN")):
        rows = table[table.MOF.eq(material) & table.record_type.eq("Eads")]
        ax.bar(rows.VOC, rows.value, color=rows.VOC.str.lower().map(GUEST_COLORS))
        ax.set(title=material, ylabel="Adsorption energy (eV)")
    bader = table[table.record_type.eq("adsorbate_net_Bader_charge")]
    axes[2].bar(bader.VOC, bader.value, color=bader.VOC.str.lower().map(GUEST_COLORS))
    axes[2].set(title="DITJOH", ylabel="Net adsorbate Bader charge (e)")
    return fig


def figure6():
    table = data(6)
    fig, axes = plt.subplots(1, 2, figsize=(9, 3), layout="constrained")
    for ax, guest in zip(axes, ("benzene", "toluene")):
        selected = table[table.VOC.eq(guest)]
        for i, row in enumerate(selected.itertuples()):
            ax.plot([row.OOF_prediction, row.reported_experiment], [i, i], color="#888888")
            ax.scatter(row.OOF_prediction, i, label="OOF prediction" if i == 0 else None,
                       color=GUEST_COLORS[guest], marker="o")
            ax.scatter(row.reported_experiment, i, label="Reported experiment" if i == 0 else None,
                       color="#414141", marker="D")
        ax.set_yticks(range(len(selected)), selected.MOF)
        ax.set(title=GUESTS[guest], xlabel=UPTAKE)
    axes[0].legend(frameon=False, fontsize=8)
    return fig


def main():
    plots = {"2": figure2, "3": landscape, "4": figure4, "5": figure5,
             "6": figure6, "S1": lambda: landscape(expanded=True)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figure", choices=plots)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    plots[args.figure]().savefig(args.output, dpi=300)


if __name__ == "__main__":
    main()
