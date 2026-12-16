"""Check release file integrity and cross-table identities without rerunning models."""

import csv
from collections import Counter, defaultdict
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ALL_GUESTS = {"hcho", "benzene", "toluene"}


def read(relative):
    with (ROOT / relative).open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def by_pair(rows, id_name="canonical_mof_id"):
    indexed = {(row[id_name].casefold(), row["VOC"].casefold()): row for row in rows}
    assert len(indexed) == len(rows)
    return indexed


def same(a, b, tolerance="1e-12"):
    assert abs(Decimal(str(a)) - Decimal(str(b))) <= Decimal(tolerance), (a, b)


def verify_screening():
    prefix = "data/screening/"
    roster = {row["canonical_mof_id"] for row in read(prefix + "screening24_roster.csv")}
    tasks = by_pair(read(prefix + "screening72_tasks.csv"))
    eligible = by_pair(read(prefix + "gcmc_screening_results.csv"))
    excluded = by_pair(read(prefix + "gcmc_excluded_cases.csv"))
    triplets = by_pair(read(prefix + "complete21_triplets.csv"))
    henry = by_pair(read(prefix + "henry_widom_results.csv"))
    assert len(roster) == 24 and {(mof, v) for mof in roster for v in ALL_GUESTS} == tasks.keys()
    assert len(eligible) == 68 and len(excluded) == 4
    assert eligible.keys().isdisjoint(excluded) and eligible.keys() | excluded.keys() == tasks.keys()
    complete = {mof for mof in roster if all((mof, v) in eligible for v in ALL_GUESTS)}
    assert len(complete) == 21 and len(triplets) == 63
    assert triplets.keys() == henry.keys() == {(mof, v) for mof in complete for v in ALL_GUESTS}
    classes = read(prefix + "phenotype_classification.csv")
    assert {r["mof_id"].casefold() for r in classes} == complete
    expected = {"aromatic-VOC-selective": 7, "HCHO-selective": 2, "mixed": 3, "low-uptake": 9}
    assert Counter(r["mechanism_class"] for r in classes) == expected
    category = {r["mof_id"].casefold(): r["mechanism_class"] for r in classes}
    q3 = by_pair(read(prefix + "q3_sensitivity_results.csv"), "MOF")
    assert len(q3) == 16 and len({mof for mof, _ in q3}) == 8
    assert sum(r["henry_production_cycles"] == "50000" for r in q3.values()) == 6
    assert len(read(prefix + "independent_seed_summary.csv")) == 6
    for number in (2, 3):
        figure = read(f"data/figures/Figure{number}_source_data.csv")
        assert len(figure) == 21 and {r["mof_id"].casefold() for r in figure} == complete
        for row in figure:
            mof = row["mof_id"].casefold()
            assert row["mechanism_class"] == category[mof]
            for voc in ("HCHO", "benzene", "toluene"):
                field = f"{voc}_uptake_100Pa_mmol_g" if number == 2 else f"{voc}_uptake"
                same(row[field], triplets[mof, voc.casefold()]["uptake_mmol_g"])
    return roster, complete


def verify_modelling():
    prefix = "data/modeling/"
    data = by_pair(read(prefix + "integrated_model_table.csv"))
    folds = by_pair(read(prefix + "conservative_family_folds.csv"))
    predictions = by_pair(read(prefix + "oof_predictions.csv"))
    assert len(data) == 400 and data.keys() == folds.keys() == predictions.keys()
    assert Counter(v for _, v in data) == {"hcho": 140, "benzene": 130, "toluene": 130}
    assert len({m for m, _ in data}) == 141
    family_folds = defaultdict(set)
    mof_families = defaultdict(set)
    for key, row in folds.items():
        family = row["conservative_family_block"]
        family_folds[family].add(row["fold"])
        mof_families[key[0]].add(family)
        assert predictions[key]["family_block_conservative"] == family
        assert predictions[key]["fold"] == row["fold"]
        same(data[key]["uptake_mol_kg"], predictions[key]["y_true"])
    assert len(family_folds) == 113 and all(len(folds) == 1 for folds in family_folds.values())
    assert all(len(families) == 1 for families in mof_families.values())
    assert set.union(*family_folds.values()) == set("12345")

    held_out = defaultdict(list)
    for row in read(prefix + "oof_shap_values.csv"):
        held_out[row["canonical_mof_id"], row["VOC"]].append(row)
    assert held_out.keys() == predictions.keys()
    for key, values in held_out.items():
        assert len(values) == len({r["feature"] for r in values}) == 36
        assert all(r["fold"] == folds[key]["fold"] for r in values)
        offset, = set(r["base_value"] for r in values)
        same(Decimal(offset) + sum(Decimal(r["signed_SHAP"]) for r in values),
             predictions[key]["y_pred"], "1e-8")
    fig4 = "data/figures/Figure4/"
    fig4a = by_pair([r for r in read(fig4 + "Figure4a_oof_predictions.csv")
                     if r["record_type"] == "held_out_point"])
    assert fig4a.keys() == predictions.keys()
    for key, row in fig4a.items():
        same(row["x"], predictions[key]["y_true"])
        same(row["y"], predictions[key]["y_pred"])
    assert len(read(fig4 + "Figure4b_enrichment_metrics.csv")) == 9
    assert len(read(fig4 + "Figure4d_top_descriptor_attribution.csv")) == 18
    assert len(read(fig4 + "Figure4d_descriptor_rankings.csv")) == 108
    groups = {(r["VOC"], r["feature_group"]): r["group_fraction"]
              for r in read(fig4 + "Figure4c_global_shap_group_shares.csv")}
    assert len(groups) == 9
    assert [round(float(groups[key]) * 100, 1) for key in
            [("hcho", "chemistry"), ("benzene", "geometry"), ("toluene", "geometry")]] == [
                69.2, 74.7, 76.5,
            ]
    figure6 = by_pair(read("data/figures/Figure6_source_data.csv"))
    assert len(figure6) == 4
    for key, row in figure6.items():
        same(row["OOF_prediction"], predictions[key]["y_pred"])
        assert row["DOI_or_reference_id"]
    for guest, agreement in (("benzene", True), ("toluene", False)):
        pairs = [r for key, r in figure6.items() if key[1] == guest]
        assert (max(pairs, key=lambda r: Decimal(r["OOF_prediction"]))["MOF"]
                == max(pairs, key=lambda r: Decimal(r["reported_experiment"]))["MOF"]) is agreement
    complete = {m for m, _ in data if all((m, v) in data for v in ALL_GUESTS)}
    s1 = read("data/figures/FigureS1_source_data.csv")
    assert len(s1) == len(complete) == 128 and {r["canonical_mof_id"] for r in s1} == complete
    assert Counter(r["preference_category"] for r in s1) == {
        "aromatic-VOC-selective": 69, "HCHO-selective": 16, "mixed": 37, "low-uptake": 6,
    }
    for row in s1:
        assert row["large_probe_1_86_external_channel_accessible"] == "True"
        for voc in ("HCHO", "benzene", "toluene"):
            same(row[f"{voc}_uptake_mmol_g"],
                 data[row["canonical_mof_id"], voc.casefold()]["uptake_mol_kg"])
    return len(family_folds), len(complete)


def verify_simulation():
    q3 = ROOT / "raspa" / "q3_sensitivity"
    pseudo = (q3 / "VOC_MOF_ForceField" / "pseudo_atoms.def").read_text().splitlines()
    mixing = (q3 / "VOC_MOF_ForceField" / "force_field_mixing_rules.def").read_text().splitlines()
    for voc, tag, offset in (("benzene", "BEN", "0"), ("toluene", "TOL", "0.009600")):
        defn = (q3 / "VOCDefinitions" / f"{voc}_Q3.def").read_text().splitlines()
        coords = [tuple(map(Decimal, w[2:])) for line in defn if len(w := line.split()) == 5
                  and w[0].isdigit() and w[1] in {f"{tag}_QPOS", f"{tag}_QNEG"}]
        assert coords == [tuple(map(Decimal, p)) for p in
                          [(offset, "0", "0"), ("0", "0", "0.785"), ("0", "0", "-0.785")]]
        charge = []
        for end, expected in (("POS", "2.42"), ("NEG", "-1.21")):
            label = f"{tag}_Q{end}"
            entry, = [line.split() for line in pseudo if line.split()[:1] == [label]]
            assert Decimal(entry[5]) == 0 and Decimal(entry[6]) == Decimal(expected)
            assert [label, "none"] in [line.split() for line in mixing]
            charge.append(Decimal(entry[6]))
        assert charge[0] + 2 * charge[1] == 0
    values = {(r["MOF"], r["VOC"].lower(), r["configuration"]): Decimal(r["value"])
              for r in read("dft/summaries/adsorption_energies.csv")}
    expected = {
        ("DITJOH", "hcho", "lowest_energy_configuration"): "-0.70063204",
        ("DITJOH", "benzene", "lowest_energy_configuration"): "-0.34093551",
        ("DITJOH", "benzene", "bader_analysis_configuration"): "-0.33726165",
        ("DITJOH", "toluene", "lowest_energy_configuration"): "-0.43352063",
        ("EBIZUN", "hcho", "lowest_energy_configuration"): "-0.39069970",
        ("EBIZUN", "benzene", "lowest_energy_configuration"): "-0.58483641",
    }
    assert values == {k: Decimal(v) for k, v in expected.items()}
    assert len(read("dft/summaries/key_distances.csv")) == 8
    assert {Decimal(r["value"]) for r in read("dft/summaries/bader_summary.csv")} == {
        Decimal("0.018089"), Decimal("0.002994"),
    }
    structure_rows = read("structures/STRUCTURE_SOURCES.csv")
    for row in structure_rows:
        if row["included_in_release"] == "yes":
            assert sha256((ROOT / row["release_cif"]).read_bytes()).hexdigest() == row["sha256"]
    return Counter(r["included_in_release"] for r in structure_rows)


def verify_manifest():
    path = "manifests/release_manifest.csv"
    rows = read(path)
    manifest = {r["relative_path"]: r for r in rows}
    files = {p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*")
             if p.is_file() and not {".git", "__pycache__"}.intersection(p.relative_to(ROOT).parts)}
    assert len(manifest) == len(rows) and manifest.keys() == files
    for relative, row in manifest.items():
        file = ROOT / relative
        assert not file.is_symlink()
        assert file.stat().st_size == int(row["bytes"])
        if relative == path:
            assert row["sha256"] == "", "The manifest cannot contain its own SHA-256."
        else:
            assert sha256(file.read_bytes()).hexdigest() == row["sha256"]
    return len(manifest)


def main():
    roster, complete = verify_screening()
    blocks, expanded = verify_modelling()
    cifs = verify_simulation()
    files = verify_manifest()
    print(f"Screening: {len(roster)} frameworks, {len(complete)} complete triplets")
    print(f"Expanded: 400 records, 141 MOFs, {expanded} complete triplets, {blocks} disjoint blocks")
    print(f"Structures: {cifs['yes']} included, {cifs['no']} registry entries without a CIF")
    print(f"Verified {files} release files")


if __name__ == "__main__":
    main()
