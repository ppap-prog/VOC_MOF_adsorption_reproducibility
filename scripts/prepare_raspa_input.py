"""Write a per-guest RASPA input and copy its calculation structure and force field."""

import argparse
import csv
import hashlib
from pathlib import Path
from shutil import copy2
from string import Template

ROOT = Path(__file__).resolve().parents[1]
SCREENING = ROOT / "data" / "screening"
RASPA = ROOT / "raspa"


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def select(table, mof, voc, id_column="canonical_mof_id"):
    matching = [row for row in table if row[id_column].casefold() == mof
                and row["VOC"].casefold() == voc]
    if len(matching) != 1:
        raise ValueError(f"No unique calculation for {mof}, {voc} in the selected protocol.")
    return matching[0]


def prepare(args):
    mof, voc = args.framework.casefold(), args.guest
    task = select(rows(SCREENING / "screening72_tasks.csv"), mof, voc)
    initial, cycles, print_every = (task[key] for key in
                                    ("initialization_cycles", "production_cycles", "print_every"))
    q3 = args.protocol.startswith("q3-")
    template_path = RASPA / "screening_inputs" / "simulation.input.template"
    if args.protocol == "screening-eligible":
        chosen = select(rows(SCREENING / "gcmc_screening_results.csv"), mof, voc)
        initial, cycles = chosen["initialization_cycles"], chosen["production_cycles"]
    if args.protocol == "henry-widom":
        chosen = select(rows(SCREENING / "henry_widom_results.csv"), mof, voc)
        initial, cycles = "0", chosen["production_cycles"]
        template_path = RASPA / "henry_widom" / "simulation.input.template"
    if q3:
        chosen = select(rows(SCREENING / "q3_sensitivity_results.csv"), mof, voc, "MOF")
        if args.protocol == "q3-henry":
            initial, cycles = "0", chosen["henry_production_cycles"]
            template_path = RASPA / "q3_sensitivity" / "henry.input.template"
        else:
            initial, cycles = chosen["initialization_cycles"], chosen["production_cycles"]
            template_path = RASPA / "q3_sensitivity" / "gcmc.input.template"
    if not q3 and args.electrostatics == "explicit":
        template_path = template_path.with_name("simulation.explicit.input.template")
    source = next(row for row in rows(ROOT / "structures" / "STRUCTURE_SOURCES.csv")
                  if row["canonical_mof_id"] == mof
                  and "focused_screening" in row["structure_role"].split(";"))
    cif = args.cif
    if cif is None and source["release_cif"]:
        cif = ROOT / source["release_cif"]
    if cif is None:
        raise ValueError("Supply the exact calculation CIF via --cif. See the structure registry.")
    if hashlib.sha256(cif.read_bytes()).hexdigest() != source["sha256"]:
        raise ValueError("The CIF SHA-256 does not match the focused calculation structure.")
    guest = f"{voc}_Q3" if q3 else voc
    simulation = Template(template_path.read_text()).substitute(
        framework_name=mof, supercell=task["supercell"], guest=guest,
        initialization_cycles=initial, production_cycles=cycles, print_every=print_every,
    )
    folder = args.output
    folder.mkdir(parents=True, exist_ok=False)
    definitions = RASPA / ("q3_sensitivity" if q3 else "guest_models")
    copy2(cif, folder / f"{mof}.cif")
    copy2(definitions / "VOCDefinitions" / f"{guest}.def", folder)
    for name in ("pseudo_atoms.def", "force_field_mixing_rules.def", "force_field.def"):
        file = definitions / "VOC_MOF_ForceField" / name
        if file.is_file():
            copy2(file, folder)
    (folder / "simulation.input").write_text(simulation)
    print(folder / "simulation.input")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("framework")
    parser.add_argument("guest", choices=["hcho", "benzene", "toluene"])
    parser.add_argument("--protocol", choices=["screening-initial", "screening-eligible",
                        "henry-widom", "q3-gcmc", "q3-henry"], default="screening-initial")
    parser.add_argument("--electrostatics", choices=["explicit", "executed-style"],
                        default="explicit", help="Electrostatic settings in baseline templates.")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cif", type=Path)
    prepare(parser.parse_args())


if __name__ == "__main__":
    main()
