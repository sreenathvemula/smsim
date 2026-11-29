"""List the params files for test_write_params: every stock file and every variant in ../data/variants.
Writes test_write_params.cases with lines "label|params_file|working_folder". The driver runs in reference/harness,
changes to the working folder and then opens the params file, so the file name is relative to the working folder.
Both are relative: the working folders are the copies of Boore's example folders in ../data/smsim_inputs
(for the rv_* variants, which name their pars files relative to reference/harness, the working folder is reference/harness)."""
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
ENA, STOCK = "../data/smsim_inputs/run_ena", "../data/smsim_inputs/params_and_pars_files"

lines = [f"ena|ena.params|{ENA}"]
for f in sorted((DATA / "smsim_inputs" / "params_and_pars_files").glob("*.params")):
    lines.append(f"{f.stem[:30]}|{f.name}|{STOCK}")
for f in sorted((DATA / "variants").glob("*.params")):
    if f.stem.startswith("rv_"):  # these name their pars files relative to reference/harness, the working folder of the run
        lines.append(f"v_{f.stem}|../data/variants/{f.name}|.")
    else:
        lines.append(f"v_{f.stem}|../../variants/{f.name}|{ENA}")
(HERE / "test_write_params.cases").write_text("\n".join(lines) + "\n")
print(len(lines), "cases")
