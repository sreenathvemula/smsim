"""Merge the per-case outputs of build_units.sh into reference/data/extreme/units.json: {id: {"exit": n, "out": text}}."""
import json
import sys
from pathlib import Path

scratch = Path(sys.argv[1])
dest = Path(sys.argv[2])
res = {}
for f in sorted(scratch.glob("*.exit")):
    cid = f.stem
    out = (scratch / f"{cid}.out").read_text(errors="replace")
    res[cid] = {"exit": int(f.read_text().strip()), "out": out}
dest.parent.mkdir(parents=True, exist_ok=True)
dest.write_text(json.dumps(res))
print(len(res), "cases merged")
