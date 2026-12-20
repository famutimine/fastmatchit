"""Write fastmatchit's matched data sets for tests/effect_reference.R:
    python tests/effect_export.py OUTDIR"""
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from effect_cases import CASES, matched  # noqa: E402

out = pathlib.Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
spec = {}
for name, (_, _, _, rf, target, vc) in CASES.items():
    _, md, _ = matched(name)
    md = md.copy()
    md["subclass"] = md["subclass"].astype(object).where(md["subclass"].notna(), None) \
        if "subclass" in md else None
    md.to_csv(out / f"{name}.csv", index_label="row")
    spec[name] = dict(formula=rf, target=target, vcov=vc)
(out / "cases.json").write_text(json.dumps(spec, indent=1))
print("wrote", out)
