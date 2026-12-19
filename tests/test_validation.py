"""Validation against R MatchIt: 5 datasets x 50 configurations, classified case by case.

Reference results come from tests/validation/make_reference.py (R MatchIt and optmatch) and
are stored in tests/fixtures/r_validation.json.gz, so R is not needed to run these tests.
Each case is classified by tests/validation/ledger.py (see its docstring for the categories);
`python tests/validation/ledger.py OUTDIR` writes the full case ledger.

Requirements enforced here:
  * no case may have a higher total distance than R, or an error in only one package or
    with a different reason;
  * nearest-neighbor cases must be identical, have equal weights with different pairs, or
    differ only from a verified tie at the first divergent unit;
  * the remaining discrepancies (quick, k:k CEM, GGI full matching with max.controls) are
    reported as unresolved or as different retention and bounded here.
"""
import pathlib
import sys
import warnings

import pytest

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE / "validation"))
from grid import DATASETS, configs  # noqa: E402
from ledger import FAILURES, classify, load_reference  # noqa: E402

REF = load_reference()
CASES = [(ds, c) for ds in DATASETS for c in configs(ds) if c["name"] in REF[ds]]
NEAREST_OK = {"identical", "equal weights, other pairs", "tie at first divergence", "error, same reason"}
# documented exceptions (see the paper, Section 5): scclust's kd-tree order (quick), the
# k:k pairing inside CEM strata and optmatch's max.controls recovery step on GGI
ALLOWED_UNRESOLVED = {"quick", "quick_ate", "cem_k2k"}
ALLOWED_RETENTION = {("ggi", "full_minmax")}
# GGI with the cauchit link: the fitted scores differ from R's by up to 3e-6 (the IRLS
# iterations stop at a different point on a 29-level factor), which changes 4 controls
ALLOWED_UNRESOLVED_NEAREST = {("ggi", "nearest_cauchit")}


@pytest.mark.parametrize("ds,cfg", CASES, ids=[f"{d}-{c['name']}" for d, c in CASES])
def test_against_r(ds, cfg):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        row = classify(ds, cfg, REF[ds][cfg["name"]])
    cat = row["category"]
    assert cat not in FAILURES, row
    if cfg["method"] == "nearest":
        if (ds, cfg["name"]) in ALLOWED_UNRESOLVED_NEAREST:
            assert row["n_differ"] <= 10 and row.get("score_max_abs_diff", 1) < 1e-5, row
        else:
            assert cat in NEAREST_OK, row
    elif cat == "unresolved":
        assert cfg["name"] in ALLOWED_UNRESOLVED, row
        assert row["n_differ"] <= 0.10 * len(REF[ds][cfg["name"]]["weights"]), row
    elif cat == "different retention":
        assert (ds, cfg["name"]) in ALLOWED_RETENTION, row
    elif cat == "equal weights, other pairs":
        assert cfg["method"] in ("optimal", "subclass", "exact", "cem"), row
