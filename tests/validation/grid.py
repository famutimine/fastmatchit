"""Datasets and matching configurations for the broader validation against R MatchIt."""

DATASETS = {
    # MatchIt's lalonde (Dehejia and Wahba subset with PSID controls), 614 units
    "lalonde": dict(file="lalonde.csv", formula="treat ~ age + educ + race + married + nodegree + re74 + re75",
                    exact_formula="treat ~ race + married + nodegree", factor="race", num=("age", 5),
                    mahvars=["age", "educ", "re74"], antiexact="married", cem_cut=3),
    # Matching's lalonde (the experimental sample), 445 units
    "lalonde_dw": dict(file="lalonde_dw.csv",
                       formula="treat ~ age + educ + black + hisp + married + nodegr + re74 + re75",
                       exact_formula="treat ~ black + hisp + married + nodegr", factor="black", num=("age", 5),
                       mahvars=["age", "educ", "re75"], antiexact="hisp", cem_cut=3),
    # optmatch's nuclear plants, 32 units (small samples, ties)
    "nuclearplants": dict(file="nuclearplants.csv", formula="pr ~ cap + date + t1 + t2 + bw + cum_n",
                          exact_formula="pr ~ bw + ne + ct", factor="bw", num=("cap", 200),
                          mahvars=["cap", "date"], antiexact="ne", cem_cut=2),
    # Matching's Gerber, Green and Imai get-out-the-vote data, 10,829 units, 29-level factor
    "ggi": dict(file="ggi.csv", formula="phn_c1 ~ persons + vote96_1 + new + majorpty + age + ward",
                exact_formula="phn_c1 ~ persons + vote96_1 + new + majorpty", factor="majorpty",
                num=("age", 5), mahvars=["age", "persons"], antiexact="new", cem_cut=3,
                r_pre="d$ward <- factor(d$ward)"),
    # simulated, 3,000 units, 3-level factor
    "sim": dict(file="sim.csv", formula="treat ~ x1 + x2 + x3 + x4 + b + grp", exact_formula="treat ~ b + grp",
                factor="grp", num=("x1", 0.5), mahvars=["x1", "x2"], antiexact="b", cem_cut=3),
}
for _d in DATASETS.values():
    _d["r_formula"] = _d["formula"]
    # unit.id: consecutive rows form one unit (for nearest_unit_id)
    _d["r_pre"] = _d.get("r_pre", "") + "\nd$uid <- (seq_len(nrow(d)) - 1) %/% 2"


def add_derived(d):
    """Columns the configurations use that are not in the stored datasets."""
    import numpy as np
    d = d.copy()
    d["uid"] = np.arange(len(d)) // 2
    return d


def configs(name):
    """List of dicts: name, method, py (keyword arguments for fastmatchit), r (R arguments),
    check ('exact': same weights and balance table; 'cost': total distance <= R's;
    'count': same number of matched units), and optionally formula."""
    ds = DATASETS[name]
    fac, (num, numcal), mv, ae = ds["factor"], ds["num"], ds["mahvars"], ds["antiexact"]
    C = []

    def add(nm, method, py, r, check="exact", formula=None):
        C.append(dict(name=nm, method=method, py=py, r=f"method = '{method}'" + (", " + r if r else ""),
                      check=check, formula=formula))

    # nearest neighbor
    add("nearest", "nearest", {}, "")
    add("nearest_atc", "nearest", dict(estimand="ATC"), "estimand = 'ATC'")
    add("nearest_replace", "nearest", dict(replace=True), "replace = TRUE")
    add("nearest_ratio3", "nearest", dict(ratio=3), "ratio = 3")
    add("nearest_caliper", "nearest", dict(caliper=0.1), "caliper = 0.1")
    add("nearest_caliper_cov", "nearest", dict(caliper={num: numcal}, std_caliper=False),
        f"caliper = c({num} = {numcal}), std.caliper = FALSE")
    for order in ("largest", "smallest", "closest", "farthest"):
        add(f"nearest_order_{order}", "nearest", dict(m_order=order), f"m.order = '{order}'")
    add("nearest_discard_both", "nearest", dict(discard="both"), "discard = 'both'")
    add("nearest_discard_control_reest", "nearest", dict(discard="control", reestimate=True),
        "discard = 'control', reestimate = TRUE")
    add("nearest_probit", "nearest", dict(link="probit"), "link = 'probit'")
    add("nearest_cloglog", "nearest", dict(link="cloglog"), "link = 'cloglog'")
    add("nearest_linear_logit", "nearest", dict(link="linear.logit"), "link = 'linear.logit'")
    for dist in ("mahalanobis", "robust_mahalanobis", "euclidean", "scaled_euclidean"):
        add(f"nearest_{dist}", "nearest", dict(distance=dist), f"distance = '{dist}'")
    add("nearest_exact", "nearest", dict(exact=[fac]), f"exact = ~{fac}")
    add("nearest_antiexact", "nearest", dict(antiexact=[ae]), f"antiexact = ~{ae}")
    add("nearest_mahvars", "nearest", dict(mahvars=mv, caliper=0.25),
        "mahvars = ~" + " + ".join(mv) + ", caliper = 0.25")
    add("nearest_sweights", "nearest", dict(s_weights="sw"), "s.weights = ~sw")
    add("nearest_varratio", "nearest", dict(ratio=2, min_controls=1, max_controls=3),
        "ratio = 2, min.controls = 1, max.controls = 3")
    add("nearest_reuse2", "nearest", dict(replace=True, reuse_max=2), "replace = TRUE, reuse.max = 2")
    add("nearest_caliper_neg", "nearest", dict(caliper={num: -numcal}, std_caliper=False),
        f"caliper = c({num} = -{numcal}), std.caliper = FALSE")
    add("nearest_unit_id", "nearest", dict(unit_id=["uid"]), "unit.id = ~uid")
    add("nearest_log", "nearest", dict(link="log"), "link = 'log'")
    add("nearest_cauchit", "nearest", dict(link="cauchit"), "link = 'cauchit'")
    # optimal and full (optmatch rounds distances, so the total distance is compared)
    add("optimal", "optimal", {}, "", "cost")
    add("optimal_ratio2", "optimal", dict(ratio=2), "ratio = 2", "cost")
    add("optimal_atc", "optimal", dict(estimand="ATC"), "estimand = 'ATC'", "cost")
    add("optimal_exact", "optimal", dict(exact=[fac]), f"exact = ~{fac}", "cost")
    add("full", "full", {}, "", "cost")
    add("full_ate", "full", dict(estimand="ATE"), "estimand = 'ATE'", "cost")
    add("full_atc", "full", dict(estimand="ATC"), "estimand = 'ATC'", "cost")
    add("full_minmax", "full", dict(min_controls=1, max_controls=3), "min.controls = 1, max.controls = 3",
        "cost")
    add("full_exact", "full", dict(exact=[fac]), f"exact = ~{fac}", "cost")
    # quick (generalized full matching)
    add("quick", "quick", {}, "")
    add("quick_ate", "quick", dict(estimand="ATE"), "estimand = 'ATE'")
    # subclassification
    add("subclass", "subclass", {}, "")
    add("subclass_ate10", "subclass", dict(estimand="ATE", subclass=10), "estimand = 'ATE', subclass = 10")
    add("subclass_atc", "subclass", dict(estimand="ATC"), "estimand = 'ATC'")
    add("subclass_minn", "subclass", dict(subclass=8, min_n=3), "subclass = 8, min.n = 3")
    # exact and coarsened exact matching
    ef = ds["exact_formula"]
    add("exact", "exact", {}, "", formula=ef)
    add("exact_ate", "exact", dict(estimand="ATE"), "estimand = 'ATE'", formula=ef)
    add("cem", "cem", {}, "")
    add("cem_ate", "cem", dict(estimand="ATE"), "estimand = 'ATE'")
    add("cem_k2k", "cem", dict(k2k=True), "k2k = TRUE")
    add("cem_cut", "cem", dict(cutpoints=ds["cem_cut"]), f"cutpoints = {ds['cem_cut']}")
    for c in C:
        if c["formula"]:
            c["r"] = c["r"]  # formula applied by the caller
    return C
