"""Matched data sets for the effect-estimation check against R (shared by the export script
and tests/test_effect.py). Each case: matching call, data used, estimate_effect arguments,
and the R specification (formula, target group, variance)."""
import fastmatchit as fm

F = "treat ~ age + educ + race + married + nodegree + re74 + re75"
FI = "re78 ~ treat * (age + educ + race + married + nodegree + re74 + re75)"

CASES = {
    # name: (matchit kwargs, use get_matches, estimate_effect kwargs, R formula, target, R vcov)
    "nearest_cluster": (dict(), False, dict(vcov="cluster"), FI, "ATT", "~subclass"),
    "nearest_nocov": (dict(), False, dict(covariates=False, vcov="cluster"), "re78 ~ treat", "ATT",
                      "~subclass"),
    "nearest_hc1": (dict(), False, dict(vcov="HC1"), FI, "ATT", "HC1"),
    "nearest_const": (dict(), False, dict(vcov="const"), FI, "ATT", "iid"),
    "replace_hc3": (dict(replace=True, ratio=2), False, dict(), FI, "ATT", "HC3"),
    "replace_matches_2way": (dict(replace=True, ratio=2), True, dict(), FI, "ATT", "~subclass + id"),
    "full_att_cluster": (dict(method="full"), False, dict(vcov="cluster"), FI, "ATT", "~subclass"),
    "full_ate_cluster": (dict(method="full", estimand="ATE"), False, dict(vcov="cluster"), FI, "ATE",
                         "~subclass"),
    "full_atc_hc3": (dict(method="full", estimand="ATC"), False, dict(vcov="HC3"), FI, "ATC", "HC3"),
    "full_ate_hc2": (dict(method="full", estimand="ATE"), False, dict(vcov="HC2"), FI, "ATE", "HC2"),
    # CR2 (default for subclass clustering) against clubSandwich::vcovCR(type = "CR2") and the
    # Satterthwaite degrees of freedom of clubSandwich::linear_contrast()
    "nearest_cr2": (dict(), False, dict(), FI, "ATT", "CR2"),
    "full_att_cr2": (dict(method="full"), False, dict(), FI, "ATT", "CR2"),
    "full_ate_cr2": (dict(method="full", estimand="ATE"), False, dict(), FI, "ATE", "CR2"),
    "full_att_cr2_nocov": (dict(method="full"), False, dict(covariates=False), "re78 ~ treat", "ATT",
                           "CR2"),
}


def matched(name, d=None):
    d = fm.load_lalonde() if d is None else d
    mk, gm, ek, *_ = CASES[name]
    m = fm.matchit(F, data=d, **mk)
    md = m.get_matches() if gm else m.match_data()
    return m, md, ek
