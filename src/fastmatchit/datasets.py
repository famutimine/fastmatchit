"""Bundled example data."""
from importlib import resources

import pandas as pd


def load_lalonde() -> pd.DataFrame:
    """The Lalonde (1986) NSW / PSID data used throughout MatchIt's documentation (614 rows)."""
    with resources.files("fastmatchit").joinpath("data/lalonde.csv").open("r") as f:
        df = pd.read_csv(f, index_col=0)
    df["race"] = pd.Categorical(df["race"], categories=["black", "hispan", "white"])
    return df
