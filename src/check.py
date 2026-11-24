import pandas as pd

# Receive + check the CSV (light checks only; real cleaning is done elsewhere)
def check_inputs(data_csv, coords_csv):
    d, c = pd.read_csv(data_csv), pd.read_csv(coords_csv)
    nv = len(c)
    assert list(d.columns[:2]) == ["year", "season"], "data.csv must start with year,season"
    assert d.shape[1] - 2 == nv, f"data.csv has {d.shape[1]-2} data columns but coords.csv has {nv} rows"
    assert not d.isnull().any().any(), "data.csv contains NaN - clean it first"
    assert d.season.between(1, 12).all() and d.groupby("season").size().nunique() == 1, \
        "each season 1..12 needs the same number of years"
    n_sst = (c.variable == "sst").sum()
    assert n_sst > 0 and (c.variable[:n_sst] == "sst").all(), "SST rows must come first in coords.csv"
    print(f"Input OK: {d.year.nunique()} years x 12 seasons, {nv} columns ({n_sst} SST points)")
