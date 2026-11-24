import numpy as np
import pandas as pd

# Mock data (stand-in for the real cleaned CSV from the EDA/cleaning step)
def make_mock(data_csv, coords_csv, nd=38, seed=0):
    """Synthetic ENSO-like data: one shared 'ENSO' signal x spatial pattern + noise."""
    rng = np.random.default_rng(seed)
    lons = [120, 150, 180, 200, 215, 230, 250, 270]          # deg E (0-360)
    lats = [-10, 0, 10]                                      # deg N
    pts = [(lo, la) for la in lats for lo in lons]           # 24 points per variable
    amp = {                                                  # spatial pattern of each variable
        "sst": lambda lo, la: 1.5 * np.exp(-((lo - 215) / 45) ** 2 - (la / 12) ** 2),
        "msl": lambda lo, la: -200 * (lo - 195) / 75,
        "u10": lambda lo, la: 3.0 * np.exp(-((lo - 180) / 40) ** 2 - (la / 12) ** 2),
        "v10": lambda lo, la: -1.5 * np.exp(-(la / 10) ** 2),
    }
    noise = {"sst": 0.4, "msl": 60.0, "u10": 0.8, "v10": 0.5}

    coords = [(c + 1, v, lo, la) for c, (v, (lo, la)) in
              enumerate((v, p) for v in amp for p in pts)]
    pd.DataFrame(coords, columns=["col", "variable", "lon", "lat"]).to_csv(coords_csv, index=False)

    rows = []
    for t in range(nd):                                      # years 1980..
        for s in range(1, 13):
            tau = t + s / 12                                 # continuous time -> season-to-season persistence
            enso = np.sin(2 * np.pi * tau / 3.7) + 0.6 * np.sin(2 * np.pi * tau / 5.3 + 1.0)
            vals = [amp[v](lo, la) * enso + noise[v] * rng.normal() for v in amp for lo, la in pts]
            rows.append([1980 + t, s, *vals])
    cols = ["year", "season"] + [f"c{i+1}" for i in range(len(coords))]
    pd.DataFrame(rows, columns=cols).to_csv(data_csv, index=False, float_format="%.4f")
    print(f"Mock data written: {data_csv.name} ({len(rows)} rows x {len(coords)} cols), {coords_csv.name}")