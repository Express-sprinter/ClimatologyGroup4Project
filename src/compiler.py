import shutil
import sys
import subprocess
import pandas as pd
import numpy as np

import matplotlib
matplotlib.use("Agg") # save figures, no window needed
import matplotlib.pyplot as plt
from pathlib import Path

ROOT = Path(__file__).parent.parent
DATA, OUT = ROOT / "data", ROOT / "output"

# scratch fpm project (only needs the CSV path, no NetCDF)
STAGE = OUT / "_fpm" 

# Build + run Fortran
def run_fortran(data_csv, coords_csv, STAGE):
    # gfortran check
    if not shutil.which("fpm") or not shutil.which("gfortran"):
        sys.exit("fpm and gfortran are required (e.g. brew install fpm gfortran)")

    # folder prep
    (STAGE / "src").mkdir(parents=True, exist_ok=True)
    (STAGE / "app").mkdir(exist_ok=True)
    shutil.copy2(ROOT / "src" / "mei_module.f90", STAGE / "src")
    shutil.copy2(ROOT / "app" / "main_csv.f90", STAGE / "app")

    # fpm env using toml
    (STAGE / "fpm.toml").write_text(  # needs fsml (+ stdlib), not NetCDF
        'name = "mei"\n[build]\nauto-executables = true\n'
        '[dependencies]\nstdlib = "*"\n'
        'fsml = { git = "https://github.com/sebastian-mutz/fsml.git" }\n')

    print("\nBuilding Fortran (first run downloads fsml + stdlib, can take a few minutes) ...")

    # compile f90
    subprocess.run(["fpm", "build"], cwd=STAGE, check=True)

    # find executable file
    exes = sorted(STAGE.glob("build/*/app/main_csv"), key=lambda p: p.stat().st_mtime)
    exe = exes[-1] # newest build

    print("\nRunning Fortran ...")
    subprocess.run([str(exe), str(data_csv), str(coords_csv), str(OUT)], check=True)


# Read Fortran output + summary + plot
def report():
    # read the output
    mei = pd.read_csv(OUT / "mei_index.csv")
    n34 = pd.read_csv(OUT / "nino34.csv")

    # create time axis/chanel
    for df in (mei, n34):
        df["t"] = df.year + (df.season - 1) / 12  # season label -> decimal year
    mei, n34 = mei.sort_values("t"), n34.sort_values("t")

    # variance (r2)
    r2 = mei.groupby("label", sort=False)[["r2_eof1", "r2_eof2", "r2_eof3"]].first() * 100
    print("\nVariance explained (%), per season:")
    print(r2.round(1).T.to_string())
    print(f"\ncorr(MEI, Nino-3.4) over all seasons: {np.corrcoef(mei.mei, n34.nino34_anom)[0, 1]:.2f}")

    # visualize
    fig, ax = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
    ax[0].fill_between(mei.t, mei.mei, 0, where=mei.mei > 0, color="tab:red", lw=0)
    ax[0].fill_between(mei.t, mei.mei, 0, where=mei.mei < 0, color="tab:blue", lw=0)
    ax[0].axhline(0, color="k", lw=0.5)
    ax[0].set_title("MEI (EOF1 PC, standardised)")
    ax[1].plot(n34.t, n34.nino34_anom, color="k", lw=0.8)
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_title("Nino-3.4 SST anomaly (check)")
    fig.tight_layout()
    fig.savefig(OUT / "mei_timeseries.png", dpi=120)
    print(f"\nFigure: {OUT / 'mei_timeseries.png'}")