"""
compiler.py - build and run the Fortran program, then show its results.

run_fortran : compile app/main_csv.f90 + src/mei_module.f90 with fpm and run it
report      : read the CSV files Fortran wrote, print a summary, save a plot
"""
import shutil
import subprocess

import matplotlib
matplotlib.use("Agg")                                  # save plots to file, do not open a window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

FPM_TOML = """name = "mei"
[build]
auto-executables = true
[dependencies]
stdlib = "*"
fsml = { git = "https://github.com/sebastian-mutz/fsml.git" }
"""                                                    # build recipe: our code + fsml library (EOF routine)


def run_fortran(root, data_csv, coords_csv, out):
    """Copy the 2 Fortran files to a build folder, compile them, run the program."""
    if not shutil.which("fpm"):                                    # fpm = Fortran build tool
        raise SystemExit("fpm and gfortran are needed: brew install fpm gfortran")

    build = out / "_fpm"                                           # separate build folder (no NetCDF needed)
    (build / "src").mkdir(parents=True, exist_ok=True)
    (build / "app").mkdir(exist_ok=True)
    shutil.copy2(root / "src" / "mei_module.f90", build / "src")   # MEI / EOF calculations
    shutil.copy2(root / "app" / "main_csv.f90", build / "app")     # reads CSV, calls mei_module
    (build / "fpm.toml").write_text(FPM_TOML)

    print("\nCompiling Fortran (first time downloads libraries, takes a few minutes) ...")
    for old in build.glob("build/*/app/main_csv"):
        old.unlink()                                               # remove old program so it is always rebuilt
    big_stack = "-Wl,-stack_size,0x20000000"                       # 512 MB stack (macOS max): the EOF uses large temporary arrays
    subprocess.run(["fpm", "build", "--link-flag", big_stack], cwd=build, check=True)
    program = max(build.glob("build/*/app/main_csv"), key=lambda p: p.stat().st_mtime)  # newest build

    print("\nRunning Fortran ...")
    subprocess.run([program, data_csv, coords_csv, out], check=True)  # the actual calculation


def report(out):
    """Print explained variance per season and MEI vs Nino-3.4 agreement; save a plot."""
    mei = pd.read_csv(out / "mei_index.csv")                       # MEI time series per season
    n34 = pd.read_csv(out / "nino34.csv")                          # Nino-3.4 SST index (for checking)
    for table in (mei, n34):
        table["time"] = table.year + (table.season - 1) / 12       # year + season -> one time axis
    mei, n34 = mei.sort_values("time"), n34.sort_values("time")    # put in time order

    variance = mei.sort_values("season").groupby("label", sort=False)[["r2_eof1", "r2_eof2", "r2_eof3"]].first() * 100
    print("\nVariance explained by EOF 1-3 (%), per season:")
    print(variance.round(1).T.to_string())
    r = np.corrcoef(mei.mei, n34.nino34_anom)[0, 1]                # close to 1 = MEI follows ENSO
    print(f"\nCorrelation MEI vs Nino-3.4: {r:.2f}")

    fig, ax = plt.subplots(2, 1, figsize=(12, 7), sharex=True)     # 2 panels, same time axis
    ax[0].fill_between(mei.time, mei.mei, 0, where=mei.mei > 0, color="tab:red")   # El Nino
    ax[0].fill_between(mei.time, mei.mei, 0, where=mei.mei < 0, color="tab:blue")  # La Nina
    ax[0].set_title("Multivariate ENSO Index (MEI)")
    ax[1].plot(n34.time, n34.nino34_anom, color="black")
    ax[1].set_title("Nino-3.4 SST index (check)")
    for a in ax:
        a.axhline(0, color="grey", lw=0.5)                         # zero line
    fig.tight_layout()
    fig.savefig(out / "mei_timeseries.png", dpi=120)
    print(f"Plot saved: {out / 'mei_timeseries.png'}")
