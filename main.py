"""
main.py - compute the Multivariate ENSO Index (MEI).

Python prepares the data and saves the results; the group's Fortran (src/mei_module.f90) does the EOF maths.
    1. SeasonData : read the 12 season CSV files -> plain arrays (one table per season)
    2. FortranMEI : pass the arrays to Fortran -> MEI, PCs, explained variance, loading patterns, Nino-3.4
    3. MEIReport  : save tables + figures in the output folder and print a summary

Run:  python main.py                    (uses data/DATA___2)
      python main.py path/to/folder     (any folder holding the 12 files 01-02_data.csv ... 12-01_data.csv)
"""
import sys
from pathlib import Path

from src.fortran_mei import FortranMEI
from src.mei_report import MEIReport
from src.season_data import SeasonData

ROOT = Path(__file__).parent                           # project folder
OUT = ROOT / "output"                                  # all results go here
BLOCK = 8                                              # average 8 x 8 cells of 0.75 deg = 6 deg blocks
PERIOD = (1980, 2016)                                  # years used for every season

folder = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data" / "DATA___2"  # input folder
OUT.mkdir(exist_ok=True)                               # create the output folder if missing

data = SeasonData(folder, BLOCK, PERIOD)               # step 1: read and prepare
fortran = FortranMEI(ROOT, OUT / "_build")             # step 2a: build / load the Fortran code
results = []                                           # one result per season
for season in data.seasons:                            # step 2b: run Fortran season by season
    results.append(fortran.analyse(season, data))
    print(f"  {season.label}: EOF1 explains {results[-1].variance[0]:.1%} of the variance")
MEIReport(data, results, OUT).save_all()               # step 3: tables, figures, summary
