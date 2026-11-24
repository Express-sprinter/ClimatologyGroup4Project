"""
MEI pipeline runner: Python = data in / results out, Fortran = computation.

  CSV (data + coords) -> input checks -> build Fortran (fpm) -> run -> read
  output CSVs -> summary + plot

Usage:
  python main.py                          # uses (and creates if missing) mock CSVs
  python main.py --mock                   # regenerate the mock CSVs first
  python main.py --data D.csv --coords C.csv

CSV formats (see app/main_csv.f90):
  data.csv   : year,season,c1..cNV   (season 1..12, columns [SST|MSL|U10|V10], no NaN)
  coords.csv : col,variable,lon,lat  (one row per data column, SST rows first)
"""
import argparse
from pathlib import Path

# import local func
from src.check import check_inputs
from src.compiler import run_fortran, report
from src.make_mock import make_mock

ROOT = Path(__file__).parent
DATA, OUT = ROOT / "data", ROOT / "output"

# scratch fpm project (only needs the CSV path, no NetCDF)
STAGE = OUT / "_fpm" 

# if __name__ == "__main__": 
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--data", type=Path, default=DATA / "mock_data.csv")
ap.add_argument("--coords", type=Path, default=DATA / "mock_coords.csv")
ap.add_argument("--mock", action="store_true", help="(re)generate the mock CSVs")
a = ap.parse_args()

DATA.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True)

if a.mock or not (a.data.exists() and a.coords.exists()):
    make_mock(DATA / "mock_data.csv", DATA / "mock_coords.csv")

check_inputs(a.data, a.coords)
run_fortran(a.data.resolve(), a.coords.resolve(), STAGE)
report()
