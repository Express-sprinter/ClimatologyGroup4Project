"""
main.py - compute the Multivariate ENSO Index (MEI).

Python prepares the data and shows the results; Fortran does the calculation.
    1. prepare  : 12 season CSV files -> 2 files Fortran can read
    2. Fortran  : EOF analysis per season -> MEI, Nino-3.4, correlation maps
    3. report   : summary table + plot

Run:  python main.py                      (uses data/DATA___2)
      python main.py path/to/folder       (another folder with the same file layout)
"""
import sys
from pathlib import Path

from src.compiler import report, run_fortran
from src.prepare import prepare_csv

ROOT = Path(__file__).parent                       # project folder
OUT = ROOT / "output"                              # all results go here
STRIDE = 8                                         # keep every 8th grid point (6 deg); smaller = more detail, more memory

folder = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data" / "DATA___2"   # input folder
OUT.mkdir(exist_ok=True)

prepare_csv(folder, STRIDE, OUT / "fortran_data.csv", OUT / "fortran_coords.csv")  # step 1
run_fortran(ROOT, OUT / "fortran_data.csv", OUT / "fortran_coords.csv", OUT)       # step 2
report(OUT)                                                                       # step 3
