"""
season_data.py - read the 12 season CSV files and turn them into plain arrays for Fortran.

Input folder: the output of dataCleaning.py, one file per two-month season:
    12-01_data.csv (Dec-Jan) ... 11-12_data.csv (Nov-Dec)
    each row         = one year (two-month mean, anomaly: the seasonal mean already removed)
    each column name = "variable - latitude - longitude", e.g. "sst - 30.0 - 122.25"

What this file does (the CSV files themselves are never changed):
    1. finds exactly 12 season files (other CSV files in the folder are ignored)
    2. gives every row its year and keeps the common period (default 1980-2016)
    3. regrids 0.75 deg cells to coarser blocks by averaging (default 8 x 8 cells = 6 deg)
    4. hands each season to Fortran as plain arrays (numbers in a table, one per grid column)

Standardising each column (z-score) is NOT done here: the Fortran EOF routine does it.
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd

SEASON_LABELS = ["DJ", "JF", "FM", "MA", "AM", "MJ", "JJ", "JA", "AS", "SO", "ON", "ND"]  # season 1..12
VARIABLE_ORDER = ["sst", "msl", "u10", "v10"]          # Fortran needs the SST columns first


@dataclass
class Season:
    """One two-month season, ready for Fortran."""
    number: int                                        # 1 = DJ, 2 = JF, ... 12 = ND
    label: str                                         # "DJ", "JF", ...
    years: np.ndarray                                  # year of each row (DJ uses the January year)
    x: np.ndarray                                      # data table: rows = years, columns = grid points


class SeasonData:
    """Loads the 12 season files and prepares them as arrays Fortran can use directly."""

    FILE_PATTERN = "[0-9][0-9]-[0-9][0-9]_data.csv"    # only files like "01-02_data.csv" are read
    FIRST_YEAR = 1979                                  # the raw ERA-Interim data start in January 1979

    def __init__(self, folder, block=8, period=(1980, 2016)):
        """Read every season file in `folder`, keep `period`, average `block` x `block` cells."""
        self.folder = folder                           # where the 12 season files are
        self.block = block                             # how many 0.75 deg cells per block side
        self.first_year, self.last_year = period       # common period kept for every season
        paths = self._find_files()                     # the 12 season files, in season order
        self._check_same_columns(paths)                # all seasons must describe the same grid
        self.seasons = [self._load_season(path) for path in paths]   # read and prepare each season
        print(f"Prepared 12 seasons x {len(self.seasons[0].years)} years x {len(self.lat)} columns "
              f"({self.block * self.step:g} deg blocks, {self.first_year}-{self.last_year})")

    def _find_files(self):
        """Return the 12 season files ordered DJ, JF, ..., ND; stop with a clear message otherwise."""
        paths = sorted(self.folder.glob(self.FILE_PATTERN), key=self.season_number)  # DJ first
        if len(paths) != 12:                           # we need exactly one file per season
            raise SystemExit(f"Expected 12 files like '01-02_data.csv' in {self.folder}, found {len(paths)}")
        return paths

    @staticmethod
    def season_number(path):
        """'12-01_data.csv' -> 1 (DJ), '01-02_data.csv' -> 2 (JF), ... '11-12_data.csv' -> 12 (ND)."""
        return int(path.name[3:5])                     # the second month gives the season number

    @staticmethod
    def _check_same_columns(paths):
        """Stop if the season files do not all have the same column names in the same order."""
        first = pd.read_csv(paths[0], nrows=0).columns  # column names of the first file only
        for path in paths[1:]:                         # compare every other file with it
            if not pd.read_csv(path, nrows=0).columns.equals(first):
                raise SystemExit(f"{path.name} has different columns from {paths[0].name}")

    def _load_season(self, path):
        """Read one season file, label its years, keep the period, regrid it."""
        number = self.season_number(path)              # 1..12
        table = pd.read_csv(path)                      # rows = years, columns = grid points
        if table.isnull().values.any():                # the EOF cannot handle gaps
            raise SystemExit(f"{path.name} contains empty values (NaN); clean them first")
        start = self.FIRST_YEAR + 1 if number == 1 else self.FIRST_YEAR  # Dec-Jan starts with Jan 1980
        years = np.arange(start, start + len(table))   # one year per row
        keep = (years >= self.first_year) & (years <= self.last_year)  # rows inside the common period
        values = self._regrid(table.columns, table.to_numpy()[keep])   # average cells into blocks
        return Season(number, SEASON_LABELS[number - 1], years[keep], np.asfortranarray(values))

    def _regrid(self, names, values):
        """Average every block x block group of 0.75 deg cells, separately for each variable."""
        grid = names.str.split(" - ", expand=True).to_frame(index=False)  # "sst - 30.0 - 122.25" -> 3 parts
        grid.columns = ["variable", "lat", "lon"]       # name the three parts
        grid[["lat", "lon"]] = grid[["lat", "lon"]].astype(float)  # text -> numbers
        lats, lons = np.unique(grid.lat), np.unique(grid.lon)  # all latitudes / longitudes on the grid
        self.step = lats[1] - lats[0]                  # cell size in degrees (0.75)
        row = np.round((grid.lat - lats[0]) / self.step).astype(int) // self.block  # block number north-south
        col = np.round((grid.lon - lons[0]) / self.step).astype(int) // self.block  # block number west-east
        full = (row < len(lats) // self.block) & (col < len(lons) // self.block)  # drop incomplete edge blocks
        order = grid.variable.map(VARIABLE_ORDER.index)  # 0 = sst, 1 = msl, 2 = u10, 3 = v10
        keys = [k[full].to_numpy() for k in (order, row, col)]  # one group per variable and block
        blocks = pd.DataFrame(values[:, full].T).groupby(keys).mean()  # average the cells of each block
        var_id, block_row, block_col = (blocks.index.get_level_values(i).to_numpy() for i in range(3))
        half = (self.block - 1) / 2                    # offset from first cell to block centre
        self.variable = np.array(VARIABLE_ORDER)[var_id]  # variable name of each new column
        self.lat = lats[0] + (block_row * self.block + half) * self.step  # block centre latitude
        self.lon = lons[0] + (block_col * self.block + half) * self.step  # block centre longitude
        self.n_sst = int((self.variable == "sst").sum())  # SST columns come first; Fortran needs their count
        return blocks.to_numpy().T                     # back to rows = years, columns = blocks
