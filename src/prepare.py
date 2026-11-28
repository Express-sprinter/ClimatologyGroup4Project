"""
prepare.py - turn the 12 season files into the 2 files Fortran reads.

Input folder (one pair of files per two-month season):
    12-01_data.csv  (Dec-Jan) ... 11-12_data.csv (Nov-Dec)
    each row  = one year, already cleaned (anomaly, standardised, no NaN)
    each column name = "variable - latitude - longitude", e.g. "sst - 30.0 - 122.25"

Output (written to the output folder):
    fortran_data.csv   : year, season, then one column per grid point
    fortran_coords.csv : col, variable, lon, lat  (describes each data column)
"""
import pandas as pd

FIRST_YEAR = 1979   # the raw data start in January 1979


def season_number(path):
    """'12-01_data.csv' -> 1 (DJ), '01-02_data.csv' -> 2 (JF), ... '11-12_data.csv' -> 12 (ND)."""
    return int(path.name[3:5])                                     # the 2nd month gives the season number


def prepare_csv(folder, stride, data_out, coords_out):
    """Read all season files, keep every `stride`-th grid point, write the 2 Fortran files."""
    tables = []                                                    # one table per season
    for path in sorted(folder.glob("*_data.csv")):                 # loop over the 12 season files
        table = pd.read_csv(path)                                  # read one season
        season = season_number(path)                               # 1..12
        first = FIRST_YEAR + 1 if season == 1 else FIRST_YEAR      # Dec-Jan needs Dec 1979 -> starts 1980
        table.insert(0, "season", season)                          # add season column at the front
        table.insert(0, "year", range(first, first + len(table)))  # add year column at the front
        tables.append(table)
    if len(tables) != 12:
        raise SystemExit(f"Expected 12 season files in {folder}, found {len(tables)}")

    data = pd.concat(tables)                                       # stack all seasons into one table
    if data.isnull().values.any():                                 # Fortran cannot handle gaps
        raise SystemExit("Data contain empty values (NaN) - clean them first")

    # Describe every grid-point column: "sst - 30.0 - 122.25" -> variable, lat, lon
    coords = data.columns[2:].str.split(" - ", expand=True).to_frame(index=False)
    coords.columns = ["variable", "lat", "lon"]
    coords[["lat", "lon"]] = coords[["lat", "lon"]].astype(float)

    # Thin the grid: keep every `stride`-th latitude and longitude (memory grows with columns^2)
    lats = sorted(coords.lat.unique())[::stride]                   # latitudes we keep
    lons = sorted(coords.lon.unique())[::stride]                   # longitudes we keep
    keep = coords.lat.isin(lats) & coords.lon.isin(lons)           # True for columns we keep
    coords = coords[keep].reset_index(drop=True)
    data = data[["year", "season"] + list(data.columns[2:][keep])]

    if not coords.variable[: (coords.variable == "sst").sum()].eq("sst").all():
        raise SystemExit("SST columns must come first")            # Fortran expects SST block first

    coords.insert(0, "col", range(1, len(coords) + 1))             # column number 1..N
    data.to_csv(data_out, index=False, float_format="%.5f")        # write the data table
    coords[["col", "variable", "lon", "lat"]].to_csv(coords_out, index=False)  # write the column list
    print(f"Prepared {len(data)} rows (years x seasons) and {len(coords)} columns "
          f"(every {stride}th grid point)")
