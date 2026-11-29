"""
mei_report.py - save Fortran's results as CSV tables and figures, and print a short summary.

Tables (in the output folder):
    mei_index.csv       : year, season, MEI (PC1), PC2, PC3, explained variance of EOF 1-3
    nino34.csv          : year, season, Nino-3.4 SST anomaly (K)
    eof_correlation.csv : every grid column's correlation with PC1, PC2, PC3 (= loading patterns)

Signs: an EOF's sign is arbitrary. EOF1 (MEI) already follows Nino-3.4 (set in the Fortran code).
EOF2 and EOF3 are flipped per season so their loading pattern matches the DJ pattern (positive
pattern correlation), so the 12 seasons can be compared and read as one time series.

Figures:
    mei_timeseries.png          : MEI (PC1), PC2, PC3 and Nino-3.4 through time
    variance_explained.png      : how much variance EOF 1-3 explain in each season
    eof1_loading_DJ.png         : EOF1 loading pattern for Dec-Jan, one map per variable
    eof1_sst_all_seasons.png    : EOF1 SST pattern for all 12 seasons
    eof2_loading_DJ.png, eof3_loading_DJ.png : the same maps for EOF2 and EOF3 (optional part of the brief)
"""
import matplotlib
matplotlib.use("Agg")                                  # save figures to files, do not open windows
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle

try:                                                   # cartopy draws coastlines; optional so the code also runs without it
    import cartopy.crs as ccrs
    DATA_CRS = ccrs.PlateCarree()                      # the grid is plain lat/lon degrees
    MAP_CRS = ccrs.PlateCarree(central_longitude=180)  # centre maps on the dateline (region is 100E-70W)
except ImportError:
    ccrs = None
    print("Note: cartopy not installed, maps are drawn without coastlines (pip install cartopy).")

VARIABLE_TITLES = {"sst": "Sea surface temperature", "msl": "Mean sea level pressure",
                   "u10": "Zonal wind at 10 m (u10)", "v10": "Meridional wind at 10 m (v10)"}
NINO34_BOX = (190, -5, 50, 10)                         # Nino-3.4: lon 190-240 E, lat 5S-5N (x, y, width, height)


class MEIReport:
    """Turns the per-season Fortran results into tables, figures and a printed summary."""

    def __init__(self, data, results, out):
        """`data` = SeasonData, `results` = one SeasonResult per season, `out` = output folder."""
        self.data, self.out = data, out                # keep the grid and the output folder
        self._align_signs(results)                     # make EOF2/EOF3 signs consistent across seasons
        self.index = self._index_table(results)        # one row per year and season
        self.loadings = self._loading_table(results)   # one row per season and grid column

    @staticmethod
    def _align_signs(results, modes=(1, 2)):
        """Flip EOF2/EOF3 (columns 1, 2) of a season when its loading pattern is opposite to DJ's.
        A sign flip changes nothing physically: PC x loading pattern stays the same."""
        reference = results[0].correlation             # DJ (first season) is the reference pattern
        for result in results:
            for mode in modes:
                if np.corrcoef(result.correlation[:, mode], reference[:, mode])[0, 1] < 0:
                    result.pcs[:, mode] *= -1          # flip the time series ...
                    result.correlation[:, mode] *= -1  # ... and its loading pattern together

    def _index_table(self, results):
        """Combine MEI, PCs, explained variance and Nino-3.4 of all seasons into one table."""
        rows = []                                      # one small table per season
        for season, result in zip(self.data.seasons, results):
            rows.append(pd.DataFrame({
                "year": season.years, "season": season.number, "label": season.label,
                "mei": result.pcs[:, 0], "pc2": result.pcs[:, 1], "pc3": result.pcs[:, 2],
                "r2_eof1": result.variance[0], "r2_eof2": result.variance[1], "r2_eof3": result.variance[2],
                "nino34_K": result.nino34}))
        table = pd.concat(rows, ignore_index=True)    # stack the 12 seasons
        table["time"] = table.year + (table.season - 1) / 12  # DJ 1980 -> 1980.0 (the Dec/Jan boundary)
        return table.sort_values("time", ignore_index=True)    # time order

    def _loading_table(self, results):
        """Correlation of every grid column with PC1-3, for all seasons."""
        rows = []                                      # one small table per season
        for season, result in zip(self.data.seasons, results):
            rows.append(pd.DataFrame({
                "season": season.number, "label": season.label, "variable": self.data.variable,
                "lat": self.data.lat, "lon": self.data.lon, "corr_eof1": result.correlation[:, 0],
                "corr_eof2": result.correlation[:, 1], "corr_eof3": result.correlation[:, 2]}))
        return pd.concat(rows, ignore_index=True)     # stack the 12 seasons

    def save_all(self):
        """Write all tables and figures, then print the summary."""
        columns = ["year", "season", "label", "mei", "pc2", "pc3", "r2_eof1", "r2_eof2", "r2_eof3"]
        self.index[columns].to_csv(self.out / "mei_index.csv", index=False, float_format="%.4f")
        self.index[["year", "season", "label", "nino34_K"]].to_csv(
            self.out / "nino34.csv", index=False, float_format="%.4f")
        self.loadings.to_csv(self.out / "eof_correlation.csv", index=False, float_format="%.4f")
        self.plot_timeseries()
        self.plot_variance()
        for mode in (1, 2, 3):                         # EOF1 is required, EOF2/3 are optional
            self.plot_loading(mode, "DJ")
        self.plot_sst_all_seasons()
        self.print_summary()

    def print_summary(self):
        """Print explained variance and how well the MEI follows Nino-3.4."""
        per_season = self.index.groupby("season").first().set_index("label")  # one row per season, DJ first
        print("\nVariance explained (%) by EOF 1-3, per season:")
        print((per_season[["r2_eof1", "r2_eof2", "r2_eof3"]] * 100).round(1).T.to_string())
        pooled = self.index.mei.corr(self.index.nino34_K)  # all seasons together
        by_season = self.index.groupby("label", sort=False).apply(lambda t: t.mei.corr(t.nino34_K))
        print(f"\nCorrelation MEI vs Nino-3.4: {pooled:.2f} (all seasons pooled), "
              f"{by_season.min():.2f} to {by_season.max():.2f} per season")
        print(f"Results saved in {self.out}")

    def plot_timeseries(self):
        """(a) MEI with El Nino / La Nina shading, (b) PC2, (c) PC3, (d) Nino-3.4 SST anomaly."""
        t = self.index                                 # short name
        share = lambda mode: f"{t[f'r2_eof{mode}'].min():.0%}-{t[f'r2_eof{mode}'].max():.0%} of variance"  # range over seasons
        fig, ax = plt.subplots(4, 1, figsize=(12, 11), sharex=True)  # four panels, same time axis
        ax[0].fill_between(t.time, t.mei, 0, where=t.mei > 0, interpolate=True, color="tab:red", label="El Nino phase")
        ax[0].fill_between(t.time, t.mei, 0, where=t.mei < 0, interpolate=True, color="tab:blue", label="La Nina phase")
        ax[0].set(title=f"(a) Multivariate ENSO Index (MEI = PC1, EOF1: {share(1)})", ylabel="PC1 (standardised)")
        ax[0].legend(loc="upper right")
        for a, letter, mode in ((ax[1], "b", 2), (ax[2], "c", 3)):
            a.plot(t.time, t[f"pc{mode}"], color="tab:green" if mode == 2 else "tab:purple")
            a.set(title=f"({letter}) PC{mode} (EOF{mode}: {share(mode)})", ylabel=f"PC{mode} (standardised)")
        ax[3].plot(t.time, t.nino34_K, color="black")  # check index
        ax[3].set(title="(d) Nino-3.4 SST anomaly (check)", ylabel="SST anomaly (K)", xlabel="Year")
        for a in ax:
            a.axhline(0, color="grey", lw=0.5)         # zero line
        fig.tight_layout()
        fig.savefig(self.out / "mei_timeseries.png", dpi=150)
        plt.close(fig)

    def plot_variance(self):
        """Explained variance of EOF 1-3 for each season."""
        per_season = self.index.groupby("season").first()  # one row per season
        fig, ax = plt.subplots(figsize=(8, 4))
        for mode in (1, 2, 3):
            percent = per_season[f"r2_eof{mode}"] * 100
            ax.plot(per_season.label, percent, marker="o", label=f"EOF{mode}")
            for x, y in zip(per_season.label, percent):  # write the value next to each point
                ax.annotate(f"{y:.1f}", (x, y), textcoords="offset points", xytext=(0, 5), ha="center", fontsize=7)
        ax.margins(y=0.1)                              # room above the top labels
        ax.set(ylabel="Variance explained (%)", xlabel="Season", title="Variance explained per season")
        ax.legend()
        fig.tight_layout()
        fig.savefig(self.out / "variance_explained.png", dpi=150)
        plt.close(fig)

    @staticmethod
    def _map_axes(rows, columns, figsize):
        """Figure with map panels (dateline-centred with coastlines if cartopy is installed)."""
        projection = {"projection": MAP_CRS} if ccrs else {}
        return plt.subplots(rows, columns, figsize=figsize, constrained_layout=True, subplot_kw=projection)

    def _draw_map(self, ax, table, column):
        """Colour map of one variable's correlation values on the lat-lon grid, with coastlines."""
        grid = table.pivot(index="lat", columns="lon", values=column)  # rows = lat, columns = lon
        on_map = {"transform": DATA_CRS} if ccrs else {}              # tell cartopy the data are lat/lon degrees
        image = ax.pcolormesh(grid.columns, grid.index, grid, cmap="RdBu_r", vmin=-1, vmax=1,
                              shading="nearest", **on_map)
        ax.add_patch(Rectangle(NINO34_BOX[:2], *NINO34_BOX[2:], fill=False, lw=1, **on_map))  # Nino-3.4 box
        if ccrs:
            ax.set_extent([100, 290, -30, 30], crs=DATA_CRS)           # study region 30S-30N, 100E-70W
            ax.coastlines(lw=0.7)                                     # land / island outlines
            lines = ax.gridlines(draw_labels=True, lw=0.3, color="grey", alpha=0.5)
            lines.top_labels = lines.right_labels = False             # degree labels on left and bottom only
            lines.xlabel_style = lines.ylabel_style = {"size": 7}
        else:
            ax.set(xlabel="Longitude (deg E)", ylabel="Latitude (deg)", aspect="equal")
        return image

    def plot_loading(self, mode, label):
        """Loading pattern of EOF `mode` for one season: one map per variable."""
        season = self.loadings[self.loadings.label == label]  # rows of this season
        share = self.index.loc[self.index.label == label, f"r2_eof{mode}"].iloc[0]  # variance explained
        fig, axes = self._map_axes(2, 2, (14, 6))
        for letter, ax, variable in zip("abcd", axes.flat, VARIABLE_TITLES):
            image = self._draw_map(ax, season[season.variable == variable], f"corr_eof{mode}")
            ax.set_title(f"({letter}) {VARIABLE_TITLES[variable]}")
        fig.colorbar(image, ax=axes, label=f"Correlation with PC{mode}")
        fig.suptitle(f"EOF{mode} loading pattern, {label} season, {share:.1%} of variance (box = Nino-3.4)")
        fig.savefig(self.out / f"eof{mode}_loading_{label}.png", dpi=150)
        plt.close(fig)

    def plot_sst_all_seasons(self):
        """EOF1 SST pattern for each of the 12 seasons, to see how it changes through the year."""
        sst = self.loadings[self.loadings.variable == "sst"]  # SST rows only
        share = self.index.groupby("season").r2_eof1.first()  # EOF1 variance per season
        fig, axes = self._map_axes(4, 3, (15, 9))
        for ax, (number, table) in zip(axes.flat, sst.groupby("season")):  # seasons in order DJ ... ND
            image = self._draw_map(ax, table, "corr_eof1")
            ax.set_title(f"{table.label.iloc[0]} ({share[number]:.1%})")  # season name + variance
            if not ccrs:
                ax.label_outer()                       # axis labels only on the outer panels
        fig.colorbar(image, ax=axes, label="Correlation with MEI (PC1)")
        fig.suptitle("EOF1 sea surface temperature pattern for each season")
        fig.savefig(self.out / "eof1_sst_all_seasons.png", dpi=150)
        plt.close(fig)
