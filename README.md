# Rebuilding the Multivariate ENSO Index (MEI) from ERA-Interim
 
**Climatology Group · Group 4**
 
This project rebuilds an MEI-type index of the El Niño–Southern Oscillation (ENSO) from four ERA-Interim fields: sea-level pressure (SLP), sea surface temperature (SST), and the 10 m zonal (U10) and meridional (V10) winds. It then tests the result against NOAA's published MEI.v2. NOAA's index also uses outgoing longwave radiation (OLR); this project leaves OLR out to see whether four variables are enough.
 
## Method in brief
 
| Step | Tool | What happens |
|---|---|---|
| 1. Data | ERA-Interim | Monthly means, Jan 1979 – Mar 2017, 30°S–30°N, 100°E–70°W |
| 2. Seasons | Python (xarray, pandas, NumPy) | 12 overlapping bimonthly seasons (DJ, JF … ND); DJ takes the year of its January |
| 3. Anomalies | Python | Relative to each season's 1980–2016 mean (n = 37 years) |
| 4. Regrid | Python | 6° × 6° blocks; blocks without SST (land) removed from all variables |
| 5. EOF | Fortran + [FSML](https://github.com/sebastian-mutz/fsml) `fsml_eof` | Columns standardised to unit variance, weighted by √cos φ, then decomposed |
| 6. MEI | Python | PC1 standardised within each season; sign set so MEI > 0 means El Niño |
| 7. Validation | Python | Correlation with Niño 3.4 and with NOAA MEI.v2 |
 
The EOF step solves
 
```
C  = 1/(n-1) · Zwᵀ Zw        (covariance of the weighted, standardised anomalies)
C E = E Λ                     (E = spatial patterns, Λ = eigenvalues)
PC = Zw E                     (principal component time series)
r²_k = λ_k / Σ λ_i            (fraction of variance explained by mode k)
```
 
## Usage
 
```bash
# main program, run the whole fortran module and return the result in csv and png
python main.py path/dir/
```
 
Example output:
 
```text
Prepared 12 seasons x 37 years x 1192 columns (6 deg blocks, 1980-2016)
  DJ: EOF1 explains 31.4% of the variance
  JF: EOF1 explains 30.7% of the variance
  FM: EOF1 explains 28.1% of the variance
  MA: EOF1 explains 25.0% of the variance
  AM: EOF1 explains 21.8% of the variance
  MJ: EOF1 explains 18.7% of the variance
  JJ: EOF1 explains 21.3% of the variance
  JA: EOF1 explains 26.3% of the variance
  AS: EOF1 explains 29.4% of the variance
  SO: EOF1 explains 31.0% of the variance
  ON: EOF1 explains 29.9% of the variance
  ND: EOF1 explains 29.6% of the variance

Variance explained (%) by EOF 1-3, per season:
label      DJ    JF    FM    MA    AM    MJ    JJ    JA    AS    SO    ON    ND
r2_eof1  31.4  30.7  28.1  25.0  21.8  18.7  21.3  26.3  29.4  31.0  29.9  29.6
r2_eof2  11.3  13.6  14.9  15.0  14.1  12.4  11.4  12.2  11.8  10.8  11.4  10.9
r2_eof3   8.2   7.1   7.5   7.6   7.5   7.9   8.2   7.7   7.5   7.2   7.1   8.2

Correlation MEI vs Nino-3.4: 0.90 (all seasons pooled), 0.90 to 0.96 per season
Results saved in /Users/akmal/Library/CloudStorage/OneDrive-UniversityofGlasgow/4_gla/EARTH5019-Theoretical and Applied Climatology/ClimatologyGroup4Project/output
```
 
## Results
 
- **The MEI captures ENSO.** It follows Niño 3.4 at r = 0.90 and peaks in the 1982–83, 1997–98 and 2015–16 El Niños and the 1988–89, 1998–99 and 2010–11 La Niñas.
- **It agrees with NOAA.** Correlation with MEI.v2 is 0.8644 (p < 0.001), with a small negative bias of −0.0195.
- **EOF1 is the Bjerknes feedback.** In DJ the pattern shows warm central–eastern SST, an SLP see-saw, weakened trade winds and winds converging on the equator.
- **The signal is seasonal.** EOF1 explains 31.4% of the variance in DJ but only 18.7% in MJ, consistent with ENSO's spring phase-locking.
- **EOF2 and EOF3 add nuance, not new physics.** EOF2 resembles the Pacific meridional mode and responds to extreme El Niños (ENSO nonlinearity). EOF3 resembles the South Pacific meridional mode and holds the long-term trend, because the data were not detrended.
## Limitations
 
The 6° blocks smooth small-scale structure, a few Caribbean blocks remain in the domain, and 37 years of data limit how well EOF2 and EOF3 separate. Adding OLR, a finer grid, an Atlantic mask and detrending would improve the index.
 
## Data sources
 
- ERA-Interim reanalysis: Dee, D.P. et al. (2011), *Q. J. R. Meteorol. Soc.*, 137, 553–597.
- NOAA MEI.v2: <https://psl.noaa.gov/enso/mei/>
- FSML: Mutz, S.G. (2025), *Journal of Open Source Software*, 10(116), 9058.
 
