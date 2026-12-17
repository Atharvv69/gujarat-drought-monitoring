# Multi-Sensor Spatiotemporal Assessment of Meteorological and Agricultural Drought Dynamics in Gujarat (2001–2025)

A reproducible geospatial Python workflow analyzing meteorological, root-zone soil moisture, and vegetation drought dynamics across all **33 districts of Gujarat, India** (`186,827.93 km²` in `EPSG:32643`; `154,687.5 km²` stratified vegetated domain). The pipeline separates cropland-dominated and natural-vegetation regimes using `ESA WorldCover`, compares precipitation (`CHIRPS`) and soil-moisture (`ERA5-Land`) coupling to deseasonalized canopy anomalies (`MODIS`), diagnoses sub-pixel heterogeneity (`Sentinel-2` 20 m), and validates `CHIRPS` against 30 years of `IMD` `0.25°` station-interpolated grids.

---

## Study Motivation & Domain Context
More than 95% of Gujarat's annual rainfall occurs during the southwest monsoon (June–September), spanning a steep climatic gradient from arid Kachchh (`< 350 mm/yr`) to sub-humid South Gujarat (`> 1,500 mm/yr`). Analyzing state-wide averages obscures two physical factors:
1. Unmasked barren salt flats in the Great and Little Rann of Kachchh (`17.3%` of pixels), water bodies, and urban surfaces distort state-wide vegetation indices.
2. Multi-decadal canopy greening (`2001–2025`) creates strong upward drift in fixed-baseline raw `VCI`, biasing cross-year drought comparisons unless vegetation indices are detrended (`dVCI`) and stratified across Gujarat's agro-climatic zones.

---

## Datasets

| Dataset | Source / Collection ID | Spatial & Temporal Coverage | Variables Used |
|---|---|---|---|
| **Administrative Boundaries** | `FAO/GAUL/2025/level2` | 33 Gujarat districts (`EPSG:4326` / `EPSG:32643`) | District polygons, 5 agro-climatic zones |
| **Land Cover Mask** | `ESA/WorldCover/v200` (2021) | 10 m aggregated to 250 m (`0.002246°`) | Cropland (`40`) & natural veg (`10,20,30`) fractions |
| **CHIRPS Precipitation** | `UCSB-CHG/CHIRPS/DAILY` | `0.05°`, Jan 1995 – Dec 2024 (360 months) | Monthly totals (`mm/month`), SPI-1 / SPI-3 / SPI-6 |
| **ERA5-Land Climate** | `ECMWF/ERA5_LAND/MONTHLY_AGGR` | `0.10°`, Jan 1995 – Dec 2024 (360 months) | 2 m air temperature (`°C`), 0–100 cm RZSM (`m³/m³`) |
| **MODIS Vegetation** | `MODIS/061/MOD13Q1` | 250 m seasonal (2001–2025); 1 km monthly (2015–2025) | `SummaryQA` (`0,1`) masked Kharif/Rabi & MVC NDVI |
| **Sentinel-2 L2A Hotspots** | `COPERNICUS/S2_SR_HARMONIZED` | 20 m (`EPSG:32643`), Sep–Oct 2018 & 2020 | `SCL` (`4–7`) masked `NDVI` and canopy `NDMI` |
| **IMD Gridded Rainfall** | IMD Pune via `imdlib` | `0.25°` daily → monthly, 1995–2024 (30/30 yrs) | Independent gauge-interpolated validation reference |

---

## Methodology Summary
- **Stratification & Equal-Area Accounting**: `ESA WorldCover` 10 m classes are aggregated to a 250 m grid aligned pixel-for-pixel with seasonal `MODIS NDVI` (`2046 × 2812`). Only pixels with `>= 50%` combined cropland + natural vegetation cover (`154,687.5 km²` total: `58.4%` cropland-dominated, `24.3%` natural-vegetation-dominated) enter stress accounting, with pixel areas evaluated in UTM Zone 43N (`EPSG:32643`).
- **Standardized Climate Indices**: `SPI-1`, `SPI-3`, and `SPI-6` are calibrated over the 30-year WMO baseline (`1995–2024`) using per-pixel, per-month two-parameter Gamma MLE (`floc=0`) with empirical zero-probability adjustment ($H(0) = 0.5q$ when $q > 0$). Depth-weighted 0–100 cm root-zone soil moisture ($\theta_{rz} = (7\theta_{L1} + 21\theta_{L2} + 72\theta_{L3})/100$) and `T2m` anomalies are standardized by calendar month against `1995–2024`.
- **QA-Masked & Detrended Vegetation Condition (`dVCI`)**: `MOD13Q1` pixels with `SummaryQA` in `{2, 3}` are masked prior to seasonal median compositing (`44.09%` filtered in Kharif; `3.22%` in Rabi). Because `2001–2025` exhibits strong multi-decadal greening (`+1.56 VCI pts/yr`), fixed-baseline **raw VCI** inflates stress in early years and suppresses stress in recent years. Cross-year drought severity rankings therefore use **linearly detrended VCI (`dVCI`)**, obtained by removing each pixel's OLS linear NDVI trend prior to `[0, 100]` normalization (raw `VCI` is retained alongside `dVCI` as a diagnostic).
- **BH-FDR Trends, Bonferroni Lag Coupling & Seasonal Propagation**: Pixel-wise Mann–Kendall tests and Sen's slopes quantify 25–30 year trends under **Benjamini–Hochberg False Discovery Rate (BH-FDR, `q < 0.05`)** control across valid domain pixels. Monthly `2015–2024` NDVI is deseasonalized by calendar month before evaluating lagged Pearson $r(\tau)$ at $\tau \in \{0, 1, 2, 3\}$ months against `SPI-1`, `SPI-3`, and `RZSM Z` with **Bonferroni adjustment** ($p_{\text{adj}} = \min(1, 4p) < 0.05$), reporting unbiased all-pixel mean $r_{\max}$ alongside significant-only means. Monthly anomalies from Jan 2017–Dec 2020 trace seasonal drought propagation and post-2018 monsoon return.
- **Independent Meteorological Validation & Qualitative Sub-Pixel Diagnosis**: `CHIRPS` (`0.05°` upscaled to `0.25°`) is independently validated against `IMD` `0.25°` gridded rainfall (`1995–2024`) using continuous skill, categorical drought skill (`POD`, `FAR`, `CSI`, `HSS`), and a 30-year monsoon trend cross-check. `Sentinel-2` 20 m `NDVI` and `NDMI` provide qualitative sub-pixel heterogeneity diagnosis ($\sigma_{\text{S2}}$) over Surendranagar and Anand, while historical drought declarations provide contextual record comparison.

---

## Key Findings

| Analytical Dimension | Validated Quantitative Result |
|---|---|
| **VCI Stationarity Fix (`2001–2025`)** | Raw Kharif `VCI` drifts strongly with time (`r = 0.7852`, `+1.56 pts/yr`, `p = 0.000003`); detrended `dVCI` removes temporal drift (`r = -0.0000`, `0.00 pts/yr`, `p = 0.9999`) while preserving correlation with `Sep SPI-3` (`r = 0.5354`; `0.6193` on natural vegetation). |
| **Detrended Drought Rankings (`dVCI < 35%`)** | **2002**: `56.7%` (`87,547 km²`, `dVCI = 32.6%`; raw `VCI` was `80.7%` / `124,706 km²`). **2012**: `52.5%` (`81,110 km²`, `dVCI = 35.6%`; raw `53.9%` / `83,272 km²`). **2018**: `51.8%` (`80,098 km²`, `dVCI = 35.4%`; raw `40.9%` / `63,266 km²`). Normal-rain `2004` (`Sep SPI-3 = -0.11`) drops from `64.9%` (raw) to `34.2%` (`52,875 km²`) under `dVCI`. |
| **Sub-Regional Contrast (`2018`)** | Western arid/semi-arid group (`Kachchh, Surendranagar, Jamnagar, Rajkot, Banaskantha`): `Sep SPI-3 = -0.84`, `Cropland dVCI = 26.5%` (`36.0%` raw), `7,843 km²/district` stressed (`Kachchh dVCI = 6.2%`). Central/southern group (`Anand, Kheda, Vadodara, Bharuch, Surat`): `Sep SPI-3 = -0.38`, `Cropland dVCI = 53.2%` (`58.8%` raw), `986 km²/district` stressed (`Anand dVCI = 62.7%`, `Kheda dVCI = 65.2%`). *(No external irrigation mask applied; rainfall deficits differed and Banaskantha also relies substantially on groundwater.)* |
| **25–30 Year Trends (BH-FDR `q < 0.05`)** | Significant greening under BH-FDR covers **`64.39%`** (`68.87%` raw `p < 0.05`) in Kharif (`2001–2025`, `+0.00484 NDVI/yr`) and **`78.33%`** (`79.23%` raw) in Rabi (`2001–2024`, `+0.00486 NDVI/yr`; `76.45%` cropland). CHIRPS monsoon rainfall shows `+11.10 mm/yr` (`78.82%` BH-FDR vs. `84.01%` raw); ERA5 `T2m` shows `0.00%` significant area (`-0.0034 °C/yr`). |
| **3-Driver Lag Coupling (`2015–2024`, Bonf. `p_adj < 0.05`)** | Across **all valid pixels (unbiased)**: `RZSM Z` reaches **`mean r_max = 0.4983`** (`79.9%` Bonf. significant, `sig-only = 0.5379`, `89.5%` peaking at $\tau^* = 0$ mo), outperforming **`SPI-3`** (`all-pixel = 0.3005`, `65.6%` significant, `sig-only = 0.3607`) and **`SPI-1`** (`all-pixel = 0.2563`, `55.7%` significant, `sig-only = 0.3141`). |
| **2017–2020 Seasonal Propagation** | Arid `Kachchh` reached peak deseasonalized canopy deficit (`-1.89σ`) in `2018-09` and returned above `-0.25σ` with the next summer monsoon in `2019-08` (spanning the climatological Oct–Jun dry season). `Central Gujarat` maintained above-normal Kharif condition (`dVCI = 56.1%`, raw `VCI = 65.5%`) and experienced no agricultural drought in 2018. |
| **Qualitative Sub-Pixel Diagnosis (`Sentinel-2`)** | Within the `Surendranagar` focus window, mean 20 m `NDVI` fell by `Δ = -0.059` and `NDMI` by `Δ = -0.062` in 2018 vs. 2020, whereas `Anand` held `ΔNDVI = +0.048` and `ΔNDMI = -0.009`. Intra-MODIS 20 m heterogeneity averaged `σ_S2 = 0.107–0.138`. |
| **Independent Validation (`CHIRPS` vs. `IMD 0.25°`)** | **Continuous (`1995–2024`)**: State Jun–Oct `r = 0.9056`, `R² = 0.8201`, `RMSE = 94.4 mm`, `Bias = -2.39%` (regional bias `-20.79%` in Kachchh to `+13.40%` in Central Gujarat); pixel-level `Sep SPI-3` `r = 0.7581` (`state r = 0.9259`). For `2002`, `IMD Sep SPI-3 = -1.67` vs. `CHIRPS = -2.50`. **Categorical (`Sep SPI-3 <= -1.0`, `n = 7,890`, `16.0%` base rate)**: `POD = 0.560`, `FAR = 0.391`, `CSI = 0.412`, `HSS = 0.508`, `Accuracy = 0.872`. **Trend cross-check**: State Jun–Oct slopes align (`IMD +10.75 mm/yr, p = 0.035` vs. `CHIRPS +11.30 mm/yr, p = 0.010`), but `CHIRPS` overstates wetting in `Central Gujarat` (`+9.72 mm/yr` vs. `IMD +1.47 mm/yr`). |
| **Sensitivity Checks** | Varying raw VCI cutoffs (`<25`, `<35`, `<40`) shifts 2018 stressed area from `30.6%` to `40.9%` to `46.2%`. Shortening SPI calibration from `1995–2024` to `2010–2024` shifts 2018 `Sep SPI-3` by `-0.75` (`-0.63` → `-1.38`) due to the wetting trend. |

---

## Limitations & Scope Caveats
1. **Static Land-Cover Mask**: Stratification relies on the single-epoch `2021 ESA WorldCover` product and does not capture 2001–2025 cropland expansion, urbanization, or Rann shoreline shifts.
2. **No Explicit Irrigation-Extent Layer**: Sub-regional contrasts compare administrative agro-climatic district groups without an external canal/borewell command-area mask; groundwater-irrigated western/northern districts (`Banaskantha`) and differences in meteorological forcing (`Sep SPI-3`) confound pure causal attribution.
3. **Reanalysis Soil Moisture Physics**: `ERA5-Land` (`0.10°`) lacks representation of anthropogenic canal diversions, groundwater pumping, and reservoir releases.
4. **Single-Sensor MODIS Drift Check**: Post-2020 `MODIS Terra (MOD13Q1)` calibration/orbital-drift behavior was not cross-checked against `MODIS Aqua (MYD13Q1)`.
5. **No Ground Yield Validation**: Satellite vegetation stress (`VCI`/`dVCI`) and canopy `NDMI` are evaluated against climate grids and historical scarcity records rather than plot- or district-level crop yield statistics.

---

## Visual Results

| Figure | Description |
|---|---|
| ![Study Area and Land-Cover Stratification](outputs/figures/fig01_study_area_and_landcover_stratification.png) | **Fig. 1** — Gujarat's 33 districts across five agro-climatic zones (`FAO GAUL 2025`) and `ESA WorldCover v200` 250 m stratification (`58.4%` cropland, `24.3%` natural vegetation, `17.3%` masked Rann/barren/urban/water). |
| ![Multi-Indicator Drought Comparison](outputs/figures/fig02_multi_indicator_drought_comparison.png) | **Fig. 2** — Spatial comparison of `Sep SPI-3`, Kharif `0–100 cm RZSM Z`, Kharif `T2m` anomaly, 250 m raw `VCI`, and detrended `dVCI` across deficit years (`2015`, `2018`) and the `2020` wet benchmark. |
| ![Sub-Regional Drought Divergence](outputs/figures/fig03_subregional_drought_divergence.png) | **Fig. 3** — Sub-regional `Cropland dVCI` boxplots, district `Sep SPI-3` vs. `Cropland dVCI` scatter (`r = -0.03`), and 2018 contrast across western arid/semi-arid and central/southern district groups. |
| ![Spatiotemporal Mann-Kendall Trends](outputs/figures/fig04_spatiotemporal_trends_mann_kendall.png) | **Fig. 4** — Pixel-wise Sen's slopes with BH-FDR `q < 0.05` stippling for Kharif NDVI (`2001–2025`), Rabi NDVI (`2001–2024`), monsoon CHIRPS precipitation (`1995–2024`), and Kharif `T2m` (`1995–2024`). |
| ![Lagged Moisture-Vegetation Coupling](outputs/figures/fig05_lagged_moisture_vegetation_coupling.png) | **Fig. 5** — Peak deseasonalized `RZSM Z -> NDVI Z` Pearson correlation (`r_max`, Bonferroni `p_adj < 0.05`), optimal lead time ($\tau^*$), and sub-regional lag curves (`0–3` months) for `RZSM Z`, `SPI-3`, and `SPI-1` with `±0.5 Spatial SD` envelope. |
| ![Drought Propagation and Monsoon Return 2017-2020](outputs/figures/fig06_drought_propagation_and_recovery_2017_2020.png) | **Fig. 6** — 48-month seasonal drought propagation from `SPI-3` through `RZSM Z` and `T2m Z` into deseasonalized `NDVI Z` during `2018–2019` and next-monsoon return in `2019–2020`. |
| ![Sentinel-2 Sub-Pixel Hotspot Diagnosis](outputs/figures/fig07_sentinel2_subpixel_hotspot_diagnosis.png) | **Fig. 7** — Qualitative sub-pixel diagnosis using 20 m `Sentinel-2` `NDVI` (with 250 m MODIS grids) and canopy `NDMI` in Surendranagar and Anand for 2018 vs. 2020. |
| ![CHIRPS vs IMD Validation](outputs/figures/fig08_chirps_imd_validation.png) | **Fig. 8** — Independent meteorological validation of CHIRPS (`0.25°`) against `IMD` `0.25°` gridded rainfall (`1995–2024`): Jun–Oct scatter, monsoon anomaly & Sen's slope cross-check, sub-regional RMSE/r, and categorical drought skill (`Sep SPI-3 <= -1.0`). |

---

## Repository Structure

```text
gujarat-drought-monitoring/
├── .gitignore
├── README.md
├── requirements.txt
├── src/
│   ├── __init__.py
│   └── drought_utils.py
├── notebooks/
│   ├── 01_data_acquisition_and_preprocessing.ipynb
│   ├── 02_multi_indicator_drought_analysis.ipynb
│   ├── 03_spatiotemporal_trends_and_lag_dynamics.ipynb
│   └── 04_sentinel2_hotspots_and_validation.ipynb
├── data/                                    # Local cubes & IMD grids (git-ignored; see data/README.md)
│   └── README.md
└── outputs/
    ├── figures/                             # fig01_*.png .. fig08_*.png
    └── tables/                              # 12 CSV summary and validation tables
```

---

## Reproducibility Instructions
1. **Environment**: Install dependencies from `requirements.txt` (`Python >= 3.11`, tested on `Python 3.14.10` with `rasterio 1.5.2`, `rioxarray 0.25.2`, `xarray`, `geopandas`, `earthengine-api`, `imdlib`, `pymannkendall`).
2. **Google Earth Engine Setup**: Run `earthengine authenticate` and update `DEFAULT_EE_PROJECT` in `src/drought_utils.py` (or pass your Google Cloud project ID to `init_ee(...)`).
3. **Execute Notebooks in Order**:
   ```bash
   python -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=1800 notebooks/01_data_acquisition_and_preprocessing.ipynb
   python -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=1800 notebooks/02_multi_indicator_drought_analysis.ipynb
   python -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=1800 notebooks/03_spatiotemporal_trends_and_lag_dynamics.ipynb
   python -m nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=1800 notebooks/04_sentinel2_hotspots_and_validation.ipynb
   ```
   Notebook `04` automatically downloads `1995–2024` `0.25°` daily gridded rainfall from IMD Pune into `data/imd_rain/` via `imdlib`.
