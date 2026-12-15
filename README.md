# Multi-Sensor Spatiotemporal Assessment of Meteorological and Agricultural Drought Dynamics in Gujarat (2001–2025)

An end-to-end geospatial Python workflow analyzing meteorological, soil-moisture, and vegetation drought across all **33 districts of Gujarat, India** (`186,827.93 km²` in `EPSG:32643`; `154,687.5 km²` stratified vegetated domain). The project separates cropland-dominated and natural-vegetation regimes using `ESA WorldCover`, evaluates drought propagation from rainfall (`CHIRPS`) through root-zone soil water (`ERA5-Land`) to canopy stress (`MODIS` 250 m and `Sentinel-2` 20 m), and validates satellite rainfall against 30 years of `IMD` 0.25° station-interpolated grids.

---

## Study Motivation & Domain Context
More than 95% of Gujarat's annual rainfall falls during the southwest monsoon (June–September), across a sharp gradient from arid Kachchh (< 350 mm/yr) to sub-humid South Gujarat (> 1,500 mm/yr). Treating the state as a single spatial average hides two major physical effects:
1. Unmasked barren salt flats in the Great and Little Rann of Kachchh (`17.3%` of pixels), water bodies, and urban centers distort state-wide vegetation indices.
2. Canal- and groundwater-irrigated plains in Central and South Gujarat decouple from moderate rainfall deficits, whereas rainfed districts in Kachchh and Saurashtra experience severe canopy collapse and multi-month recovery lags.

---

## Datasets

| Dataset | GEE / Source ID | Spatial & Temporal Coverage | Variables Used |
|---|---|---|---|
| **Administrative Boundaries** | `FAO/GAUL/2025/level2` | 33 Gujarat districts (`EPSG:4326` / `EPSG:32643`) | District polygons, 5 agro-climatic zones |
| **Land Cover Mask** | `ESA/WorldCover/v200` (2021) | 10 m aggregated to 250 m (`0.002246°`) | Cropland (`40`) & natural veg (`10,20,30`) fractions |
| **CHIRPS Precipitation** | `UCSB-CHG/CHIRPS/DAILY` | `0.05°`, Jan 1995 – Dec 2024 (360 months) | Monthly rainfall totals (`mm/month`), SPI-1/3/6 |
| **ERA5-Land Climate** | `ECMWF/ERA5_LAND/MONTHLY_AGGR` | `0.10°`, Jan 1995 – Dec 2024 (360 months) | 2 m air temperature (`°C`), 0–100 cm RZSM (`m³/m³`) |
| **MODIS Vegetation** | `MODIS/061/MOD13Q1` | 250 m seasonal (2001–2025); 1 km monthly (2015–2025) | `SummaryQA` (`0,1`) masked Kharif/Rabi & MVC NDVI |
| **Sentinel-2 L2A Hotspots** | `COPERNICUS/S2_SR_HARMONIZED` | 20 m (`EPSG:32643`), Sep–Oct 2018 & 2020 | `SCL` (`4–7`) masked `NDVI` and canopy `NDMI` |
| **IMD Gridded Rainfall** | IMD Pune via `imdlib` | `0.25°` daily → monthly, 1995–2024 (30/30 yrs) | Independent gauge-interpolated validation reference |

---

## Methodology Summary
- **Stratification & Equal-Area Accounting**: `ESA WorldCover` 10 m classes are aggregated to a 250 m grid aligned pixel-for-pixel with seasonal MODIS NDVI (`2046 × 2812`). Only pixels with `>= 50%` combined cropland + natural vegetation cover (`154,687.5 km²` total: `58.4%` cropland-dominated, `24.3%` natural-vegetation-dominated) enter stress calculations, with pixel areas evaluated in UTM Zone 43N (`EPSG:32643`).
- **Standardized Drought Indices**: `SPI-1`, `SPI-3`, and `SPI-6` are calibrated over the 30-year WMO baseline (`1995–2024`) using per-pixel, per-month two-parameter Gamma MLE (`floc=0`) with empirical zero-probability adjustment ($H(0) = 0.5q$ when $q > 0$). Depth-weighted 0–100 cm root-zone soil moisture ($\theta_{rz} = (7\theta_{L1} + 21\theta_{L2} + 72\theta_{L3})/100$) and `T2m` anomalies are standardized by calendar month against `1995–2024`.
- **QA-Masked VCI**: `MOD13Q1` pixels with `SummaryQA` in `{2, 3}` are masked prior to seasonal median compositing (`44.09%` filtered in Kharif; `3.22%` in Rabi), and pixel-wise VCI (`0–100`) is computed over 2001–2025 (Kharif) and 2001–2024 (Rabi).
- **Trends, Deseasonalized Lag Coupling & Recovery**: Pixel-wise Mann–Kendall tests (`p < 0.05`) and Sen's slopes quantify 25–30 year trends. Monthly `2015–2024` NDVI is deseasonalized by calendar month before computing Pearson $r(\tau)$ at leads $\tau \in \{0,1,2,3\}$ months against `SPI-1` and `RZSM Z`. Monthly anomalies from Jan 2017–Dec 2020 track 2018 trough depth and months-to-recovery (`NDVI Z >= -0.25σ` sustained for 2 months).
- **Sub-Pixel Diagnosis & Validation**: Sentinel-2 20 m `NDVI` and `NDMI` measure intra-MODIS heterogeneity ($\sigma_{\text{S2}}$) across rainfed **Surendranagar** and canal-irrigated **Anand**, while `CHIRPS` (`0.05°` → `0.25°` area-averaged) is validated against `IMD` `0.25°` gridded rainfall (`1995–2024`) and VCI/SPI sensitivity tests.

---

## Key Findings

| Analytical Dimension | Key Quantitative Result |
|---|---|
| **Worst Historical & Modern Droughts** | **2002**: `Sep SPI-3 = -2.50`, `RZSM Z = -1.09σ`, `Kharif VCI = 17.18%`, **`124,706.1 km²` (`80.68%`)** stressed (`VCI < 35`). **2018**: `Sep SPI-3 = -0.63`, `RZSM Z = -0.58σ`, `T2m = +0.39 °C`, `Kharif VCI = 44.17%`, **`63,265.8 km²` (`40.93%`)** stressed. |
| **Rainfed vs. Irrigated Buffering (2018)** | Rainfed group (`Kachchh, Surendranagar, Jamnagar, Rajkot, Banaskantha`): `Sep SPI-3 = -0.84`, `Cropland VCI = 35.95%`, `6,561.1 km²/district` stressed (`Kachchh VCI = 14.29%`). Irrigated group (`Anand, Kheda, Vadodara, Bharuch, Surat`): `Sep SPI-3 = -0.38`, `Cropland VCI = 58.84%`, `701.8 km²/district` stressed (`Anand = 68.92%`, `Kheda = 71.52%`). |
| **25–30 Year Trends (`p < 0.05`)** | Significant greening covers **`68.87%`** of valid Gujarat in Kharif (`2001–2025`, `+0.00484 NDVI/yr`) and **`79.23%`** in Rabi (`2001–2024`, `+0.00486 NDVI/yr`; `77.40%` on cropland). CHIRPS monsoon rainfall increased **`+11.10 mm/yr`** (`84.0%` of state significant); Kharif `T2m` showed `0.0%` significant trend (`-0.0034 °C/yr`). |
| **Moisture–Vegetation Coupling** | `RZSM Z` couples nearly twice as strongly to deseasonalized `NDVI Z` (`mean r_max = 0.525`, `83.3%` significant; `0.685` in Kachchh) as `SPI-1` (`mean r_max = 0.290`), with `89.1%` of RZSM-coupled pixels peaking at $\tau^* = 0$ months. |
| **2018 Drought Recovery Time** | Rainfed `Kachchh` (`-1.89σ`) and `South Gujarat` (`-1.39σ`) took **`11 months`** (`2018-09/10` → `2019-08/09`) and `Saurashtra` took **`8 months`** to recover (`>= -0.25σ`), whereas canal-buffered `Central Gujarat` recovered in **`1 month`**. |
| **Sub-Pixel Sentinel-2 Diagnosis** | Rainfed **Surendranagar** dropped by $\Delta\text{NDVI} = -0.0590$ and $\Delta\text{NDMI} = -0.0624$ in 2018 vs. 2020; irrigated **Anand** held $\Delta\text{NDVI} = +0.0475$ and $\Delta\text{NDMI} = -0.0092$. Intra-MODIS 20 m spread averaged $\sigma_{\text{S2}} = 0.107–0.138$. |
| **CHIRPS vs. IMD `0.25°` Validation** | Across 30 years (`1995–2024`), state Jun–Oct totals match closely (`r = 0.9056`, `R² = 0.8201`, `RMSE = 94.41 mm`, `Bias = -2.39%`); state `Sep SPI-3` reaches `r = 0.9259` (`87.2%` pixel-level `SPI-3 <= -1.0` agreement). |
| **Sensitivity Checks** | Varying VCI cutoffs (`<25`, `<35`, `<40`) shifts 2018 stressed area from `30.58%` to `40.93%` to `46.23%`. Shortening SPI calibration from `1995–2024` to `2010–2024` shifts 2018 `Sep SPI-3` by `-0.75` (`-0.63` → `-1.38`) due to the wetting trend. |

---

## Visual Results

| Figure | Description |
|---|---|
| ![Study Area and Land-Cover Stratification](outputs/figures/fig01_study_area_and_landcover_stratification.png) | **Fig. 1** — Gujarat's 33 districts across five agro-climatic zones (`FAO GAUL 2025`) and `ESA WorldCover v200` 250 m stratification (`58.4%` cropland, `24.3%` natural vegetation, `17.3%` masked Rann/barren/urban/water). |
| ![Multi-Indicator Drought Comparison](outputs/figures/fig02_multi_indicator_drought_comparison.png) | **Fig. 2** — Spatial comparison of `Sep SPI-3`, Kharif `0–100 cm RZSM Z`, Kharif `T2m` anomaly, and 250 m `VCI` across deficit years (`2015`, `2018`) and the `2020` wet benchmark. |
| ![Sub-Regional Drought Divergence](outputs/figures/fig03_subregional_drought_divergence.png) | **Fig. 3** — Sub-regional `Cropland VCI` boxplots, district `Sep SPI-3` vs. `Cropland VCI` scatter (`r = 0.12`), and rainfed vs. canal/groundwater-irrigated contrast in 2018. |
| ![Spatiotemporal Mann-Kendall Trends](outputs/figures/fig04_spatiotemporal_trends_mann_kendall.png) | **Fig. 4** — Pixel-wise Sen's slopes with `p < 0.05` stippling for Kharif NDVI (`2001–2025`), Rabi NDVI (`2001–2024`), monsoon CHIRPS precipitation (`1995–2024`), and Kharif `T2m` (`1995–2024`). |
| ![Lagged Moisture-Vegetation Coupling](outputs/figures/fig05_lagged_moisture_vegetation_coupling.png) | **Fig. 5** — Peak deseasonalized `RZSM Z -> NDVI Z` Pearson correlation (`r_max`, `p < 0.05`), optimal lead time ($\tau^*$), and sub-regional lag decay curves (`0–3` months) vs. `SPI-1`. |
| ![Drought Propagation and Recovery 2017-2020](outputs/figures/fig06_drought_propagation_and_recovery_2017_2020.png) | **Fig. 6** — 48-month propagation from `SPI-3` through `RZSM Z` and `T2m Z` into deseasonalized `NDVI Z` during the 2018 drought and 2019–2020 recovery. |
| ![Sentinel-2 Sub-Pixel Hotspot Diagnosis](outputs/figures/fig07_sentinel2_subpixel_hotspot_diagnosis.png) | **Fig. 7** — 20 m `Sentinel-2` `NDVI` (with 250 m MODIS pixel grids) and canopy `NDMI` comparing rainfed Surendranagar vs. canal-irrigated Anand in 2018 and 2020. |
| ![CHIRPS vs IMD Validation](outputs/figures/fig08_chirps_imd_validation.png) | **Fig. 8** — Validation of CHIRPS (`0.05°` upscaled to `0.25°`) against `IMD` `0.25°` gridded Jun–Oct monsoon totals (`1995–2024`) across Gujarat and its five sub-regions. |

---

## Repository Structure

```text
RS_PROJECT_4/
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
    └── tables/                              # 11 CSV summary and validation tables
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
