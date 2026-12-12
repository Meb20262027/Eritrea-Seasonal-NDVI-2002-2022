# Eritrea-Seasonal-NDVI-2002-2022
Google Earth Engine scripts for seasonal MODIS NDVI analysis and vegetation trend assessment in Eritrea (2002–2022).
# Eritrea seasonal NDVI, 2002–2022

Code for: "[Seasonal MODIS NDVI dynamics, trends and cross-product consistency in a data-scarce dryland: Eritrea, 2002-2022]" ([Mebrahtom Zerom Gebreyesus], [Scientif Reports]).

## Contents
| File | Purpose |
|---|---|
| 01_MODIS_Monthly_NDVI.js | Monthly MODIS NDVI composites |
| 02_MODIS_NDVI_Seasonal.js | Seasonal mean NDVI maps and national-mean series |
| 03_..., 04_... | RMSE and bias against MODIS EVI and Landsat NDVI |
| 05_Trend_Analysis_TFPW_MK.js | Annual TFPW-MK trend, Theil–Sen slope |
| 06_MODIS_Seasonal_TFPW_MK.js | Seasonal TFPW-MK trend, Theil–Sen slope |
| 07_Landsat_NDVI.js | Landsat NDVI processing |
| R/ | Validation metrics, Kruskal–Wallis/Dunn tests |

## Data sources (Google Earth Engine)
- MODIS MOD13Q1 v6.1: `MODIS/061/MOD13Q1` (SummaryQA ≤ 1)
- Landsat 7/8/9 C2 L2: `LANDSAT/LE07/C02/T1_L2`, `LANDSAT/LC08/C02/T1_L2`, `LANDSAT/LC09/C02/T1_L2`
- [Rainfall, soil moisture, LST, SOC, DEM IDs and versions from Table 1]

## Key parameters
YEAR_START = 2002, YEAR_END = 2022; seasons: winter = Dec(t−1)–Feb(t), spring MAM, summer JJA, autumn SON; ALWAYS_PREWHITEN = false; significance |Z| > 1.96.

## Boundary
Scripts expect an Eritrea boundary asset. Replace `[ASSET PATH]` with your own or [public source].

## Run order
Run 01 → 07 in the Earth Engine Code Editor, export results, then run the R scripts on the exports. R version and packages: see `R/sessionInfo.txt`.

## Citation
See CITATION.cff. Archived release: https://doi.org/[DOI]

## Licence
MIT (code).
