# Multi-Source Machine Learning for Urban Heat Analysis and Green Infrastructure Planning in Riyadh

[![GEE](https://img.shields.io/badge/Google%20Earth%20Engine-Ready-green)](https://earthengine.google.com/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**Companion repository for:** *Multi-Source Machine Learning for Urban Heat Analysis and Green Infrastructure Planning in Riyadh*

Submitted to: Sustainable Cities and Society (March 2026)

---

## Repository Structure

```
├── notebooks/
│   └── Riyadh_Urban_Heat_Analysis.ipynb   # Main analysis notebook (GEE + Python)
├── code/
│   ├── riyadh_thermal_analysis.js         # GEE JavaScript: core LST analysis
│   ├── green_corridor_analysis.js         # GEE JavaScript: corridor vs parks
│   ├── dust_heat_analysis.js              # GEE JavaScript: AOD-LST relationship
│   └── model_validation.js               # GEE JavaScript: spatial cross-validation
├── figures/                               # Publication figures (1–7)
└── README.md
```

## Quick Start

### Jupyter Notebook

```bash
git clone https://github.com/[username]/riyadh-urban-heat.git
cd riyadh-urban-heat
pip install earthengine-api matplotlib numpy pandas scikit-learn shap
earthengine authenticate
jupyter notebook notebooks/Riyadh_Urban_Heat_Analysis.ipynb
```

### Google Earth Engine (JavaScript)

1. Open [GEE Code Editor](https://code.earthengine.google.com/)
2. Paste the contents of any script from `code/`
3. Click **Run**

## Key Results

| Metric | Value | Description |
|--------|-------|-------------|
| Model R² | 0.687 ± 0.02 | Spatially-blocked cross-validation (10 iterations) |
| RMSE | 1.12 ± 0.05°C | Prediction error |
| Validation bias | +0.73°C | Against 12 in-situ weather stations |
| NDVI-only R² | 0.312 | Baseline comparison |
| Improvement | +120% | Multi-source fusion over NDVI-only |
| Corridor efficiency | +18% | Linear corridors vs isolated parks |
| Projected cooling | 2.1°C (90% CI: 1.4–2.9°C) | Green Riyadh 2030 moderate scenario |
| Avoided deaths | 127/year (90% CI: 89–165) | Health impact under full implementation |

## Data Sources

| Dataset | GEE Asset ID | Resolution |
|---------|--------------|------------|
| Landsat 8/9 LST | `LANDSAT/LC08/C02/T1_L2` | 30/100 m |
| Sentinel-2 | `COPERNICUS/S2_SR_HARMONIZED` | 10–20 m |
| Dynamic World | `GOOGLE/DYNAMICWORLD/V1` | 10 m |
| WUDAPT LCZ | Global v1 | 100 m |
| SRTM Elevation | `USGS/SRTMGL1_003` | 30 m |
| MODIS LST | `MODIS/061/MOD11A2` / `MYD11A2` | 1 km |
| MODIS AOD | `MODIS/061/MCD19A2_GRANULES` | 1 km |

LCZ data: [WUDAPT](https://www.wudapt.org)
Weather station data: available upon request from the Saudi Meteorological Authority.

## Citation

```bibtex
@article{alfadhly2026riyadh,
  title={Multi-Source Machine Learning for Urban Heat Analysis
         and Green Infrastructure Planning in Riyadh},
  author={Alfadhly, Abdullah and Alheilali, Abdulaziz},
  journal={Sustainable Cities and Society},
  year={2026},
  note={Under review}
}
```

## License

This project is licensed under the MIT License.

## Acknowledgments

- Google Earth Engine for cloud computing resources
- Royal Commission for Riyadh City for urban boundary data
- Saudi Meteorological Authority for in-situ temperature records
- WUDAPT project for Local Climate Zone data

---

**Contact:** aalfadhly@psu.edu.sa
