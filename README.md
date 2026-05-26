# ENM Model Scripts — *Ophisops elegans* Ecological Niche Modelling

Reproducible R and Python scripts for the full ecological niche modelling (ENM) workflow used in:

> Kuyucu AC. *From Past to Future: The Impact of Climate Change on Snake Eyed Lizard, Ophisops elegans.* Zoology in the Middle East (2026).

The pipeline models the climatic niche of *Ophisops elegans* using Maxent via the **kuenm** R package, with projections to the Last Glacial Maximum (LGM; 5 PMIP3 GCMs via CHELSA) and two future emission scenarios (SSP3-7.0 and SSP5-8.5; 5 CMIP6 GCMs each).

---

## Repository structure

```
ENM_Model_Scripts/
├── Preparing_climate_data/
│   └── clip_convert_extract_v2.ipynb   # CHELSA raster clipping, conversion, and extraction
├── Pre_modelling_works/
│   ├── out_continents_or_M_revised.R          # Occurrence filtering (water bodies, M space)
│   ├── variable_correlation_vif_selection.R   # Correlation analysis and VIF-based variable selection
│   ├── thinning_split_train_test_revised.R    # Spatial thinning and three-way data split
│   └── masking_variables_with_M_200km.R       # 200 km buffer M space construction and masking
└── Kuenm/
    ├── kuenm_full_workflow.R   # Complete kuenm modelling pipeline (Steps 1–5)
    └── Locations/              # Occurrence CSV files
        ├── Oelegans_joint.csv  # Train + cross-validation set (kuenm calibration)
        ├── Oelegans_train.csv  # Training set only
        ├── Oelegans_test.csv   # Cross-validation test set
        └── Oelegans_ind.csv    # Independent test set (final model evaluation)
```

---

## Workflow overview

### 1. Prepare climate data (`Preparing_climate_data/`)

`clip_convert_extract_v2.ipynb` — Clips CHELSA bioclimatic rasters to the study extent, converts them to ASCII format compatible with Maxent, and organises files by scenario (current, LGM, SSP3-7.0, SSP5-8.5). Requires `rasterio` and `fiona`.

### 2. Pre-modelling data preparation (`Pre_modelling_works/`)

Run scripts in the following order:

| Step | Script | Purpose |
|------|--------|---------|
| 2a | `out_continents_or_M_revised.R` | Remove records on water bodies, outside study rasters, or outside M space |
| 2b | `variable_correlation_vif_selection.R` | Pairwise correlation + VIF-based elimination of collinear variables |
| 2c | `thinning_split_train_test_revised.R` | 5 km spatial thinning (spThin); 60/30/10% three-way split |
| 2d | `masking_variables_with_M_200km.R` | Build 200 km circular buffer M space; mask bioclimatic variables |

### 3. Ecological niche modelling (`Kuenm/`)

`kuenm_full_workflow.R` — Runs the complete kuenm pipeline in five sequential steps:

| Step | Function | Description |
|------|----------|-------------|
| 1 | `kuenm_cal` | 250 candidate models: 50 regularisation multipliers × 5 feature class sets |
| 2 | `kuenm_ceval` | pROC null model test + omission rate + AICc model selection |
| 3 | `kuenm_mod` | Final model: 10 bootstrap replicates, projected to LGM + SSP futures |
| 4 | `kuenm_feval` | Independent test set evaluation |
| 5 | `kuenm_mmop` | MOP extrapolation risk analysis for all 15 projection scenarios |

---

## Requirements

### R packages

```r
install.packages(c("kuenm", "raster", "sf", "usdm", "ellipsenm", "spThin"))
# kuenm from GitHub: remotes::install_github("marlonecobos/kuenm")
# ellipsenm from GitHub: remotes::install_github("marlonecobos/ellipsenm")
```

Maxent (maxent.jar) must be present in the working directory or on the system PATH.  
Download from: https://biodiversityinformatics.amnh.org/open_source/maxent/

### Python packages (Jupyter notebook)

```bash
pip install rasterio fiona numpy jupyter
```

---

## Usage

1. Set all path variables in the configuration block at the top of each script (marked with `# ── Configuration ──`).
2. All paths are left empty (`""`) in the repository — fill them in for your local directory structure.
3. Run scripts in the order described in the workflow overview above.
4. For the kuenm workflow, set `WORKING_DIR` to the folder containing your `Locations/`, `M_variables/`, and `G_variables/` subdirectories.

---

## Data

Occurrence data for *O. elegans* were downloaded from the Global Biodiversity Information Facility (GBIF). Bioclimatic variables were obtained from CHELSA v2.1 (Karger et al. 2017). North African records belonging to *O. occidentalis* (Harris et al. 2025) were excluded prior to modelling.

---

## References

- Cobos ME, Peterson AT, Barve N, Osorio-Olvera L (2019) kuenm: an R package for detailed development of ecological niche models using Maxent. *PeerJ* 7:e6281.
- Karger DN et al. (2017) Climatologies at high resolution for the earth's land surface areas. *Scientific Data* 4:170122.
- Aiello-Lammens ME et al. (2015) spThin: an R package for spatial thinning of species occurrence records for use in ecological niche models. *Ecography* 38:541–545.
- Owens HL et al. (2013) Constraints on interpretation of ecological niche models by limited environmental ranges on calibration areas. *Ecological Modelling* 263:10–18.
- Barve N et al. (2011) The crucial role of the accessible area in ecological niche modeling. *Ecological Modelling* 222:1810–1819.
- Harris DJ, Bouam I, Ferreira AI (2025) Genetic diversity within species of *Ophisops* (Reptilia, Lacertidae) from the Maghreb. *Herpetozoa* 38:205–210.

---

## License

Scripts are released under the [MIT License](LICENSE). Occurrence data are subject to GBIF's terms of use.
