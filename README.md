# Random forests for spatially dependent data

**Does better prediction imply a better estimate of the mean function?** We compared ordinary random forests (RF), a spatial linear mixed model (LMM) and random forests with generalized least squares (RF-GLS) in 500 simulations. We also studied forest canopy height in Alaska.

[Simulation code](RFGLS_simulation.R) · [Results table](results/simulation-summary.csv) · [Forest canopy analysis](BCEF.Rmd)

## What changes when spatial correlation extends farther?

As spatial correlation extended farther, all three models improved at predicting held-out observations but lost accuracy in estimating the same nonlinear mean function. For RF-GLS, test RMSE fell from **0.856 to 0.506** while mean integrated squared error (MISE) rose from **0.102 to 0.354**.

![Prediction RMSE decreases and mean-function MISE increases from short to long spatial range for all three models.](results/spatial-range.png)

*Each point averages 100 simulations. Bars extend 1.96 Monte Carlo standard errors on either side of the mean. Lower values are better in both panels.*

How much did the spatial residual correction contribute? In the long-range scenario, the fitted RF-GLS forest alone had an RMSE of 0.882. Adding a prediction of the spatial residual from nearby observations brought it down to 0.506. This gain applies to interpolation within the sampled region.

## Simulation design

Each run generates 500 locations in the unit square, fits all three models on the same 400 locations and holds out 100 for prediction. We evaluate the estimated mean separately on 2,000 independent covariate draws. The table shows average test RMSE from the original simulation runs.

| Scenario | Quadratic share of signal variance | Spatial range | RF | Spatial LMM | RF-GLS |
|:--|--:|:--|--:|--:|--:|
| A | 0% | Medium | 1.0231 | **0.5239** | 0.5691 |
| B | 50% | Medium | 1.0231 | 0.9209 | **0.5861** |
| C | 80% | Medium | 1.0515 | 1.0957 | **0.6131** |
| D | 50% | Short | 1.0906 | 1.1037 | **0.8557** |
| E | 50% | Long | 0.8614 | 0.8658 | **0.5055** |

- **A → B → C** increases nonlinearity at a fixed spatial range. The spatial LMM uses linear fixed effects and performs best in A. RF-GLS has the lowest RMSE in all four nonlinear scenarios.
- **D → B → E** increases the spatial range at a fixed mean function. The exponential decay parameter takes values 20, 5 and 2. Both comparisons use the same 100 runs of B.

### Run the simulation

Install the simulation packages in R, then choose one shell command from the repository root. Both commands fit models.

```r
install.packages(c("randomForest", "spmodel", "RandomForestsGLS", "BRISC"))
```

```sh
# One replicate per scenario (five fits per model)
Rscript --vanilla RFGLS_simulation.R --check

# Full study (100 replicates per scenario)
Rscript --vanilla RFGLS_simulation.R
```

The original study used R 4.5.0 with randomForest 4.7-1.2, spmodel 0.15.0, RandomForestsGLS 0.1.5 and BRISC 1.0.6.

<details>
<summary>Output files and resuming a run</summary>

The short run writes to `rfgls_output/check/simulation/`. The full run writes to `rfgls_output/full/simulation/`.

| Full-run output | Contents |
|:--|:--|
| `seeds.csv`, `environment.txt` | Scenario settings, seeds and R session details |
| `per_run.csv`, `summary.csv` | Per-run errors, model summaries and fitting times |
| `paired.csv`, `changes.csv` | Within-run model comparisons and differences across scenarios |
| `curves.csv`, `fig1.png`–`fig5.png` | Mean-function slices and figures |

The script resumes from cached records in `runs/`. Use a fresh output directory after changing the model settings. The optional `--reuse` mode requires the original `RFGLS_experiment1/runs/` and `RFGLS_experiment2/runs/` archives, which are not included. The [saved summary](results/simulation-summary.csv) is available without running R.

</details>

## Forest canopy height in Alaska

The [BCEF notebook](BCEF.Rmd) uses the Bonanza Creek Experimental Forest data bundled with `spNNGP`. It predicts forest canopy height (`FCH`) from percent tree cover (`PTC`). Spatial methods also use location coordinates.

For a comparison on shared test sets, open the [final section](BCEF.Rmd#L423) in RStudio and run its chunks in order. It loads its own data and compares six methods over 20 draws of 225 training and 25 test observations each.

RF-GLS had the lowest reported mean test MSE (40.44), while RF with coordinates (RF-Loc) ranked first in 12 of 20 draws. The small test sets make individual rankings sensitive to the split. Check the valid run counts and RF-GLS fallback count when interpreting the results.

```r
# Packages for the final section
install.packages(c("spNNGP", "RandomForestsGLS", "ranger", "gstat", "sp", "GpGp"))

# Additional packages for the earlier sections and R Markdown
install.packages(c("spatialRF", "spdep", "blockCV", "sf", "knitr", "rmarkdown"))
```

**Notes on the single-split experiments**

- The [250-observation RFsp chunk](BCEF.Rmd#L94-L128) references `dist_test_to_train` without defining it. If spatial predictors are selected, rendering the whole notebook can stop there. You can skip this chunk to explore the other models.
- In the 1,000-observation example, the forest models use a spatial block split and the LMMs use stratified sampling. Their test errors come from different test sets.

## Credits

Spatial Statistics course project at Beijing Normal University. 李曼瑶 designed and implemented the simulation study. 王轩 wrote the BCEF analysis.

**Method** · Saha, A., Basu, S., & Datta, A. (2023). [Random Forests for Spatially Dependent Data](https://doi.org/10.1080/01621459.2021.1950003). *Journal of the American Statistical Association*, 118, 665–683.
