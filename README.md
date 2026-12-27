<!-- PROJECT LOGO -->
<br />
<div align="center">
  <a href="https://github.com/YangANU/Ensemble_Mortality_Models">
    <img src="logo.png" alt="Logo" width="400" height="400">
  </a>

<h3 align="center">Shapley-based decomposition of life expectancy changes by cause of death</h3>

</div>

<!-- ABOUT THE PROJECT -->
## Abstract

<p align="justify">
Changes in life expectancy are often decomposed by cause of death. Because life expectancy is a nonlinear function of its underlying age-specific mortality, existing methods depend on the order in which components are replaced or on how interaction effects are allocated among causes. We propose a Shapley-based decomposition in which the players of a cooperative game are cause-specific mortality improvements, obtained by allocating all-cause improvements to
causes in proportion to their mortality shares. Each coalition's value is the life expectancy of a counterfactual mortality schedule that includes only that coalition's improvements. The resulting contributions do not depend on any ordering and sum exactly to the observed change. We show that the decomposition is stable under perturbations of the mortality schedules and that a Monte Carlo permutation estimator is unbiased and asymptotically normal, with contributions that sum exactly to the total for any number of draws. We apply the method to 16 cause groups in 18 national populations. The decomposition often ranks causes differently from the symmetrised Arriaga decomposition, and the two methods disagree on the sign of about 20% to 30% of cause-specific contributions. With 1,000 permutations, the Monte Carlo standard errors of the three leading contributions in each population stay below 2% of those contributions. This supports using the estimator for finer cause classifications, where exact computation is infeasible.
<br />


### Shapley-based decomposition of life expectancy changes by cause of death
R code for replication of Tables 1–13, including the comparison with symmetrised endpoint Arriaga decomposition, the U.S. case study for 1979–2019, and the 56-cause robustness analysis in Appendix B.

### Data
The paper is based on a download on 13 July 2026 from the [Human Cause-of-Death Data series](https://www.mortality.org/Data/HCD). For each of 18 populations, the analyses use reconstructed death counts and age-specific death rates for the short and intermediate lists, with ill-defined deaths redistributed. For example, one expected input is `USA/Reconstructed/USA_d_short_idr.csv`.

### Scripts
| Script | Role |
| --- | --- |
| `1_download_hcd_data.R` | Verify existing HCD files, import a ZIP, or request the historical archive. |
| `2_short_list_shapley.R` | Build mortality schedules and life tables, then enumerate all 65,536 coalitions of 16 causes. |
| `3_endpoint_arriaga.R` | Calculate the symmetrised endpoint Arriaga benchmark. |
| `4_permutation_uncertainty.R` | Estimate short-list contributions at 100, 1,000 and 10,000 nested permutations, with standard errors and intervals. |
| `5_intermediate_list.R` | Compare grouping the 56 causes before and after decomposition, using 8,000 permutations per population and sex and 20,000 for the U.S. case study. |
| `6_manuscript_tables.R` | Generate Tables 1–13, plus sign and ranking comparisons and Monte Carlo coverage. Tables 1 and 10 use the classification files in `Metadata/`. |
| `7_check_reproduction.R` | Compare keyed results with the project archive and check numerical results reported in the paper. A failed check returns a nonzero exit status. |
| `8_shiny_app.R` | An R Shiny App for exploring short-list, intermediate-list and U.S. results by population, sex, age and window. |

The two computation windows cover each country's full series and the common period 2001–2013. Sex codes 1, 2 and 3 refer to male, female and the combined population. The combined population uses pooled deaths and exposures. Contribution estimates are in years of life expectancy at birth.

### Shiny App
Install `shiny` and `DT`. Run `Rscript --vanilla 8_shiny_app.R` and open the local URL it prints. The app uses `data/all_data/` or the directory specified in `HCD_DATA_DIR`. If you passed a path to the replication driver, set `HCD_DATA_DIR` to that path for the app as well. It calculates each selection on first use and caches derived estimates in `output/shiny/`. Run `0_reproduce.R` to populate the manuscript table viewer with all 13 tables.

## Contact

Giovanna Bimonte - gbimonte@unisa.it

Maria Russolillo - mrussolillo@unisa.it

Han Lin Shang - hanlin.shang@mq.edu.au

Yang Yang - yang.yang10@newcastle.edu.au

<br />
    <a href="https://github.com/YangANU/Shapley-based-decomposition-of-life-expectancy/tree/main/R%20Code"><strong>Explore R code »</strong></a>
<br />
