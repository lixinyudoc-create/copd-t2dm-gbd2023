# COPD and type 2 diabetes: geographical co-occurrence, GBD 2023

Analysis and figure code for: "Diverging trajectories and persistent geographical
co-occurrence of chronic obstructive pulmonary disease and type 2 diabetes,
1990–2023: a systematic analysis of the Global Burden of Disease Study 2023".

## Data sources
- **GBD 2023** estimates (DALYs, deaths, prevalence and incidence of COPD and type 2
  diabetes; summary exposure values; population attributable fractions; SDI) from the
  GBD Results Tool, https://vizhub.healthdata.org/gbd-results/. These data are not
  redistributed here, in line with the IHME terms of use.
- **GWAS summary statistics**: FinnGen R12 (https://www.finngen.fi/en/access_results),
  OpenGWAS (https://gwas.mrcieu.ac.uk) and DIAMANTE-EUR
  (https://diagram-consortium.org/downloads.html).
- OpenGWAS requires a personal token: add `OPENGWAS_JWT=<your token>` to `~/.Renviron`.

## Folder layout
Run all scripts from the repository root. Downloaded GBD files go in `raw_data/`:
```
raw_data/
  analysis_data/     DALYs_COPD.csv, DALYs_Diabetes.csv, Deaths_*, Prevalence_*, Incidence_*
  EAPC_data/         EAPC outputs used by Figure 2 and Figure S5
  map_data_results/  country-level age-standardised rates for Figure 1A–D
  summary_tables/    trend and spatial statistics for Figures S6–S7
  IHME_GBD_2023_SDI_1950_2023_Y2025M10D12.csv
output/              created by the scripts
```

## Scripts
| Script | Analysis | Output |
|---|---|---|
| 01_table1_ASR_EAPC.R | Age-standardised rates, EAPC, rate ratios | Table 1 |
| 02a_fig1AD_maps.R, 02b_fig1EF_SDI.R | Maps; burden by SDI | Figure 1 |
| 03_fig2_sex_EAPC.R | EAPC by sex and SDI | Figure 2 |
| 04_figS1_pyramid.R | Age–sex DALY structure | Figure S1 |
| 05_figS2_S4_maps.R | Deaths, prevalence, incidence maps | Figures S2–S4 |
| 06_figS5_age_EAPC_by_sex.R | Age-specific EAPC by sex | Figure S5 |
| 07_figS6_S7_spatial_trends.R | Mann–Kendall, Theil–Sen, Moran's I, Getis–Ord Gi* | Figures S6–S7, Table S2 |
| 08a_fig3_cooccurrence_3x3.R, 08b_export_classification.R | Tertile-based co-occurrence classification | Figure 3, Table S3 |
| 09_fig4_PAF_rank.R | Global risk attribution, 1990 and 2023 | Figure 4, Table S4 |
| 10b_fig5AB_SEV_forest.R | Exposure–burden associations (plot) | Figure 5A–B |
| 11_fig5CD_PAF_matrix.R | Attributable fractions by co-occurrence pattern | Figure 5C–D, Table S6 |
| 12_figS8_joint_exposure.R | Joint exposure, partial correlation, logistic models | Figure S8 |
| 13a–13d_*.R | Mendelian randomisation (univariable, bidirectional, multivariable) | Tables S7–S12 |
| 13e_fig6_MR.R | Mendelian randomisation (plot) | Figure 6 |
| 14a_ARIMA_forecast.R | ARIMA projections, 2020–2023 hold-out check | Tables S13–S14 |
| 14b_fig7_forecast.R | Projections (plot) | Figure 7 |

Run 08b in the same R session after 08a. Run 14b after 14a. The exposure–burden
model script (gamma GLM, Table S5) is available from the corresponding authors on request.

## Software
R 4.6.1; package versions are listed in Table S15 of the appendix.

## Licence
MIT
