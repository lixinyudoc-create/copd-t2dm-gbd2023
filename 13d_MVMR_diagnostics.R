# =============================================================================
# mvmr_diagnostics_and_loo_summary.R
#
# PART 1  Re-run MVMR for the CURRENT four-exposure model and compute the two
#         diagnostics that were never saved:
#           - Sanderson-Windmeijer conditional F statistic (instrument strength
#             for each exposure *given the others*; conventional threshold >10)
#           - Q_A statistic (test for residual pleiotropy in the MVMR model)
#         The saved MVMR_*.rds files contain $conditional = NULL, so these
#         cannot be recovered and must be recomputed.
#
# PART 2  Condense the 16 leave-one-out CSVs into a single summary table:
#         for each exposure-outcome pair, the range of the IVW estimate when
#         any one SNP is removed. This is what goes in the supplement instead
#         of 16 separate figures.
#
# OUTPUT (into 4.Results_Unified/)
#   MVMR_conditionalF_QA.csv          -> Table S10
#   MVMR_estimates_4exposure.csv      -> MVMR ORs (matches Fig 7B)
#   leaveoneout_summary.csv           -> leave-one-out summary table
# =============================================================================

suppressPackageStartupMessages({
  library(TwoSampleMR); library(dplyr); library(readr); library(tidyr)
})
if (!requireNamespace("MVMR", quietly = TRUE)) {
  stop("The MVMR package is required.\n",
       "Install with: remotes::install_github('WSpiller/MVMR')")
}
if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) stop("Set OPENGWAS_JWT in ~/.Renviron first.")

## ---- locate folders / files ------------------------------------------------
find_dir <- function(pat) {
  d <- list.dirs(".", recursive = FALSE, full.names = FALSE)
  h <- d[grepl(pat, d, ignore.case = TRUE)]
  if (!length(h)) stop("No folder matching '", pat, "'. Folders: ", paste(d, collapse=" | "))
  h[1]
}
find_file <- function(pat, what) {
  h <- list.files(".", pattern = pat, recursive = TRUE, full.names = TRUE)
  h <- h[!grepl("^\\./\\.", h)]
  if (!length(h)) stop("Cannot find ", what, " (pattern ", pat, ")")
  message("  ", what, ": ", h[1]); h[1]
}
OUTDIR <- find_dir("Results_Unified")
LOODIR <- file.path(OUTDIR, "leaveoneout")
message("Output folder: ", OUTDIR)

message("Locating outcome GWAS ...")
COPD_GZ <- find_file("finngen_R12_J10_COPD\\.gz$", "COPD outcome")
T2D_GZ  <- find_file("finngen_R12_T2D\\.gz$",      "T2D outcome")

## =============================================================================
## PART 1 - MVMR with conditional F and Q_A
## =============================================================================

# the four exposures actually in the current model (must match Fig 7B)
EXP <- tribble(
  ~id,          ~label,
  "ieu-b-40",   "Body mass index",
  "ieu-b-4877", "Smoking initiation",
  "ieu-b-73",   "Alcoholic drinks/week",
  "ieu-a-1239", "Years of schooling"
)

message("\nExtracting the joint instrument set for MVMR ...")
mv_exp <- mv_extract_exposures(EXP$id)   # common clumped set across exposures
message("  joint instruments: ", length(unique(mv_exp$SNP)))

load_outcome <- function(path, label) {
  dt <- data.table::fread(path,
        select = c("#chrom","pos","ref","alt","rsids","beta","sebeta","pval","af_alt"))
  data.table::setnames(dt, c("chr","pos","other_allele.outcome","effect_allele.outcome",
                             "SNP","beta.outcome","se.outcome","pval.outcome","eaf.outcome"))
  dt$outcome <- label; dt$id.outcome <- label
  as.data.frame(dt)
}
OUT <- list(COPD = load_outcome(COPD_GZ, "COPD"),
            T2D  = load_outcome(T2D_GZ,  "T2D"))

id2lab <- setNames(EXP$label, EXP$id)

run_one <- function(dz) {
  message("\n=== MVMR: ", dz, " ===")
  mvdat <- mv_harmonise_data(mv_exp, OUT[[dz]])

  ## ---- MVMR-IVW estimates (same as before, for cross-checking Fig 7B) ----
  res <- mv_multiple(mvdat)$result %>%
    mutate(exposure = sub(" \\|\\|.*", "", exposure),
           exposure = ifelse(exposure %in% names(id2lab), id2lab[exposure], exposure),
           OR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
           outcome = dz)

  ## ---- format for the MVMR package ----
  # mvdat$exposure_beta / exposure_se are SNP x exposure matrices
  bx  <- mvdat$exposure_beta
  bxse<- mvdat$exposure_se
  by  <- mvdat$outcome_beta
  byse<- mvdat$outcome_se
  cols <- colnames(bx)
  labs <- ifelse(cols %in% names(id2lab), id2lab[cols], cols)

  F.data <- MVMR::format_mvmr(BXGs = bx, BYG = by, seBXGs = bxse, seBYG = byse,
                              RSID = rownames(bx))

  ## conditional F assuming NO overlap between exposure GWAS (gencov = 0)
  sres0 <- MVMR::strength_mvmr(r_input = F.data, gencov = 0)

  ## conditional F using a phenotypic covariance approximation
  ## (exposure GWAS partly overlap: GSCAN / GIANT / SSGAC)
  sres_p <- tryCatch({
    cormat <- cor(bx, use = "pairwise.complete.obs")
    pcov <- MVMR::phenocov_mvmr(Pcov = cormat, seBXGs = bxse)
    MVMR::strength_mvmr(r_input = F.data, gencov = pcov)
  }, error = function(e) { message("  phenocov failed: ", conditionMessage(e)); NULL })

  ## Q_A: residual pleiotropy in the MVMR model
  pres <- MVMR::pleiotropy_mvmr(r_input = F.data, gencov = 0)

  diag <- tibble(
    outcome   = dz,
    exposure  = labs,
    condF_gencov0 = as.numeric(sres0[1, ]),
    condF_phenocov = if (is.null(sres_p)) NA_real_ else as.numeric(sres_p[1, ]),
    QA_stat   = as.numeric(pres$Qstat),
    QA_pval   = as.numeric(pres$Qpval),
    n_snp     = nrow(bx))

  cat("\n-- conditional F (", dz, ") --\n", sep = "")
  print(diag %>% select(exposure, condF_gencov0, condF_phenocov), n = 20)
  cat("Q_A =", round(pres$Qstat, 1), " p =", format.pval(pres$Qpval, digits = 3), "\n")

  list(res = res, diag = diag)
}

r_copd <- run_one("COPD")
r_t2d  <- run_one("T2D")

mvmr_est  <- bind_rows(r_copd$res,  r_t2d$res) %>%
  select(outcome, exposure, nsnp, b, se, pval, OR, lo, hi)
mvmr_diag <- bind_rows(r_copd$diag, r_t2d$diag)

write_csv(mvmr_est,  file.path(OUTDIR, "MVMR_estimates_4exposure.csv"))
write_csv(mvmr_diag, file.path(OUTDIR, "MVMR_conditionalF_QA.csv"))

cat("\n############ INTERPRETATION GUIDE ############\n")
cat("Conditional F > 10  -> instrument strong enough in the multivariable model.\n")
cat("Exposures below 10 must be reported as weakly instrumented; their MVMR\n")
cat("estimates are directional support, not primary causal evidence.\n")
cat("Q_A with a small p indicates residual pleiotropy in the MVMR model.\n\n")
print(mvmr_diag %>%
        mutate(passes_F10 = ifelse(pmax(condF_gencov0, condF_phenocov, na.rm = TRUE) > 10,
                                   "yes", "NO")) %>%
        select(outcome, exposure, condF_gencov0, condF_phenocov, passes_F10), n = 20)

## =============================================================================
## PART 2 - leave-one-out summary table
## =============================================================================
message("\n=== Summarising leave-one-out ===")
loo_files <- list.files(LOODIR, pattern = "_LOO\\.csv$", full.names = TRUE)
if (!length(loo_files)) {
  message("  no leave-one-out CSVs found in ", LOODIR, " - skipping Part 2")
} else {
  loo_sum <- lapply(loo_files, function(f) {
    d <- read_csv(f, show_col_types = FALSE)
    d <- d[d$SNP != "All", ]                     # drop the all-SNP row
    base <- read_csv(f, show_col_types = FALSE)
    all_row <- base[base$SNP == "All", ]
    tibble(
      file        = basename(f),
      exposure    = unique(d$exposure)[1],
      outcome     = unique(d$outcome)[1],
      n_snp       = nrow(d),
      or_all      = if (nrow(all_row)) exp(all_row$b[1]) else NA_real_,
      or_min      = min(exp(d$b), na.rm = TRUE),
      or_max      = max(exp(d$b), na.rm = TRUE),
      any_flips_sign = any(sign(d$b) != sign(d$b[1]), na.rm = TRUE),
      any_loses_sig  = any(d$p >= 0.05, na.rm = TRUE))
  }) %>% bind_rows() %>%
    mutate(exposure = sub(" \\|\\|.*", "", exposure)) %>%
    arrange(exposure, outcome)

  write_csv(loo_sum, file.path(OUTDIR, "leaveoneout_summary.csv"))
  cat("\n-- leave-one-out summary --\n")
  print(loo_sum %>% select(exposure, outcome, n_snp, or_all, or_min, or_max,
                           any_loses_sig), n = 30)
  cat("\nor_min / or_max = range of the IVW OR when any single SNP is removed.\n")
  cat("A narrow range around or_all means no single variant drives the result.\n")
}

message("\nDONE. Files written to ", OUTDIR, ":")
message("  MVMR_conditionalF_QA.csv       -> Table S10")
message("  MVMR_estimates_4exposure.csv   -> cross-check against Fig 7B")
message("  leaveoneout_summary.csv        -> leave-one-out supplementary table")
