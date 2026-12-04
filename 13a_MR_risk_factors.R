# =============================================================================
# risk_factor_MR_clean.R
#   Merged, corrected replacement for the three TB scripts
#   (batch_risk_factor_MR.R + bidirectional_MR_COPD_T2D.R + mvmr_analysis_Fgt10.R)
#
# Configuration for THIS run (agreed Jul 2026):
#   - exposures    : 暴露_v2.txt (6 primary risk factors + 3 positive controls
#                    + 1 negative control + 1 MVMR covariate)
#   - COPD outcome : FinnGen R12 J10_COPD  (local .gz)
#   - T2D outcome  : FinnGen R12 T2D       (local .gz)  <-- replaces UKB GCST90013892
#   - smoking      : ieu-b-4877 smoking initiation (GSCAN, non-UKB)
#
# WHAT WAS FIXED relative to TB:
#   1. REMOVED the outcome pval > 5e-6 "winner's curse" filter. It deleted the
#      SNPs most associated with the outcome and biased every IVW toward null.
#   2. Threshold 5e-8 primary (was 5e-6). Under-powered exposures flagged, not
#      rescued by relaxing the threshold.
#   3. MHC region (chr6:25-34 Mb) excluded for all exposures.
#   4. Univariable and MVMR run on the SAME harmonised SNP set (TB's did not).
#   5. MVMR strength = MVMR::strength_mvmr (conditional F), NOT mean(t^2).
#      Pleiotropy = MVMR::pleiotropy_mvmr (Q_A), NOT the hand-rolled Sargan.
#   6. Token from OPENGWAS_JWT (.Renviron); no Windows USERPROFILE path.
#   7. Clumping via API by default; set USE_LOCAL_CLUMP=TRUE to use a 1000G
#      panel + plink (deterministic, no allowance, no 500kb distance fallback).
#
# UNITS: exposures from GSCAN/GIANT/MAGIC/SSGAC are per-SD or per-defined-unit
#   already (see 暴露_v2.txt$unit_confirmed). Do NOT re-standardise by sd(beta).
# =============================================================================

suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr)
  library(data.table); library(dplyr); library(readr); library(purrr); library(tidyr)
})

## ---- config ---------------------------------------------------------------
EXPOSURE_FILE <- "暴露_v2.txt"
COPD_FILE     <- "finngen_R12_J10_COPD.gz"
T2D_FILE      <- "finngen_R12_T2D.gz"   # <-- download from FinnGen R12; confirm exact filename
OUTDIR        <- "Results_RiskFactor_MR_clean"
SIG_P         <- 5e-8
CLUMP_R2      <- 0.001
CLUMP_KB      <- 10000
USE_LOCAL_CLUMP <- FALSE                 # TRUE once you have plink + 1000G EUR panel
LOCAL_LD_BFILE  <- "~/ref/1kg/EUR"       # plink bfile prefix, used only if USE_LOCAL_CLUMP
MHC <- list(chr = 6, start = 25e6, end = 34e6)   # build-37 MHC

dir.create(OUTDIR, showWarnings = FALSE)

## ---- token ----------------------------------------------------------------
if (!nzchar(Sys.getenv("OPENGWAS_JWT")))
  stop("OPENGWAS_JWT not set. Put it in ~/.Renviron and restart R.")
invisible(tryCatch(ieugwasr::user(),
  error = function(e) stop("OpenGWAS token rejected: ", conditionMessage(e))))

## ---- clumping wrapper (deterministic local option) ------------------------
do_clump <- function(dat) {
  if (USE_LOCAL_CLUMP) {
    d <- dat %>% transmute(rsid = SNP, pval = pval.exposure, id = id.exposure)
    keep <- ieugwasr::ld_clump_local(d, clump_r2 = CLUMP_R2, clump_kb = CLUMP_KB,
                                     clump_p = 1,
                                     bfile = path.expand(LOCAL_LD_BFILE),
                                     plink_bin = genetics.binaRies::get_plink_binary())
    dat[dat$SNP %in% keep$rsid, ]
  } else {
    clump_data(dat, clump_r2 = CLUMP_R2, clump_kb = CLUMP_KB)  # NO distance fallback
  }
}

drop_mhc <- function(dat, chr_col, pos_col) {
  if (!all(c(chr_col, pos_col) %in% names(dat))) return(dat)
  in_mhc <- dat[[chr_col]] == MHC$chr & dat[[pos_col]] >= MHC$start & dat[[pos_col]] <= MHC$end
  if (any(in_mhc, na.rm = TRUE))
    message("  dropped ", sum(in_mhc, na.rm = TRUE), " MHC SNP(s)")
  dat[!in_mhc | is.na(in_mhc), ]
}

## ---- load a FinnGen outcome file -----------------------------------------
load_finngen <- function(path, id) {
  stopifnot(file.exists(path))
  dt <- fread(path, select = c("#chrom","pos","ref","alt","rsids",
                               "beta","sebeta","pval","af_alt"))
  setnames(dt, c("chr.outcome","pos.outcome","other_allele.outcome",
                 "effect_allele.outcome","SNP","beta.outcome","se.outcome",
                 "pval.outcome","eaf.outcome"))
  dt$outcome    <- id
  dt$id.outcome <- id
  as.data.frame(dt)
}

message("Loading FinnGen outcomes ...")
COPD_out <- load_finngen(COPD_FILE, "FinnGen_COPD")
T2D_out  <- load_finngen(T2D_FILE,  "FinnGen_T2D")

## ---- exposures ------------------------------------------------------------
expo <- read_tsv(EXPOSURE_FILE, show_col_types = FALSE)
stopifnot(all(c("Open GWAS ID","expose","tier") %in% names(expo)))
message("Exposures: ", nrow(expo), " (", paste(expo$expose, collapse = ", "), ")")

get_instruments <- function(id, label) {
  message("\n[", label, "]  extract_instruments(", id, ") @ p<", SIG_P)
  ins <- tryCatch(extract_instruments(id, p1 = SIG_P, clump = FALSE),
                  error = function(e) { message("  FAILED: ", conditionMessage(e)); NULL })
  if (is.null(ins) || nrow(ins) == 0) return(NULL)
  ins$exposure <- label
  ins <- drop_mhc(ins, "chr.exposure", "pos.exposure")
  ins <- do_clump(ins)
  message("  ", nrow(ins), " instruments after MHC + clump")
  ins
}

## ---- univariable MR: each exposure -> each outcome ------------------------
run_uni <- function(ins, out_df, out_label) {
  h <- harmonise_data(ins, out_df, action = 2)          # 2 = drop palindromic w/ ambiguous AF
  h <- h[h$mr_keep, ]
  if (nrow(h) == 0) return(NULL)
  res <- mr(h, method_list = c("mr_ivw","mr_egger_regression",
                               "mr_weighted_median","mr_weighted_mode",
                               "mr_simple_mode"))
  res <- generate_odds_ratios(res)
  # per-exposure diagnostics
  het  <- tryCatch(mr_heterogeneity(h), error = function(e) NULL)
  plei <- tryCatch(mr_pleiotropy_test(h), error = function(e) NULL)
  F_mean <- mean((h$beta.exposure / h$se.exposure)^2, na.rm = TRUE)
  res$outcome  <- out_label
  res$exposure <- unique(ins$exposure)
  res$nsnp_harmonised <- nrow(h)
  res$mean_F   <- F_mean
  res$egger_intercept_p <- if (!is.null(plei)) plei$pval else NA
  res$Q_ivw_p  <- if (!is.null(het)) het$Q_pval[het$method == "Inverse variance weighted"][1] else NA
  list(res = res, harmonised = h)
}

all_res <- list(); all_h <- list()
for (i in seq_len(nrow(expo))) {
  ins <- get_instruments(expo$`Open GWAS ID`[i], expo$expose[i])
  if (is.null(ins)) { message("  -> skipped (no instruments)"); next }
  for (oo in list(list(COPD_out,"COPD"), list(T2D_out,"T2D"))) {
    r <- run_uni(ins, oo[[1]], oo[[2]])
    if (!is.null(r)) {
      all_res[[paste(expo$expose[i], oo[[2]])]] <- r$res
      all_h[[paste(expo$expose[i], oo[[2]])]]   <- r$harmonised
    }
  }
}

uni <- bind_rows(all_res)

## FDR within (outcome x tier=="1" primary set only); controls reported separately
uni <- uni %>%
  left_join(expo %>% select(expose, tier), by = c("exposure" = "expose")) %>%
  group_by(outcome) %>%
  mutate(qval_ivw = ifelse(method == "Inverse variance weighted" & tier == "1",
                           p.adjust(ifelse(method == "Inverse variance weighted" & tier == "1",
                                           pval, NA), method = "BH"), NA)) %>%
  ungroup()

write_csv(uni, file.path(OUTDIR, "univariable_all_methods.csv"))
message("\nWrote univariable results: ", file.path(OUTDIR, "univariable_all_methods.csv"))

# tidy IVW-only table for the forest plot (feeds Fig5_riskfactor_MR_forest_v2.R)
ivw <- uni %>% filter(method == "Inverse variance weighted") %>%
  transmute(exposure, outcome, tier, nsnp = nsnp_harmonised,
            or, or_lci95, or_uci95, pval, qval = qval_ivw,
            mean_F, egger_intercept_p, Q_ivw_p)
write_csv(ivw, file.path(OUTDIR, "Summary_IVW_for_forest.csv"))

## ---- MVMR: shared-driver model -------------------------------------------
# Small, non-collinear, both outcomes:
#   smoking initiation + BMI + drinks/week + physical activity + education
MVMR_SET <- expo %>%
  filter(expose %in% c("Smoking initiation","Body mass index",
                       "Alcoholic drinks per week","Physical activity",
                       "Years of schooling"))

run_mvmr <- function(out_df, out_label) {
  message("\nMVMR -> ", out_label)
  mv_ids <- MVMR_SET$`Open GWAS ID`
  exp_mv <- tryCatch(mv_extract_exposures(mv_ids, clump_r2 = CLUMP_R2, clump_kb = CLUMP_KB),
                     error = function(e) { message("  mv_extract failed: ", conditionMessage(e)); NULL })
  if (is.null(exp_mv)) return(NULL)
  h <- mv_harmonise_data(exp_mv, out_df)
  ivw_mv <- mv_multiple(h)   # TwoSampleMR MVMR-IVW

  # proper conditional strength + pleiotropy via the MVMR package
  cond <- tryCatch({
    if (!requireNamespace("MVMR", quietly = TRUE))
      stop("install.packages('MVMR') for conditional F / Q_A")
    bx  <- h$exposure_beta; bxse <- h$exposure_se
    by  <- h$outcome_beta;  byse <- h$outcome_se
    fmt <- MVMR::format_mvmr(BXGs = bx, BYG = by, seBXGs = bxse, seBYG = byse,
                             RSID = rownames(bx))
    list(strength = MVMR::strength_mvmr(fmt, gencov = 0),   # gencov=0 = assume no sample overlap
         qa       = MVMR::pleiotropy_mvmr(fmt, gencov = 0))
  }, error = function(e) { message("  MVMR pkg step: ", conditionMessage(e)); NULL })

  saveRDS(list(ivw = ivw_mv, conditional = cond),
          file.path(OUTDIR, paste0("MVMR_", out_label, ".rds")))
  ivw_mv
}

mvmr_copd <- run_mvmr(COPD_out, "COPD")
mvmr_t2d  <- run_mvmr(T2D_out,  "T2D")

message("\nDONE. Key outputs in ", OUTDIR, ":")
message("  Summary_IVW_for_forest.csv  -> feed to Fig5_riskfactor_MR_forest_v2.R")
message("  univariable_all_methods.csv -> full 5-method table + diagnostics")
message("  MVMR_COPD.rds / MVMR_T2D.rds -> IVW-MVMR + conditional F (strength_mvmr) + Q_A")
message("\nREAD BEFORE WRITING RESULTS:")
message("  * gencov=0 in strength_mvmr/pleiotropy_mvmr assumes independent exposure")
message("    samples. GSCAN/GIANT/MAGIC/SSGAC overlap partially -- for the final")
message("    numbers, supply a phenotypic covariance matrix from LD-score intercepts.")
message("  * smoking = initiation (GSCAN). Lifetime Smoking Index is a to-do")
message("    sensitivity if you can source it off GWAS Catalog.")
