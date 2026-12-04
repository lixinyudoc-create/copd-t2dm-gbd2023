# =============================================================================
# rerun_unified_univariable.R
#
# WHY THIS EXISTS
#   Summary_IVW_RE.csv (random-effects IVW) and univariable_all_methods.csv
#   were produced by TWO SEPARATE instrument extractions, so their SNP counts
#   disagree (BMI 476 vs 482, smoking 85 vs 84, skin tanning 120 vs 137,
#   schooling 297 vs 296). A reviewer comparing the main figure with the
#   supplementary table would see two different N for the same analysis.
#
# WHAT IT DOES
#   1. Extracts each exposure's instruments ONCE.
#   2. Runs all FIVE MR methods + random-effects IVW on that single SNP set.
#   3. Runs heterogeneity, Egger intercept, mean F, and LEAVE-ONE-OUT.
#   4. Writes one consistent set of outputs. Everything downstream (Fig 7A,
#      Table S) should be regenerated from these files only.
#
# OUTPUT (into 4.Results_Unified/)
#   univariable_all_methods_unified.csv   <- supplementary table
#   Summary_IVW_RE_unified.csv            <- feeds Fig 7A
#   leaveoneout/<exposure>_<outcome>_LOO.csv + .png
#   instruments_used.csv                  <- exact SNP list per exposure (audit)
# =============================================================================

suppressPackageStartupMessages({
  library(TwoSampleMR); library(dplyr); library(readr); library(ggplot2)
})

if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) stop("Set OPENGWAS_JWT in ~/.Renviron first.")

## ---- locate input folders regardless of the "1. " vs "1." naming -----------
find_dir <- function(pattern) {
  hit <- list.dirs(".", recursive = FALSE, full.names = FALSE)
  hit <- hit[grepl(pattern, hit, ignore.case = TRUE)]
  if (!length(hit)) stop("Could not find a folder matching: ", pattern,
                         "\nFolders here: ", paste(list.dirs(".", recursive=FALSE, full.names=FALSE), collapse=" | "))
  hit[1]
}
DIR_RF <- find_dir("RiskFactor_MR_clean")
message("Using risk-factor folder: ", DIR_RF)

OUTDIR <- "4.Results_Unified"
LOODIR <- file.path(OUTDIR, "leaveoneout")
dir.create(OUTDIR, showWarnings = FALSE)
dir.create(LOODIR, showWarnings = FALSE)

## ---- locate the FinnGen files anywhere under the working directory --------
find_file <- function(pattern, what) {
  hits <- list.files(".", pattern = pattern, recursive = TRUE, full.names = TRUE)
  hits <- hits[!grepl("^\\./\\.", hits)]          # skip hidden dirs
  if (!length(hits)) {
    stop("Cannot find the ", what, " file (pattern: ", pattern, ").\n",
         "Searched recursively under: ", normalizePath("."), "\n",
         "Move the file under this folder, or edit the path at the top of the script.")
  }
  if (length(hits) > 1) message("  multiple matches for ", what, "; using: ", hits[1])
  message("  ", what, ": ", hits[1])
  hits[1]
}
message("Locating outcome GWAS files ...")
COPD_GZ <- find_file("finngen_R12_J10_COPD\\.gz$", "COPD outcome")
T2D_GZ  <- find_file("finngen_R12_T2D\\.gz$",      "T2D outcome")

SIG <- 5e-8
MHC <- c(6, 25e6, 34e6)

## ---- exposures: id + display label + tier ---------------------------------
## tier 1 = modifiable risk factor (main figure)
## tier 3 = positive control, tier 4 = negative control, cov = MVMR covariate
EXP <- tribble(
  ~id,            ~label,                    ~tier,
  "ieu-b-40",     "Body mass index",         "1",
  "ieu-b-4877",   "Smoking initiation",      "1",
  "ieu-b-73",     "Alcoholic drinks/week",   "1",
  "ieu-b-114",    "Fasting glucose",         "3",
  "ieu-b-116",    "Fasting insulin",         "3",
  "ieu-b-103",    "HbA1c",                   "3",
  "ukb-b-533",    "Ease of skin tanning",    "4",
  "ieu-a-1239",   "Years of schooling",      "cov"
)

## ---- outcome loaders (FinnGen schema) -------------------------------------
load_outcome <- function(path, label) {
  dt <- data.table::fread(path,
        select = c("#chrom","pos","ref","alt","rsids","beta","sebeta","pval","af_alt"))
  data.table::setnames(dt, c("chr","pos","other_allele.outcome","effect_allele.outcome",
                             "SNP","beta.outcome","se.outcome","pval.outcome","eaf.outcome"))
  dt$outcome <- label; dt$id.outcome <- label
  as.data.frame(dt)
}
message("Loading outcomes ...")
OUT_COPD <- load_outcome(COPD_GZ, "COPD")
OUT_T2D  <- load_outcome(T2D_GZ,  "T2D")

## ---- main loop: ONE extraction per exposure, reused for both outcomes -----
all_methods <- list(); ivw_re <- list(); instr_log <- list()

for (i in seq_len(nrow(EXP))) {
  lab <- EXP$label[i]
  message("\n=== ", lab, " (", EXP$id[i], ") ===")

  ins <- tryCatch(extract_instruments(EXP$id[i], p1 = SIG, clump = TRUE),
                  error = function(e) { message("  extract failed: ", conditionMessage(e)); NULL })
  if (is.null(ins) || nrow(ins) == 0) { message("  SKIPPED - no instruments"); next }

  # drop MHC if position columns are available
  if (all(c("chr.exposure","pos.exposure") %in% names(ins))) {
    ins <- ins[!(ins$chr.exposure == MHC[1] &
                 ins$pos.exposure >= MHC[2] & ins$pos.exposure <= MHC[3]), ]
  }
  ins$exposure <- lab
  message("  instruments: ", nrow(ins))

  instr_log[[lab]] <- data.frame(exposure = lab, id = EXP$id[i],
                                 SNP = ins$SNP, stringsAsFactors = FALSE)

  for (oc in c("COPD","T2D")) {
    out <- if (oc == "COPD") OUT_COPD else OUT_T2D
    h <- harmonise_data(ins, out, action = 2)
    h <- h[h$mr_keep, ]
    if (nrow(h) < 3) { message("  <3 SNPs for ", oc, " - skipped"); next }

    # ---- all five methods, SAME SNP set ----
    res5 <- mr(h, method_list = c("mr_ivw","mr_egger_regression",
                                  "mr_weighted_median","mr_weighted_mode","mr_simple_mode"))
    # ---- random-effects IVW on the SAME SNP set ----
    resRE <- mr(h, method_list = "mr_ivw_mre")

    res <- bind_rows(res5, resRE) %>% generate_odds_ratios()
    res$exposure <- lab; res$outcome <- oc; res$tier <- EXP$tier[i]
    res$nsnp_harmonised   <- nrow(h)
    res$mean_F            <- mean((h$beta.exposure / h$se.exposure)^2)
    res$Q_ivw_p           <- tryCatch(mr_heterogeneity(h)$Q_pval[1], error = function(e) NA)
    res$egger_intercept_p <- tryCatch(mr_pleiotropy_test(h)$pval,    error = function(e) NA)
    all_methods[[paste(lab, oc)]] <- res

    ivw_re[[paste(lab, oc)]] <- res %>%
      filter(grepl("random effects", method)) %>%
      transmute(exposure, outcome, tier, nsnp, or, or_lci95, or_uci95, pval)

    # ---- LEAVE-ONE-OUT ----
    loo <- tryCatch(mr_leaveoneout(h), error = function(e) NULL)
    if (!is.null(loo)) {
      slug <- gsub("[^A-Za-z0-9]+", "_", lab)
      write_csv(loo, file.path(LOODIR, sprintf("%s_%s_LOO.csv", slug, oc)))
      p <- mr_leaveoneout_plot(loo)[[1]] +
        labs(title = sprintf("Leave-one-out: %s on %s", lab, oc))
      ggsave(file.path(LOODIR, sprintf("%s_%s_LOO.png", slug, oc)),
             p, width = 6, height = max(4, 0.12 * nrow(loo)), dpi = 200,
             bg = "white", limitsize = FALSE)
    }
    message("  ", oc, ": n=", nrow(h),
            "  IVW-RE OR=", round(ivw_re[[paste(lab, oc)]]$or, 3))
  }
}

## ---- write unified outputs -------------------------------------------------
am <- bind_rows(all_methods)
# BH-FDR across tier-1 exposures only, within outcome, on the RE-IVW rows
am <- am %>%
  group_by(outcome) %>%
  mutate(qval_ivw = ifelse(grepl("random effects", method) & tier == "1",
                           p.adjust(ifelse(grepl("random effects", method) & tier == "1", pval, NA),
                                    method = "BH"), NA)) %>%
  ungroup()

write_csv(am, file.path(OUTDIR, "univariable_all_methods_unified.csv"))
write_csv(bind_rows(ivw_re), file.path(OUTDIR, "Summary_IVW_RE_unified.csv"))
write_csv(bind_rows(instr_log), file.path(OUTDIR, "instruments_used.csv"))

## ---- consistency check ----------------------------------------------------
cat("\n================ SNP COUNT CHECK (should be identical per exposure) ==========\n")
am %>% filter(method %in% c("Inverse variance weighted",
                            "Inverse variance weighted (multiplicative random effects)")) %>%
  select(exposure, outcome, method, nsnp) %>%
  tidyr::pivot_wider(names_from = method, values_from = nsnp) %>%
  print(n = 50)

cat("\nDONE. Everything downstream should now be rebuilt from:\n",
    "  ", file.path(OUTDIR, "Summary_IVW_RE_unified.csv"), " (Fig 7A)\n",
    "  ", file.path(OUTDIR, "univariable_all_methods_unified.csv"), " (supplementary table)\n",
    "  ", LOODIR, "/ (leave-one-out CSV + PNG)\n", sep = "")
