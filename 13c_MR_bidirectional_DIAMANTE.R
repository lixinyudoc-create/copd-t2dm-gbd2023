# =============================================================================
# bidirectional_and_sensitivity.R
#   Two jobs, both using DIAMANTE-EUR (non-UKB) as the T2D dataset:
#     (1) T2D SENSITIVITY — re-run BMI / smoking / alcohol -> T2D with DIAMANTE
#         instead of FinnGen, to show the main findings replicate across
#         T2D sources.
#     (2) BIDIRECTIONAL Fig 5C — COPD <-> T2D directly, using FinnGen COPD and
#         DIAMANTE T2D (NOT FinnGen on both sides, which would be one-sample MR).
#
# DIAMANTE-EUR columns (tab-sep, build37, NO sample-size column):
#   chromosome(b37) position(b37) chrposID rsID effect_allele other_allele
#   effect_allele_frequency Fixed-effects_beta Fixed-effects_SE Fixed-effects_p-value
# =============================================================================
suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr)
  library(data.table); library(dplyr); library(readr)
})

if (!nzchar(Sys.getenv("OPENGWAS_JWT"))) stop("Set OPENGWAS_JWT in ~/.Renviron first.")

DIAMANTE <- "DIAMANTE-EUR.sumstat.txt"
COPD_GZ  <- "finngen_R12_J10_COPD.gz"
OUTDIR   <- "Results_Bidirectional_Sensitivity"
dir.create(OUTDIR, showWarnings = FALSE)
CLUMP_R2 <- 0.001; CLUMP_KB <- 10000; SIG <- 5e-8
MHC <- c(6, 25e6, 34e6)

## ---- load DIAMANTE T2D (as outcome OR as exposure) -------------------------
message("Loading DIAMANTE-EUR (695 MB, ~30s) ...")
DT <- fread(DIAMANTE, sep = "\t",
  select = c("chromosome(b37)","position(b37)","rsID","effect_allele","other_allele",
             "effect_allele_frequency","Fixed-effects_beta","Fixed-effects_SE","Fixed-effects_p-value"))
setnames(DT, c("chr","pos","SNP","ea","oa","eaf","beta","se","pval"))
DT$ea <- toupper(DT$ea); DT$oa <- toupper(DT$oa)

diamante_as_outcome <- function() {
  d <- DT %>% transmute(SNP, effect_allele.outcome=ea, other_allele.outcome=oa,
                        eaf.outcome=eaf, beta.outcome=beta, se.outcome=se,
                        pval.outcome=pval, outcome="T2D_DIAMANTE", id.outcome="T2D_DIAMANTE")
  as.data.frame(d)
}
diamante_as_exposure <- function() {
  # clump DIAMANTE's genome-wide hits locally-through-API to build T2D instruments
  sig <- DT[pval < SIG & !(chr==MHC[1] & pos>=MHC[2] & pos<=MHC[3])]
  ex <- sig %>% transmute(SNP, beta.exposure=beta, se.exposure=se, pval.exposure=pval,
                          effect_allele.exposure=ea, other_allele.exposure=oa,
                          eaf.exposure=eaf, exposure="T2D", id.exposure="T2D_DIAMANTE")
  ex <- as.data.frame(ex)
  cl <- ld_clump(dplyr::tibble(rsid=ex$SNP, pval=ex$pval.exposure, id=ex$id.exposure),
                 clump_r2=CLUMP_R2, clump_kb=CLUMP_KB,
                 plink_bin=NULL, bfile=NULL)   # server-side clump
  ex[ex$SNP %in% cl$rsid, ]
}

## ---- load FinnGen COPD (as outcome OR as exposure) -------------------------
load_copd_outcome <- function() {
  dt <- fread(COPD_GZ, select=c("#chrom","pos","ref","alt","rsids","beta","sebeta","pval","af_alt"))
  setnames(dt, c("chr","pos","other_allele.outcome","effect_allele.outcome","SNP",
                 "beta.outcome","se.outcome","pval.outcome","eaf.outcome"))
  dt$outcome <- "COPD"; dt$id.outcome <- "COPD"
  as.data.frame(dt)
}
copd_as_exposure <- function() {
  dt <- fread(COPD_GZ, select=c("#chrom","pos","ref","alt","rsids","beta","sebeta","pval","af_alt"))
  setnames(dt, c("chr","pos","oa","ea","SNP","beta","se","pval","eaf"))
  sig <- dt[pval < SIG & !(chr==MHC[1] & pos>=MHC[2] & pos<=MHC[3])]
  ex <- sig %>% transmute(SNP, beta.exposure=beta, se.exposure=se, pval.exposure=pval,
                          effect_allele.exposure=ea, other_allele.exposure=oa,
                          eaf.exposure=eaf, exposure="COPD", id.exposure="COPD")
  ex <- as.data.frame(ex)
  cl <- ld_clump(dplyr::tibble(rsid=ex$SNP, pval=ex$pval.exposure, id=ex$id.exposure),
                 clump_r2=CLUMP_R2, clump_kb=CLUMP_KB, plink_bin=NULL, bfile=NULL)
  ex[ex$SNP %in% cl$rsid, ]
}

full_mr <- function(h, tag) {
  h <- h[h$mr_keep, ]
  if (nrow(h) < 3) { message("  <3 SNPs for ", tag); return(NULL) }
  res <- mr(h, method_list=c("mr_ivw_mre","mr_egger_regression",
                             "mr_weighted_median","mr_weighted_mode"))
  res <- generate_odds_ratios(res)
  res$het_Q_p <- tryCatch(mr_heterogeneity(h)$Q_pval[1], error=function(e) NA)
  res$egger_intercept_p <- tryCatch(mr_pleiotropy_test(h)$pval, error=function(e) NA)
  res$analysis <- tag
  res
}

## ===========================================================================
## (1) SENSITIVITY: BMI / smoking / alcohol -> T2D (DIAMANTE)
## ===========================================================================
message("\n=== T2D sensitivity (DIAMANTE) ===")
T2D_out <- diamante_as_outcome()
prim <- tribble(~id, ~lab,
  "ieu-b-40","Body mass index",
  "ieu-b-4877","Smoking initiation",
  "ieu-b-73","Alcoholic drinks per week")

sens <- list()
for (i in seq_len(nrow(prim))) {
  ins <- tryCatch(extract_instruments(prim$id[i], p1=SIG, clump=TRUE), error=function(e) NULL)
  if (is.null(ins)) { message("  no instruments: ", prim$lab[i]); next }
  ins$exposure <- prim$lab[i]
  h <- harmonise_data(ins, T2D_out, action=2)
  r <- full_mr(h, paste0(prim$lab[i], " -> T2D (DIAMANTE)"))
  if (!is.null(r)) sens[[prim$lab[i]]] <- r
}
sens_tbl <- bind_rows(sens)
write_csv(sens_tbl, file.path(OUTDIR, "T2D_sensitivity_DIAMANTE.csv"))
cat("\n-- IVW-MRE rows, DIAMANTE T2D --\n")
print(sens_tbl %>% filter(method=="Inverse variance weighted (multiplicative random effects)") %>%
        select(exposure, nsnp, or, or_lci95, or_uci95, pval), row.names=FALSE)

## ===========================================================================
## (2) BIDIRECTIONAL: COPD <-> T2D
## ===========================================================================
message("\n=== Bidirectional COPD <-> T2D ===")

# Direction A: COPD -> T2D  (FinnGen COPD instruments, DIAMANTE outcome)
insC <- copd_as_exposure()
message("COPD instruments: ", nrow(insC))
hA <- harmonise_data(insC, diamante_as_outcome(), action=2)
resA <- full_mr(hA, "COPD -> T2D")

# Direction B: T2D -> COPD  (DIAMANTE instruments, FinnGen COPD outcome)
insT <- diamante_as_exposure()
message("T2D instruments: ", nrow(insT))
hB <- harmonise_data(insT, load_copd_outcome(), action=2)
resB <- full_mr(hB, "T2D -> COPD")

bidir <- bind_rows(resA, resB)
write_csv(bidir, file.path(OUTDIR, "bidirectional_COPD_T2D.csv"))
cat("\n-- Bidirectional (all methods) --\n")
print(bidir %>% select(analysis, method, nsnp, or, or_lci95, or_uci95, pval,
                       het_Q_p, egger_intercept_p), row.names=FALSE)

message("\nDONE. Outputs in ", OUTDIR, ":")
message("  T2D_sensitivity_DIAMANTE.csv  — compare with FinnGen main results")
message("  bidirectional_COPD_T2D.csv    — Fig 5C (expect ~null both directions)")
