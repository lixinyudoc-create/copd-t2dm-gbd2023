# Run after 08a_fig3_cooccurrence_3x3.R in the same R session (uses copd, t2d, binq,
# copd_br, t2d_br, YEARS and OUT_DIR created there). Writes the country-level
# co-occurrence classification used by 11_fig5CD_PAF_matrix.R.
# ==== 追加:导出每国分档 + 各格国家清单（1990 & 2023）====
lvl <- c("Low","Med","High")
classify <- function(yr) {
  inner_join(copd[[as.character(yr)]], t2d[[as.character(yr)]], by = "location_name") %>%
    transmute(year = yr, location_name,
              COPD_rate = round(COPD, 1), T2DM_rate = round(T2D, 1),
              COPD_q = binq(COPD, copd_br), T2DM_q = binq(T2D, t2d_br),
              COPD_level = lvl[COPD_q], T2DM_level = lvl[T2DM_q],
              cell = paste0(lvl[T2DM_q], " T2DM / ", lvl[COPD_q], " COPD")) %>%
    arrange(desc(T2DM_q), desc(COPD_q), location_name)
}
cls <- bind_rows(lapply(YEARS, classify))
write.csv(cls, file.path(OUT_DIR, "cooccurrence_classification_1990_2023.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

for (yr in YEARS) {
  cat("\n===============  ", yr, "  ===============\n")
  d <- dplyr::filter(cls, year == yr)
  for (t in 3:1) for (cc in 3:1) {
    s <- dplyr::filter(d, T2DM_q == t, COPD_q == cc)
    cat(sprintf("\n[%s T2DM / %s COPD]  n = %d\n", lvl[t], lvl[cc], nrow(s)))
    if (nrow(s)) cat(strwrap(paste(s$location_name, collapse = ", "), width = 100), sep = "\n")
  }
}