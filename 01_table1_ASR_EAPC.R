# =============================================================
# Table 1 —— 负担总表（带 95% UI）+ T2DM : COPD 比值列
#
# 相对上一版的改动：
#  (1) 每个指标块末尾新增 1 列 "T2DM : COPD"，内容为 1990 → 2023 的比值
#      比值 = T2DM 的 ASR ÷ COPD 的 ASR（用点估计 val 计算，不带 UI）
#      >1 表示糖尿病负担更重；<1 表示 COPD 负担更重
#  (2) METRICS 开关：自由选择要出哪几个指标
#      推荐主文用 c("Prevalence","DALYs","Deaths") —— 患病/DALY/死亡三点成梯度
#  (3) RATIO_STYLE 开关：
#      "arrow"  → 一列，写成 "0.61 → 1.16"（省宽，推荐）
#      "twocol" → 两列，1990 和 2023 分开
# =============================================================
library(dplyr); library(readr)

# ---- 改这两行 -----------------------------------------------
RAW <- "raw_data/analysis_data"
OUT <- "output/Table1_burden_summary.csv"
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
# -------------------------------------------------------------

# 选指标：主文推荐三个（患病 / DALY / 死亡），发病可省
METRICS     <- c("Prevalence", "DALYs", "Deaths")
# 其他可选写法：
#   c("DALYs","Deaths")                                    # 最窄
#   c("Prevalence","Incidence","DALYs","Deaths")           # 全四个（补充材料）

RATIO_STYLE <- "arrow"     # "arrow" 或 "twocol"
YEARS <- 1990:2023

find_csv <- function(stem) {
  hits <- list.files(RAW, pattern = paste0("^", stem, "\\.csv$"),
                     recursive = TRUE, full.names = TRUE)
  if (!length(hits)) return(NA_character_)
  hits[1]
}

files_all <- list(
  Prevalence = c(COPD = "Prevalence_COPD", T2DM = "Prevalence_Diabetes"),
  Incidence  = c(COPD = "Incidence_COPD",  T2DM = "Incidence_Diabetes"),
  DALYs      = c(COPD = "DALYs_COPD",      T2DM = "DALYs_Diabetes"),
  Deaths     = c(COPD = "Deaths_COPD",     T2DM = "Deaths_Diabetes"))

stopifnot(all(METRICS %in% names(files_all)))
files    <- files_all[METRICS]          # 保持 METRICS 指定的顺序
DISEASES <- c("COPD", "T2DM")

rows <- tibble::tribble(
  ~label,             ~sex,     ~loc,               ~section,
  "Global",           "Both",   "Global",           FALSE,
  "Sex",              NA,       NA,                 TRUE,
  "Female",           "Female", "Global",           FALSE,
  "Male",             "Male",   "Global",           FALSE,
  "SDI",              NA,       NA,                 TRUE,
  "High SDI",         "Both",   "High SDI",         FALSE,
  "High-middle SDI",  "Both",   "High-middle SDI",  FALSE,
  "Middle SDI",       "Both",   "Middle SDI",       FALSE,
  "Low-middle SDI",   "Both",   "Low-middle SDI",   FALSE,
  "Low SDI",          "Both",   "Low SDI",          FALSE)

# ---- 读原始长表：Age-standardized × Rate，保留 upper/lower ----
raw_cache <- new.env()
get_raw <- function(measure, disease) {
  key <- paste(measure, disease)
  if (!is.null(raw_cache[[key]])) {
    v <- raw_cache[[key]]; if (isTRUE(is.na(v))) return(NULL) else return(v)
  }
  path <- find_csv(files[[measure]][[disease]])
  if (is.na(path)) { raw_cache[[key]] <- NA; return(NULL) }
  d <- suppressMessages(read_csv(path, show_col_types = FALSE)) %>%
    filter(age_name == "Age-standardized", metric_name == "Rate") %>%
    select(location_name, sex_name, year, val, upper, lower)
  raw_cache[[key]] <- d; d
}

eapc <- function(s) {
  s <- s[is.finite(s$val) & s$val > 0, ]
  if (nrow(s) < 3) return(c(NA, NA, NA))
  m <- lm(log(val) ~ year, s); b <- coef(m)[["year"]]; ci <- confint(m)["year", ]
  (exp(c(b, ci[1], ci[2])) - 1) * 100
}

asr_ui <- function(row) {
  if (nrow(row) == 0) return("—")
  sprintf("%.1f (%.1f\u2013%.1f)", row$val, row$lower, row$upper)
}

cell <- function(measure, disease, sex, loc) {   # 1990 / 2023 / EAPC(CI)
  d <- get_raw(measure, disease); if (is.null(d)) return(c("NF", "NF", "NF"))
  s <- d %>% filter(sex_name == sex, location_name == loc) %>% arrange(year)
  if (nrow(s) == 0) return(c("—", "—", "—"))
  r90 <- s %>% filter(year == 1990); r23 <- s %>% filter(year == 2023)
  e <- eapc(s %>% select(year, val))
  c(asr_ui(r90), asr_ui(r23),
    if (is.na(e[1])) "—" else sprintf("%.2f (%.2f, %.2f)", e[1], e[2], e[3]))
}

# ---- 新增：取某年某指标某病的点估计，用于算比值 -------------
val_at <- function(measure, disease, sex, loc, yr) {
  d <- get_raw(measure, disease); if (is.null(d)) return(NA_real_)
  v <- d %>% filter(sex_name == sex, location_name == loc, year == yr) %>% pull(val)
  if (!length(v)) NA_real_ else v[1]
}

# ---- 新增：比值单元格（T2DM ÷ COPD） -------------------------
ratio_cells <- function(measure, sex, loc) {
  r90 <- val_at(measure, "T2DM", sex, loc, 1990) /
         val_at(measure, "COPD", sex, loc, 1990)
  r23 <- val_at(measure, "T2DM", sex, loc, 2023) /
         val_at(measure, "COPD", sex, loc, 2023)
  f <- function(x) if (is.na(x) || !is.finite(x)) "—" else sprintf("%.2f", x)
  if (RATIO_STYLE == "arrow") sprintf("%s \u2192 %s", f(r90), f(r23))
  else c(f(r90), f(r23))
}

n_ratio_col <- if (RATIO_STYLE == "arrow") 1L else 2L
block_width <- length(DISEASES) * 3L + n_ratio_col     # 6 或 7/8

miss <- character(0)
build_row <- function(rw) {
  if (rw$section) return(c(rw$label, rep("", length(files) * block_width)))
  out <- rw$label
  for (mt in names(files)) {
    for (dz in DISEASES) {
      trio <- cell(mt, dz, rw$sex, rw$loc)
      if (all(trio == "—")) miss <<- union(miss, rw$loc)
      out <- c(out, trio)
    }
    out <- c(out, ratio_cells(mt, rw$sex, rw$loc))   # 比值列接在该指标块末尾
  }
  out
}
mat <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) build_row(rows[i, ])))
if (length(miss)) { cat("\n\u26a0 未找到 location:\n"); print(miss) }

# ---- Word 三线表 --------------------------------------------
library(flextable); library(officer)

cn <- "Location"
for (m in names(files)) {
  for (d in DISEASES) cn <- c(cn, paste(m, d, c("1990", "2023", "EAPC"), sep = "_"))
  cn <- c(cn, if (RATIO_STYLE == "arrow") paste0(m, "_ratio")
              else paste0(m, "_ratio_", c("1990", "2023")))
}
df <- as.data.frame(mat, stringsAsFactors = FALSE); colnames(df) <- cn
readr::write_csv(df, OUT)

nblk <- length(files)

# 底层表头
bottom <- "Location"
for (m in names(files)) {
  bottom <- c(bottom, rep(c("ASR 1990\n(95% UI)", "ASR 2023\n(95% UI)",
                            "EAPC\n(%, 95% CI)"), length(DISEASES)))
  bottom <- c(bottom, if (RATIO_STYLE == "arrow") "1990 \u2192 2023" else c("1990", "2023"))
}

# 中层表头：COPD / T2DM / T2DM : COPD
mid_vals  <- c("", rep(c(DISEASES, "T2DM : COPD"), nblk))
mid_width <- c(1, rep(c(3, 3, n_ratio_col), nblk))

ft <- flextable(df)
ft <- set_header_labels(ft, values = setNames(as.list(bottom), cn))
ft <- add_header_row(ft, top = TRUE, values = mid_vals, colwidths = mid_width)
ft <- add_header_row(ft, top = TRUE,
        values = c("Location", paste0(names(files), " \u2014 ASR per 100,000")),
        colwidths = c(1, rep(block_width, nblk)))
ft <- merge_at(ft, i = 1:3, j = 1, part = "header")

ft <- theme_booktabs(ft)
ft <- align(ft, align = "center", part = "all")
ft <- align(ft, j = 1, align = "left", part = "all")
ft <- bold(ft, part = "header")
ft <- bold(ft, j = 1, part = "body")
sec_i <- which(rows$section)
if (length(sec_i)) { ft <- bold(ft, i = sec_i, part = "body")
                     ft <- bg(ft, i = sec_i, bg = "#F2F2F2", part = "body") }
ft <- fontsize(ft, size = 7, part = "all")
ft <- add_footer_lines(ft, values = c(
  "ASR, age-standardised rate per 100 000 person-years (GBD world standard population), shown with 95% uncertainty interval (UI). EAPC, estimated annual percentage change = (exp(\u03b2) \u2212 1) \u00d7 100 from a log-linear regression of ln(ASR) on calendar year over 1990\u20132023, with 95% CI from the same regression.",
  "T2DM : COPD, ratio of the age-standardised type 2 diabetes rate to the age-standardised COPD rate, calculated from point estimates; a value above 1 indicates a greater type 2 diabetes burden and a value below 1 a greater COPD burden.",
  "COPD, chronic obstructive pulmonary disease; T2DM, type 2 diabetes mellitus; DALYs, disability-adjusted life-years; SDI, Socio-demographic Index."))
ft <- fontsize(ft, size = 6.5, part = "footer")
ft <- set_table_properties(ft, layout = "autofit")

OUT_DOCX <- sub("\\.csv$", paste0("_", paste(METRICS, collapse = "-"), ".docx"), OUT)
sect <- prop_section(page_size = page_size(orient = "landscape"), type = "continuous")
save_as_docx(ft, path = OUT_DOCX, pr_section = sect)
cat("\n完成 ->", OUT_DOCX, "\n指标:", paste(METRICS, collapse = ", "),
    " 比值样式:", RATIO_STYLE, "\n")
