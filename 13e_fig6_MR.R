# =============================================================================
# Fig 6 — Mendelian randomisation  (v2, Dec 2026)
#   Panel A: univariable MR (random-effects IVW), (1) COPD and (2) type 2 diabetes
#   Panel B: univariable vs multivariable MR (dumbbell), COPD | type 2 diabetes
#
# 相对原图的改动(按 eClinicalMedicine 格式与正文统一):
#   * T2D → T2DM(图注中定义 T2DM=type 2 diabetes)
#   * "P-value" → "p value";图例 "P<0.05" → "p<0.05"
#   * p 值按 Lancet 规则:两位有效数字,<0.0001 时写 "<0.0001"
#   * Body mass index → Body-mass index
#   * B 图:条件 F<10 的暴露自动加 †(与图注一致)
#   * 自动查找输入文件,不需要 setwd();直接点 Source 运行
#
# 输入(在 ~/Desktop/Co-occurred 下任意位置均可,脚本会自动找):
#   Summary_IVW_RE_unified.csv       (rerun_unified_univariable.R 输出)
#   MVMR_estimates_4exposure.csv     (mvmr_diagnostics_and_loo_summary.R 输出)
#   MVMR_conditionalF_QA.csv         (同上,用于 † 标记)
# 输出(与 Summary_IVW_RE_unified.csv 同一文件夹):
#   Fig6A_univariable_MR.png/.pdf, Fig6B_MVMR_dumbbell.png/.pdf
#   图上不加 A/B 面板字母,后期在 PS 里加
# =============================================================================
library(tidyverse)
library(patchwork)

## ---- 自动查找输入文件 --------------------------------------------------------
find_input <- function(name) {
  roots <- unique(c(getwd(), path.expand("~/Desktop/Co-occurred"),
                    path.expand("~/Downloads")))
  roots <- roots[dir.exists(roots)]
  for (r in roots) {
    hits <- list.files(r, pattern = paste0("^", gsub(".", "\\.", name, fixed = TRUE), "$"),
                       recursive = TRUE, full.names = TRUE)
    if (length(hits)) {
      hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
      if (length(hits) > 1) message("  找到多个 ", name, ",使用最新的一个")
      message("找到 ", name, ":\n  ", hits[1])
      return(hits[1])
    }
  }
  message("没有自动找到 ", name, ",请在弹出的窗口里选择这个文件")
  file.choose()
}

F_UNI  <- find_input("Summary_IVW_RE_unified.csv")
F_MV   <- find_input("MVMR_estimates_4exposure.csv")
F_COND <- find_input("MVMR_conditionalF_QA.csv")
OUT    <- dirname(F_UNI)

## ---- 常量 ----------------------------------------------------------------------
BLUE <- "#2166ac"; RED <- "#b2182b"; UNI_COL <- "#9aa0a6"; INK <- "grey10"
BRK  <- c(0.5, 1, 2, 4); XLO <- 0.4; XHI <- 4.0

EXPOSURES <- c("Body mass index", "Smoking initiation",
               "Alcoholic drinks/week", "Years of schooling")
DISPLAY <- c("Body mass index"       = "Body-mass index",
             "Smoking initiation"    = "Smoking initiation",
             "Alcoholic drinks/week" = "Alcoholic drinks/week",
             "Years of schooling"    = "Years of schooling")
GROUP <- c("Body mass index" = "Modifiable risk factors",
           "Smoking initiation" = "Modifiable risk factors",
           "Alcoholic drinks/week" = "Modifiable risk factors",
           "Years of schooling" = "Socioeconomic covariate")
DZ_LAB <- c(COPD = "COPD", T2D = "Type 2 diabetes")

norm_exposure <- function(x) {
  x <- sub(" \\|\\|.*", "", x)
  recode(x, "Alcoholic drinks per week" = "Alcoholic drinks/week",
            "body mass index" = "Body mass index",
            "smoking initiation" = "Smoking initiation",
            "Educational attainment (years of schooling)" = "Years of schooling")
}
norm_outcome <- function(x) ifelse(grepl("COPD", x, ignore.case = TRUE), "COPD", "T2D")

## Lancet: 两位有效数字;<0.0001 写 "<0.0001"
fmt_p <- function(p) ifelse(p < 1e-4, "<0.0001", formatC(signif(p, 2), format = "fg", digits = 2, flag = "#"))
fmt_or <- function(o, l, h) sprintf("%.2f (%.2f–%.2f)", o, l, h)

## ---- 读数据 --------------------------------------------------------------------
uni <- read_csv(F_UNI, show_col_types = FALSE) %>%
  mutate(exposure = norm_exposure(exposure), outcome = norm_outcome(outcome)) %>%
  filter(exposure %in% EXPOSURES)
stopifnot("Summary_IVW_RE_unified.csv 里缺少暴露或结局" = nrow(uni) == 8)

mv <- read_csv(F_MV, show_col_types = FALSE) %>%
  mutate(exposure = norm_exposure(exposure), outcome = norm_outcome(outcome)) %>%
  filter(exposure %in% EXPOSURES)
stopifnot("MVMR_estimates_4exposure.csv 里缺少暴露或结局" = nrow(mv) == 8)

cond <- read_csv(F_COND, show_col_types = FALSE) %>%
  mutate(exposure = norm_exposure(exposure)) %>%
  group_by(exposure) %>% summarise(condF = max(condF_gencov0, na.rm = TRUE), .groups = "drop")
weak <- cond$exposure[cond$condF < 10]
message("条件 F<10(加 †): ", paste(weak, collapse = ", "))

## =============================================================================
## Panel A — 每个结局一张表格式森林图
## =============================================================================
rows_A <- tibble(exposure = EXPOSURES, group = GROUP[EXPOSURES]) %>%
  group_by(group) %>% mutate(first = row_number() == 1) %>% ungroup()
## 行布局:组标题行 + 暴露行
layout_A <- bind_rows(lapply(unique(rows_A$group), function(g) {
  bind_rows(tibble(type = "header", label = g),
            tibble(type = "row", exposure = rows_A$exposure[rows_A$group == g]))
})) %>% mutate(y = rev(seq_len(n())) + 0.8)   # 底部留出 Protective/Risk 箭头的位置
NY <- nrow(layout_A) + 0.8

panelA <- function(dz, col, shp) {
  d <- layout_A %>% filter(type == "row") %>%
    left_join(filter(uni, outcome == dz), by = "exposure") %>%
    mutate(sig = pval < 0.05, name = DISPLAY[exposure],
           or_txt = fmt_or(or, or_lci95, or_uci95), p_txt = fmt_p(pval))
  hdr <- layout_A %>% filter(type == "header")
  top <- NY + 1

  ## 左:表格
  tbl <- ggplot() +
    geom_rect(data = hdr, aes(xmin = 0, xmax = 1, ymin = y - 0.42, ymax = y + 0.42),
              fill = "grey90") +
    geom_text(data = hdr, aes(x = 0.01, y = y, label = label), hjust = 0,
              fontface = "bold", size = 3.4, colour = INK) +
    geom_text(data = d, aes(x = 0.01, y = y, label = name), hjust = 0, size = 3.4, colour = INK) +
    geom_text(data = d, aes(x = 0.42, y = y, label = or_txt), hjust = 0, size = 3.4, colour = INK) +
    geom_text(data = d, aes(x = 0.70, y = y, label = p_txt), hjust = 0, size = 3.4, colour = INK) +
    geom_text(data = d, aes(x = 0.88, y = y, label = nsnp), hjust = 0, size = 3.4, colour = INK) +
    annotate("text", x = c(0.01, 0.42, 0.70, 0.88), y = top, hjust = 0, fontface = "bold",
             size = 3.4, label = c("Exposure", "OR (95% CI)", "p value", "N SNP"), colour = INK) +
    annotate("segment", x = 0, xend = 1, y = top - 0.5, yend = top - 0.5, linewidth = 0.4) +
    annotate("segment", x = 0, xend = 1, y = 0.25, yend = 0.25, linewidth = 0.4) +
    coord_cartesian(xlim = c(0, 1), ylim = c(-0.9, top + 0.3), expand = FALSE, clip = "off") +
    theme_void()

  ## 右:森林图(对数刻度)
  fr <- ggplot(d, aes(y = y)) +
    annotate("segment", x = 1, xend = 1, y = 0.4, yend = top - 0.6,
             colour = col, linetype = "dashed", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = pmax(or_lci95, XLO), xmax = pmin(or_uci95, XHI)),
                   height = 0.18, linewidth = 0.45, colour = INK) +
    geom_point(aes(x = or, fill = ifelse(sig, col, "white")), shape = shp, size = 3,
               colour = col, stroke = 0.9) +
    scale_fill_identity() +
    annotate("segment", x = XLO, xend = XHI, y = 0.25, yend = 0.25, linewidth = 0.4) +
    annotate("segment", x = BRK, xend = BRK, y = 0.25, yend = 0.05, linewidth = 0.4) +
    annotate("text", x = BRK, y = -0.25, label = c("0.5", "1", "2", "4"), size = 3.2, colour = INK) +
    annotate("segment", x = 0.97, xend = 0.48, y = 0.65, yend = 0.65, linewidth = 0.35,
             arrow = arrow(length = unit(0.12, "cm"), ends = "first", type = "closed")) +
    annotate("segment", x = 1.03, xend = 3.6, y = 0.65, yend = 0.65, linewidth = 0.35,
             arrow = arrow(length = unit(0.12, "cm"), ends = "first", type = "closed")) +
    annotate("text", x = 0.72, y = 0.92, label = "Protective", size = 2.9, colour = INK) +
    annotate("text", x = 1.9,  y = 0.92, label = "Risk", size = 2.9, colour = INK) +
    scale_x_log10() +
    coord_cartesian(xlim = c(XLO, XHI), ylim = c(-0.9, top + 0.3), expand = FALSE, clip = "off") +
    theme_void()

  ## 图例
  lg <- ggplot() +
    annotate("point", x = c(0.02, 0.02), y = c(2, 1), shape = shp, size = 3,
             colour = col, fill = c(col, "white"), stroke = 0.9) +
    annotate("text", x = 0.05, y = c(2, 1), hjust = 0, size = 3.2, colour = INK,
             label = paste0(DZ_LAB[[dz]], c(" – significant (p<0.05)", " – not significant"))) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0.5, 2.5), clip = "off") + theme_void()

  ((tbl | fr) + plot_layout(widths = c(1.15, 1))) / (plot_spacer() | lg) +
    plot_layout(heights = c(1, 0.16))
}

pA1 <- panelA("COPD", BLUE, 22)
pA2 <- panelA("T2D",  RED,  21)
figA <- wrap_elements(pA1) / wrap_elements(pA2) +
  plot_annotation(tag_levels = list(c("(1)", "(2)"))) &
  theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(OUT, "Fig6A_univariable_MR.png"), figA, width = 10, height = 8.6, dpi = 400, bg = "white")
ggsave(file.path(OUT, "Fig6A_univariable_MR.pdf"), figA, width = 10, height = 8.6, bg = "white",
       device = cairo_pdf)

## =============================================================================
## Panel B — 单变量 vs 多变量(dumbbell)
## =============================================================================
datB <- mv %>%
  transmute(exposure, outcome, or_mv = OR, p_mv = pval) %>%
  left_join(uni %>% transmute(exposure, outcome, or_uni = or), by = c("exposure", "outcome")) %>%
  mutate(sig = p_mv < 0.05,
         lab = paste0(DISPLAY[exposure], ifelse(exposure %in% weak, " †", "")),
         lab = factor(lab, levels = rev(paste0(DISPLAY[EXPOSURES],
                                              ifelse(EXPOSURES %in% weak, " †", "")))))

panelB <- function(dz, col, shp, show_y = TRUE) {
  d <- filter(datB, outcome == dz)
  p <- ggplot(d, aes(y = lab)) +
    geom_vline(xintercept = 1, colour = col, linetype = "dashed", linewidth = 0.4) +
    geom_segment(aes(x = or_uni, xend = or_mv, yend = lab), colour = "grey80", linewidth = 1,
                 arrow = arrow(length = unit(0.14, "cm"), type = "closed")) +
    geom_point(aes(x = or_uni), shape = shp, size = 3.2, colour = UNI_COL, fill = "white", stroke = 0.9) +
    geom_point(aes(x = or_mv, fill = ifelse(sig, col, "white")), shape = shp, size = 3.2,
               colour = col, stroke = 0.9) +
    scale_fill_identity() +
    scale_x_log10(limits = c(XLO, XHI), breaks = BRK, labels = c("0.5", "1", "2", "4")) +
    labs(x = "OR (log scale)", y = NULL) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(colour = "grey40", linewidth = 0.4),
          axis.text = element_text(colour = INK, size = 10),
          axis.title.x = element_text(colour = INK, size = 9.5))
  if (!show_y) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p
}

legB <- tibble(x = c(1, 1, 2, 2, 3, 3), y = c(2, 1, 2, 1, 2, 1),
               shp = c(22, 21, 22, 21, 22, 21),
               col = c(UNI_COL, UNI_COL, BLUE, RED, BLUE, RED),
               fil = c("white", "white", BLUE, RED, "white", "white"),
               lab = c("Univariable MR – COPD", "Univariable MR – T2DM",
                       "MVMR – COPD, significant", "MVMR – T2DM, significant",
                       "MVMR – COPD, not significant", "MVMR – T2DM, not significant"))
leg_panel <- ggplot(legB) +
  geom_point(aes(x, y, shape = shp, colour = col, fill = fil), size = 3.2, stroke = 0.9) +
  geom_text(aes(x + 0.07, y, label = lab), hjust = 0, size = 3.1, colour = INK) +
  scale_shape_identity() + scale_colour_identity() + scale_fill_identity() +
  coord_cartesian(xlim = c(0.9, 3.9), ylim = c(0.5, 2.5), clip = "off") + theme_void()

figB <- (panelB("COPD", BLUE, 22) | panelB("T2D", RED, 21, show_y = FALSE)) / leg_panel +
  plot_layout(heights = c(1, 0.22))

ggsave(file.path(OUT, "Fig6B_MVMR_dumbbell.png"), figB, width = 11, height = 5, dpi = 400, bg = "white")
ggsave(file.path(OUT, "Fig6B_MVMR_dumbbell.pdf"), figB, width = 11, height = 5, bg = "white",
       device = cairo_pdf)

message("\n完成。图已保存到:\n  ", OUT,
        "\n  Fig6A_univariable_MR.png / .pdf\n  Fig6B_MVMR_dumbbell.png / .pdf")
cat("\n核对用:单变量 OR\n"); print(uni %>% transmute(exposure, outcome, nsnp, OR = fmt_or(or, or_lci95, or_uci95), p = fmt_p(pval)))
cat("\n核对用:MVMR OR\n");  print(mv %>% transmute(exposure, outcome, OR = fmt_or(OR, lo, hi), p = fmt_p(pval)))
