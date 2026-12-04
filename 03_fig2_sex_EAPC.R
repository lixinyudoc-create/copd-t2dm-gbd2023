# =============================================================
# Fig 2 · Panel C (COPD) / Panel D (T2DM) —— 分开导出,各一份文件
# EAPC of age-standardised DALY rate, 1990-2023, by SDI region x sex
#
# v8 (Dec 2026):
#   [1] y 轴标题改英式拼写 age-standardised(与正文、图注一致)
#   [2] 负数用真正的减号 − (U+2212),不用连字符 -:柱顶数值、y 轴刻度、全球参考线图例三处
#
# 排版对齐 fig1_maps.R:base_size 11 / 图例 8-7 / dpi 400 / bg white / cairo_pdf
# 配色取自与 Fig1 地图同一套 Brewer 调色板(Blues = COPD, Reds = T2DM)
# 图上不写疾病名、不写 panel 字母 —— 后期在 PS 里加
# =============================================================
library(tidyverse)

# ---- 路径 ----------------------------------------------------
root <- "."
eapc <- file.path(root, "raw_data", "EAPC_data")

f_copd <- file.path(eapc, "COPD", "DALYs",
                    "EAPC_COPD_DALYs_Age-standardized_1990_2023.csv")
f_t2d  <- file.path(eapc, "Diabetes", "DALYs",
                    "EAPC_Diabetes_DALYs_Age-standardized_1990_2023.csv")

OUT_DIR <- file.path(root, "output", "fig2")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
stopifnot(file.exists(f_copd), file.exists(f_t2d))
# --------------------------------------------------------------

sdi_levels <- c("Low SDI", "Low-middle SDI", "Middle SDI",
                "High-middle SDI", "High SDI")

# 蓝 = COPD、红 = T2DM(与 Fig1 地图同色系);Male 用更深的一档
pal_copd <- c(Female = "#A8CBE8", Male = "#123F66")
pal_t2d  <- c(Female = "#F0A9A0", Male = "#700000")

# 全球参考线的线型:图上与图例共用,避免两处不一致
GLOB_LTY <- "dotdash"   # - . - .

# [2] 把连字符负号换成排版用减号 −
minus <- function(x) gsub("-", "\u2212", x, fixed = TRUE)

read_eapc <- function(file) {
  read_csv(file, show_col_types = FALSE) %>%
    filter(sex_name %in% c("Male", "Female")) %>%
    mutate(sex_name = factor(sex_name, levels = c("Female", "Male")))
}

make_panel <- function(df, pal, legend_pos, ybreaks) {
  bars <- df %>%
    filter(location_name %in% sdi_levels) %>%
    mutate(location_name = factor(location_name, levels = sdi_levels))

  # 全球参考线按性别各一条(Both 是人口加权平均,会掩盖性别分化,不用)
  glob <- df %>%
    filter(location_name == "Global") %>%
    mutate(lab = minus(sprintf("Global, %s (%+.2f)", tolower(sex_name), eapc)))
  glob_lab <- setNames(glob$lab, as.character(glob$sex_name))

  ggplot(bars, aes(location_name, eapc, fill = sex_name)) +
    geom_hline(yintercept = 0, colour = "grey20", linewidth = 0.35) +
    geom_hline(data = glob, aes(yintercept = eapc, colour = sex_name),
               linetype = GLOB_LTY, linewidth = 0.5) +
    geom_col(position = position_dodge(width = 0.72), width = 0.62,
             colour = "grey35", linewidth = 0.2) +
    geom_errorbar(aes(ymin = eapc_lower, ymax = eapc_upper),
                  position = position_dodge(width = 0.72),
                  width = 0.14, linewidth = 0.35, colour = "grey20") +
    geom_text(aes(y = if_else(eapc > 0, eapc_upper, eapc_lower),
                  label = minus(sprintf("%.2f", eapc)),
                  vjust = if_else(eapc > 0, -0.7, 1.5)),
              position = position_dodge(width = 0.72),
              size = 2.3, colour = "grey20", fontface = "bold") +
    scale_y_continuous(breaks = ybreaks, labels = function(b) minus(format(b, trim = TRUE)),
                       expand = expansion(mult = c(0.08, 0.10))) +
    scale_fill_manual(values = pal, name = "Sex") +
    scale_colour_manual(values = pal, name = "Global EAPC",
                        labels = glob_lab) +
    labs(x = "Socio-demographic Index (SDI)",
         y = "EAPC of age-standardised DALY rate (%)") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey90"),
          panel.border       = element_rect(linewidth = 0.4, colour = "grey40"),
          axis.title.x       = element_text(size = 11, face = "bold",
                                             margin = margin(t = 8)),
          axis.title.y       = element_text(size = 11, face = "bold",
                                             margin = margin(r = 6)),
          axis.text          = element_text(size = 8),   # 刻度不加粗
          legend.title       = element_text(size = 8),   # 图例不加粗
          legend.text        = element_text(size = 7),
          legend.key.size    = unit(3.5, "mm"),
          legend.key.spacing.y = unit(1.8, "mm"),   # 图例色块之间拉开距离
          legend.spacing.y     = unit(1.5, "mm"),
          legend.background  = element_blank(),
          legend.position    = legend_pos,
          legend.justification = legend_pos)
}

pC <- make_panel(read_eapc(f_copd), pal_copd, c(0.02, 0.02), ybreaks = -3:0)
pD <- make_panel(read_eapc(f_t2d),  pal_t2d,  c(0.98, 0.98), ybreaks = 0:2)

# ---- 分开导出 ------------------------------------------------
for (x in list(list(p = pC, nm = "Fig2_C_COPD"),
               list(p = pD, nm = "Fig2_D_T2DM"))) {
  ggsave(file.path(OUT_DIR, paste0(x$nm, ".pdf")), x$p,
         width = 6.6, height = 5.0, device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(x$nm, ".png")), x$p,
         width = 6.6, height = 5.0, dpi = 400, bg = "white")
}
cat("\n完成 ->", normalizePath(OUT_DIR), "\n")
