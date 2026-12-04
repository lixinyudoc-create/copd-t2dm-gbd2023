# =============================================================================
# GBD (Lancet Fig 3)-style risk-factor rank table  -- v11 (PAF, GBD Percent for both diseases)
#
# v11 (Dec 2026):
#   * 风险因素名称保留 GBD 原名(High body-mass index、sugar-sweetened),与正文和附表一致
#   * 负数用排版减号 − (U+2212):相对变化列和 1990 PAF 列(High alcohol use −0.2)
#
# 相对 v7 的改动：只换数据来源，版式、字号、配色、尺寸全部沿用 v7
#   * 数值由 SHAP importance share 改为 GBD 2023 全球年龄标化 PAF (% of DALYs)
#   * COPD: 归因年龄标化率 / 总年龄标化率（与 GBD 年龄标化 Percent 定义一致）
#   * T2DM: GBD 直接给出的年龄标化 Percent
#   * 只保留最细一级风险；剔除父层与高空腹血糖（定义性）；保留 GBD 认定的全部其他最细一级风险
#   * 1990 PAF < 0.5% 时相对变化不计算，显示 "—"（High alcohol use 1990 为负值）
#
# 输入（与本脚本放在同一文件夹）：
#   GBD_riskattrib_1990.csv / GBD_riskattrib_2023.csv
#   (GBD Results: Risk factor, DALYs, Percent, Age-standardized, Global)
# Run from the repository root: source("09_fig4_PAF_rank.R")
# =============================================================================
library(tidyverse)
library(patchwork)

OUT   <- getwd()
YEARS <- c(1990, 2023)

## GBD rei_id：父层 + 高空腹血糖（定义性）
DROP_REI <- c(85, 98, 104, 110, 126, 169, 202, 203, 331, 380, 381, 105)

## ---- vertical padding knobs (same as v7) -----------------------------------
PAD_TOP <- 1.15
PAD_BOT <- 0.55

raw <- bind_rows(read.csv("GBD_riskattrib_1990.csv", stringsAsFactors = FALSE),
                 read.csv("GBD_riskattrib_2023.csv", stringsAsFactors = FALSE)) %>%
  filter(location_name == "Global", sex_name == "Both", age_name == "Age-standardized",
         metric_name == "Percent", year %in% YEARS, !rei_id %in% DROP_REI)
copd <- raw %>% filter(grepl("obstructive", cause_name)) %>%
  transmute(year, feature = rei_name, share = 100 * val)
t2dm <- raw %>% filter(grepl("type 2", cause_name)) %>%
  transmute(year, feature = rei_name, share = 100 * val)

## 标签与 v7 写法一致
## v11: 保留 GBD 原名,不再改写
tidy_label <- function(f) f
minus <- function(x) gsub("-", "\u2212", x, fixed = TRUE)

CATS <- c("Behavioural", "Metabolic", "Environmental/occupational")
classify <- function(f) {
  factor(case_when(
    grepl("Smoking|Secondhand|^Diet|physical activity|alcohol|Sexual violence", f,
          ignore.case = TRUE)                          ~ "Behavioural",
    grepl("body-mass index|body mass index|fasting plasma glucose", f) ~ "Metabolic",
    TRUE                                               ~ "Environmental/occupational"
  ), levels = CATS)
}

fill_pal   <- c("Behavioural"                = "#FBD9D3",
                "Metabolic"                  = "#DADCEF",
                "Environmental/occupational" = "#D8EBD9")
border_pal <- c("Behavioural"                = "#E09A8D",
                "Metabolic"                  = "#8E93C4",
                "Environmental/occupational" = "#83BE88")

BW <- 0.46; BH <- 0.36
x1 <- 1; x2 <- 2.45
xc <- c(3.30, 3.85, 4.40)
XLIM <- c(0.50, 4.75)

prep <- function(d) {
  d %>% mutate(feature = tidy_label(feature)) %>%
    group_by(year) %>% mutate(rank = rank(-share, ties.method = "first")) %>%
    ungroup() %>%
    mutate(category = classify(feature),
           label = str_wrap(feature, 26),
           x = if_else(year == 1990, x1, x2))
}
dat_all <- list(COPD = prep(copd), T2DM = prep(t2dm))
n_rows  <- map_int(dat_all, ~ max(.x$rank))
message("rows per panel: ", paste(names(n_rows), n_rows, collapse = ", "))
if (n_rows[["COPD"]] != 8 || n_rows[["T2DM"]] != 17)
  stop("行数与预期 (8 / 17) 不符，检查输入文件")

make_panel <- function(dis) {
  dat <- dat_all[[dis]]
  n   <- max(dat$rank)

  wide <- dat %>% select(feature, category, year, rank, share) %>%
    pivot_wider(names_from = year, values_from = c(rank, share)) %>%
    mutate(pct_change = if_else(share_1990 > 0.5,
                                100 * (share_2023 - share_1990) / share_1990,
                                NA_real_),
           lty = if_else(share_2023 < share_1990, "dashed", "solid"),
           chg_lab = if_else(is.na(pct_change), "\u2014",
                             minus(sprintf("%+.0f%%", pct_change))),
           chg_col = case_when(is.na(pct_change) ~ "grey30",
                               pct_change >= 0   ~ "#B03A2E",
                               TRUE              ~ "#21618C"))

  ggplot() +
    geom_segment(data = wide,
                 aes(x = x1 + BW, xend = x2 - BW,
                     y = rank_1990, yend = rank_2023, linetype = lty),
                 colour = "grey50", linewidth = 0.45) +
    geom_rect(data = dat,
              aes(xmin = x - BW, xmax = x + BW,
                  ymin = rank - BH, ymax = rank + BH,
                  fill = category, colour = category),
              linewidth = 0.4) +
    geom_text(data = dat, aes(x = x, y = rank, label = label),
              size = 2.5, lineheight = 0.92, colour = "grey15") +
    geom_text(data = wide, aes(x = xc[1], y = rank_2023,
                               label = minus(sprintf("%.1f", share_1990))),
              size = 3.5, fontface = "bold", colour = "grey10") +
    geom_text(data = wide, aes(x = xc[2], y = rank_2023,
                               label = minus(sprintf("%.1f", share_2023))),
              size = 3.5, fontface = "bold", colour = "grey10") +
    geom_text(data = wide, aes(x = xc[3], y = rank_2023, label = chg_lab),
              size = 3.5, fontface = "bold", colour = wide$chg_col) +
    annotate("text", x = c(x1, x2), y = -0.50,
             label = c("1990", "2023"), fontface = "bold", size = 3.6) +
    annotate("text", x = xc, y = -0.50, size = 3.2, fontface = "bold",
             label = c("PAF\n1990 (%)", "PAF\n2023 (%)", "Relative\nchange")) +
    scale_y_reverse(limits = c(n + PAD_BOT, -PAD_TOP)) +
    scale_x_continuous(limits = XLIM) +
    scale_fill_manual(values = fill_pal,     limits = CATS, drop = FALSE, name = NULL) +
    scale_colour_manual(values = border_pal, limits = CATS, drop = FALSE, name = NULL) +
    scale_linetype_identity() +
    guides(colour = "none") +
    labs(x = NULL, y = "Rank (1 = highest population attributable fraction)") +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(),
          axis.text  = element_blank(),
          axis.ticks = element_blank(),
          axis.title.y = element_text(face = "bold", size = 11,
                                      margin = margin(r = -10)),
          legend.position = "bottom",
          legend.justification = "center",
          legend.key.size = unit(0.5, "cm"),
          legend.text = element_text(size = 9),
          plot.margin = margin(2, 4, 2, 4))
}

p_copd <- make_panel("COPD")
p_t2dm <- make_panel("T2DM")

h <- n_rows + PAD_TOP + PAD_BOT
comb <- (p_copd + theme(legend.position = "none")) /
        (p_t2dm + theme(legend.position = "bottom",
                        legend.justification = "center")) +
  plot_layout(heights = c(h[["COPD"]], h[["T2DM"]])) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 20))

ggsave(file.path(OUT, "Fig4_PAF_rankTable_v11.png"),
       comb, width = 8.8, height = 13.2, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Fig4_PAF_rankTable_v11.pdf"),
       comb, width = 8.8, height = 13.2, bg = "white", device = cairo_pdf)

## ---- 正文用的数字 -----------------------------------------------------------
cat("\n", strrep("=", 64), "\n写正文用的 PAF 表\n", strrep("=", 64), "\n", sep = "")
for (dis in names(dat_all)) {
  cat("\n### ", dis, "\n", sep = "")
  tb <- dat_all[[dis]] %>%
    select(feature, year, share) %>%
    pivot_wider(names_from = year, values_from = share, names_prefix = "PAF_") %>%
    mutate(rel_change_pct = if_else(PAF_1990 > 0.5,
                                    100 * (PAF_2023 - PAF_1990) / PAF_1990, NA_real_)) %>%
    arrange(desc(PAF_2023)) %>%
    mutate(across(where(is.numeric), ~round(.x, 1)))
  print(as.data.frame(tb), row.names = FALSE)
  write.csv(tb, file.path(OUT, paste0("Fig4_PAF_table_", dis, ".csv")), row.names = FALSE)
}

if (interactive()) print(comb)   # RStudio 中显示在 Plots 窗口
