# =============================================================
# Age-sex pyramid —— COPD / T2DM,1990 与 2023
#
#   柱 = age-specific DALY Number;Male 在 0 轴上方,Female 在下方
#        按 SDI 堆叠(High SDI 贴 0 轴 -> Low SDI 在最外)
#   线 = Global 的 age-specific DALY rate(右轴);实线 = 男,虚线 = 女
#
# 输出 4 张图:COPD_1990 / COPD_2023 / T2DM_1990 / T2DM_2023
#
# 排版沿用既有规范:轴标题加粗 / 刻度与图例不加粗 / dpi 400 / bg white / cairo_pdf
# 图上不写疾病名、不写年份、不写 panel 字母 —— 后期在 PS 里加
# =============================================================
library(tidyverse)
library(scales)

# ---- 路径:只改这一行 ----------------------------------------
root <- "."
# --------------------------------------------------------------

raw     <- file.path(root, "raw_data", "analysis_data")
OUT_DIR <- file.path(root, "output", "figS1")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

f_copd <- file.path(raw, "DALYs_COPD.csv")
f_t2d  <- file.path(raw, "DALYs_Diabetes.csv")
stopifnot(file.exists(f_copd), file.exists(f_t2d))

AGES <- c("15-19 years", "20-24 years", "25-29 years", "30-34 years",
          "35-39 years", "40-44 years", "45-49 years", "50-54 years",
          "55-59 years", "60-64 years", "65-69 years", "70-74 years",
          "75-79 years", "80-84 years", "85-89 years", "90-94 years",
          "95+ years")
AGE_LAB <- str_remove(AGES, " years")

# 堆叠顺序 = 图例顺序:High SDI 贴 0 轴,Low SDI 在最外
SDI <- c("High SDI", "High-middle SDI", "Middle SDI",
         "Low-middle SDI", "Low SDI")

pal_copd <- c("High SDI"       = "#08306B", "High-middle SDI" = "#2171B5",
              "Middle SDI"     = "#4292C6", "Low-middle SDI"  = "#9ECAE1",
              "Low SDI"        = "#DEEBF7")
pal_t2d  <- c("High SDI"       = "#67000D", "High-middle SDI" = "#CB181D",
              "Middle SDI"     = "#EF3B2C", "Low-middle SDI"  = "#FC9272",
              "Low SDI"        = "#FEE0D2")

read_pyr <- function(file, yr) {
  read.csv(file) %>%
    filter(year == yr,
           age_name %in% AGES,
           sex_name %in% c("Male", "Female"),
           metric_name %in% c("Number", "Rate")) %>%
    mutate(age_name = factor(age_name, levels = AGES))
}

# ---- 绘图 -----------------------------------------------------
make_pyramid <- function(df, pal, ymax, ystep, rate_max) {

  bars <- df %>%
    filter(metric_name == "Number", location_name %in% SDI) %>%
    mutate(location_name = factor(location_name, levels = SDI),
           val_signed = if_else(sex_name == "Male", val, -val))  # 男上女下

  # ggplot 的第二轴只能是第一轴的线性变换,先把 rate 缩放到左轴坐标系:
  #   rate = 0        -> 左轴底 (-ymax)
  #   rate = rate_max -> 左轴顶 (+ymax)
  # 跨度是 2*ymax,分子必须乘 2。
  k <- (2 * ymax * 1e6) / rate_max

  lines <- df %>%
    filter(metric_name == "Rate", location_name == "Global") %>%
    mutate(y_scaled = val * k - ymax * 1e6)

  # 刻度从 0 往两边对称展开 —— 保证 0 一定有刻度,且正负两侧对齐。
  # (若写成 seq(-ymax, ymax, by = ystep),当 ymax 为奇数、ystep 为偶数时会跳过 0)
  half <- seq(0, ymax, by = ystep)
  brk  <- sort(unique(c(-half, half))) * 1e6

  ggplot() +
    geom_col(data = bars,
             aes(age_name, val_signed, fill = location_name),
             width = 0.8, colour = "white", linewidth = 0.15) +
    geom_line(data = lines,
              aes(age_name, y_scaled, linetype = sex_name, group = sex_name),
              colour = "grey10", linewidth = 0.7) +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.8) +
    annotate("text", x = 0.05, y =  ymax * 1e6 * 0.055, label = "Male",
             hjust = 0, vjust = 0, fontface = "bold", size = 3.3) +
    annotate("text", x = 0.05, y = -ymax * 1e6 * 0.055, label = "Female",
             hjust = 0, vjust = 1, fontface = "bold", size = 3.3) +
    scale_x_discrete(labels = AGE_LAB, expand = expansion(add = c(1.2, 0.6))) +
    scale_y_continuous(
      name     = "DALYs, number (millions)",
      breaks   = brk,
      labels   = function(v) abs(v) / 1e6,      # 负半轴显示为正数
      limits   = c(-ymax, ymax) * 1e6,
      sec.axis = sec_axis(~ (. + ymax * 1e6) / k,
                          name   = "Global age-specific DALY rate (per 100,000)",
                          labels = comma)) +
    scale_fill_manual(values = pal, name = NULL, breaks = SDI) +
    scale_linetype_manual(values = c(Male = "solid", Female = "dashed"),
                          name   = NULL,
                          labels = c(Male   = "Global rate, male",
                                     Female = "Global rate, female"),
                          breaks = c("Male", "Female")) +
    labs(x = "Age group (years)") +
    guides(fill     = guide_legend(order = 1, ncol = 1),
           linetype = guide_legend(order = 2, ncol = 1)) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.2, colour = "grey92"),
          panel.border       = element_rect(linewidth = 0.4, colour = "grey40"),
          axis.title         = element_text(size = 11, face = "bold"),
          axis.text          = element_text(size = 8,  face = "plain"),
          axis.text.x        = element_text(angle = 45, hjust = 1),
          legend.title       = element_blank(),
          legend.text        = element_text(size = 7.5, face = "plain"),
          legend.key.size    = unit(3.5, "mm"),
          legend.background  = element_blank(),
          legend.position    = c(0.02, 0.98),
          legend.justification = c(0, 1),
          legend.box         = "horizontal",
          legend.spacing.x   = unit(3, "mm"))
}

# ---- 四张图:同一疾病的两年共用轴范围(否则 1990/2023 不可比)----
jobs <- expand_grid(disease = c("COPD", "T2DM"), yr = c(1990, 2023)) %>%
  mutate(file = if_else(disease == "COPD", f_copd, f_t2d),
         data = map2(file, yr, read_pyr))

axis_lim <- jobs %>%
  mutate(
    bar_max = map_dbl(data, ~ .x %>%                    # 柱高 = 5 个 SDI 之和
                        filter(metric_name == "Number", location_name %in% SDI) %>%
                        group_by(age_name, sex_name) %>%
                        summarise(tot = sum(val), .groups = "drop") %>%
                        pull(tot) %>% max()),
    rate_max = map_dbl(data, ~ .x %>%
                         filter(metric_name == "Rate", location_name == "Global") %>%
                         pull(val) %>% max())) %>%
  group_by(disease) %>%
  summarise(ymax     = ceiling(max(bar_max)  * 1.05 / 1e6),
            rate_max = ceiling(max(rate_max) * 1.05 / 500) * 500,
            .groups = "drop") %>%
  # ystep 取能整除 ymax 的值,刻度才落在整数上
  mutate(ystep = if_else(ymax %% 2 == 0, 2, 1))

cat("\n--- 各疾病的轴范围(1990/2023 共用)---\n"); print(axis_lim)

jobs <- jobs %>% left_join(axis_lim, by = "disease")

for (i in seq_len(nrow(jobs))) {
  r <- jobs[i, ]
  p <- make_pyramid(r$data[[1]],
                    if (r$disease == "COPD") pal_copd else pal_t2d,
                    ymax = r$ymax, ystep = r$ystep, rate_max = r$rate_max)
  nm <- sprintf("Pyramid_%s_%d", r$disease, r$yr)
  ggsave(file.path(OUT_DIR, paste0(nm, ".pdf")), p,
         width = 9.8, height = 6.4, device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(nm, ".png")), p,
         width = 9.8, height = 6.4, dpi = 400, bg = "white")
}
cat("\n完成 ->", normalizePath(OUT_DIR), "\n")

# ---- Results 用的数字 ----------------------------------------
cat("\n--- 峰值年龄组 ---\n")
jobs %>%
  mutate(peak = map_chr(data, ~ .x %>%
    filter(metric_name == "Number", location_name %in% SDI) %>%
    group_by(age_name) %>%
    summarise(tot = sum(val), .groups = "drop") %>%
    slice_max(tot, n = 1) %>% pull(age_name) %>% as.character())) %>%
  select(disease, yr, peak) %>%
  pivot_wider(names_from = yr, values_from = peak, names_prefix = "peak_") %>%
  print()

cat("\n--- 各 SDI 层占总 DALY 的百分比 ---\n")
jobs %>%
  mutate(comp = map(data, ~ .x %>%
    filter(metric_name == "Number", location_name %in% SDI) %>%
    group_by(location_name) %>%
    summarise(tot = sum(val), .groups = "drop") %>%
    mutate(pct = round(100 * tot / sum(tot), 1)) %>%
    select(location_name, pct))) %>%
  select(disease, yr, comp) %>%
  unnest(comp) %>%
  pivot_wider(names_from = yr, values_from = pct, names_prefix = "pct_") %>%
  mutate(change = pct_2023 - pct_1990) %>%
  arrange(disease, factor(location_name, levels = SDI)) %>%
  print(n = Inf)
