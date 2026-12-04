# =============================================================================
#  Fig 1E/F — ASR vs SDI 散点图(COPD / T2DM,1990 & 2023,双性别)
#  v9
#
#  === v9 (Dec 2026) ===
#   [FIX-23] 外框开关 SHOW_BOX:默认保留(与其他图一致);eCM 须知建议去掉,改成 FALSE 即可
#   [FIX-22] 图显小:原 13×9 英寸画布 + 右侧图例,缩进 Fig 1 后字和点都小
#            → 画布改 8.5×6.5 英寸(字号不变,相对放大约 1.5 倍)
#            → 国家标签字号 3.1 → 2.8,减少标签互相挤压
#            → 图例默认放右侧(LEGEND_INSIDE = FALSE);画布宽 9.5 英寸补回右侧图例占的宽度
#              设 LEGEND_INSIDE = TRUE 可放进图内空白角(COPD 右上;T2DM 左上)
#            → x 轴两端留白收窄
#            x 轴仍从 0 开始:从 0.3 开始会截掉 1990 年 39 个国家,
#            包括被标注的 Bangladesh / Nepal / Bhutan(只剩标签没有点)
#
#  === v8 (Dec 2026) ===
#   [FIX-19] 标签压在气泡上:ggrepel 原来只认识带标签的点,而且按小点处理,
#            不知道 India/China 等大气泡的实际大小
#            → 所有点都传给 geom_text_repel(无标签的 label = ""),
#              并用 point.size = ps 告诉它每个气泡的真实大小
#   [FIX-20] 文字加白色描边(bg.color),压在点上也能看清
#   [FIX-21] 气泡大小范围提成参数 SIZE_RANGE,散点和避让共用同一组数值
#
#  === v7 (Dec 2026) ===
#   [FIX-16] x 轴原固定为 0.3–1.0，SDI < 0.3 的国家（1990 年较多）被截掉；
#            改为按数据自动取下限（向下取到 0.1 的整数倍），所有 204 国都画出
#   [FIX-17] 去掉图内标题/副标题（拼进 Fig 1 后由图注说明）；可用 SHOW_TITLE 打开
#   [FIX-18] 英式拼写 age-standardised，与正文一致
#
#  === v1–v5 已修(保留)===
#   [FIX-1] 原脚本 filter() 缺 sex_name == "Both",distinct() 静默只留 Male
#           → 标题写 "(Both)",画的其实是男性数据
#           (中国 COPD 1990: Male 3050.5 / Female 1190.2 / Both 2000.6)
#   [FIX-2] SDI 同名不同 id:Georgia 35 vs 533;Niger 213 vs 25344(SDI 差 2.5 倍)
#           → slice_min(location_id):GBD 国家级 id 恒小于次国家级
#   [FIX-3] 所有 distinct() 换成 stopifnot() 断言
#   [FIX-4] is_extreme 原为 |asr_z|>1.5 OR |sdi_z|>1.5 → 去掉 SDI 那半边
#   [FIX-5] LOESS 及 95%CI 跌破 0 → 手动 loess() + pmax(., 0) 截断
#   [FIX-9] LOESS 只在 3%–97% 分位数内拟合,不外推到数据稀疏的极端 SDI
#   [FIX-11] 标题/副标题居中
#   [FIX-12] 副标题精简;LOESS 方法学细节移到图注(见文件末尾)
#   [FIX-13] 上方留白从 1.22× 降到 1.10×,标签不再被甩出画布
#   [FIX-14] y 轴刻度加密
#
#  === v6 新增 ===
#   [FIX-15] 那些最大的气泡(中国/印度/美国/印尼…)一个都没被标注 ——
#            因为原标注规则只看【年龄标化率】是否极端(|Z|>2),
#            而这些国家的 ASR 只是中等,极端的是【DALYs 绝对数】。
#            读者看到大圈必然想知道是谁。
#            → 标注条件改为:  |Z| > 2 (率极端)  OR  DALYs 数量前 5
#            → 且用【粗体】区分两类:粗体 = 负担总量大;常规 = 率极端
#
#            这本身是一个值得写进正文的发现:
#            "率"的热点(太平洋岛国)和"绝对负担"的热点(印度/中国)
#            几乎完全不重叠 —— 前者是干预效率最高处,后者是负担最大处。
# =============================================================================

library(tidyverse)
library(ggrepel)
stopifnot("ggrepel 需 >= 0.9.0(point.size / bg.color)" =
            packageVersion("ggrepel") >= "0.9.0")

# ---- 路径 --------------------------------------------------------------------
BASE       <- "."
SDI_FILE   <- file.path(BASE, "raw_data",
                        "IHME_GBD_2023_SDI_1950_2023_Y2025M10D12.csv")
DATA_DIR   <- file.path(BASE, "raw_data", "analysis_data")
OUTPUT_DIR <- file.path(BASE, "output", "fig1")

stopifnot("SDI 文件不存在"       = file.exists(SDI_FILE))
stopifnot("analysis_data 不存在" = dir.exists(DATA_DIR))
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- 参数 --------------------------------------------------------------------
diseases   <- c("COPD", "Diabetes")
indicators <- c("DALYs")
years      <- c(1990, 2023)
SEX        <- "Both"
LOESS_SPAN <- 0.9
TRIM_LO    <- 0.03
TRIM_HI    <- 0.97
Z_CUT      <- 2        # 率极端的阈值
TOP_N      <- 5        # [FIX-15] 每年额外标注 DALYs 数量前 N 的国家
SHOW_TITLE <- FALSE    # [FIX-17] TRUE = 保留图内标题和副标题
SIZE_RANGE <- c(1.8, 9) # [FIX-21] 气泡大小范围
FIG_W      <- 9.5       # [FIX-22] 输出尺寸(英寸)
FIG_H      <- 6.5

LABEL_SIZE <- 2.8      # 国家标签字号(mm)
SHOW_BOX   <- TRUE     # [FIX-23] TRUE = 保留外框(与 Fig 2–7 一致);FALSE = 去外框(eCM 须知建议)

# [FIX-22] 图例放进绘图区空白角(兼容 ggplot2 3.5 前后两种写法)
#          COPD 右上角空;T2DM 右上角有 Fiji,改放左上角
legend_inside <- function(pos) {
  just <- c(pos[1] > 0.5, 1) * 1
  if (packageVersion("ggplot2") >= "3.5.0") {
    theme(legend.position = "inside", legend.position.inside = pos,
          legend.justification = just)
  } else {
    theme(legend.position = pos, legend.justification = just)
  }
}
LEGEND_POS <- list(COPD = c(0.99, 0.99), Diabetes = c(0.01, 0.99))
LEGEND_INSIDE <- FALSE  # FALSE = 图例放右侧(默认);TRUE = 放进图内空白角
legend_theme <- function(disease) {
  if (LEGEND_INSIDE) return(legend_inside(LEGEND_POS[[disease]]))
  theme(legend.position = "right", legend.justification = "center",
        legend.box = "vertical")
}

indicator_titles <- c(DALYs = "DALY", Deaths = "death",
                      Incidence = "incidence", Prevalence = "prevalence")
number_nouns     <- c(DALYs = "DALYs", Deaths = "deaths",
                      Incidence = "incident cases", Prevalence = "prevalent cases")
number_titles    <- c(DALYs = "Number of DALYs", Deaths = "Number of deaths",
                      Incidence = "Number of incident cases",
                      Prevalence = "Number of prevalent cases")
disease_labels   <- c(COPD = "COPD", Diabetes = "T2DM")

noinclude <- c("Low SDI", "Low-middle SDI", "Middle SDI",
               "High-middle SDI", "High SDI", "Global")

# =============================================================================
#  SDI —— 解决同名不同 id
# =============================================================================
sdi_raw <- read.csv(SDI_FILE, header = TRUE, check.names = FALSE)

valid_locs <- read.csv(file.path(DATA_DIR, "DALYs_COPD.csv")) %>%
  filter(!location_name %in% noinclude) %>%
  pull(location_name) %>% unique()

cat("疾病数据中的国家数:", length(valid_locs), "\n")

sdi <- sdi_raw %>%
  filter(year_id %in% years, location_name %in% valid_locs) %>%
  group_by(location_name, year_id) %>%
  slice_min(location_id, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(location_name, location_id, year_id, mean_value) %>%
  rename(year = year_id, sdi_val = mean_value)

cat("\n--- 重名解决结果(必须是国家级 id)---\n")
sdi %>% filter(location_name %in% c("Georgia", "Niger")) %>%
  arrange(location_name, year) %>% as.data.frame() %>% print()
cat("  期望: Georgia = 35 (不是 533);  Niger = 213 (不是 25344)\n")

stopifnot("SDI 仍有重复的 location-year" =
            !any(duplicated(sdi[, c("location_name", "year")])))

sdi <- dplyr::select(sdi, location_name, year, sdi_val)
cat("\nSDI 最终行数:", nrow(sdi), "\n")

# =============================================================================
#  LOESS:非负 + 不外推
# =============================================================================
fit_loess_trimmed <- function(df, span = 0.9,
                              lo_q = 0.03, hi_q = 0.97, n_out = 250) {
  df %>%
    group_by(year) %>%
    group_modify(~ {
      fit  <- loess(asr ~ sdi_val, data = .x, span = span)
      x_lo <- as.numeric(quantile(.x$sdi_val, lo_q))
      x_hi <- as.numeric(quantile(.x$sdi_val, hi_q))
      nd   <- data.frame(sdi_val = seq(x_lo, x_hi, length.out = n_out))
      pr   <- predict(fit, newdata = nd, se = TRUE)
      data.frame(
        sdi_val = nd$sdi_val,
        fit = pmax(pr$fit, 0),
        lo  = pmax(pr$fit - 1.96 * pr$se.fit, 0),
        hi  = pmax(pr$fit + 1.96 * pr$se.fit, 0)
      )
    }) %>%
    ungroup() %>%
    mutate(year = factor(year))
}

# =============================================================================
#  主循环
# =============================================================================
for (disease in diseases) {

  out_d <- file.path(OUTPUT_DIR, disease)
  dir.create(out_d, recursive = TRUE, showWarnings = FALSE)

  for (indicator in indicators) {

    cat("\n===== ", disease, " - ", indicator, " =====\n", sep = "")

    fp <- file.path(DATA_DIR, paste0(indicator, "_", disease, ".csv"))
    if (!file.exists(fp)) { cat("  找不到:", fp, "\n"); next }
    data <- read.csv(fp)

    asr_data <- data %>%
      filter(year %in% years, !location_name %in% noinclude,
             sex_name == SEX,
             metric_name == "Rate", age_name == "Age-standardized") %>%
      dplyr::select(location_name, year, val) %>% rename(asr = val)

    number_data <- data %>%
      filter(year %in% years, !location_name %in% noinclude,
             sex_name == SEX,
             metric_name == "Number", age_name == "All ages") %>%
      dplyr::select(location_name, year, val) %>% rename(number = val)

    stopifnot("ASR 有重复(sex 没过滤干净?)" =
                !any(duplicated(asr_data[, c("location_name", "year")])))
    stopifnot("Number 有重复" =
                !any(duplicated(number_data[, c("location_name", "year")])))

    combined_data <- asr_data %>%
      left_join(number_data, by = c("location_name", "year")) %>%
      left_join(sdi,         by = c("location_name", "year")) %>%
      filter(!is.na(asr), !is.na(sdi_val), !is.na(number),
             number > 0, asr > 0)

    stopifnot("join 后出现重复行" =
                !any(duplicated(combined_data[, c("location_name", "year")])))

    cat("  国家数:", n_distinct(combined_data$location_name),
        "| 行数:", nrow(combined_data), "\n")

    chk <- combined_data %>% filter(location_name == "China", year == 1990)
    if (nrow(chk)) {
      cat("  [抽查] China 1990 ASR =", round(chk$asr, 1))
      if (disease == "COPD") cat("   <- 必须是 2000.6(3050.5 = 男性,错)")
      cat("\n")
    }

    # ---- [FIX-15] 标注:率极端 OR 负担总量前 5 -----------------------------
    combined_data <- combined_data %>%
      group_by(year) %>%
      mutate(
        asr_zscore = as.numeric(scale(asr)),
        lab_rate   = abs(asr_zscore) > Z_CUT,        # 率极端(太平洋岛国那批)
        lab_burden = rank(-number) <= TOP_N,         # 负担总量大(中国/印度/美国…)
        is_extreme = lab_rate | lab_burden
      ) %>%
      ungroup()

    cat("  标注:率极端", sum(combined_data$lab_rate),
        "个 | 负担前", TOP_N, "共", sum(combined_data$lab_burden),
        "个 | 合计", sum(combined_data$is_extreme), "个\n")

    # 把负担前 5 的国家打出来,人眼确认
    cat("  负担最大的国家:\n")
    combined_data %>%
      filter(lab_burden) %>%
      arrange(year, desc(number)) %>%
      mutate(number_M = round(number / 1e6, 2), asr = round(asr, 0)) %>%
      dplyr::select(year, location_name, number_M, asr) %>%
      as.data.frame() %>% print(row.names = FALSE)

    lo <- fit_loess_trimmed(combined_data, span = LOESS_SPAN,
                            lo_q = TRIM_LO, hi_q = TRIM_HI)
    stopifnot("LOESS 仍有负值" = min(lo$lo) >= 0)

    if (disease == "COPD") {
      fill_cols   <- c("1990" = "#9ECAE1", "2023" = "#2171B5")
      border_cols <- c("1990" = "#6BAED6", "2023" = "#08306B")
    } else {
      fill_cols   <- c("1990" = "#FCAE91", "2023" = "#CB181D")
      border_cols <- c("1990" = "#FB6A4A", "2023" = "#67000D")
    }

    dis_lab <- disease_labels[[disease]]
    ind_lab <- indicator_titles[[indicator]]
    num_lab <- number_nouns[[indicator]]

    y_data <- max(combined_data$asr, na.rm = TRUE)
    y_max  <- y_data * 1.10

    # [FIX-16] x 轴下限按数据自动设定，保证所有国家都在图内
    x_min <- floor(min(combined_data$sdi_val, na.rm = TRUE) * 10) / 10
    cat("  SDI 范围:", round(range(combined_data$sdi_val), 3), "| x 轴从", x_min, "开始\n")
    cat("  SDI < 0.3 的国家-年数:", sum(combined_data$sdi_val < 0.3), "（v6 中这些点被截掉）\n")

    # [FIX-19] 每个气泡的实际画图大小(与 scale_size 的面积映射一致),供标签避让
    size_lim <- range(combined_data$number, na.rm = TRUE)
    combined_data <- combined_data %>%
      mutate(ps  = SIZE_RANGE[1] + diff(SIZE_RANGE) *
                     sqrt((number - size_lim[1]) / diff(size_lim)),
             lab = ifelse(is_extreme, location_name, ""))

    p <- ggplot(combined_data, aes(x = sdi_val, y = asr)) +

      geom_ribbon(data = lo,
                  aes(x = sdi_val, ymin = lo, ymax = hi, fill = year),
                  alpha = 0.15, inherit.aes = FALSE) +
      geom_line(data = filter(lo, year == "1990"),
                aes(x = sdi_val, y = fit),
                colour = fill_cols["1990"], linewidth = 0.95,
                inherit.aes = FALSE) +
      geom_line(data = filter(lo, year == "2023"),
                aes(x = sdi_val, y = fit),
                colour = fill_cols["2023"], linewidth = 1.2,
                inherit.aes = FALSE) +

      geom_point(aes(size = number, fill = factor(year), colour = factor(year)),
                 shape = 21, stroke = 0.6, alpha = 0.75) +

      # [FIX-15] 粗体 = 负担总量大;常规 = 率极端
      # [FIX-19] 传入全部点,无标签的 lab = "",只用于避让
      geom_text_repel(
        data = combined_data,
        aes(label = lab, colour = factor(year),
            fontface = ifelse(lab_burden, "bold", "plain"),
            point.size = ps),
        size = LABEL_SIZE, show.legend = FALSE,
        bg.color = "white", bg.r = 0.12,          # [FIX-20]
        max.overlaps = Inf, max.iter = 20000,
        force = 6, force_pull = 0.4,
        box.padding = 0.5, point.padding = 0.35,
        segment.colour = "grey60", segment.size = 0.25,
        min.segment.length = 0,
        direction = "both",
        xlim = c(x_min - 0.02, 1.00),
        ylim = c(0, y_max),
        seed = 7) +   # [FIX-22] 右侧图例布局下 seed 7 标签无重叠

      scale_fill_manual(name = "Year", values = fill_cols) +
      scale_colour_manual(name = "Year", values = border_cols) +
      scale_size_continuous(name = number_titles[[indicator]],
                            range = SIZE_RANGE, labels = scales::comma) +

      coord_cartesian(xlim = c(x_min, 1), ylim = c(0, y_max)) +
      scale_x_continuous(breaks = seq(x_min, 1, 0.1),
                         expand = expansion(mult = 0.01)) +
      scale_y_continuous(labels = scales::comma,
                         breaks = scales::pretty_breaks(n = 8)) +

      labs(
        title = if (SHOW_TITLE) sprintf("%s: age-standardised %s rate versus SDI, 1990 and 2023",
                                        dis_lab, ind_lab) else NULL,
        subtitle = if (SHOW_TITLE) sprintf(
          "Both sexes. Point size, number of %s. Labelled: |z| > 2 for rate (plain), or top %d by number of %s (bold).",
          num_lab, TOP_N, num_lab) else NULL,
        x = "Socio-demographic Index (SDI)",
        y = sprintf("Age-standardised %s rate (per 100,000)", ind_lab)
      ) +

      theme_bw(base_size = 13) +
      theme(
        plot.title       = element_text(hjust = 0.5, face = "bold", size = 15,
                                        margin = margin(b = 4)),
        plot.subtitle    = element_text(hjust = 0.5, size = 8.8, colour = "grey35",
                                        margin = margin(b = 12)),
        axis.title.x     = element_text(face = "bold", size = 13,
                                        margin = margin(t = 8)),
        axis.title.y     = element_text(face = "bold", size = 13,
                                        margin = margin(r = 8)),
        axis.text        = element_text(size = 11, colour = "black"),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_line(colour = "grey93", linewidth = 0.3),
        legend.box           = "horizontal",
        legend.box.just      = "top",
        legend.background    = element_rect(fill = alpha("white", 0.85), colour = NA),
        legend.key           = element_blank(),
        legend.title     = element_text(size = 10, face = "bold"),
        legend.text      = element_text(size = 9),
        plot.margin      = margin(8, 10, 8, 8)
      ) + legend_theme(disease) +
      (if (SHOW_BOX) theme() else theme(panel.border = element_blank(),
                                       axis.line = element_line(colour = "black", linewidth = 0.4)))

    base_name <- sprintf("%s_%s_1990_2023_Both", dis_lab, indicator)
    ggsave(file.path(out_d, paste0(base_name, ".png")), p,
           width = FIG_W, height = FIG_H, dpi = 400, bg = "white")
    ggsave(file.path(out_d, paste0(base_name, ".pdf")), p,
           width = FIG_W, height = FIG_H, device = cairo_pdf, bg = "white")
    write.csv(dplyr::select(combined_data, -ps, -lab),
              file.path(out_d, paste0(base_name, ".csv")),
              row.names = FALSE)

    cat("  已保存:", base_name, "\n")
    print(p)
  }
}

cat("\n===== 完成 ->", OUTPUT_DIR, "=====\n")

# =============================================================================
#  投稿用图注(复制到 manuscript 的 Figure legend)
# -----------------------------------------------------------------------------
#  Figure 1E-F. Age-standardized DALY rate versus Socio-demographic Index (SDI)
#  for chronic obstructive pulmonary disease (E) and type 2 diabetes mellitus (F),
#  1990 and 2023, both sexes combined. Each point represents one of 204 countries
#  and territories; point size is proportional to the number of DALYs. Countries
#  are labelled if the absolute Z-score of their age-standardized rate exceeded 2
#  (plain type), or if they were among the five largest contributors by number of
#  DALYs in that year (bold type). Lines show LOESS smoothers (span = 0.9) fitted
#  separately for each year over the 3rd-97th percentile of the SDI distribution,
#  with shaded bands denoting 95% confidence intervals; fitted values and
#  confidence limits were constrained to be non-negative, as DALY rates cannot
#  take negative values. Because few countries have an SDI above 0.9, estimates at
#  the upper end of the SDI range should be interpreted with caution.
# =============================================================================
