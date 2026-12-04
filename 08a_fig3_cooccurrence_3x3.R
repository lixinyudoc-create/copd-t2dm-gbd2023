# =============================================================
# 共病双变量地图（方案 C, 3×3）—— COPD × T2DM, DALYs, Age-standardized
# 1990 + 2023 各出一张;三分位切点用两年合并数据算一次、共用（跨年可比）
# 配色:清透蓝(COPD)× 红(T2DM),双高=深紫;图例左下角,标签按参考图重排
# 底图/投影/国名匹配 与 fig1_maps.R 一致
# =============================================================
library(dplyr); library(sf); library(ggplot2)
library(rnaturalearth); library(patchwork); library(tidyr)

# ---- 只改这两行 ----------------------------------------------
root    <- "."
OUT_DIR <- "output/fig3"
YEARS   <- c(1990, 2023)               # 两年一起出
# --------------------------------------------------------------
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

raw    <- file.path(root, "raw_data", "analysis_data")
f_copd <- file.path(raw, "DALYs_COPD.csv")
f_t2d  <- file.path(raw, "DALYs_Diabetes.csv")
stopifnot(file.exists(f_copd), file.exists(f_t2d))

AGG <- c("Global","Low SDI","Low-middle SDI","Middle SDI",
         "High-middle SDI","High SDI")          # 非国家,排除

read_year <- function(p, nm, yr) {
  read.csv(p, stringsAsFactors = FALSE) %>%
    filter(year == yr, age_name == "Age-standardized",
           sex_name == "Both", metric_name == "Rate",
           !location_name %in% AGG) %>%
    select(location_name, !!nm := val)
}

# ---- 读两年 ---------------------------------------------------
copd <- setNames(lapply(YEARS, function(y) read_year(f_copd, "COPD", y)), YEARS)
t2d  <- setNames(lapply(YEARS, function(y) read_year(f_t2d,  "T2D",  y)), YEARS)

# ---- 共用三分位切点(两年合并算一次)-------------------------
# 想改成每年独立切点:把下面两行删掉,改到循环里对每年各算 quantile
copd_br <- unique(quantile(unlist(lapply(copd, `[[`, "COPD")),
                           c(0, 1/3, 2/3, 1), na.rm = TRUE))
t2d_br  <- unique(quantile(unlist(lapply(t2d,  `[[`, "T2D")),
                           c(0, 1/3, 2/3, 1), na.rm = TRUE))
binq <- function(x, br) cut(x, br, labels = seq_len(length(br) - 1),
                            include.lowest = TRUE) %>% as.integer()

# ---- 3×3 双变量色板(key = "COPD_q-T2D_q")---------------------
bivar_pal <- c(
  "1-1"="#e9e2ec","2-1"="#a9cfe5","3-1"="#4c93c3",
  "1-2"="#f4a48f","2-2"="#c29ac6","3-2"="#5a6db0",
  "1-3"="#ea3a2f","2-3"="#c34d84","3-3"="#5b2d82")

# ---- 底图(与 fig1_maps.R 一致,只读一次)---------------------
world <- ne_countries(scale = "medium", returnclass = "sf")
fix_names <- function(x) recode(x,
                                "Democratic People's Republic of Korea" = "Dem. Rep. Korea",
                                "Viet Nam" = "Vietnam",
                                "Lao People's Democratic Republic" = "Lao PDR",
                                "Micronesia (Federated States of)" = "Federated States of Micronesia",
                                "Czechia" = "Czech Republic",
                                "Republic of Moldova" = "Moldova",
                                "United States of America" = "United States",
                                "Bolivia (Plurinational State of)" = "Bolivia",
                                "Venezuela (Bolivarian Republic of)" = "Venezuela",
                                "Iran (Islamic Republic of)" = "Iran",
                                "Syrian Arab Republic" = "Syria",
                                "Congo" = "Republic of the Congo",
                                "United Republic of Tanzania" = "Tanzania",
                                "Cabo Verde" = "Republic of Cabo Verde",
                                "Eswatini" = "Kingdom of eSwatini",
                                "Sao Tome and Principe" = "S\u00e3o Tom\u00e9 and Principe",
                                "Gambia" = "The Gambia",
                                "T\u00fcrkiye" = "Turkey",
                                .default = x)

# ---- 单年出图函数 --------------------------------------------
make_fig <- function(yr) {
  dat <- inner_join(copd[[as.character(yr)]], t2d[[as.character(yr)]],
                    by = "location_name") %>%
    mutate(COPD_q = binq(COPD, copd_br), T2D_q = binq(T2D, t2d_br),
           bikey  = paste(COPD_q, T2D_q, sep = "-"),
           location_name = fix_names(location_name))
  cat(sprintf("\n[%d] 国家数: %d  未匹配到地图: %d 个\n", yr, nrow(dat),
              length(setdiff(dat$location_name, world$name_long))))

  world_f <- world %>% filter(name_long %in% dat$location_name)
  gdf     <- left_join(world_f, dat, by = c("name_long" = "location_name"))
  stopifnot("join 后行数变了" = nrow(gdf) == nrow(world_f))

  p_map <- ggplot(gdf) +
    geom_sf(aes(fill = bikey), colour = "grey35", linewidth = 0.07) +
    scale_fill_manual(values = bivar_pal, na.value = "grey92", guide = "none") +
    coord_sf(crs = "+proj=robin", expand = FALSE) +
    theme_void(base_size = 11)

  counts <- dat %>% count(COPD_q, T2D_q, name = "n") %>%
    complete(COPD_q = 1:3, T2D_q = 1:3, fill = list(n = 0)) %>%
    mutate(bikey = paste(COPD_q, T2D_q, sep = "-"))

  # 图例:T2DM 横排加粗;COPD 斜排(顶部,45°)加粗;格子数字放大
  p_leg <- ggplot(counts, aes(COPD_q, T2D_q, fill = bikey)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = n), fontface = "bold", size = 4.3) +
    scale_fill_manual(values = bivar_pal, guide = "none") +
    scale_x_continuous(position = "top", breaks = 1:3,
                       labels = c("Low COPD","Med COPD","High COPD"), expand = c(0,0)) +
    scale_y_continuous(breaks = 1:3,
                       labels = c("Low T2DM","Med T2DM","High T2DM"), expand = c(0,0)) +
    labs(x = NULL, y = NULL) +
    coord_equal() +
    theme_minimal(base_size = 8) +
    theme(panel.grid   = element_blank(),
          axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0,
                                         face = "bold", size = 7.5),
          axis.text.y  = element_text(angle = 0, hjust = 1, face = "bold", size = 7.5),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin  = margin(6, 10, 2, 2))

  # 左下角内嵌（南太平洋/南大洋空白区，不挡主图）
  fig <- p_map + inset_element(p_leg, left = 0.01, bottom = 0.02,
                               right = 0.27, top = 0.46, align_to = "full")

  ggsave(file.path(OUT_DIR, sprintf("Cooccurrence_bivariate_3x3_%d.pdf", yr)),
         fig, width = 12, height = 6.2, device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_DIR, sprintf("Cooccurrence_bivariate_3x3_%d.png", yr)),
         fig, width = 12, height = 6.2, dpi = 400, bg = "white")

  cat(sprintf("[%d] 3×3 计数(行=COPD, 列=T2DM):\n", yr))
  print(xtabs(n ~ COPD_q + T2D_q, counts))
  invisible(fig)
}

# ---- 跑两年 ---------------------------------------------------
cat("共用三分位切点:\n")
print(round(rbind(COPD = copd_br[2:3], T2DM = t2d_br[2:3]), 1))
invisible(lapply(YEARS, make_fig))
cat("\n完成 ->", normalizePath(OUT_DIR), "\n")
