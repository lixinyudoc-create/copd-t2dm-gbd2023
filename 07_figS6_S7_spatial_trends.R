# v7 (Nov 2026): no s2 make_valid at load (removes horizontal lines and restores
#   original centroids for Fiji and Russia); smaller legends placed over the Pacific;
#   assembled S6 resized so the maps fill their panels (12 x 9.5 in).
# v6 (Nov 2026): original lon/lat projection restored (Robinson caused legend overlap);
#   global s2 repair removed (it distorted Fiji/Russia, drew horizontal lines and changed
#   the spatial weights); Fiji handled per country; larger panel tags.
# v5 (Nov 2026): also assembles Figure S7 (FigS7_assembled.png/.pdf); fixes the s2 "Loop is not valid" error for Fiji (see prep()).
# v4 (Nov 2026): produces Figure S6 (Sen slope, Moran's I, Gi*) and Figure S7 (Mann–Kendall maps).
#   Changes: Robinson projection (as other maps); en dash in "1990–2023"; "Mann–Kendall";
#   empty "NA" legend key removed (na.translate = FALSE); Moran legend reads "Type 2 diabetes";
#   no outer frame around the Moran panel; assembled file renamed FigS6_assembled.
# =============================================================
# Fig 3 — Spatiotemporal dynamics（204 国 · 最终版）
# COPD & T2DM, DALYs age-standardized RATE
#
# 统计口径（写进 methods）：
#  - 204 个 GBD 2023 国家/地区；底图缺 Tokelau 多边形，KNN 权重只需质心，
#    手工补坐标，不删国家。
#  - 国家匹配走 ISO3（countrycode），不用 name_long 直接匹配。
#  - 权重：knn2nb(k=8, sym=TRUE) + st_point_on_surface，与主导比分析一致。
#  - Mann-Kendall 用 Hamed-Rao 自相关校正（modifiedmk::mmkh）；未校正结果
#    一并输出供对照。趋势窗口 1990-2023（与全文时窗一致）。
#
# 外观：
#  - 等距圆柱投影（与原始图一致），裁掉南极，硬裁切消除跨换日线横线。
#  - 连续色带图例在左下角、竖直、标题在 bar 正上方居中、0 加粗。
# =============================================================
library(tidyverse); library(sf); library(spdep)
library(rnaturalearth); library(countrycode)
library(Kendall); library(trend); library(patchwork)

# ---- edit these ---------------------------------------------
SEXES   <- c("Both", "Male", "Female")
st      <- "raw_data/summary_tables"
OUT_DIR <- "output/figS6_S7"

TREND_END  <- 2023      # 趋势窗口上界（全序列，与全文 1990-2023 一致）
MK_METHOD  <- "hamed"   # "hamed"=自相关校正; "plain"=原版
KNN_K      <- 8
KNN_SYM    <- TRUE      # 必须与主导比分析脚本一致
N_EXPECTED <- 204
# -------------------------------------------------------------
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
YEARS <- 1990:2023
YCH   <- as.character(YEARS)

# 投影 + 纬度裁切
MAP_CRS <- "+proj=longlat +datum=WGS84"   # original projection (legend positions are designed for it)
LAT_MIN <- -58
LAT_MAX <-  84

if (MK_METHOD == "hamed" && !requireNamespace("modifiedmk", quietly = TRUE))
  stop("需要 modifiedmk：install.packages('modifiedmk')")

# 底图缺多边形的地区：手工质心（经度, 纬度）
EXTRA_COORDS <- list("Tokelau" = c(-171.85, -9.20))

# ---- 底图：ISO3 + 硬裁切消横线 ------------------------------
# v7: do NOT st_make_valid() here. With s2 switched on, newer sf versions "repair"
# Fiji and the Russian Federation (which touch the 180° meridian) into polygons that
# span the whole globe -> horizontal lines on every map and displaced centroids.
# The geometry is made valid below in planar mode, as in the original analysis.
world <- ne_countries(scale = "medium", returnclass = "sf")
world$iso3 <- ifelse(is.na(world$iso_a3) | world$iso_a3 %in% c("-99", "-1"),
                     countrycode(world$name_long, "country.name", "iso3c",
                                 warn = FALSE),
                     world$iso_a3)
# 硬裁切消横线：st_crop 在 s2 球面模式下会把地图裁崩（242→2 行），
# 必须临时关闭 s2 用平面几何，并在裁切前 st_make_valid 清掉无效点。
old_s2 <- sf::sf_use_s2()
suppressMessages(sf::sf_use_s2(FALSE))
suppressWarnings({
  world <- world |>
    st_make_valid() |>                                  # 平面模式下修几何
    st_crop(xmin = -179.9, xmax = 179.9,
            ymin = LAT_MIN, ymax = LAT_MAX)
})
suppressMessages(sf::sf_use_s2(old_s2))                  # 恢复，后续质心计算用 s2
stopifnot(nrow(world) > 200, "CHN" %in% world$iso3)      # 裁崩就当场停

read_wide <- function(p) {
  read_csv(p, show_col_types = FALSE) %>%
    rename_with(~ sub("^Y", "", .x), starts_with("Y"))
}

# ---- 准备：ISO3 匹配 + 补坐标，保证 204 国 -------------------
prep <- function(df) {
  df <- df %>% filter(if_all(all_of(YCH), ~ !is.na(.)))

  nmap <- tibble(location_name = unique(df$location_name)) %>%
    mutate(iso3 = countrycode(location_name, "country.name", "iso3c", warn = FALSE))
  if (any(is.na(nmap$iso3)))
    stop("解析不出 ISO3：", paste(nmap$location_name[is.na(nmap$iso3)], collapse = ", "))
  if (any(duplicated(nmap$iso3)))
    stop("ISO3 重复：", paste(nmap$iso3[duplicated(nmap$iso3)], collapse = ", "))

  poly_src <- world %>% inner_join(nmap, by = "iso3")
  # Union and point-on-surface are computed per country in s2 mode, exactly as in
  # the original analysis. Only a country whose ring s2 rejects (Fiji, which
  # straddles the antimeridian) falls back to planar geometry, so the spatial
  # weights - and hence Moran's I and Gi* - are unchanged for every other country.
  planar <- function(expr) {
    o <- sf::sf_use_s2(); suppressMessages(sf::sf_use_s2(FALSE))
    on.exit(suppressMessages(sf::sf_use_s2(o))); force(expr)
  }
  locs <- sort(unique(poly_src$location_name))
  geoms <- lapply(locs, function(l) {
    g <- st_geometry(poly_src[poly_src$location_name == l, ])
    tryCatch(st_union(g), error = function(e) {
      message("  planar union used for ", l); planar(st_make_valid(st_union(g)))
    })
  })
  poly <- st_sf(location_name = locs, geometry = do.call(c, geoms))
  ctry <- poly$location_name
  coords <- do.call(rbind, lapply(seq_along(geoms), function(i) {
    g <- geoms[[i]]
    xy <- tryCatch(suppressWarnings(st_coordinates(st_point_on_surface(g))),
                   error = function(e) planar(suppressWarnings(st_coordinates(st_point_on_surface(g)))))
    xy[1, 1:2, drop = FALSE]
  }))

  gap <- setdiff(nmap$location_name, ctry)
  if (length(gap)) {
    unresolved <- setdiff(gap, names(EXTRA_COORDS))
    if (length(unresolved))
      stop("以下地区既无多边形也无手工坐标，补进 EXTRA_COORDS：",
           paste(unresolved, collapse = ", "))
    for (g in gap) { ctry <- c(ctry, g); coords <- rbind(coords, EXTRA_COORDS[[g]]) }
    message("底图缺多边形，已用手工质心补齐（未删国家）：", paste(gap, collapse = ", "))
  }
  rownames(coords) <- NULL

  df <- df[match(ctry, df$location_name), ]
  stopifnot(identical(df$location_name, ctry))
  if (length(ctry) != N_EXPECTED)
    stop("国家数 ", length(ctry), " != ", N_EXPECTED, "。查数据完整性。")

  list(df = df, ctry = ctry, coords = coords, poly = poly)
}

make_weights <- function(coords, k = KNN_K, sym = KNN_SYM) {
  nb <- knn2nb(knearneigh(coords, k = k), sym = sym)
  list(moran = nb2listw(nb, style = "W", zero.policy = FALSE),
       gstar = nb2listw(include.self(nb), style = "B", zero.policy = FALSE))
}

calc_trends <- function(df, year_max = TREND_END) {
  yrs <- as.character(YEARS[YEARS <= year_max])
  df %>%
    pivot_longer(all_of(yrs), names_to = "year", values_to = "v") %>%
    mutate(year = as.integer(year)) %>%
    arrange(location_name, year) %>%
    group_by(location_name) %>%
    filter(sum(!is.na(v)) >= 10) %>%
    summarise(
      sen     = as.numeric(trend::sens.slope(v)$estimates),
      p_plain = as.numeric(Kendall::MannKendall(v)$sl),
      p_hamed = if (MK_METHOD == "hamed") unname(modifiedmk::mmkh(v)[["new P-value"]]) else NA_real_,
      .groups = "drop") %>%
    mutate(p_mk = if (MK_METHOD == "hamed") p_hamed else p_plain,
           dir = case_when(p_mk < .05 & sen > 0 ~ "Significant Increase",
                           p_mk < .05 & sen < 0 ~ "Significant Decrease",
                           TRUE ~ "Not Significant"))
}

calc_moran <- function(pk, lw) {
  map_dfr(YEARS, function(y) {
    x <- pk$df[[as.character(y)]]
    mt <- moran.test(x, lw, zero.policy = FALSE)
    I <- mt$estimate[[1]]; V <- mt$estimate[[3]]
    tibble(year = y, moran_i = I, p_value = mt$p.value,
           ci_lower = I - 1.96 * sqrt(V), ci_upper = I + 1.96 * sqrt(V))
  })
}

calc_gistar <- function(pk, lw_self, z = 1.96, thr = 70) {
  hot <- cold <- integer(length(pk$ctry)); nyr <- 0L
  for (y in YEARS) {
    gi <- as.numeric(localG(pk$df[[as.character(y)]], lw_self, zero.policy = FALSE))
    hot  <- hot  + as.integer(gi >  z)
    cold <- cold + as.integer(gi < -z)
    nyr  <- nyr + 1L
  }
  tibble(location_name = pk$ctry, hot_pct = 100*hot/nyr, cold_pct = 100*cold/nyr) %>%
    mutate(hotspot = case_when(
      hot_pct  >= thr ~ "Persistent Hotspot",
      cold_pct >= thr ~ "Persistent Coldspot",
      hot_pct  >= 50  ~ "Frequent Hotspot",
      cold_pct >= 50  ~ "Frequent Coldspot",
      TRUE ~ "Not Significant") %>%
      factor(levels = c("Persistent Coldspot","Frequent Coldspot",
                        "Not Significant","Frequent Hotspot","Persistent Hotspot")))
}

# ---- 画图 ----------------------------------------------------
attach_map <- function(tbl, nmap) {
  world %>% left_join(left_join(tbl, nmap, by = "location_name"), by = "iso3")
}

# 图例：左下角，整体外移离地图更远；竖直色带、标题在 bar 上方居中
base_theme <- theme_void(base_size = 11) +
  theme(legend.position = c(0.005, 0.20),
        legend.justification = c(0, 0.5),
        legend.title = element_text(size = 8.5, face = "bold", hjust = 0.5),
        legend.text  = element_text(size = 7.5),
        plot.margin  = margin(6, 6, 6, 14))

map_coord <- coord_sf(crs = MAP_CRS, expand = FALSE, ylim = c(LAT_MIN, LAT_MAX))

# 连续色带 guide：标题在 bar 上方居中、竖直
cbar_guide <- guide_colourbar(title.position = "top", title.hjust = 0.5,
                              label.position = "right",
                              barheight = grid::unit(2.4, "cm"),
                              barwidth  = grid::unit(0.4, "cm"),
                              frame.colour = NA, ticks.colour = "grey30")

# 只让 "0" 加粗，其余正常；不用 parse，避免数字挤在一起
lab_bold_zero <- function(x) {
  labs <- lapply(x, function(v) {
    if (is.na(v)) return("")
    if (v == 0) bquote(bold(0)) else bquote(.(v))
  })
  do.call(expression, labs)
}

map_sen <- function(tr, nmap) {
  gdf <- attach_map(tr, nmap)
  lim <- max(abs(tr$sen), na.rm = TRUE)
  brk <- pretty(c(-lim, lim), n = 5)
  brk <- brk[brk >= -lim & brk <= lim]
  ggplot(gdf) + geom_sf(aes(fill = sen), colour = "grey40", linewidth = 0.06) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                         midpoint = 0, limits = c(-lim, lim), na.value = "grey92",
                         name = "Sen's slope\nDALY rate / year\n(1990\u20132023)",
                         breaks = brk, labels = lab_bold_zero(brk),
                         guide = cbar_guide) +
    map_coord + base_theme
}

# 离散图例（显著性 / Gi*）：左下角，整体外移离地图更远；标题居中在色块上方、
# 与色块留间距，文字缩小加粗；色块描边
disc_theme <- theme_void(base_size = 11) +
  theme(legend.position = c(0.005, 0.24),
        legend.justification = c(0, 0.5),
        legend.title = element_text(size = 8.5, face = "bold", hjust = 0.5,
                                    margin = margin(b = 6)),
        legend.text  = element_text(size = 7.5, face = "bold"),
        legend.key.size = grid::unit(0.34, "cm"),
        legend.spacing.y = grid::unit(0.15, "cm"),
        plot.margin  = margin(6, 6, 6, 14))

# 离散图例统一的 guide：标题顶部居中，色块描灰边（NA 也有边框，不再透明）
disc_guide <- guide_legend(title.position = "top", title.hjust = 0.5,
                           override.aes = list(colour = "grey60", linewidth = 0.3),
                           byrow = TRUE)

# drop_empty：主图(Both)传 FALSE 显示全部等级；补充图(Male/Female)传 TRUE
# 去掉没有国家的空等级，消除图例空格。
map_sig <- function(tr, nmap, drop_empty = FALSE) {
  gdf <- attach_map(tr, nmap) %>%
    mutate(dir = factor(dir, levels = c("Significant Decrease",
                                        "Not Significant","Significant Increase")))
  ggplot(gdf) + geom_sf(aes(fill = dir), colour = "grey40", linewidth = 0.06) +
    scale_fill_manual(values = c("Significant Decrease" = "#2166ac",
                                 "Not Significant" = "grey85",
                                 "Significant Increase" = "#b2182b"),
                      na.value = "white",
                      name = sprintf("Trend\n(Mann\u2013Kendall, 1990\u2013%d)", TREND_END),
                      na.translate = FALSE,   # no empty "NA" key
                      drop = drop_empty, guide = disc_guide) +
    map_coord + disc_theme
}

map_gi <- function(gi, nmap, drop_empty = FALSE) {
  gdf <- attach_map(gi, nmap)
  cols <- c("Persistent Coldspot" = "#2166ac","Frequent Coldspot" = "#92c5de",
            "Not Significant" = "grey85","Frequent Hotspot" = "#f4a582",
            "Persistent Hotspot" = "#b2182b")
  ggplot(gdf) + geom_sf(aes(fill = hotspot), colour = "grey40", linewidth = 0.06) +
    scale_fill_manual(values = cols, na.value = "white",
                      name = "Getis-Ord Gi* cluster\n(1990\u20132023)",
                      na.translate = FALSE,   # no empty "NA" key
                      drop = drop_empty, guide = disc_guide) +
    map_coord + disc_theme
}

# ---- run -----------------------------------------------------
cat("\n设置：趋势窗口 1990-", TREND_END, " | MK=", MK_METHOD,
    " | KNN k=", KNN_K, " sym=", KNN_SYM, "\n", sep = "")

for (SEX in SEXES) {
  files <- c(COPD = file.path(st, sprintf("COPD_%s_DALYs.csv", SEX)),
             T2DM = file.path(st, sprintf("T2DM_%s_DALYs.csv", SEX)))
  if (!all(file.exists(files))) {
    cat("\n[skip]", SEX, "- missing:\n  ",
        paste(files[!file.exists(files)], collapse = "\n  "), "\n"); next
  }
  cat("\n########## SEX =", SEX, "##########\n")

  moran_all <- list(); sen_p <- list(); gi_p <- list(); sig_p <- list()
  for (dz in names(files)) {
    cat("\n==== ", dz, "/", SEX, " ====\n")
    pk <- prep(read_wide(files[[dz]]))
    nmap <- tibble(location_name = pk$ctry) %>%
      mutate(iso3 = countrycode(location_name, "country.name", "iso3c", warn = FALSE))
    cat("countries (complete panel):", length(pk$ctry), "\n")

    w  <- make_weights(pk$coords)
    tr <- calc_trends(pk$df)
    mo <- calc_moran(pk, w$moran) %>% mutate(disease = dz)
    gi <- calc_gistar(pk, w$gstar)
    moran_all[[dz]] <- mo
    tr_full <- calc_trends(pk$df, year_max = 2023)

    write.csv(tr,      file.path(OUT_DIR, sprintf("trend_%s_%s.csv", dz, SEX)), row.names = FALSE)
    write.csv(tr_full, file.path(OUT_DIR, sprintf("trend_full1990_2023_%s_%s.csv", dz, SEX)), row.names = FALSE)
    write.csv(mo,      file.path(OUT_DIR, sprintf("moran_%s_%s.csv", dz, SEX)), row.names = FALSE)
    write.csv(gi,      file.path(OUT_DIR, sprintf("gistar_%s_%s.csv", dz, SEX)), row.names = FALSE)

    p_sen <- map_sen(tr, nmap)
    p_gi  <- map_gi(gi, nmap, drop_empty = SEX != "Both")
    sen_p[[dz]] <- p_sen; gi_p[[dz]] <- p_gi
    ggsave(file.path(OUT_DIR, sprintf("A_sen_%s_%s.png", dz, SEX)),
           p_sen, width = 11, height = 5.8, dpi = 400, bg = "white")
    p_sig <- map_sig(tr, nmap, drop_empty = SEX != "Both")
    sig_p[[dz]] <- p_sig
    ggsave(file.path(OUT_DIR, sprintf("C_sig_%s_%s.png", dz, SEX)),
           p_sig, width = 11, height = 5.8, dpi = 400, bg = "white")
    ggsave(file.path(OUT_DIR, sprintf("G_gistar_%s_%s.png", dz, SEX)),
           p_gi, width = 11, height = 5.8, dpi = 400, bg = "white")

    cat(sprintf("[1990-%d, %s] Sig decrease %d | Sig increase %d | NS %d  (n=%d)\n",
                TREND_END, MK_METHOD,
                sum(tr$dir == "Significant Decrease"),
                sum(tr$dir == "Significant Increase"),
                sum(tr$dir == "Not Significant"), nrow(tr)))
    cat(sprintf("  未校正 MK 对照: 显著 %d / %d\n", sum(tr$p_plain < .05), nrow(tr)))
    cat(sprintf("  全序列 1990-2023: 降 %d | 升 %d | NS %d\n",
                sum(tr_full$dir == "Significant Decrease"),
                sum(tr_full$dir == "Significant Increase"),
                sum(tr_full$dir == "Not Significant")))
    cat(sprintf("Moran's I range: %.3f - %.3f (all p<0.05: %s)\n",
                min(mo$moran_i), max(mo$moran_i), all(mo$p_value < .05)))
    print(count(gi, hotspot))
  }

  mo_df <- bind_rows(moran_all)
  p_moran <- ggplot(mo_df, aes(year, moran_i, colour = disease, fill = disease)) +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.18, colour = NA) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_line(linewidth = 1.1) + geom_point(size = 1.8) +
    scale_colour_manual(values = c(COPD = "#3182BD", T2DM = "#E31A23"), name = "Disease",
                        labels = c(COPD = "COPD", T2DM = "Type 2 diabetes")) +
    scale_fill_manual(values = c(COPD = "#3182BD", T2DM = "#E31A23"), name = "Disease",
                      labels = c(COPD = "COPD", T2DM = "Type 2 diabetes")) +
    scale_x_continuous(breaks = seq(1990, 2020, 5)) +
    labs(x = "Year", y = "Global Moran's I") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank(),
          axis.title = element_text(face = "bold"),
          plot.background = element_rect(fill = "white", colour = NA))   # no outer frame
  ggsave(file.path(OUT_DIR, sprintf("EF_moran_%s.png", SEX)), p_moran,
         width = 10, height = 6, dpi = 400, bg = "white")

  # ---- assemble Fig 3: A|B (Sen) top, C Moran full-width, D|E (Gi*) bottom ----
  if (SEX == "Both" && length(sen_p) == 2 && length(gi_p) == 2) {
    p_moran_a <- p_moran + theme(plot.margin = margin(6, 55, 6, 55))
    # Gi* legend is identical for both diseases -> keep it on D only
    # keep the Gi* legend on both maps (D and E) for a balanced look
    p_gi_E <- gi_p$T2DM
    design <- "AABB\nCCCC\nDDEE"          # C spans full width
    fig3 <- sen_p$COPD + sen_p$T2DM + p_moran_a + gi_p$COPD + p_gi_E +
      plot_layout(design = design, heights = c(1, 1.15, 1)) +
      plot_annotation(tag_levels = "A") &
      theme(plot.tag = element_text(face = "bold", size = 26))
    ggsave(file.path(OUT_DIR, "FigS6_assembled.pdf"), fig3,
           width = 12, height = 9.5, device = cairo_pdf, bg = "white")
    ggsave(file.path(OUT_DIR, "FigS6_assembled.png"), fig3,
           width = 12, height = 9.5, dpi = 400, bg = "white")
    cat("assembled -> FigS6_assembled.png / .pdf\n")
  }

  # ---- assemble Figure S7: Mann–Kendall maps, A = COPD (top), B = T2DM (bottom) ----
  if (SEX == "Both" && length(sig_p) == 2) {
    figS7 <- sig_p$COPD / sig_p$T2DM +
      plot_annotation(tag_levels = "A") &
      theme(plot.tag = element_text(face = "bold", size = 26))
    ggsave(file.path(OUT_DIR, "FigS7_assembled.pdf"), figS7,
           width = 11, height = 11.6, device = cairo_pdf, bg = "white")
    ggsave(file.path(OUT_DIR, "FigS7_assembled.png"), figS7,
           width = 11, height = 11.6, dpi = 400, bg = "white")
    cat("assembled -> FigS7_assembled.png / .pdf\n")
  }
}

cat("\nDone ->", normalizePath(OUT_DIR), "\n")
