library(dplyr); library(sf); library(ggplot2)
library(rnaturalearth); library(patchwork); library(RColorBrewer)

IN_DIR  <- "raw_data/map_data_results"
OUT_DIR <- "output/fig1"

FILES <- c(
  "COPD_1990" = "Chronic_obstructive_pulmonary_disease_1990_both_DALYs_Disability-Adjusted_Life_Years_ASR.csv",
  "COPD_2023" = "Chronic_obstructive_pulmonary_disease_2023_both_DALYs_Disability-Adjusted_Life_Years_ASR.csv",
  "T2DM_1990" = "Diabetes_mellitus_type_2_1990_both_DALYs_Disability-Adjusted_Life_Years_ASR.csv",
  "T2DM_2023" = "Diabetes_mellitus_type_2_2023_both_DALYs_Disability-Adjusted_Life_Years_ASR.csv"
)
N_BINS   <- 10
PALETTES <- c(COPD = "Blues", T2DM = "Reds")
TAGS     <- c("A", "B", "C", "D")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

slices <- list()
for (k in names(FILES)) {
  p <- file.path(IN_DIR, FILES[[k]])
  stopifnot("文件不存在" = file.exists(p))
  s <- read.csv(p, stringsAsFactors = FALSE)[, c("location_name","year","val","lower","upper")]
  stopifnot("含多个年份" = length(unique(s$year)) == 1)
  stopifnot("国家有重复" = !any(duplicated(s$location_name)))
  slices[[k]] <- s
  cat(sprintf("  %-10s n=%3d  year=%d  ASR: %.1f - %.1f\n",
              k, nrow(s), unique(s$year), min(s$val), max(s$val)))
}

world       <- ne_countries(scale = "medium", returnclass = "sf")
world_names <- unique(world$name_long)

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

slices  <- lapply(slices, function(s) mutate(s, location_name = fix_names(location_name)))
world_f <- world %>% filter(name_long %in% slices[[1]]$location_name)
cat("\n未匹配到地图:", length(setdiff(slices[[1]]$location_name, world_names)), "个\n")

all_vals <- unlist(lapply(slices, `[[`, "val"))
brks <- unique(quantile(all_vals, probs = seq(0, 1, length.out = N_BINS + 1)))
brks[1] <- floor(min(all_vals)); brks[length(brks)] <- ceiling(max(all_vals))
bin_labels <- paste0(round(brks[-length(brks)]), "\u2013", round(brks[-1]))

cat("\nbreaks 范围:", round(range(brks), 1), "| 箱数:", length(brks) - 1, "\n")
cnt <- table(cut(all_vals, brks, include.lowest = TRUE)); print(cnt)
stopifnot("有空分箱" = all(cnt > 0))

make_map <- function(key, tag) {
  disease <- sub("_.*", "", key); yr <- sub(".*_", "", key)
  s   <- slices[[key]] %>% mutate(bin = cut(val, brks, include.lowest = TRUE, labels = bin_labels))
  gdf <- left_join(world_f, s, by = c("name_long" = "location_name"))
  stopifnot("join 后行数变了" = nrow(gdf) == nrow(world_f))
  pal <- colorRampPalette(brewer.pal(9, PALETTES[[disease]])[2:9])(length(bin_labels))
  names(pal) <- bin_labels
  ggplot(gdf) +
    geom_sf(aes(fill = bin), colour = "grey35", linewidth = 0.07) +
    scale_fill_manual(values = pal, na.value = "grey92", drop = FALSE,
                      name = "Age-standardized DALY rate\n(per 100 000)",
                      guide = guide_legend(reverse = TRUE, ncol = 1,
                                           keyheight = unit(3.5, "mm"), keywidth = unit(5, "mm"))) +
    coord_sf(crs = "+proj=robin", expand = FALSE) +
    labs(title = sprintf("%s  %s, %s", tag, disease, yr)) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.02, size = 12),
          legend.title = element_text(size = 8), legend.text = element_text(size = 7))
}

plots <- Map(make_map, names(FILES), TAGS)
fig1  <- (plots[[1]] | plots[[2]]) / (plots[[3]] | plots[[4]]) +
  plot_layout(guides = "collect") & theme(legend.position = "right")

ggsave(file.path(OUT_DIR, "Fig1_maps.pdf"), fig1, width = 15, height = 8,
       device = cairo_pdf, bg = "white")
ggsave(file.path(OUT_DIR, "Fig1_maps.png"), fig1, width = 15, height = 8,
       dpi = 400, bg = "white")
cat("\n完成 ->", normalizePath(OUT_DIR), "\n")
fig1