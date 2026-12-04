# =============================================================================
# Fig 5C/D — PAF matrix by co-occurrence pattern, 2023  (v8, computed from raw)
#
# v8 (Dec 2026): 名称与正文、图注、附表统一
#   * 模式名 Dual-high burden / Dual-low burden → Dual-high / Dual-low
#   * Occupational particulate matter → Occupational particulate matter, gases, and fumes(图上自动分两行)
#   * High body mass index → High body-mass index
#   * 自动查找输入文件,不需要 setwd();直接点 Source 运行
#   * 输出表格改名 Table_S6_PAF_by_pattern_2023.csv(与附表编号一致)
#
# Replaces v5 (whose values were hard-coded from a lost rebuild script).
# Method B (primary): PAF of each pattern = unweighted mean across countries of
#   the GBD age-standardised attributable percentage (each country weighted
#   equally, because the patterns classify countries).
# Method A (sensitivity, written to CSV only): pooled = sum attributable DALYs /
#   sum total DALYs (all ages) within the pattern.
# Patterns (2023 tertiles): Dual-high = high COPD & high T2DM; COPD-dominant =
#   high COPD only; Diabetes-dominant = high T2DM only; Dual-low = neither.
# Rows: the six risks linked to both diseases + disease-specific risks (COPD: all
#   two; type 2 diabetes: top three by 2023 global PAF). Styling identical to v5.
#
# Inputs (same folder):
#   GBD_riskattrib_2023.csv                  GBD Results, risk factor, DALYs,
#                                            Number/Percent/Rate, all ages +
#                                            age-standardised, 2023
#   cooccurrence_classification_1990_2023.csv
# =============================================================================
library(tidyverse)
library(patchwork)

SQRT_SCALE <- TRUE


## ---- 自动查找输入文件(不用 setwd)------------------------------------------
## 依次在:当前工作目录、下载、桌面 Co-occurred 文件夹(含子文件夹)里找;
## 都找不到就弹窗让你手动选。
find_input <- function(name, folder_hint = NULL, check = NULL) {
  roots <- unique(c(getwd(), path.expand("~/Downloads"),
                    path.expand("~/Desktop/Co-occurred"), path.expand("~/Desktop")))
  roots <- roots[dir.exists(roots)]
  for (r in roots) {
    hits <- list.files(r, pattern = paste0("^", gsub(".", "\\.", name, fixed = TRUE), "$"),
                       recursive = (r != path.expand("~/Desktop")), full.names = TRUE)
    if (!is.null(folder_hint) && !length(hits)) {
      dirs <- list.dirs(r, recursive = (r != path.expand("~/Desktop")))
      dirs <- dirs[basename(dirs) == folder_hint]
      hits <- unlist(lapply(dirs, list.files, pattern = "\\.csv$", full.names = TRUE))
    }
    if (!is.null(check)) hits <- Filter(check, hits)
    if (length(hits)) {
      hits <- hits[order(file.mtime(hits), decreasing = TRUE)]
      message("找到 ", name, ":\n  ", hits[1])
      return(hits[1])
    }
  }
  message("没有自动找到 ", name, ",请在弹出的窗口里选择这个文件")
  file.choose()
}

F_CLS <- find_input("cooccurrence_classification_1990_2023.csv")
## GBD 风险归因数据:优先找 GBD_riskattrib_2023.csv;
## 找不到就找 GBD_riskattrib_2023 文件夹里的 IHME-GBD_2023_DATA-*.csv(需为 2023 年)
F_GBD <- find_input("GBD_riskattrib_2023.csv", folder_hint = "GBD_riskattrib_2023",
                    check = function(f) {
                      h <- tryCatch(read.csv(f, nrows = 50), error = function(e) NULL)
                      !is.null(h) && all(c("rei_name", "cause_name", "metric_name") %in% names(h)) &&
                        all(h$year == 2023)
                    })
OUT <- dirname(F_CLS)                     # 图和表存到分类文件所在的文件夹
message("输出文件夹: ", OUT)

cls <- read.csv(F_CLS) %>%
  filter(year == 2023) %>%
  mutate(Pattern = case_when(COPD_q == 3 & T2DM_q == 3 ~ "Dual-high",
                             COPD_q == 3              ~ "COPD-dominant",
                             T2DM_q == 3              ~ "Diabetes-dominant",
                             TRUE                     ~ "Dual-low")) %>%
  select(location_name, Pattern)
stopifnot(nrow(cls) == 204)
print(table(cls$Pattern))      # expect 28 / 21 / 51 / 104

raw <- read.csv(F_GBD, stringsAsFactors = FALSE) %>%
  inner_join(cls, by = "location_name") %>%
  mutate(Disease = ifelse(grepl("obstructive", cause_name), "COPD", "T2DM"))
stopifnot(n_distinct(raw$location_name) == 204)

LAB <- c("Smoking" = "Smoking", "Secondhand smoke" = "Secondhand smoke",
         "Ambient particulate matter pollution" = "Ambient particulate matter",
         "Household air pollution from solid fuels" = "Household air pollution",
         "High temperature" = "High temperature", "Low temperature" = "Low temperature",
         "Ambient ozone pollution" = "Ambient ozone pollution",
         "Occupational particulate matter, gases, and fumes" = "Occupational particulate matter, gases, and fumes",
         "High body-mass index" = "High body-mass index",
         "Low physical activity" = "Low physical activity",
         "Diet low in fruits" = "Diet low in fruits")
SHARED <- unname(LAB[1:6])
SPECIFIC <- list(COPD = c("Ambient ozone pollution", "Occupational particulate matter, gases, and fumes"),
                 T2DM = c("High body-mass index", "Low physical activity", "Diet low in fruits"))

## ---- Method B (primary) ------------------------------------------------------
paf <- raw %>%
  filter(metric_name == "Percent", age_name == "Age-standardized", rei_name %in% names(LAB)) %>%
  group_by(Disease, Risk_factor = LAB[rei_name], Pattern) %>%
  summarise(PAF = 100 * mean(val), n = n(), .groups = "drop")

## ---- Method A (sensitivity) ----------------------------------------------------
pooled <- raw %>%
  filter(age_name == "All ages", metric_name %in% c("Number", "Percent"),
         rei_name %in% names(LAB)) %>%
  select(Disease, rei_name, location_name, Pattern, metric_name, val) %>%
  pivot_wider(names_from = metric_name, values_from = val) %>%
  mutate(total = ifelse(Percent > 0, Number / Percent, NA)) %>%
  group_by(Disease, Risk_factor = LAB[rei_name], Pattern) %>%
  summarise(PAF_pooled = 100 * sum(Number, na.rm = TRUE) / sum(total, na.rm = TRUE),
            .groups = "drop")

tabS5 <- left_join(paf, pooled, by = c("Disease", "Risk_factor", "Pattern")) %>%
  mutate(across(c(PAF, PAF_pooled), ~ round(.x, 2))) %>%
  arrange(Disease, match(Risk_factor, unname(LAB)), Pattern)
write.csv(tabS5, file.path(OUT, "Table_S6_PAF_by_pattern_2023.csv"), row.names = FALSE)

## ---- plot (styling as v5) --------------------------------------------------------
pattern_levels <- c("Dual-low", "COPD-dominant", "Diabetes-dominant", "Dual-high")
hdr_name <- c(COPD = "Risk factors specific to COPD",
              T2DM = "Risk factors specific to type 2 diabetes")
WRAP <- 18

build <- function(dis) {
  d <- paf %>% filter(Disease == dis) %>%
    mutate(Pattern = factor(Pattern, levels = pattern_levels))
  out <- d %>% filter(Risk_factor %in% SHARED) %>%
    mutate(block = "Common risk factors", ord = match(Risk_factor, SHARED))
  if (length(SPECIFIC[[dis]]))
    out <- bind_rows(out, d %>% filter(Risk_factor %in% SPECIFIC[[dis]]) %>%
      mutate(block = hdr_name[[dis]], ord = length(SHARED) + match(Risk_factor, SPECIFIC[[dis]])))
  out %>% mutate(block = factor(str_wrap(block, WRAP),
                                levels = str_wrap(c("Common risk factors", hdr_name[[dis]]), WRAP)))
}

make_panel <- function(dis, low, high) {
  d  <- build(dis)
  lv <- d %>% distinct(Risk_factor, ord) %>% arrange(desc(ord)) %>% pull(Risk_factor)
  d  <- d %>% mutate(Risk_factor = factor(Risk_factor, levels = lv))
  sc <- if (SQRT_SCALE) scale_fill_gradient(low = low, high = high, name = "PAF (%)", trans = "sqrt") else
                        scale_fill_gradient(low = low, high = high, name = "PAF (%)")
  ggplot(d, aes(Pattern, Risk_factor, fill = PAF)) +
    scale_y_discrete(labels = function(x) str_wrap(x, 32)) +   # 长名称在图上分两行,表格里保持原名
    geom_tile(colour = "white", linewidth = 0.9) +
    geom_text(aes(label = sprintf("%.1f", PAF)), size = 3.4, fontface = "bold", colour = "grey10") +
    sc +
    facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(title = NULL, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), panel.spacing.y = unit(0.35, "lines"),
          strip.clip = "off", strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90, face = "bold", size = 10, lineheight = 0.95),
          axis.text.y = element_text(face = "plain", size = 8.5, colour = "grey20"),
          axis.text.x = element_text(face = "bold", size = 9.5, angle = 30, hjust = 1),
          legend.key.height = unit(1.0, "cm"),
          legend.title = element_text(face = "bold", size = 9))
}

PANEL_GAP <- 26
p_copd <- make_panel("COPD", "#F2F6FB", "#2166ac") + theme(plot.margin = margin(6, PANEL_GAP, 2, 6))
p_t2dm <- make_panel("T2DM", "#FDF3F1", "#b2182b") + theme(plot.margin = margin(6, 6, 2, PANEL_GAP))
fig <- p_copd + p_t2dm
ggsave(file.path(OUT, "Fig5CD_PAF_matrix_2023_v8.png"), fig, width = 13.8, height = 6.2, dpi = 300, bg = "white")
ggsave(file.path(OUT, "Fig5CD_PAF_matrix_2023_v8.pdf"), fig, width = 13.8, height = 6.2, bg = "white", device = cairo_pdf)
message("\n完成。图已保存到:\n  ", file.path(OUT, "Fig5CD_PAF_matrix_2023_v8.png / .pdf"))
if (interactive()) print(fig)
print(tabS5, n = 60)
