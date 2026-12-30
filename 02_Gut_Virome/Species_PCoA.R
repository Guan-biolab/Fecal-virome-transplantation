rm(list = ls())

# ============================================================
# 1. 加载R包
# ============================================================
library(vegan)
library(ggplot2)
library(dplyr)
library(scales)

# ============================================================
# 2. 读取 Bray-Curtis 距离矩阵文件（.txt）
# ============================================================
input_file <- "Species_beta_diversity_bray.txt"

bray_df <- read.delim(
  input_file,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
bray_mat <- as.matrix(bray_df)

# ============================================================
# 3. 定义样本分组（仅 PBS vs K. pneumoniae）
# ============================================================
group_info <- data.frame(
  Sample = c(
    "A23", "A25", "A27", "A28", "A30", "A33",
    "A34", "A38", "A47", "A48", "A49", "A50",
    "B23", "B25", "B27", "B28", "B30", "B33",
    "B34", "B38", "B47", "B48", "B49", "B50"
  ),
  Group = c(
    "FVT", "PBS", "PBS", "PBS", "PBS", "FVT",
    "PBS", "PBS", "FVT", "FVT", "FVT", "FVT",
    "K. pneumoniae", "vehicle", "K. pneumoniae",
    "vehicle", "vehicle", "vehicle",
    "K. pneumoniae", "K. pneumoniae",
    "K. pneumoniae", "K. pneumoniae",
    "vehicle", "vehicle"
  ),
  stringsAsFactors = FALSE
) %>%
  filter(Group %in% c("vehicle", "FVT"))

common_samples <- intersect(rownames(bray_mat), group_info$Sample)

if (length(common_samples) < 4) {
  stop("有效样本数不足（少于 4 个），请检查矩阵样本名与 PBS / K. pneumoniae 分组是否匹配！")
}

bray_mat_sub <- bray_mat[common_samples, common_samples, drop = FALSE]
bray_dist <- as.dist(bray_mat_sub)

meta <- group_info %>%
  filter(Sample %in% common_samples) %>%
  arrange(match(Sample, common_samples)) %>%
  mutate(Group = factor(Group, levels = c("vehicle", "FVT")))

rownames(meta) <- meta$Sample

cat("\n--- 当前纳入分析的样本统计 ---\n")
print(table(meta$Group))

# ============================================================
# 4. PERMANOVA 与 PERMDISP 统计检验
# ============================================================
set.seed(123)
permanova_res <- adonis2(bray_dist ~ Group, data = meta, permutations = 999)

cat("\n--- PERMANOVA 结果 ---\n")
print(permanova_res)

disp_res <- betadisper(bray_dist, meta$Group)

set.seed(123)
permdisp_res <- permutest(disp_res, permutations = 999)

cat("\n--- PERMDISP 结果 ---\n")
print(permdisp_res)

# 提取统计量
perm_r2 <- permanova_res$R2[1]
perm_f  <- permanova_res$F[1]
perm_p  <- permanova_res$`Pr(>F)`[1]

disp_f  <- permdisp_res$tab$F[1]
disp_p  <- permdisp_res$tab$`Pr(>F)`[1]

fmt_p <- function(p) {
  ifelse(p < 0.001, "P < 0.001", paste0("P = ", formatC(p, format = "f", digits = 3)))
}

stats_text <- paste0(
  "PERMANOVA\n",
  "R² = ", formatC(perm_r2, format = "f", digits = 3), "\n",
  "F = ", formatC(perm_f, format = "f", digits = 3), "\n",
  fmt_p(perm_p), "\n\n",
  "PERMDISP\n",
  "F = ", formatC(disp_f, format = "f", digits = 3), "\n",
  fmt_p(disp_p)
)

# ============================================================
# 5. PCoA 计算与绘图（无虚线，保留样本点 + 置信椭圆）
# ============================================================
pcoa_res <- cmdscale(bray_dist, k = 2, eig = TRUE)

eig_vals <- pcoa_res$eig
pos_eig_sum <- sum(eig_vals[eig_vals > 0])
pc1_var <- (eig_vals[1] / pos_eig_sum) * 100
pc2_var <- (eig_vals[2] / pos_eig_sum) * 100

pcoa_df <- as.data.frame(pcoa_res$points)
colnames(pcoa_df) <- c("PCoA1", "PCoA2")
pcoa_df$Sample <- rownames(pcoa_df)
pcoa_df <- left_join(pcoa_df, meta, by = "Sample")

group_colors <- c(
  "vehicle" = "#90cbfb",
  "FVT" = "#b175f0"
)

p_pcoa <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, color = Group, fill = Group)) +
  # 半透明置信椭圆
  stat_ellipse(
    geom = "polygon",
    aes(fill = Group, color = Group),
    level = 0.95,
    alpha = 0.14,
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  # 样本散点
  geom_point(
    size = 3.6,
    alpha = 0.95,
    show.legend = TRUE
  ) +
  # 右上角统计结果框
  annotate(
    "label",
    x = Inf,
    y = Inf,
    label = stats_text,
    hjust = 1.05,
    vjust = 1.08,
    size = 3.3,
    lineheight = 1.05,
    fontface = "bold",
    color = "black",
    fill = scales::alpha("white", 0.9),
    label.padding = unit(0.35, "lines"),
    label.r = unit(0.15, "lines"),
    linewidth = 0.4
  ) +
  scale_color_manual(values = group_colors) +
  scale_fill_manual(values = group_colors) +
  scale_x_continuous(
    labels = scales::number_format(accuracy = 0.1),
    expand = expansion(mult = c(0.12, 0.25))
  ) +
  scale_y_continuous(
    labels = scales::number_format(accuracy = 0.1),
    expand = expansion(mult = c(0.12, 0.15))
  ) +
  labs(
    x = paste0("PCoA1 (", formatC(pc1_var, format = "f", digits = 2), "%)"),
    y = paste0("PCoA2 (", formatC(pc2_var, format = "f", digits = 2), "%)"),
    color = NULL,
    fill = NULL
  ) +
  guides(
    color = guide_legend(
      override.aes = list(size = 4, alpha = 1)
    )
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.9),
    axis.text = element_text(size = 10.5, face = "bold", color = "black"),
    axis.title = element_text(size = 12, face = "bold", color = "black"),
    axis.ticks = element_line(color = "black", linewidth = 0.7),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 11, face = "bold", color = "black"),
    legend.background = element_blank(),
    legend.key = element_blank()
  )

print(p_pcoa)

# ============================================================
# 6. 导出图片
# ============================================================
ggsave(
  "Species_Vehicle_vs_FVT_PCoA.pdf",
  p_pcoa,
  width = 6.2,
  height = 5.4,
  device = cairo_pdf
)

ggsave(
  "Species_Vehicle_vs_FVT_PCoA.png",
  p_pcoa,
  width = 6.2,
  height = 5.4,
  dpi = 300
)
