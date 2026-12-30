##################################################################
rm(list = ls())

# ============================================================
# 1. 加载 R 包
# ============================================================
library(vegan)
library(ggplot2)
library(dplyr)

# ============================================================
# 2. 参数与独立颜色设置（可按需单独修改每组颜色）
# ============================================================
input_file <- "ASV_table_even.tsv"

group_colors <- c(
  "PBS"          = "#1f78b4",  # 蓝
  "K.pneumoniae" = "#B22222",  # 红
  "Vehicle"      = "#90cbfb",  # 橙/金
  "FVT"          = "#b175f0"   # 绿
)

# 设置随机种子，保证 PERMANOVA 与 PERMDISP 置换检验结果可重复
set.seed(123)
n_perm <- 999

# ============================================================
# 3. 读取 ASV 丰度矩阵
# ============================================================
asv_data <- read.delim(
  input_file,
  header = TRUE,
  sep = ",",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

rownames(asv_data) <- asv_data$ASV_ID
asv_data <- asv_data[, -1, drop = FALSE]

asv_matrix <- as.matrix(
  data.frame(
    lapply(asv_data, as.numeric),
    check.names = FALSE
  )
)
rownames(asv_matrix) <- rownames(asv_data)

stopifnot(
  !anyNA(asv_matrix),
  all(is.finite(asv_matrix)),
  all(asv_matrix >= 0)
)

# 转置为 Sample × ASV
sample_matrix <- t(asv_matrix)

# ============================================================
# 4. 创建分组信息并对齐样本
# ============================================================
metadata <- data.frame(
  SampleID = c(
    "A23", "A25", "A27", "A28", "A30", "A33",
    "A34", "A38", "A47", "A48", "A49", "A50",
    "B23", "B25", "B27", "B28", "B30", "B33",
    "B34", "B38", "B47", "B48", "B49", "B50"
  ),
  Group = c(
    "FVT", "PBS", "PBS", "PBS", "PBS", "FVT",
    "PBS", "PBS", "FVT", "FVT", "FVT", "FVT",
    "K.pneumoniae", "Vehicle", "K.pneumoniae",
    "Vehicle", "Vehicle", "Vehicle",
    "K.pneumoniae", "K.pneumoniae",
    "K.pneumoniae", "K.pneumoniae",
    "Vehicle", "Vehicle"
  ),
  stringsAsFactors = FALSE
)

if (!setequal(rownames(sample_matrix), metadata$SampleID)) {
  stop("样本名称与 metadata 不匹配！")
}

metadata <- metadata[match(rownames(sample_matrix), metadata$SampleID), , drop = FALSE]
stopifnot(identical(metadata$SampleID, rownames(sample_matrix)))

# ============================================================
# 5. 定义单组对比 PCA + PERMANOVA + PERMDISP 绘图函数
# ============================================================
plot_pca_box_style <- function(
    selected_groups,
    plot_title,
    output_prefix,
    colors_map = group_colors
) {
  cat("\n========================================\n")
  cat("Running:", plot_title, "\n")
  cat("========================================\n")
  
  sub_meta <- metadata %>%
    filter(Group %in% selected_groups) %>%
    mutate(Group = factor(Group, levels = selected_groups))
  
  sub_mat <- sample_matrix[sub_meta$SampleID, , drop = FALSE]
  sub_mat <- sub_mat[, apply(sub_mat, 2, var) > 0, drop = FALSE]
  
  # 1. PCA（中心化 + 特征标准化，与复现条件一致）
  pca_res <- prcomp(sub_mat, center = TRUE, scale. = TRUE)
  eig_val <- pca_res$sdev^2
  exp_var <- eig_val / sum(eig_val) * 100
  pc1_pct <- exp_var[1]
  pc2_pct <- exp_var[2]
  
  pca_df <- as.data.frame(pca_res$x[, 1:2, drop = FALSE])
  pca_df$SampleID <- rownames(pca_df)
  pca_df <- pca_df %>%
    left_join(sub_meta, by = "SampleID") %>%
    mutate(Group = factor(Group, levels = selected_groups))
  
  # 2. 若同时存在 FVT 与 Vehicle，确保 FVT 在 PC1 正数侧、Vehicle 在 PC1 负数侧
  if (all(c("FVT", "Vehicle") %in% as.character(pca_df$Group))) {
    mean_fvt <- mean(pca_df$PC1[pca_df$Group == "FVT"], na.rm = TRUE)
    mean_veh <- mean(pca_df$PC1[pca_df$Group == "Vehicle"], na.rm = TRUE)
    if (is.finite(mean_fvt) && is.finite(mean_veh) && mean_fvt < mean_veh) {
      pca_df$PC1 <- -pca_df$PC1
      pca_res$x[, 1] <- -pca_res$x[, 1]
    }
  }
  
  # 3. 对应标准化空间的欧氏距离矩阵，计算 PERMANOVA 与 PERMDISP
  scaled_mat <- scale(sub_mat, center = TRUE, scale = TRUE)
  dist_mat <- dist(scaled_mat, method = "euclidean")
  
  adonis_res <- adonis2(dist_mat ~ Group, data = sub_meta, permutations = n_perm)
  r2_val <- adonis_res$R2[1]
  f_permanova <- adonis_res$F[1]
  p_permanova <- adonis_res$`Pr(>F)`[1]
  
  disp_res <- betadisper(dist_mat, group = sub_meta$Group)
  disp_perm <- permutest(disp_res, permutations = n_perm)
  f_permdisp <- disp_perm$tab$F[1]
  p_permdisp <- disp_perm$tab$`Pr(>F)`[1]
  
  stat_label <- paste0(
    "PERMANOVA\n",
    "R\u00b2 = ", sprintf("%.3f", r2_val), "\n",
    "F = ", sprintf("%.3f", f_permanova), "\n",
    "P = ", sprintf("%.3f", p_permanova), "\n\n",
    "PERMDISP\n",
    "F = ", sprintf("%.3f", f_permdisp), "\n",
    "P = ", sprintf("%.3f", p_permdisp)
  )
  
  cat(sprintf(
    "PC1: %.2f%% | PC2: %.2f%% | R2: %.3f, F: %.3f, P: %.3f | PERMDISP F: %.3f, P: %.3f\n",
    pc1_pct, pc2_pct, r2_val, f_permanova, p_permanova, f_permdisp, p_permdisp
  ))
  
  # 4. 构建基础图层并提取椭圆顶点，确保椭圆完整显示在画框内
  cur_colors <- colors_map[selected_groups]
  
  p_base <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group, fill = Group)) +
    stat_ellipse(
      aes(group = Group),
      geom = "polygon",
      type = "t",
      level = 0.95,
      alpha = 0.15,
      linewidth = 0.9,
      show.legend = FALSE
    ) +
    geom_point(
      size = 3.8,
      alpha = 0.95,
      stroke = 0.4
    ) +
    scale_color_manual(values = cur_colors, drop = FALSE) +
    scale_fill_manual(values = cur_colors, drop = FALSE) +
    labs(
      title = plot_title,
      x = paste0("PC1 (", sprintf("%.2f", pc1_pct), "%)"),
      y = paste0("PC2 (", sprintf("%.2f", pc2_pct), "%)"),
      color = NULL,
      fill = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(
        size = 15,
        face = "bold",
        hjust = 0.5,
        color = "black",
        margin = margin(b = 10)
      ),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 0.9, fill = NA),
      axis.title = element_text(size = 12.5, face = "bold", color = "black"),
      axis.text = element_text(size = 10.5, face = "bold", color = "black"),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.text = element_text(size = 11, color = "black"),
      legend.key.size = unit(0.5, "cm"),
      legend.margin = margin(t = 4, b = 2),
      plot.margin = margin(t = 12, r = 14, b = 10, l = 12)
    )
  
  gb <- ggplot_build(p_base)
  ellipse_df <- bind_rows(lapply(gb$data, function(d) {
    if (
      "group" %in% names(d) &&
      length(unique(d$group)) == length(levels(pca_df$Group)) &&
      nrow(d) > nrow(pca_df)
    ) {
      d
    } else {
      NULL
    }
  }))
  
  all_x <- c(pca_df$PC1, ellipse_df$x)
  all_y <- c(pca_df$PC2, ellipse_df$y)
  
  x_rng <- range(all_x, na.rm = TRUE)
  y_rng <- range(all_y, na.rm = TRUE)
  
  x_span <- diff(x_rng)
  y_span <- diff(y_rng)
  
  # 左右留白，右侧额外预留右上角统计框空间
  xlim_vec <- c(x_rng[1] - x_span * 0.08, x_rng[2] + x_span * 0.24)
  ylim_vec <- c(y_rng[1] - y_span * 0.08, y_rng[2] + y_span * 0.10)
  
  box_x <- xlim_vec[2] - diff(xlim_vec) * 0.015
  box_y <- ylim_vec[2] - diff(ylim_vec) * 0.02
  
  p <- p_base +
    annotate(
      "label",
      x = box_x,
      y = box_y,
      label = stat_label,
      hjust = 1,
      vjust = 1,
      size = 3.3,
      lineheight = 1.15,
      color = "black",
      fill = "white",
      alpha = 0.92,
      label.size = 0.5,
      label.padding = unit(0.35, "lines"),
      label.r = unit(0.15, "lines")
    ) +
    coord_cartesian(xlim = xlim_vec, ylim = ylim_vec, expand = FALSE)
  
  print(p)
  
  # 5. 导出图片
  ggsave(
    paste0(output_prefix, ".pdf"),
    plot = p,
    width = 7.6,
    height = 6.2,
    device = cairo_pdf
  )
  
  ggsave(
    paste0(output_prefix, ".png"),
    plot = p,
    width = 7.6,
    height = 6.2,
    dpi = 300,
    bg = "white"
  )
  
  return(invisible(list(
    plot = p,
    coordinates = pca_df,
    permanova = adonis_res,
    permdisp = disp_perm
  )))
}

# ============================================================
# 6. 分别绘制两组对比 PCA 图
# ============================================================
res_pbs_kp <- plot_pca_box_style(
  selected_groups = c("PBS", "K.pneumoniae"),
  plot_title = "PBS vs K. pneumoniae",
  output_prefix = "PCA_PBS_vs_Kp_box"
)

res_veh_fvt <- plot_pca_box_style(
  selected_groups = c("Vehicle", "FVT"),
  plot_title = "Vehicle vs FVT",
  output_prefix = "PCA_Vehicle_vs_FVT_box"
)
