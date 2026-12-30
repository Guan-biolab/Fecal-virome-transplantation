# 1. 加载依赖包
# 如缺少依赖，可在 R/RStudio 中运行：
# install.packages(c("readxl", "dplyr", "tibble", "ggplot2"))

rm(list = ls())

library(readxl)
library(dplyr)
library(tibble)
library(ggplot2)

# 2. 读取原始数据
input_file <- "B_A_POS.xlsx"
sheet_name <- "B_vs_A"

df <- read_excel(input_file, sheet = sheet_name)

cat("原始数据维度：", nrow(df), "行 ×", ncol(df), "列\n")
cat("工作表：", sheet_name, "\n")
print(head(df))

# 3. 选择 PBS 与 K. pneumoniae 样本
pbs_samples <- c("A25", "A27", "A28", "A30", "A34", "A38")
kp_samples  <- c("B23", "B27", "B34", "B38", "B47", "B48")
sample_order <- c(pbs_samples, kp_samples)

group_map <- setNames(
  c(rep("PBS", length(pbs_samples)), rep("K. pneumoniae", length(kp_samples))),
  sample_order
)

missing_cols <- setdiff(sample_order, colnames(df))
if (length(missing_cols) > 0) {
  stop("缺少样本列：", paste(missing_cols, collapse = ", "))
}

cat("PBS 样本数：", length(pbs_samples), "\n")
cat("K. pneumoniae 样本数：", length(kp_samples), "\n")
cat("纳入样本：", paste(sample_order, collapse = ", "), "\n")

# 4. 提取丰度矩阵并进行基础质量检查
# 原始表格：行 = 代谢物，列 = 样本
abundance <- df[, sample_order] %>%
  mutate(across(everything(), ~ suppressWarnings(as.numeric(.x)))) %>%
  as.matrix()

abundance[!is.finite(abundance)] <- NA_real_

n_missing <- sum(is.na(abundance))
cat("缺失值数量：", n_missing, "\n")

if (n_missing > 0) {
  # 以该代谢物在 12 个样本中的中位数填补
  for (i in seq_len(nrow(abundance))) {
    na_idx <- is.na(abundance[i, ])
    if (any(na_idx)) {
      med_val <- stats::median(abundance[i, !na_idx], na.rm = TRUE)
      abundance[i, na_idx] <- if (is.na(med_val)) 0 else med_val
    }
  }
}

if (any(abundance <= 0, na.rm = TRUE)) {
  stop(
    "检测到 0 或负值。请先确认零值的含义及处理方法；",
    "本流程不自动添加伪计数。"
  )
}

# 去除在 12 个样本中没有变化的代谢物
feature_sd <- apply(abundance, 1, stats::sd, na.rm = TRUE)
keep_rows <- !is.na(feature_sd) & (feature_sd > 0)
abundance <- abundance[keep_rows, , drop = FALSE]

cat("用于 PCA 的代谢物数量：", nrow(abundance), "\n")
cat("丰度矩阵维度（代谢物 × 样本）：", nrow(abundance), "×", ncol(abundance), "\n")

# 5. Normalization by Sum（总峰面积归一化 × 1000）
sample_totals <- colSums(abundance, na.rm = TRUE)
cat("各样本总峰面积：\n")
print(data.frame(Sample = names(sample_totals), Total_intensity = sample_totals, row.names = NULL))

relative_abundance <- sweep(abundance, 2, sample_totals, "/") * 1000
cat("归一化后各样本总和（应约等于 1000）：\n")
print(data.frame(Sample = colnames(relative_abundance), Normalized_sum = colSums(relative_abundance), row.names = NULL))

# 6. Pareto scaling
# PCA 输入格式：行 = 样本，列 = 代谢物
X <- t(relative_abundance)

# 均值中心化
X_centered <- scale(X, center = TRUE, scale = FALSE)

# 除以标准差的平方根
sd_vec <- apply(X, 2, stats::sd, na.rm = TRUE)
valid_features <- !is.na(sd_vec) & (sd_vec > 0)

X_pareto <- sweep(X_centered[, valid_features, drop = FALSE], 2, sqrt(sd_vec[valid_features]), "/")
cat("Pareto scaling 后矩阵维度（样本 × 代谢物）：", nrow(X_pareto), "×", ncol(X_pareto), "\n")

# 7. PCA
# 已手动完成中心化与 Pareto scaling，因此 prcomp 中关闭重复中心化与缩放
pca_res <- prcomp(X_pareto, center = FALSE, scale. = FALSE)
explained <- (pca_res$sdev^2 / sum(pca_res$sdev^2)) * 100

cat(sprintf("PC1 explained variance: %.2f%%\n", explained[1]))
cat(sprintf("PC2 explained variance: %.2f%%\n", explained[2]))
cat(sprintf("PC1 + PC2: %.2f%%\n", sum(explained[1:2])))

score_df <- tibble(
  Sample = sample_order,
  Group  = factor(unname(group_map[sample_order]), levels = c("PBS", "K. pneumoniae")),
  PC1    = pca_res$x[, 1],
  PC2    = pca_res$x[, 2]
)

cat("PCA 得分范围：\n")
print(score_df %>% summarise(across(c(PC1, PC2), list(min = min, max = max))))
print(score_df)

# 8. 绘制 PCA 图（横轴镜像 + 沿 X 轴旋转 180°/上下翻转 + 等粗四周边框 + 无样本标注 + 图例不含样本数）
flip_x              <- TRUE   # TRUE: 横轴镜像 / 左右翻转（PC1 取反）
rotate_180_around_x <- FALSE  # TRUE: 沿 X 轴旋转 180° / 上下翻转（PC2 取反）；FALSE: 不上下翻转
draw_ellipse        <- TRUE   # TRUE: 绘制 95% 置信椭圆（每组样本数 >= 3 时生效）
xlim                <- NULL   # 默认 NULL 自适应；需要固定时可设为如 c(-40, 20)
ylim                <- NULL   # 默认 NULL 自适应；需要固定时可设为如 c(-20, 20)
pad_ratio           <- 0.14   # 自适应范围时的边距比例
border_lw           <- 0.8    # 四周边框统一线宽
out_png             <- "PCA_PBS_vs_Kp_POS_R.png"
out_pdf             <- "PCA_PBS_vs_Kp_POS_R.pdf"

plot_df <- score_df
if (isTRUE(flip_x)) {
  plot_df$PC1 <- -plot_df$PC1
}
if (isTRUE(rotate_180_around_x)) {
  plot_df$PC2 <- -plot_df$PC2
}

cat("变换后得分范围：\n")
print(plot_df %>% summarise(across(c(PC1, PC2), list(min = min, max = max))))

palette_vec <- c(
  "PBS" = "#1f78b4",
  "K. pneumoniae" = "#B22222"
)

# 图例仅显示分组名称（K. pneumoniae 使用斜体，不附加样本数）
legend_labels <- list(
  "PBS" = "PBS",
  "K. pneumoniae" = expression(italic("K. pneumoniae"))
)

# 计算置信椭圆边界，保证自适应坐标轴不会裁切椭圆
calc_ellipse_df <- function(df_in, level = 0.95, n_pts = 100) {
  out_list <- list()
  angles <- seq(0, 2 * pi, length.out = n_pts)
  for (grp in levels(df_in$Group)) {
    sub <- df_in[df_in$Group == grp, , drop = FALSE]
    if (nrow(sub) >= 3) {
      cov_mat <- stats::cov(sub[, c("PC1", "PC2")])
      center_vec <- colMeans(sub[, c("PC1", "PC2")])
      radius <- sqrt(stats::qchisq(level, df = 2))
      eig <- eigen(cov_mat)
      radii <- radius * sqrt(pmax(eig$values, 0))
      circle <- cbind(radii[1] * cos(angles), radii[2] * sin(angles))
      pts <- t(t(circle %*% t(eig$vectors)) + center_vec)
      out_list[[grp]] <- tibble(
        Group = factor(grp, levels = levels(df_in$Group)),
        PC1 = pts[, 1],
        PC2 = pts[, 2]
      )
    }
  }
  bind_rows(out_list)
}

ellipse_df <- if (isTRUE(draw_ellipse)) calc_ellipse_df(plot_df, level = 0.95) else tibble()

x_candidates <- c(plot_df$PC1, if (nrow(ellipse_df) > 0) ellipse_df$PC1 else numeric(0))
y_candidates <- c(plot_df$PC2, if (nrow(ellipse_df) > 0) ellipse_df$PC2 else numeric(0))

if (is.null(xlim)) {
  span_x <- max(diff(range(x_candidates)), 1e-6)
  xlim <- c(min(x_candidates) - span_x * pad_ratio, max(x_candidates) + span_x * pad_ratio)
}
if (is.null(ylim)) {
  span_y <- max(diff(range(y_candidates)), 1e-6)
  ylim <- c(min(y_candidates) - span_y * pad_ratio, max(y_candidates) + span_y * pad_ratio)
}

p <- ggplot(plot_df, aes(x = PC1, y = PC2, color = Group, fill = Group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray60", linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60", linewidth = 0.45)

if (isTRUE(draw_ellipse) && nrow(ellipse_df) > 0) {
  p <- p + geom_polygon(
    data = ellipse_df,
    aes(x = PC1, y = PC2, fill = Group, color = Group),
    alpha = 0.12,
    linewidth = 0.6,
    show.legend = FALSE
  )
}

p <- p +
  geom_point(
    shape = 21,
    size = 3.6,
    stroke = 0.55,
    color = "#222222",
    alpha = 0.9
  ) +
  scale_color_manual(
    values = palette_vec,
    breaks = c("PBS", "K. pneumoniae"),
    labels = legend_labels,
    name = NULL
  ) +
  scale_fill_manual(
    values = palette_vec,
    breaks = c("PBS", "K. pneumoniae"),
    labels = legend_labels,
    name = NULL
  ) +
  coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(
    x = sprintf("PC1 (%.1f%%)", explained[1]),
    y = sprintf("PC2 (%.1f%%)", explained[2])
  ) +
  theme_bw(base_size = 12, base_family = "sans") +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = border_lw),
    axis.title = element_text(size = 13, color = "#222222"),
    axis.text = element_text(size = 11, color = "#222222"),
    axis.ticks = element_line(linewidth = border_lw, color = "#222222"),
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 10.5, color = "#222222"),
    plot.margin = margin(8, 10, 8, 8)
  )

print(p)

# 导出高分辨率 PNG 与矢量 PDF
ggsave(
  filename = out_png,
  plot = p,
  width = 7.2,
  height = 6.0,
  units = "in",
  dpi = 600
)

ggsave(
  filename = out_pdf,
  plot = p,
  width = 7.2,
  height = 6.0,
  units = "in",
  device = cairo_pdf
)
