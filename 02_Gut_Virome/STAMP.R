rm(list = ls())
# 加载必要的包（如未安装请先运行 install.packages(c("tidyverse", "patchwork"))）
library(tidyverse)
library(patchwork)

# ==========================================
# 1. 读取数据与预处理
# ==========================================
# 读取丰度表
raw_data <- read.delim("D-C.spf", sep = "\t", check.names = FALSE)

# 读取分组文件
meta <- read.delim("Grouping.txt", sep = "\t", header = FALSE, col.names = c("Sample", "Group"))
# 去除可能存在的表头或空白行
meta <- meta %>%
  filter(!Sample %in% c("Sample", "sample", "ID", ""), !is.na(Group), Group != "")

# 设置当前要对比的两个分组（第1组作为基准/左侧蓝色，第2组作为对比/右侧橙色）
target_groups <- c("vehicle", "FVT")
grp1 <- target_groups[1]
grp2 <- target_groups[2]

meta_sub <- meta %>% filter(Group %in% target_groups)

# 提取物种列 (Level_7) 和当前分组在丰度表中存在的样本列
sample_cols <- intersect(colnames(raw_data), meta_sub$Sample)
if (length(sample_cols) == 0) {
  stop("丰度表列名与 Grouping.txt 中的样本名没有任何交集，请检查样本 ID 是否一致！")
}

# 同步过滤 meta_sub，确保只保留丰度表中实际存在的样本
meta_sub <- meta_sub %>% filter(Sample %in% sample_cols)
grp1_samples <- meta_sub$Sample[meta_sub$Group == grp1]
grp2_samples <- meta_sub$Sample[meta_sub$Group == grp2]

if (length(grp1_samples) < 2 || length(grp2_samples) < 2) {
  warning(paste0("某一组样本数少于 2 个 (", grp1, ": ", length(grp1_samples),
                 ", ", grp2, ": ", length(grp2_samples), ")，t 检验可能无法正常计算。"))
}

df <- raw_data %>%
  select(Species = Level_7, all_of(sample_cols))

# 清理物种名称（去掉 "s_" 前缀，把下划线替换为空格）
df$Species <- df$Species %>%
  gsub("^s_", "", .) %>%
  gsub("_", " ", .)

# 按物种合并相同名称的行
df_agg <- df %>%
  group_by(Species) %>%
  summarise(across(everything(), ~ sum(as.numeric(.x), na.rm = TRUE)), .groups = "drop")

# 计算每个样本的相对丰度（百分比 %），并处理总丰度为 0 的边界情况
df_rel <- df_agg
col_sums <- colSums(df_rel[, -1, drop = FALSE])
for (j in seq_along(col_sums)) {
  if (col_sums[j] > 0) {
    df_rel[, j + 1] <- (df_rel[, j + 1] / col_sums[j]) * 100
  } else {
    df_rel[, j + 1] <- 0
  }
}

# 过滤掉在所有选定样本中丰度全为 0 的物种
df_rel <- df_rel[rowSums(df_rel[, -1, drop = FALSE]) > 0, , drop = FALSE]

# ==========================================
# 2. 统计学检验 (Welch's t-test)
# ==========================================
stat_res <- lapply(seq_len(nrow(df_rel)), function(i) {
  sp <- df_rel$Species[i]
  x <- as.numeric(df_rel[i, grp2_samples])  # 对比组 (grp2)
  y <- as.numeric(df_rel[i, grp1_samples])  # 基准组 (grp1)
  
  # 若两组数据均无变异（例如全相同），t.test 会报错，做安全保护
  if (sd(x, na.rm = TRUE) == 0 && sd(y, na.rm = TRUE) == 0) {
    p_val <- 1
    ci_low <- mean(x) - mean(y)
    ci_high <- mean(x) - mean(y)
  } else {
    t_res <- t.test(x, y, var.equal = FALSE)
    p_val <- t_res$p.value
    ci_low <- t_res$conf.int[1]
    ci_high <- t_res$conf.int[2]
  }
  
  data.frame(
    Species = sp,
    mean_grp1 = mean(y, na.rm = TRUE),
    mean_grp2 = mean(x, na.rm = TRUE),
    diff = mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE),
    ci_low = ci_low,
    ci_high = ci_high,
    p_val = p_val,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

# 多重检验校正 (BH / FDR)
stat_res$p_adj <- p.adjust(stat_res$p_val, method = "BH")

# 筛选展示的物种数量（不超过实际有丰度的物种总数）
n_show <- min(3, nrow(stat_res))
plot_data <- stat_res %>%
  arrange(p_val) %>%
  slice(seq_len(n_show)) %>%
  mutate(Species = factor(Species, levels = rev(Species)))

# 添加奇偶行背景条带标记
plot_data$row_id <- as.numeric(plot_data$Species)
plot_data$stripe <- ifelse(plot_data$row_id %% 2 == 1, "grey", "white")

# ==========================================
# 3. 绘制左图：平均相对丰度柱状图 (Mean proportion %)
# ==========================================
bar_data <- plot_data %>%
  select(Species, row_id, stripe, all_of(setNames(c("mean_grp1", "mean_grp2"), target_groups))) %>%
  pivot_longer(cols = all_of(target_groups), names_to = "Group", values_to = "Mean") %>%
  mutate(Group = factor(Group, levels = target_groups))

max_mean <- max(bar_data$Mean, na.rm = TRUE)
max_mean <- ifelse(max_mean == 0, 1, ceiling(max_mean * 10) / 10)

grp_colors <- setNames(c("#90cbfb", "#b175f0"), target_groups)

p_left <- ggplot(bar_data, aes(y = Species, x = Mean, fill = Group)) +
  geom_rect(
    data = plot_data,
    aes(ymin = row_id - 0.5, ymax = row_id + 0.5, xmin = -Inf, xmax = Inf, fill = NULL),
    fill = ifelse(plot_data$stripe == "grey", "#E8E8E8", "white"),
    inherit.aes = FALSE
  ) +
  geom_col(position = position_dodge(width = 0.6), width = 0.5, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = grp_colors) +
  scale_x_continuous(limits = c(0, max_mean), breaks = c(0, max_mean), expand = c(0, 0)) +
  labs(x = "Mean proportion (%)", y = NULL, fill = NULL) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    legend.justification = "left",
    legend.text = element_text(size = 11),
    legend.key.size = unit(0.4, "cm"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(face = "italic", color = "black", size = 11),
    axis.text.x = element_text(color = "black", size = 10),
    axis.title.x = element_text(size = 11, margin = margin(t = 8)),
    plot.margin = margin(t = 10, r = 15, b = 10, l = 10)
  )

# ==========================================
# 4. 绘制右图：95% 置信区间误差棒图 & P值
# ==========================================
# diff > 0 表示 grp2（橙色）更高，diff < 0 表示 grp1（蓝色）更高
plot_data$point_color <- ifelse(plot_data$diff >= 0, grp_colors[grp2], grp_colors[grp1])

# 自动计算右图 X 轴范围，保证包含 0 和所有置信区间
ci_min <- min(plot_data$ci_low, 0, na.rm = TRUE)
ci_max <- max(plot_data$ci_high, 0, na.rm = TRUE)
span <- max(abs(ci_min), abs(ci_max), 1)
step_size <- ifelse(span <= 5, 2, ifelse(span <= 20, 5, 20))
x_lim_min <- floor(ci_min / step_size) * step_size
x_lim_max <- ceiling(ci_max / step_size) * step_size

# 若需改回 BH 校正后的 P 值，把下面的 plot_data$p_val 改为 plot_data$p_adj
p_right <- ggplot(plot_data, aes(y = Species, x = diff)) +
  geom_rect(
    aes(ymin = row_id - 0.5, ymax = row_id + 0.5, xmin = -Inf, xmax = Inf),
    fill = ifelse(plot_data$stripe == "grey", "#E8E8E8", "white"),
    inherit.aes = FALSE
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.25, color = "black", linewidth = 0.6) +
  geom_point(aes(fill = point_color), shape = 21, size = 3.5, color = "black", stroke = 0.6) +
  scale_fill_identity() +
  scale_x_continuous(limits = c(x_lim_min, x_lim_max), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_discrete(position = "right", labels = sprintf("%.3f", rev(plot_data$p_val))) +
  labs(
    title = "95% confidence intervals",
    x = "Difference in mean proportions (%)",
    y = "p-value  (corrected)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y.right = element_text(color = "black", size = 11, margin = margin(l = 8)),
    axis.title.y.right = element_text(color = "black", size = 11, angle = 90, margin = margin(l = 10)),
    axis.text.x = element_text(color = "black", size = 10),
    axis.title.x = element_text(size = 11, margin = margin(t = 8)),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
  )

# ==========================================
# 5. 拼图并导出
# ==========================================
final_plot <- p_left + p_right + plot_layout(widths = c(1, 1.8))
print(final_plot)

out_prefix <- paste0("STAMP_", grp1, "_vs_", grp2)
ggsave(paste0(out_prefix, ".pdf"), final_plot, width = 9.5, height = 3.2)
ggsave(paste0(out_prefix, ".png"), final_plot, width = 9.5, height = 3.2, dpi = 300)
