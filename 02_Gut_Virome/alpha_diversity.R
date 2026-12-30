

group_colors <- c(
  "PBS" = "#1f78b4",
  "K. pneumoniae" = "#B22222",
  "Vehicle" = "#90cbfb",
  "FVT" = "#b175f0"
)


rm(list = ls())

# ============================================================
# 1. 加载R包
# ============================================================
library(dplyr)
library(ggplot2)
library(scales)
library(coin)

# ============================================================
# 2. 读取Txt文件
# ============================================================
# 请将此处替换为你的实际txt文件名
input_file <- "alpha_diversity_simpson.txt" 

df <- read.delim(input_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 检查原始数据
print(head(df))

# ============================================================
# 3. 筛选 Species 水平并重命名分组
# ============================================================
plot_data <- df %>%
  filter(Basedprofile == "Species") %>%
  mutate(
    Group = case_when(
      Group == "C" ~ "Vehicle",
      Group == "D" ~ "FVT",
      TRUE ~ Group
    ),
    Group = factor(Group, levels = c("Vehicle", "FVT"))
  ) %>%
  rename(Simpson = Index) # 统一列名为 Simpson 方便后续调用

# 检查是否存在未匹配分组或缺失值
if (any(is.na(plot_data$Group)) || nrow(plot_data) == 0) {
  stop("数据筛选或分组匹配异常，请检查 Basedprofile 和 Group 列！")
}

# 检查样本数量及数据分布
print(table(plot_data$Group))
print(summary(plot_data$Simpson))

# ============================================================
# 4. 统计检验（正态性检查 + 精确秩和检验）
# ============================================================
cat("\n--- 正态性检验 (Shapiro-Wilk) 仅供参考 ---\n")
print(by(plot_data$Simpson, plot_data$Group, shapiro.test))

# 微生物组Alpha多样性推荐：精确 Wilcoxon 秩和检验
test_result <- coin::wilcox_test(
  Simpson ~ Group,
  data = plot_data,
  alternative = "two.sided",
  distribution = "exact"
)

cat("\n--- 精确秩和检验结果 (PBS vs K. pneumoniae) ---\n")
print(test_result)

p_value <- as.numeric(coin::pvalue(test_result))
p_label <- ifelse(
  p_value < 0.001,
  "P < 0.001",
  paste0("P = ", formatC(p_value, format = "f", digits = 3))
)

# ============================================================
# 5. 设置颜色与动态坐标轴参数
# ============================================================
group_colors <- c(
  "Vehicle" = "#90cbfb",
  "FVT" = "#b175f0"
)

# 动态计算 Y 轴范围和显著性括号位置（适配 0.22 - 0.73 区间）
y_min <- min(plot_data$Simpson)
y_max <- max(plot_data$Simpson)
y_span <- y_max - y_min

plot_y_min <- max(0, floor((y_min - 0.12 * y_span) * 10) / 10)
plot_y_max <- min(1, ceiling((y_max + 0.25 * y_span) * 10) / 10)

bracket_y <- y_max + 0.08 * y_span
tick_len  <- 0.025 * y_span
text_y    <- bracket_y + 0.04 * y_span

# ============================================================
# 6. 绘制箱线图 + 散点图
# ============================================================
p_final <- ggplot(
  plot_data,
  aes(
    x = Group,
    y = Simpson,
    fill = Group
  )
) +
  # 箱线图
  geom_boxplot(
    width = 0.50,
    linewidth = 0.7,
    color = "black",
    outlier.shape = NA,
    alpha = 0.85
  ) +
  # 样本散点（固定随机种子保证每次出图散点位置一致）
  geom_jitter(
    aes(color = Group),
    width = 0.12,
    size = 2.8,
    alpha = 0.9,
    seed = 123
  ) +
  # 动态Y轴刻度
  scale_y_continuous(
    limits = c(plot_y_min, plot_y_max),
    breaks = scales::pretty_breaks(n = 5),
    labels = scales::number_format(accuracy = 0.01),
    expand = expansion(mult = c(0, 0))
  ) +
  # P值及显著性括号
  annotate(
    "segment",
    x = 1, xend = 2,
    y = bracket_y, yend = bracket_y,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = bracket_y - tick_len, yend = bracket_y,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 2, xend = 2,
    y = bracket_y - tick_len, yend = bracket_y,
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = 1.5,
    y = text_y,
    label = p_label,
    size = 4,
    family = "Arial",
    fontface = "bold"
  ) +
  # 颜色映射
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  # 标签
  labs(
    title = "Species Simpson Diversity (PBS vs K. pneumoniae)",
    x = NULL,
    y = "Simpson index"
  ) +
  # 主题设置
  theme_classic(
    base_size = 13,
    base_family = "Arial"
  ) +
  theme(
    plot.title = element_text(
      size = 13,
      face = "bold",
      color = "black",
      hjust = 0.5
    ),
    axis.text.x = element_text(
      size = 11,
      face = "bold",
      color = "black"
    ),
    axis.text.y = element_text(
      size = 11,
      face = "bold",
      color = "black"
    ),
    axis.title.y = element_text(
      size = 13,
      face = "bold",
      color = "black"
    ),
    axis.line = element_line(
      linewidth = 0.7,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    legend.position = "none"
  )

print(p_final)

# ============================================================
# 7. 导出图片
# ============================================================
ggsave(
  "Species_Simpson_Alpha_Diversity_Vehicle_FVT.pdf",
  p_final,
  width = 4.8,
  height = 5,
  device = cairo_pdf
)
