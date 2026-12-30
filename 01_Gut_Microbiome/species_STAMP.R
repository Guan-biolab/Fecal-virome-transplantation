rm(list = ls())

# ============================================================
# 1. 加载 R 包
# ============================================================
library(tidyverse)
library(patchwork)

# ============================================================
# 2. 参数与自定义分组颜色设置
# ============================================================
# 替换为你的实际 CSV 文件路径
input_file <- "species_STAMP_Vehicle_FVT.csv"

# 筛选阈值（默认 Pvalue < 0.05）
p_cutoff <- 0.05

# 在这里自由指定 D 组与 C 组的显示名称与颜色
group_d_label <- "Group_D"
group_c_label <- "Group_C"

group_colors <- c(
  "Group_D" = "#b175f0",  # 对应 D_MeanRel(%) 的颜色（可单独修改）
  "Group_C" = "#90cbfb"   # 对应 C_MeanRel(%) 的颜色（可单独修改）
)

# ============================================================
# 3. 从文件读取并整理数据
# ============================================================
df <- read_csv(input_file, show_col_types = FALSE)

sig_df <- df %>%
  filter(Pvalue < p_cutoff) %>%
  arrange(Pvalue, desc(abs(`Difference between means`))) %>%
  mutate(
    # 清理物种名并折行长名称
    species_clean = species %>%
      str_remove_all("^\\[|\\]$") %>%
      str_replace_all("_", " ") %>%
      str_replace("^uncultured Desulfovibrionaceae$", "uncultured\nDesulfovibrionaceae") %>%
      str_replace("^Candidatus Gastranaerophilales$", "Candidatus\nGastranaerophilales"),
    # 正差值归入 D 组颜色，负差值归入 C 组颜色
    dominant_group = factor(
      ifelse(`Difference between means` >= 0, group_d_label, group_c_label),
      levels = c(group_d_label, group_c_label)
    ),
    p_label = signif(Pvalue, 3),
    y_id = rev(row_number())
  )

stopifnot(nrow(sig_df) > 0)

# 交替浅灰背景条带（偶数行添加灰色底纹）
stripe_df <- sig_df %>%
  filter(row_number() %% 2 == 0) %>%
  mutate(ymin = y_id - 0.5, ymax = y_id + 0.5)

# 转换为平均相对丰度长表（D 在上、C 在下）
bar_long <- sig_df %>%
  select(y_id, species_clean, `D_MeanRel(%)`, `C_MeanRel(%)`) %>%
  pivot_longer(
    cols = c(`D_MeanRel(%)`, `C_MeanRel(%)`),
    names_to = "raw_group",
    values_to = "mean_rel"
  ) %>%
  mutate(
    group_label = ifelse(raw_group == "D_MeanRel(%)", group_d_label, group_c_label),
    group_label = factor(group_label, levels = c(group_d_label, group_c_label)),
    ymin = ifelse(group_label == group_d_label, y_id, y_id - 0.34),
    ymax = ifelse(group_label == group_d_label, y_id + 0.34, y_id)
  )

y_breaks <- sig_df$y_id
y_labels <- sig_df$species_clean
names(y_labels) <- y_breaks

# 动态计算左右栏 X 轴上限与下限，防止不同组对比时被截断
left_max <- max(bar_long$mean_rel, na.rm = TRUE) * 1.15
left_max <- max(left_max, 0.3)

ci_low_min <- min(sig_df$`95% lowerCI`, na.rm = TRUE)
ci_high_max <- max(sig_df$`95% upperCI`, na.rm = TRUE)
mid_min <- min(ci_low_min * 1.15, -0.3)
mid_max <- max(ci_high_max * 1.15, 0.15)

# ============================================================
# 4. 绘制三栏图形（左：平均相对丰度柱状图；中：差异均值与 95% CI；右：P 值）
# ============================================================
p_left <- ggplot() +
  geom_rect(
    data = stripe_df,
    aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
    fill = "grey92", color = NA
  ) +
  geom_rect(
    data = bar_long,
    aes(xmin = 0, xmax = mean_rel, ymin = ymin, ymax = ymax, fill = group_label),
    color = "black", linewidth = 0.45
  ) +
  scale_fill_manual(values = group_colors, drop = FALSE) +
  scale_y_continuous(
    breaks = y_breaks,
    labels = y_labels,
    expand = c(0.02, 0.02)
  ) +
  scale_x_continuous(
    limits = c(0, left_max),
    n.breaks = 5,
    expand = c(0.01, 0.01)
  ) +
  labs(x = "Mean proportion(%)", y = NULL, fill = NULL) +
  theme_classic(base_size = 12) +
  theme(
    axis.line.y = element_line(color = "black", linewidth = 0.7),
    axis.line.x = element_line(color = "black", linewidth = 0.7),
    axis.ticks.y = element_line(color = "black", linewidth = 0.7),
    axis.ticks.x = element_line(color = "black", linewidth = 0.7),
    axis.text.y = element_text(face = "bold.italic", size = 11.5, color = "black", lineheight = 0.95),
    axis.text.x = element_text(face = "bold", size = 10, color = "black"),
    axis.title.x = element_text(face = "bold", size = 11.5, color = "black", margin = margin(t = 6)),
    legend.position = "none",
    plot.margin = margin(t = 5, r = 6, b = 5, l = 5)
  )

p_mid <- ggplot(sig_df, aes(y = y_id)) +
  geom_rect(
    data = stripe_df,
    aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
    fill = "grey92", color = NA,
    inherit.aes = FALSE
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.7) +
  geom_errorbarh(
    aes(xmin = `95% lowerCI`, xmax = `95% upperCI`, color = dominant_group),
    height = 0.28, linewidth = 0.75
  ) +
  geom_point(
    aes(x = `Difference between means`, color = dominant_group),
    size = 3.2
  ) +
  scale_color_manual(values = group_colors, drop = FALSE) +
  scale_y_continuous(limits = range(y_breaks) + c(-0.5, 0.5), expand = c(0.02, 0.02)) +
  scale_x_continuous(
    limits = c(mid_min, mid_max),
    n.breaks = 5,
    expand = c(0.01, 0.01)
  ) +
  labs(x = "Difference in mean proportions (%)", y = NULL, color = NULL) +
  theme_classic(base_size = 12) +
  theme(
    axis.line.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.x = element_line(color = "black", linewidth = 0.7),
    axis.ticks.x = element_line(color = "black", linewidth = 0.7),
    axis.text.x = element_text(face = "bold", size = 10, color = "black"),
    axis.title.x = element_text(face = "bold", size = 11.5, color = "black", margin = margin(t = 6)),
    legend.position = "none",
    plot.margin = margin(t = 5, r = 4, b = 5, l = 4)
  )

p_right <- ggplot(sig_df, aes(y = y_id)) +
  geom_text(
    aes(x = 0, label = p_label),
    hjust = 0, size = 3.8, color = "black"
  ) +
  scale_y_continuous(limits = range(y_breaks) + c(-0.5, 0.5), expand = c(0.02, 0.02)) +
  scale_x_continuous(limits = c(0, 1.2), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  annotate(
    "text", x = 1.12, y = mean(range(y_breaks)),
    label = "P-value (corrected)", angle = 90, size = 4.2, fontface = "bold", color = "black"
  ) +
  theme_void() +
  theme(plot.margin = margin(t = 5, r = 8, b = 5, l = 2))

p_final <- p_left + p_mid + p_right + plot_layout(widths = c(1.05, 1.45, 0.55))

print(p_final)

# ============================================================
# 5. 导出高清图片
# ============================================================
ggsave("STAMP_diff_abundance_Vehicle_FVT.pdf", p_final, width = 8.5, height = 6.5, device = cairo_pdf)
ggsave("STAMP_diff_abundance_Vehicle_FVT.png", p_final, width = 8.5, height = 6.5,dpi = 300, bg = "white")
