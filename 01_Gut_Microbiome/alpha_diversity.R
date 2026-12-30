
rm(list = ls())

# ============================================================
# 1. 加载R包
# ============================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)

# ============================================================
# 2. 读取Excel文件
# ============================================================

input_file <- "alpha_diversity_index.xlsx"

df <- read_excel(input_file, sheet = 1)

# 检查数据
print(df)

# ============================================================
# 3. 设置样本分组信息
# ============================================================

group_info <- data.frame(
  sample = c(
    "A23", "A25", "A27", "A28", "A30", "A33",
    "A34", "A38", "A47", "A48", "A49", "A50",
    "B23", "B25", "B27", "B28", "B30", "B33",
    "B34", "B38", "B47", "B48", "B49", "B50"
  ),
  
  Group = c(
    "FVT", "PBS", "PBS", "PBS", "PBS", "FVT",
    "PBS", "PBS", "FVT", "FVT", "FVT", "FVT",
    "K. pneumoniae", "Vehicle", "K. pneumoniae",
    "Vehicle", "Vehicle", "Vehicle",
    "K. pneumoniae", "K. pneumoniae",
    "K. pneumoniae", "K. pneumoniae",
    "Vehicle", "Vehicle"
  )
)

# ============================================================
# 4. 合并数据
# ============================================================

plot_data <- df %>%
  mutate(sample = as.character(sample)) %>%
  left_join(group_info, by = "sample")

# 检查是否存在未分组的样本
if (any(is.na(plot_data$Group))) {
  stop("存在未匹配分组的样本，请检查sample名称！")
}

# 检查样本数量
print(table(plot_data$Group))

# 检查Simpson数据
summary(plot_data$Simpson)

# ============================================================
# 5. 设置颜色
# ============================================================

group_colors <- c(
  "PBS" = "#1f78b4",
  "K. pneumoniae" = "#B22222",
  "Vehicle" = "#90cbfb",
  "FVT" = "#b175f0"
)

# ============================================================
# 6. 定义绘图函数
# ============================================================

plot_simpson <- function(data, group1, group2, panel_title) {
  
  sub_data <- data %>%
    filter(Group %in% c(group1, group2)) %>%
    mutate(
      Group = factor(Group, levels = c(group1, group2))
    )
  
  test_result <- coin::wilcox_test(
    Simpson ~ Group,
    data = sub_data,
    alternative = "two.sided",
    distribution = "exact"
  )
  
  p_value <- as.numeric(
    coin::pvalue(test_result)
  )
  
  # P值显示格式
  p_label <- ifelse(
    p_value < 0.001,
    "P < 0.001",
    paste0("P = ", formatC(p_value, format = "f", digits = 3))
  )
  
  # 设置统计标注位置
  y_range <- diff(range(sub_data$Simpson))
  
  if (y_range == 0) y_range <- 0.01
  
  y_max <- max(sub_data$Simpson)
  
  bracket_y <- 0.985
  
  # 绘图
  p <- ggplot(
    sub_data,
    aes(
      x = Group,
      y = Simpson,
      fill = Group
    )
  ) +
    
    # 箱线图
    geom_boxplot(
      width = 0.55,
      linewidth = 0.7,
      color = "black",
      outlier.shape = NA,
      alpha = 0.85
    ) +
    
    # 样本散点
    geom_jitter(
      aes(color = Group),
      width = 0.12,
      size = 2,
      alpha = 0.9
    ) +
    
    scale_y_continuous(
      limits = c(0.90, 1.00),
      breaks = seq(0.90, 1.00, by = 0.02),
      labels = scales::number_format(accuracy = 0.01),
      expand = expansion(mult = c(0, 0))
    ) +
    
    # ============================================================
  # P值及显著性括号
  # ============================================================
  
  annotate(
    "segment",
    x = 1,
    xend = 2,
    y = 0.985,
    yend = 0.985,
    linewidth = 0.6
  ) +
    
    annotate(
      "segment",
      x = 1,
      xend = 1,
      y = 0.980,
      yend = 0.985,
      linewidth = 0.6
    ) +
    
    annotate(
      "segment",
      x = 2,
      xend = 2,
      y = 0.980,
      yend = 0.985,
      linewidth = 0.6
    ) +
    
    annotate(
      "text",
      x = 1.5,
      y = 0.990,
      label = p_label,
      size = 2,
      family = "Arial",
      fontface = "bold"
    ) +
    
    # 颜色
    scale_fill_manual(
      values = group_colors
    ) +
    
    scale_color_manual(
      values = group_colors
    ) +
    
    
    labs(
      title = panel_title,
      x = NULL,
      y = "Simpson index"
    ) +
    
    theme_classic(
      base_size = 13,
      base_family = "Arial"
    ) +
    
    theme(
      
      # 标题
      plot.title = element_text(
        size = 14,
        face = "bold",
        color = "black",
        hjust = 0
      ),
      
      # X轴
      axis.text.x = element_text(
        size = 11,
        face = "bold",
        color = "black"
      ),
      
      # Y轴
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
      
      # 坐标轴线
      axis.line = element_line(
        linewidth = 0.7,
        color = "black"
      ),
      
      axis.ticks = element_line(
        linewidth = 0.6,
        color = "black"
      ),
      
      # 不显示图例
      legend.position = "none"
    )
  
  return(list(
    plot = p,
    p_value = p_value,
    test = test_result
  ))
}

# ============================================================
# 7. 分别绘制两组比较
# ============================================================

# PBS vs K. pneumoniae
result1 <- plot_simpson(
  plot_data,
  group1 = "PBS",
  group2 = "K. pneumoniae",
  panel_title = "PBS vs K. pneumoniae"
)

# Vehicle vs FVT
result2 <- plot_simpson(
  plot_data,
  group1 = "Vehicle",
  group2 = "FVT",
  panel_title = "Vehicle vs FVT"
)

# ============================================================
# 8. 查看统计结果
# ============================================================

cat("\nPBS vs K. pneumoniae:\n")
print(result1$test)

cat("\nVehicle vs FVT:\n")
print(result2$test)

# ============================================================
# 9. 合并两张图
# ============================================================

p_final <- result1$plot +
  result2$plot +
  
  plot_layout(
    ncol = 2
  )

print(p_final)

# ============================================================
# 10. 导出图片
# ============================================================

# PDF
ggsave(
  "Simpson_Alpha_Diversity_5_5.pdf",
  p_final,
  width = 5,
  height = 5,
  device = cairo_pdf
)

