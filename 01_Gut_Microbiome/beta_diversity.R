###################################################################################################################################################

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
library(coin)

# ============================================================
# 2. 读取Excel文件
# ============================================================

input_file <- "weighted_unifrac_dm.xlsx"

df <- read_excel(
  input_file,
  sheet = 1
)

# 转换为data.frame
df <- as.data.frame(df)

# 第一列作为样本名称
rownames(df) <- as.character(df[[1]])

# 删除第一列，提取距离矩阵
dist_mat <- as.matrix(
  df[, -1, drop = FALSE]
)

# 转换为数值型矩阵
storage.mode(dist_mat) <- "numeric"

# ============================================================
# 3. 检查距离矩阵
# ============================================================

print(dim(dist_mat))

print(rownames(dist_mat))

print(colnames(dist_mat))

# 检查是否为对称矩阵
if (!isTRUE(all.equal(
  dist_mat,
  t(dist_mat),
  tolerance = 1e-6
))) {
  stop("距离矩阵不是对称矩阵，请检查数据！")
}

# 检查对角线
if (any(abs(diag(dist_mat)) > 1e-8)) {
  stop("距离矩阵对角线不为0，请检查数据！")
}

# ============================================================
# 4. 设置样本分组信息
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
# 5. 检查样本名称是否匹配
# ============================================================

if (!all(group_info$sample %in% rownames(dist_mat))) {
  stop("部分样本在距离矩阵行名中不存在！")
}

if (!all(group_info$sample %in% colnames(dist_mat))) {
  stop("部分样本在距离矩阵列名中不存在！")
}

# 检查样本数量
print(table(group_info$Group))

# ============================================================
# 6. 提取组内两两距离
# ============================================================

get_within_distance <- function(samples, group_name) {
  
  # 提取对应组内距离矩阵
  sub_mat <- dist_mat[
    samples,
    samples,
    drop = FALSE
  ]
  
  # 只提取上三角，避免重复计算
  idx <- which(
    upper.tri(sub_mat),
    arr.ind = TRUE
  )
  
  data.frame(
    
    Sample1 = rownames(sub_mat)[idx[, 1]],
    
    Sample2 = colnames(sub_mat)[idx[, 2]],
    
    Distance = sub_mat[idx],
    
    Group = group_name
  )
}

# ============================================================
# 7. 设置颜色
# ============================================================

group_colors <- c(
  
  "PBS" = "#1f78b4",
  
  "K. pneumoniae" = "#B22222",
  
  "Vehicle" = "#90cbfb",
  
  "FVT" = "#b175f0"
)

# ============================================================
# 8. 定义绘图函数
# ============================================================

plot_weighted_unifrac <- function(
    data,
    group1,
    group2,
    panel_title
) {
  
  # ----------------------------------------------------------
  # 提取两个组的样本
  # ----------------------------------------------------------
  
  samples1 <- group_info %>%
    filter(Group == group1) %>%
    pull(sample)
  
  samples2 <- group_info %>%
    filter(Group == group2) %>%
    pull(sample)
  
  # ----------------------------------------------------------
  # 提取组内两两距离
  # ----------------------------------------------------------
  
  data1 <- get_within_distance(
    samples1,
    group1
  )
  
  data2 <- get_within_distance(
    samples2,
    group2
  )
  
  sub_data <- bind_rows(
    data1,
    data2
  )
  
  sub_data$Group <- factor(
    sub_data$Group,
    levels = c(group1, group2)
  )
  
  # ----------------------------------------------------------
  # Wilcoxon秩和检验
  # ----------------------------------------------------------
  
  test_result <- coin::wilcox_test(
    
    Distance ~ Group,
    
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
    
    paste0(
      "P = ",
      formatC(
        p_value,
        format = "f",
        digits = 4
      )
    )
  )
  
  # ----------------------------------------------------------
  # 自动设置纵坐标及P值标注位置
  # ----------------------------------------------------------
  
  y_min <- 0
  
  y_max <- max(sub_data$Distance, na.rm = TRUE)
  
  if (y_max == 0) {
    y_max <- 0.01
  }
  
  bracket_y <- y_max * 1.18
  
  label_y <- y_max * 1.28
  
  plot_y_max <- y_max * 1.42
  
  # ----------------------------------------------------------
  # 绘图
  # ----------------------------------------------------------
  
  p <- ggplot(
    
    sub_data,
    
    aes(
      x = Group,
      y = Distance,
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
    
    # ========================================================
  # P值及显著性括号
  # ========================================================
  
  annotate(
    
    "segment",
    
    x = 1,
    
    xend = 2,
    
    y = bracket_y,
    
    yend = bracket_y,
    
    linewidth = 0.6
    
  ) +
    
    annotate(
      
      "segment",
      
      x = 1,
      
      xend = 1,
      
      y = bracket_y - y_max * 0.04,
      
      yend = bracket_y,
      
      linewidth = 0.6
      
    ) +
    
    annotate(
      
      "segment",
      
      x = 2,
      
      xend = 2,
      
      y = bracket_y - y_max * 0.04,
      
      yend = bracket_y,
      
      linewidth = 0.6
      
    ) +
    
    annotate(
      
      "text",
      
      x = 1.5,
      
      y = label_y,
      
      label = p_label,
      
      size = 4,
      
      family = "Arial",
      
      fontface = "bold"
      
    ) +
    
    # ========================================================
  # 颜色
  # ========================================================
  
  scale_fill_manual(
    
    values = group_colors
    
  ) +
    
    scale_color_manual(
      
      values = group_colors
      
    ) +
    
    # ========================================================
  # 坐标轴
  # ========================================================
  
  scale_y_continuous(
    
    limits = c(y_min, plot_y_max),
    
    breaks = pretty(
      c(y_min, y_max),
      n = 5
    ),
    
    labels = scales::number_format(
      accuracy = 0.01
    ),
    
    expand = expansion(
      mult = c(0, 0)
    )
    
  ) +
    
    labs(
      
      title = panel_title,
      
      x = NULL,
      
      y = "Weighted UniFrac distance"
      
    ) +
    
    # ========================================================
  # 主题
  # ========================================================
  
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
  
  # 返回结果
  return(
    
    list(
      
      plot = p,
      
      p_value = p_value,
      
      test = test_result,
      
      data = sub_data
      
    )
    
  )
}

# ============================================================
# 9. 分别绘制两组比较
# ============================================================

# PBS vs K. pneumoniae

result1 <- plot_weighted_unifrac(
  
  data = dist_mat,
  
  group1 = "PBS",
  
  group2 = "K. pneumoniae",
  
  panel_title = "PBS vs K. pneumoniae"
  
)

# Vehicle vs FVT

result2 <- plot_weighted_unifrac(
  
  data = dist_mat,
  
  group1 = "Vehicle",
  
  group2 = "FVT",
  
  panel_title = "Vehicle vs FVT"
  
)

# ============================================================
# 10. 查看统计结果
# ============================================================

cat("\nPBS vs K. pneumoniae:\n")

print(result1$test)

cat("\nVehicle vs FVT:\n")

print(result2$test)

# 查看提取的组内距离
cat("\nPBS vs K. pneumoniae distance data:\n")

print(result1$data)

cat("\nVehicle vs FVT distance data:\n")

print(result2$data)

# ============================================================
# 11. 合并两张图
# ============================================================

p_final <- result1$plot +
  
  result2$plot +
  
  plot_layout(
    ncol = 2
  )

print(p_final)

# ============================================================
# 12. 导出图片
# ============================================================

# PDF
ggsave(
  
  "Weighted_UniFrac_Beta_Diversity_5_5.pdf",
  
  p_final,
  
  width = 5,
  
  height = 5,
  
  device = cairo_pdf
  
)

