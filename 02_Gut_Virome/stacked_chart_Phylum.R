rm(list = ls())
# ============================================================
# 1. 加载R包
# ============================================================

library(dplyr)
library(ggplot2)
library(scales)

# ============================================================
# 2. 读取txt文件
# ============================================================

# 若为逗号分隔的 txt，可将 sep = "\t" 改为 sep = ","
input_file <- "Taxonomy.phylum.group.topall_Stacked_bar.txt"

df <- read.delim(
  file = input_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# 检查数据
print(df)

# ============================================================
# 3. 数据整理
# ============================================================

plot_data <- df %>%
  mutate(
    value = as.numeric(value),
    orders = as.numeric(orders),
    # 将 A 映射为 PBS，B 映射为 K. pneumoniae
    sampleid = recode(
      sampleid,
      "C" = "Vehicle",
      "D" = "FVT"
    ),
    sampleid = factor(
      sampleid,
      levels = c("Vehicle", "FVT")
    )
  )

# 根据自带的 orders 列排序（orders 越大越靠后，位于堆叠柱底部）
taxa_levels <- plot_data %>%
  distinct(item, orders) %>%
  arrange(orders) %>%
  pull(item)

plot_data$item <- factor(
  plot_data$item,
  levels = taxa_levels
)

# ============================================================
# 4. 设置颜色
# ============================================================

taxa_colors <- c(
  "p_Phixviricota"     = "#6c78b7",
  "p_Uroviricota"      = "#c67bae",
  "p_Cressdnaviricota" = "#c6967b",
  "p_Hofneiviricota"   = "#c4c67b"
)

# ============================================================
# 5. 绘制堆叠柱状图
# ============================================================

p <- ggplot(
  plot_data,
  aes(
    x = sampleid,
    y = value,
    fill = item
  )
) +
  
  geom_col(
    width = 0.65,
    color = "white",
    linewidth = 0.25,
    position = "stack"
  ) +
  
  scale_fill_manual(
    values = taxa_colors,
    breaks = taxa_levels,
    drop = FALSE
  ) +
  
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0))
  ) +
  
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  
  labs(
    x = NULL,
    y = "Relative abundance (%)",
    fill = NULL
  ) +
  
  theme_classic(
    base_size = 13,
    base_family = "Arial"
  ) +
  
  theme(
    # X轴文字（若想让 K. pneumoniae 斜体，可将 face = "bold" 改为 face = "bold.italic"）
    axis.text.x = element_text(
      size = 13,
      color = "black",
      face = "bold"
    ),
    
    # Y轴文字
    axis.text.y = element_text(
      size = 11,
      color = "black",
      face = "bold"
    ),
    
    # Y轴标题
    axis.title.y = element_text(
      size = 13,
      color = "black",
      face = "bold"
    ),
    
    # 坐标轴线
    axis.line = element_line(
      linewidth = 0.6,
      color = "black"
    ),
    
    # 图例
    legend.position = "right",
    legend.text = element_text(
      size = 10,
      color = "black",
      face = "bold"
    ),
    legend.key.size = unit(0.45, "cm")
  )

print(p)

ggsave(
  filename = "Phylum_Stacked_Barplot_Vehicle_FVT.pdf",
  plot = p,
  device = cairo_pdf,
  width = 7,
  height = 6,
  units = "in"
)
