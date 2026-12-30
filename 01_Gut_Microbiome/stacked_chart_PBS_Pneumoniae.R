rm(list=ls())
# ============================================================
# 1. 加载R包
# ============================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(forcats)

# ============================================================
# 2. 读取Excel文件
# ============================================================

input_file <- "Genus_group_top10_PBS_klebsiella_Genus.xlsx"

df <- read_excel(input_file, sheet = 1)

# 检查数据
print(df)

# ============================================================
# 3. 数据整理
# ============================================================

# 转换为长格式
plot_data <- df %>%
  pivot_longer(
    cols = c(PBS, `K. pneumoniae`),
    names_to = "Group",
    values_to = "Abundance"
  )

# 设置组别顺序
plot_data$Group <- factor(
  plot_data$Group,
  levels = c("PBS", "K. pneumoniae")
)

# 按照两组平均相对丰度从高到低排序
taxa_order <- df %>%
  mutate(
    Mean_abundance = (PBS + `K. pneumoniae`) / 2
  ) %>%
  arrange(desc(Mean_abundance)) %>%
  pull(Taxonomy)

# 反转因子顺序，使高丰度菌属位于堆叠柱底部
plot_data$Taxonomy <- factor(
  plot_data$Taxonomy,
  levels = rev(taxa_order)
)

# ============================================================
# 4. 设置颜色
# ============================================================


taxa_colors <- c(
  "g__Muribaculaceae" = "#1f78b4",
  "g__Clostridia_UCG-014" = "#B22222",
  "g__Lactobacillus" = "#b175f0",
  "g__Lachnospiraceae_NK4A136_group" = "#75f0d3",
  "f__Lachnospiraceae|g__uncultured" = "#fea443",
  "g__Bacteroides" = "#E6E6FA",
  "g__Akkermansia" = "#66A61E",
  "g__Odoribacter" = "#f0e275",
  "f__Oscillospiraceae|g__uncultured" = "#A6761D",
  "g__Prevotellaceae_NK3B31_group"  = "#fdc7af",
  "Others"  = "#DCDCDC"
)


# ============================================================
# 5. 绘制堆叠柱状图
# ============================================================


p <- ggplot(
  plot_data,
  aes(
    x = Group,
    y = Abundance,
    fill = Taxonomy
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
    breaks = rev(taxa_order),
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
    
    # X轴文字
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

# ============================================================
# 6. 导出图片
# ============================================================
ggsave(
  filename = "Genus_Stacked_Barplot_PBS_Pneumoniae.pdf",
  plot = p,
  device = cairo_pdf,
  width = 7,
  height = 6,
  units = "in"
)
