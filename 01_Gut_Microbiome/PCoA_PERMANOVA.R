
#############################################################################################################################################################################

rm(list = ls())

# ============================================================
# 1. 加载 R 包
# ============================================================

library(readxl)
library(vegan)
library(ggplot2)
library(dplyr)
library(ggrepel)

# ============================================================
# 2. 设置参数
# ============================================================

input_file <- "weighted_unifrac_dm.xlsx"

permutation_number <- 999

# 指定颜色
group_colors <- c(
  "PBS" = "#1f78b4",
  "K.pneumoniae" = "#B22222",
  "Vehicle" = "#90cbfb",
  "FVT" = "#b175f0"
)

# 输出图片尺寸
figure_width <- 7.5
figure_height <- 6.5

# ============================================================
# 3. 读取 Excel 距离矩阵
# ============================================================

dist_data <- read_excel(input_file, sheet = 1)

dist_data <- as.data.frame(dist_data)

sample_names <- trimws(as.character(dist_data[[1]]))

dist_data <- dist_data[, -1, drop = FALSE]

colnames(dist_data) <- trimws(colnames(dist_data))

rownames(dist_data) <- sample_names

dist_matrix <- as.matrix(
  data.frame(
    lapply(
      dist_data,
      function(x) as.numeric(as.character(x))
    ),
    check.names = FALSE
  )
)

rownames(dist_matrix) <- sample_names

# ============================================================
# 4. 检查距离矩阵
# ============================================================

cat("\n========== Distance matrix check ==========\n")

print(dim(dist_matrix))

stopifnot(
  nrow(dist_matrix) == ncol(dist_matrix),
  !anyDuplicated(rownames(dist_matrix)),
  !anyDuplicated(colnames(dist_matrix)),
  !anyNA(dist_matrix),
  identical(rownames(dist_matrix), colnames(dist_matrix)),
  isTRUE(all.equal(
    dist_matrix,
    t(dist_matrix),
    tolerance = 1e-8
  )),
  all(abs(diag(dist_matrix)) < 1e-8),
  all(dist_matrix >= 0)
)

weighted_dist <- as.dist(dist_matrix)

cat("Distance matrix check passed!\n")

# ============================================================
# 5. 创建样本分组信息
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

metadata$Group <- factor(
  metadata$Group,
  levels = names(group_colors)
)

# 检查样本数量

cat("\n========== Sample numbers ==========\n")

print(table(metadata$Group))

# 检查样本匹配

if (!setequal(rownames(dist_matrix), metadata$SampleID)) {
  stop("距离矩阵样本与 metadata 样本不完全匹配！")
}

metadata <- metadata[
  match(rownames(dist_matrix), metadata$SampleID),
  ,
  drop = FALSE
]

stopifnot(
  identical(metadata$SampleID, rownames(dist_matrix))
)

# ============================================================
# 6. 定义统计分析函数
# ============================================================

analyze_beta <- function(
    
  dist_matrix,
  metadata,
  group1,
  group2,
  comparison_name,
  output_prefix,
  seed = 123
  
) {
  
  cat("\n")
  cat("====================================================\n")
  cat("Analysis:", comparison_name, "\n")
  cat("====================================================\n")
  
  # ----------------------------------------------------------
  # 6.1 提取两组样本
  # ----------------------------------------------------------
  
  meta_sub <- metadata %>%
    filter(Group %in% c(group1, group2))
  
  meta_sub$Group <- factor(
    as.character(meta_sub$Group),
    levels = c(group1, group2)
  )
  
  sample_ids <- meta_sub$SampleID
  
  sub_matrix <- dist_matrix[
    sample_ids,
    sample_ids,
    drop = FALSE
  ]
  
  sub_dist <- as.dist(sub_matrix)
  
  meta_sub <- meta_sub[
    match(attr(sub_dist, "Labels"), meta_sub$SampleID),
    ,
    drop = FALSE
  ]
  
  cat("\nSample numbers:\n")
  print(table(meta_sub$Group))
  
  # ----------------------------------------------------------
  # 6.2 PCoA
  # ----------------------------------------------------------
  
  # Lingoes correction
  
  pcoa_result <- cmdscale(
    sub_dist,
    k = 2,
    eig = TRUE,
    add = TRUE
  )
  
  eig_values <- pcoa_result$eig
  
  positive_eig <- eig_values[eig_values > 0]
  
  axis1_percent <- eig_values[1] /
    sum(positive_eig) * 100
  
  axis2_percent <- eig_values[2] /
    sum(positive_eig) * 100
  
  cat("\n========== PCoA ==========\n")
  
  cat(
    "PCoA1:",
    round(axis1_percent, 2),
    "%\n"
  )
  
  cat(
    "PCoA2:",
    round(axis2_percent, 2),
    "%\n"
  )
  
  # 整理坐标
  
  pcoa_df <- as.data.frame(pcoa_result$points)
  
  colnames(pcoa_df) <- c("PCoA1", "PCoA2")
  
  pcoa_df$SampleID <- rownames(pcoa_df)
  
  pcoa_df <- pcoa_df %>%
    left_join(meta_sub, by = "SampleID")
  
  # ----------------------------------------------------------
  # 6.3 PERMANOVA
  # ----------------------------------------------------------
  
  set.seed(seed)
  
  permanova_result <- adonis2(
    sub_dist ~ Group,
    data = meta_sub,
    permutations = permutation_number
#    method = "euclidean"
#    add = "lingoes"
  )
  
  cat("\n========== PERMANOVA ==========\n")
  
  print(permanova_result)
  
  permanova_R2 <- permanova_result$R2[1]
  
  permanova_F <- permanova_result$F[1]
  
  permanova_P <- permanova_result$`Pr(>F)`[1]
  
  # ----------------------------------------------------------
  # 6.4 PERMDISP
  # ----------------------------------------------------------
  
  dispersion_result <- betadisper(
    sub_dist,
    group = meta_sub$Group,
    type = "median",
    bias.adjust = TRUE
#    add = "lingoes"
  )
  
  set.seed(seed + 1)
  
  permdisp_result <- permutest(
    dispersion_result,
    permutations = permutation_number
  )
  
  cat("\n========== PERMDISP ==========\n")
  
  print(permdisp_result)
  
  permdisp_F <- permdisp_result$tab[1, "F"]
  
  permdisp_P <- permdisp_result$tab[1, "Pr(>F)"]
  
  # ----------------------------------------------------------
  # 6.5 P 值格式化
  # ----------------------------------------------------------
  
  format_p <- function(p) {
    
    if (is.na(p)) {
      return("NA")
    }
    
    if (p < 0.001) {
      return("< 0.001")
    }
    
    return(
      paste0("= ", sprintf("%.3f", p))
    )
  }
  
  # ----------------------------------------------------------
  # 6.6 统计结果文字
  # ----------------------------------------------------------
  
  stat_label <- paste0(
    
    "PERMANOVA\n",
    
    "R² = ", sprintf("%.3f", permanova_R2), "\n",
    
    "F = ", sprintf("%.3f", permanova_F), "\n",
    
    "P ", format_p(permanova_P), "\n\n",
    
    "PERMDISP\n",
    
    "F = ", sprintf("%.3f", permdisp_F), "\n",
    
    "P ", format_p(permdisp_P)
    
  )
  
  # ----------------------------------------------------------
  # 6.7 PCoA 绘图
  # ----------------------------------------------------------
  
  p <- ggplot(
    
    pcoa_df,
    
    aes(
      x = PCoA1,
      y = PCoA2,
      color = Group,
      fill = Group
    )
    
  ) +
    
    # 95% 置信椭圆
    
    stat_ellipse(
      aes(group = Group),
      geom = "polygon",
      type = "t",
      level = 0.95,
      alpha = 0.13,
      linewidth = 0.55,
      show.legend = FALSE
    ) +
    
    # 散点
    
    geom_point(
      shape = 21,
      size = 4.2,
      stroke = 0.8,
      alpha = 0.95
    ) +
    
    # 样本名称
    
#    geom_text_repel(
#      aes(label = SampleID),
#      size = 3.4,
#      color = "black",
#      fontface = "plain",
#      box.padding = 0.45,
#      point.padding = 0.3,
#      force = 1.5,
#      max.overlaps = Inf,
#      min.segment.length = 0,
#      segment.color = "grey55",
#      segment.linewidth = 0.35,
#      show.legend = FALSE
#    ) +
    
    # 统计结果注释框
    
    annotate(
      "label",
      x = Inf,
      y = Inf,
      label = stat_label,
      hjust = 1.05,
      vjust = 1.05,
      size = 3.5,
      fontface = "plain",
      family = "sans",
      color = "black",
      fill = "white",
      alpha = 0.92,
      label.size = 0.35,
      label.padding = unit(0.35, "lines"),
      lineheight = 1.15
    ) +
    
    # 固定颜色
    
    scale_color_manual(
      values = group_colors[c(group1, group2)],
      breaks = c(group1, group2),
      drop = FALSE
    ) +
    
    scale_fill_manual(
      values = group_colors[c(group1, group2)],
      breaks = c(group1, group2),
      drop = FALSE
    ) +
    
    # 坐标轴
    
    labs(
      
      x = paste0(
        "PCoA1 (",
        sprintf("%.2f", axis1_percent),
        "%)"
      ),
      
      y = paste0(
        "PCoA2 (",
        sprintf("%.2f", axis2_percent),
        "%)"
      ),
      
      title = comparison_name,
      
      color = NULL,
      fill = NULL
      
    ) +
    
    # 主题
    
    theme_classic(base_size = 13) +
    
    theme(
      
      plot.title = element_text(
        size = 15,
        face = "bold",
        hjust = 0.5,
        color = "black",
        margin = margin(b = 12)
      ),
      
      axis.title = element_text(
        size = 13,
        face = "bold",
        color = "black"
      ),
      
      axis.text = element_text(
        size = 11,
        face = "bold",
        color = "black"
      ),
      
      axis.line = element_blank(),
      
      axis.ticks = element_line(
        linewidth = 1.5,
        color = "black"
      ),
      
      # 添加四周完整线框
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.7
      ),
      
      legend.position = "bottom",
      
      legend.text = element_text(
        size = 11,
        color = "black"
      ),
      
      legend.key.size = unit(0.55, "cm"),
      
      legend.spacing.x = unit(0.35, "cm"),
      
      legend.margin = margin(t = 5),
      
      plot.margin = margin(
        t = 15,
        r = 15,
        b = 12,
        l = 15
      )
      
    )
  
  print(p)
  
  # ----------------------------------------------------------
  # 6.8 保存图片
  # ----------------------------------------------------------
  
  ggsave(
    paste0(output_prefix, "_PCoA.pdf"),
    plot = p,
    width = figure_width,
    height = figure_height,
    device = cairo_pdf
  )
  
  ggsave(
    paste0(output_prefix, "_PCoA.png"),
    plot = p,
    width = figure_width,
    height = figure_height,
    dpi = 300,
    bg = "white"
  )
  
  # ----------------------------------------------------------
  # 6.9 保存 PCoA 坐标
  # ----------------------------------------------------------
  
  write.csv(
    pcoa_df,
    paste0(output_prefix, "_PCoA_coordinates.csv"),
    row.names = FALSE
  )
  
  # ----------------------------------------------------------
  # 6.10 保存 PERMANOVA 结果
  # ----------------------------------------------------------
  
  permanova_table <- as.data.frame(permanova_result)
  
  permanova_table$Term <- rownames(permanova_table)
  
  write.csv(
    permanova_table,
    paste0(output_prefix, "_PERMANOVA.csv"),
    row.names = FALSE
  )
  
  # ----------------------------------------------------------
  # 6.11 保存 PERMDISP 结果
  # ----------------------------------------------------------
  
  permdisp_table <- as.data.frame(permdisp_result$tab)
  
  permdisp_table$Term <- rownames(permdisp_table)
  
  write.csv(
    permdisp_table,
    paste0(output_prefix, "_PERMDISP.csv"),
    row.names = FALSE
  )
  
  # ----------------------------------------------------------
  # 6.12 返回结果
  # ----------------------------------------------------------
  
  return(
    list(
      
      PCoA = pcoa_result,
      
      PCoA_coordinates = pcoa_df,
      
      PERMANOVA = permanova_result,
      
      PERMDISP = permdisp_result,
      
      Dispersion = dispersion_result,
      
      Plot = p
      
    )
  )
  
}


# ============================================================
# 7. PBS vs K. pneumoniae
# ============================================================

result_PBS_Kp <- analyze_beta(
  
  dist_matrix = dist_matrix,
  
  metadata = metadata,
  
  group1 = "PBS",
  
  group2 = "K.pneumoniae",
  
  comparison_name = "PBS vs K. pneumoniae",
  
  output_prefix = "PBS_vs_Kp",
  
  seed = 123
  
)


# ============================================================
# 8. Vehicle vs FVT
# ============================================================

result_Vehicle_FVT <- analyze_beta(
  
  dist_matrix = dist_matrix,
  
  metadata = metadata,
  
  group1 = "Vehicle",
  
  group2 = "FVT",
  
  comparison_name = "Vehicle vs FVT",
  
  output_prefix = "Vehicle_vs_FVT",
  
  seed = 14
  
)


# ============================================================
# 9. 汇总 PERMANOVA 结果
# ============================================================

p_values <- c(
  
  result_PBS_Kp$PERMANOVA$`Pr(>F)`[1],
  
  result_Vehicle_FVT$PERMANOVA$`Pr(>F)`[1]
  
)

summary_permanova <- data.frame(
  
  Comparison = c(
    "PBS vs K. pneumoniae",
    "Vehicle vs FVT"
  ),
  
  R2 = c(
    result_PBS_Kp$PERMANOVA$R2[1],
    result_Vehicle_FVT$PERMANOVA$R2[1]
  ),
  
  F_value = c(
    result_PBS_Kp$PERMANOVA$F[1],
    result_Vehicle_FVT$PERMANOVA$F[1]
  ),
  
  P_value = p_values,
  
  P_adjusted_Holm = p.adjust(
    p_values,
    method = "holm"
  )
  
)

write.csv(
  summary_permanova,
  "PERMANOVA_summary.csv",
  row.names = FALSE
)

# ============================================================
# 10. 汇总 PERMDISP 结果
# ============================================================

summary_permdisp <- data.frame(
  
  Comparison = c(
    "PBS vs K. pneumoniae",
    "Vehicle vs FVT"
  ),
  
  F_value = c(
    result_PBS_Kp$PERMDISP$tab[1, "F"],
    result_Vehicle_FVT$PERMDISP$tab[1, "F"]
  ),
  
  P_value = c(
    result_PBS_Kp$PERMDISP$tab[1, "Pr(>F)"],
    result_Vehicle_FVT$PERMDISP$tab[1, "Pr(>F)"]
  )
  
)

write.csv(
  summary_permdisp,
  "PERMDISP_summary.csv",
  row.names = FALSE
)

# ============================================================
# 11. 输出汇总结果
# ============================================================

cat("\n========== PERMANOVA summary ==========\n")

print(summary_permanova)

cat("\n========== PERMDISP summary ==========\n")

print(summary_permdisp)

cat("\nAll analyses completed successfully!\n")

