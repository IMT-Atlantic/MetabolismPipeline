# PCA plot has drew in <02 DESeq2FindDiffMeta.R>
setwd("D:/Rproject/metabolismOmic/DT20250819")

library(readxl)
library(tidyverse)
library(dplyr)

# Read data from txt doc instead of csv for avoiding abnormal NA
lines <- readLines("F:/BioBank/MetabolicOmic/DT20250819/cleanData.txt")
nfields <- count.fields(textConnection(lines), sep = "\t", comment.char = "", blank.lines.skip = FALSE)
correct_lines <- lines[nfields == 7]
mycounts <- read.table(text = correct_lines, header = FALSE, sep = "\t", stringsAsFactors = FALSE, comment.char = "")
rownames(mycounts) <- mycounts[,1]
colnames(mycounts) <- mycounts[1,]
mycounts <- mycounts[-1,]
mycounts <- mycounts[, -1]

# read data from diff result
diffResult <- read.csv("175ug.ml_vs_Control[selectedDiffMeta].csv")

# match rows
clean_data <- mycounts[rownames(mycounts) %in% diffResult$geneID, ]

### 热图绘制
# 转换数据格式：将tibble转换为数值矩阵
# 第一列是代谢物名称，其余列是样本
library(pheatmap)

metabolite_names <- rownames(clean_data)
matrix_data <- clean_data

# 将字符型矩阵转换为数值型矩阵
matrix_data <- apply(matrix_data, 2, as.numeric)
rownames(matrix_data) <- metabolite_names

# 创建分组注释（根据列名判断分组）
# 0_1, 0_2, 0_3 属于"0"组；150_1, 150_2, 150_3 属于"150"组
group <- c(rep("Control", 3), rep("175ug/ml", 3))

# 创建注释数据框
annotation_col <- data.frame(
  Group = factor(group, levels = c("Control", "175ug/ml"))  # 设置因子顺序
)
rownames(annotation_col) <- colnames(matrix_data)

# 设置分组颜色
ann_colors <- list(
  Group = c("Control" = "navy", "175ug/ml" = "firebrick3")
)

# 数据标准化（Z-score标准化）
scaled_matrix <- t(scale(t(matrix_data)))

# 生成热图
init_heatmap <- pheatmap(
  scaled_matrix,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_rownames = FALSE,
  show_colnames = TRUE,  # 显示列名以便查看样本
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  border = FALSE,
  gaps_col = 3,  # 在第3列后添加分隔线（分隔两个组）
  cellwidth = 15,
  cellheight = 12,
  fontsize = 10,
  main = "Metabolite Abundance Heatmap",
  silent = TRUE
)

# 按聚类顺序重组数据
ordered_matrix <- scaled_matrix[init_heatmap$tree_row$order, ]

# 生成最终热图（显示代谢物名称）
final_heatmap <- pheatmap(
  ordered_matrix,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,  # 代谢物名称的字号
  fontsize_col = 10, # 样本名称的字号
  cellwidth = 20,
  cellheight = 10,   # 根据代谢物数量调整
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  border = FALSE,
  gaps_col = 3,
  main = "Metabolite Abundance Heatmap",
  silent = TRUE
)

# 导出高分辨率TIFF
tiff("Metabolite_Heatmap.tiff", 
     width = 18,     # 增加宽度以容纳代谢物名称
     height = 16,    # 增加高度以容纳更多行
     units = "cm", 
     res = 600,
     compression = "lzw")

grid::grid.draw(final_heatmap$gtable)
dev.off()













