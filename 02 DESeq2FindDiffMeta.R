setwd("D:/Rproject/metabolismOmic/DT20250819")

library(DESeq2)
library(readxl)
library(pheatmap)
library(ggplot2)
library(ggsci)
library(ggrepel)

################################################################################
# function for numeric check and round data
forceMatrixToInteger <- function(m){
  apply (m, c (1, 2), function (x) {
    (as.integer(x))
  })
}
################################################################################

# Read data from txt doc instead of csv for avoiding abnormal NA
lines <- readLines("F:/BioBank/MetabolicOmic/DT20250819/cleanData.txt")
nfields <- count.fields(textConnection(lines), sep = "\t", comment.char = "", blank.lines.skip = FALSE)
correct_lines <- lines[nfields == 7]
mycounts <- read.table(text = correct_lines, header = FALSE, sep = "\t", stringsAsFactors = FALSE, comment.char = "")

# create nouveau matrix for our post-analysis
rownames(mycounts) <- mycounts[,1]
colnames(mycounts) <- mycounts[1,]
mycounts <- mycounts[-1,]
mycounts <- mycounts[, -1]

condition <- factor(c(rep("Control", 3), rep("175ug/ml", 3)),
                    levels = c("Control", "175ug/ml"))

# 设置colData用于将condition与样本进行对应(check condition and treatment)
colData <- data.frame(row.names = colnames(mycounts), condition)
# round data for dds
mycounts <- forceMatrixToInteger(mycounts)
mycounts_df <- as.data.frame(mycounts)
mycounts_clean_df <- na.omit(mycounts_df)
mycounts <- as.matrix(mycounts_clean_df)
# 创建dds对象
mycounts[is.na(mycounts)] <- 0
dds <- DESeqDataSetFromMatrix(mycounts, colData, design = ~condition)
dds <- DESeq(dds, fitType = "local")
saveRDS(dds, "F:/BioBank/MetabolicOmic/DT20250819/Nor_mergeMatrix.rds")
# 收集并保存标准化后的数据
nor_counts <- as.data.frame(counts(dds, nor = T))
write.csv(nor_counts, "F:/BioBank/MetabolicOmic/DT20250819/Nor_mergeMatrix.csv")

# 上游处理结束
dds <- readRDS("F:/BioBank/MetabolicOmic/DT20250819/Nor_mergeMatrix.rds") # ————————————————————这是一个checkpoint

## ——————————————————————————————开始进行数据软化——————————————————————————————
# 使用不同方法进行数据软化
vst <- vst(dds, blind = FALSE, fitType = "local")
vst_data <- as.data.frame(assay(vst))
# 控制图片大小
options(repr.plot.width = 6,repr.plot.height = 6)
plotPCA(vst)
# 如果需要就图片进行存储，还需运行下列两行代码
# png(filename = "vstPCA.png")
# dev.off()

# 使用rld算法进行数据可视化，基础代码同上
rld <- rlog(dds, blind = FALSE, fitType = "local")
rld_data <- as.data.frame(assay(vst))
options(repr.plot.width = 6,repr.plot.height = 6)
plotPCA(rld)

# 使用ntd算法进行数据可视化
ntd <- normTransform(dds)
ntd_data <- as.data.frame(assay(ntd))
options(repr.plot.width = 6,repr.plot.height = 6)
plotPCA(ntd)
## ——————————————————————————————数据软化结束——————————————————————————————

PCA_plot <- ggplot(PCA_data, aes(x = PC1, y = PC2)) +
  geom_point(aes(color = Group), size = 3) +
  labs(x = "PC1:28% variance", y = "PC2:48% variance") +
  scale_color_aaas() +
  theme_bw() +
  theme(
    legend.position = c(0.2, 0.83),
    legend.background = element_rect(colour = "grey"),
    legend.text = element_text(size = 15)
  ) +
  coord_cartesian(xlim = c(-15, 15), ylim = c(-15, 15))

## ——————————————————————————————进行降维聚类——————————————————————————————
# 取信vst结果 因为最优秀
PCA_data <- plotPCA(ntd, intgroup = "condition", returnData = T)
names(PCA_data)[3] <- "Group"

# draw PCA plot (attention: Tiff)
PCA_plot <- ggplot(PCA_data, aes(x = PC1, y = PC2)) +      # ggplot2需要数据集与横纵轴的映射
  geom_point(aes(color = Group), size = 3) +               # 可以通过data.frame中的一些选项映射颜色
  labs(x = "PC1:28% variance", y = "PC2:48% variance") +   # 标签为前述plotPCA的标签(must change here)
  scale_color_aaas() +                                     # 本行为一个配色方案，来自ggsci包
  theme_bw() +
  theme(
    legend.position = c(0.2, 0.83),
    legend.background = element_rect(colour = "grey"),
    legend.text = element_text(size = 10)
  ) +
  coord_cartesian(xlim = c(-10, 10), ylim = c(-10, 10))    # change the extent of the aixs
ggsave(filename = "PCA.tiff", plot = PCA_plot, width = 8, height = 8, dpi = 800)
## ——————————————————————————————降维聚类结束——————————————————————————————

# 从 DESeq2 分析中获取结果并转换为数据框，同时保留基因ID
res <- results(dds, contrast = c("因子变量", "对比组", "参考组")) #——————————————————————————不运行这一行
# 定义函数用于后期对比对的批量化执行 批量化执行的结果将会被存放进一个矩阵列表中
find_diff_genes <- function(dds, groups, p_filter = 0.05, log_fc_threshold = log2(2)) {
  results_list <- list()
  for (i in 1:(length(groups) - 1)) {
    for (j in (i + 1):length(groups)) {
      contrast <- c("condition", groups[j], groups[i])
      res <- results(dds, contrast = contrast)
      diff_org <- as.data.frame(res@listData)
      diff_org$geneID <- rownames(res)
      diff1 <- na.omit(diff_org)
      diff1$Change <- as.factor(ifelse(diff1$padj < p_filter & abs(diff1$log2FoldChange) > log_fc_threshold, 
                                       ifelse(diff1$log2FoldChange > log_fc_threshold, "Up", "Down"), "Not"))
      diffPeak <- diff1[diff1$Change %in% c("Down", "Up"), ]
      result_name <- paste0(groups[j], "_vs_", groups[i])
      results_list[[result_name]] <- diffPeak
      write.csv(diffPeak, file = paste0(result_name, ".csv"), row.names = FALSE)
    }
  }
  return(results_list)
}

condition <- factor(c(rep("Control", 3), rep("175ug.ml", 3)),
                    levels = c("Control", "175ug.ml"))
groups <- levels(condition)
diff_results <- find_diff_genes(dds, groups)
saveRDS(diff_results, 'DiffResultAll.rds')

diff_results <- as.data.frame(diff_results)
write.csv(diff_results, 'diff_Meta_results.csv')













