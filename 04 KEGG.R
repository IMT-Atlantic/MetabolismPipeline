setwd("D:/Rproject/metabolismOmic/DT20250819")

library(readxl)
library(tidyverse)

index <- read.csv("F:/BioBank/Index/metabolismIndex/DT20250819/name_map.csv")
diffResult <- read.csv("175ug.ml_vs_Control[allDiffMeta].csv")

# 创建临时列（转换为大写，忽略大小写）
index$Query_upper <- toupper(index$Query)
diffResult$geneID_upper <- toupper(diffResult$geneID)

# 合并数据框（内连接，仅保留匹配的行）
merged_data <- merge(
  x = index,
  y = diffResult,
  by.x = "Query_upper",
  by.y = "geneID_upper",
  all = FALSE  # 仅保留匹配的行
)

# 移除临时列
merged_data$Query_upper <- NULL
merged_data$geneID_upper <- NULL

# delet NA rows
library(dplyr)
merged_data_clean <- merged_data %>%
  filter(!is.na(KEGG),
         KEGG != "<NA>", 
         KEGG != "")
allDiff <- merged_data_clean

# get down mrtabolism
down_data <- merged_data[merged_data$Change == "Down", ]
write.csv(down_data, "down_data_metabolism_KEGG_ID.csv")
write.csv(merged_data, "all_data_metabolism_KEGG_ID.csv")









### ----------------------------------------------------------------------------往下不跑，直接跳转到https://www.metaboanalyst.ca/线上操作 操作流程见："C:\Users\Administrator\Videos\Captures\MetaboAnalyst操作手册.mp4"
# 加载必要的包
library(tidyverse)
library(clusterProfiler)
library(pathview)
library(metaboliteIDmapping)

# 数据准备与清洗 --------------------------------------------------
# 过滤掉KEGG缺失或无效的代谢物
merged_data_clean <- merged_data %>%
  filter(!is.na(KEGG), 
         KEGG != "" & KEGG != "<NA>",
         !is.na(padj)) %>%
  # 拆分多个KEGG ID（某些行可能包含多个ID）
  mutate(KEGG = str_split(KEGG, ";")) %>%
  unnest(KEGG) %>%
  filter(KEGG != "") %>%
  distinct(Query, KEGG, .keep_all = TRUE)

# 添加代谢物显著性标记
merged_data_clean <- merged_data_clean %>%
  mutate(
    significant = ifelse(padj < 0.05, "Yes", "No"),
    direction = case_when(
      padj < 0.05 & log2FoldChange > 0 ~ "Up",
      padj < 0.05 & log2FoldChange < 0 ~ "Down",
      TRUE ~ "Not significant"
    )
  )

# 获取KEGG通路映射关系 --------------------------------------------
# 下载所有KEGG通路信息
pathways <- keggList("pathway", "hsa") %>%
  enframe(name = "pathway_id", value = "pathway_name") %>%
  mutate(pathway_name = str_remove(pathway_name, " - Homo sapiens \\(human\\)"))

# 下载通路与化合物的映射关系
pathway_compound <- keggLink("pathway", "compound") %>%
  enframe(name = "pathway_id", value = "compound_id") %>%
  mutate(
    pathway_id = str_remove(pathway_id, "path:"),
    compound_id = str_remove(compound_id, "cpd:")
  )

# 合并通路信息
full_pathway_info <- pathway_compound %>%
  inner_join(pathways, by = "pathway_id") %>%
  distinct(compound_id, pathway_name, pathway_id)

# MSEA富集分析 ---------------------------------------------------
# 准备富集分析输入数据
msea_input <- merged_data_clean %>%
  # 创建包含所有代谢物及其统计量的有序列表
  mutate(rank_metric = -log10(padj) * sign(log2FoldChange)) %>%
  arrange(desc(rank_metric)) %>%
  dplyr::select(KEGG, rank_metric) %>%
  deframe()

# 执行MSEA
set.seed(123) # 确保可重复性
msea_result <- enricher(
  gene = names(msea_input),
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.1,
  TERM2GENE = dplyr::select(full_pathway_info, pathway_name, compound_id),
  TERM2NAME = dplyr::select(full_pathway_info, pathway_name, pathway_name),
  universe = unique(full_pathway_info$compound_id),
  minGSSize = 3,
  maxGSSize = 200,
  pAdjustMethod = "BH"
)

# 转换结果为数据框
msea_df <- msea_result %>%
  as.data.frame() %>%
  arrange(p.adjust)

# 可视化主要结果 -------------------------------------------------
# 创建富集图
ggplot(msea_df %>% head(20), aes(-log10(p.adjust), reorder(Description, -log10(p.adjust)))) +
  geom_col(aes(fill = Count), width = 0.7) +
  scale_fill_gradient(low = "#E0F3F8", high = "#4575B4") +
  labs(x = "-log10(Adjusted p-value)", 
       y = "KEGG Pathway",
       title = "Top Enriched Metabolic Pathways") +
  theme_minimal() +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_text(size = 12)
  )

# 代谢通路映射可视化 ----------------------------------------------
# 选择最显著的通路
top_pathway <- msea_df$ID[1]
pathway_id <- full_pathway_info %>% 
  filter(pathway_name == top_pathway) %>% 
  pull(pathway_id) %>% 
  unique() %>% 
  .[1]

# 准备通路映射数据
pathway_data <- merged_data_clean %>%
  dplyr::select(KEGG, logFC = log2FoldChange) %>%
  mutate(compound_id = str_remove(KEGG, "C")) %>%
  as.data.frame()

# 生成通路图
pathview(
  gene.data = pathway_data[, "logFC", drop = FALSE],
  gene.idtype = "KEGG", 
  pathway.id = pathway_id,
  species = "hsa",
  out.suffix = "metabolic_pathway",
  kegg.native = TRUE,
  same.layer = TRUE,
  keys.align = "y",
  kegg.dir = ".",
  map.symbol = FALSE,
  discrete = list(gene = FALSE),
  limit = list(gene = max(abs(pathway_data$logFC), na.rm = TRUE)),
  low = list(gene = "blue"),
  mid = list(gene = "gray"),
  high = list(gene = "red")
)

# 功能分析报告 ----------------------------------------------------
# 提取富集通路的代谢物
pathway_metabolites <- merged_data_clean %>%
  inner_join(full_pathway_info, by = c("KEGG" = "compound_id")) %>%
  filter(pathway_name == top_pathway) %>%
  arrange(desc(abs(log2FoldChange)))

# 创建代谢物变化热图
pathway_metabolites %>%
  ggplot(aes(x = reorder(Query, log2FoldChange), y = log2FoldChange)) +
  geom_col(aes(fill = direction), width = 0.7) +
  scale_fill_manual(values = c(Down = "#4D96FF", Up = "#FF6B6B", 
                               `Not significant` = "gray")) +
  labs(x = NULL, y = "log2 Fold Change", 
       title = paste("Metabolite Changes in", top_pathway)) +
  coord_flip() +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 9))

# 输出结果表格 ----------------------------------------------------
msea_df %>%
  dplyr::select(Pathway = Description, 
                p_value = pvalue, 
                Adjusted_p = p.adjust,
                GeneRatio, 
                Count, 
                GeneID) %>%
  head(20) %>%
  write.csv("msea_top_results.csv", row.names = FALSE)