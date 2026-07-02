rm(list = ls())
setwd("D:/CZZD/学习/复现材料-ZQN/Fig.5")
library(tidyverse)
library(limma)
library(ggplot2)
library(dplyr)
dat_expr <- readRDS('input/联合分析_TCGA-COAD_tpm_tumor.Rds')
key_gene <- c('AURKA','TP53','PTGS2','TIMP1')

# 基因高低分组（AURKA）-----------------------------------------------------
# 正确提取AURKA表达量（保持矩阵结构）
dat_expr_AURKA <- dat_expr[rownames(dat_expr) == "AURKA", , drop = FALSE] %>% 
  t() %>% 
  as.data.frame()
# 高低分组
dat_group <- data.frame(
  row.names = colnames(dat_expr),
  sample = colnames(dat_expr),
  group = ifelse(dat_expr_AURKA$AURKA > median(dat_expr_AURKA$AURKA),'High','Low')
)

# limma差异分析-----------------------------------------------------------------

# 创建模型矩阵
design <- model.matrix(~ 0 + factor(dat_group$group))
colnames(design) <- levels(factor(dat_group$group))
rownames(design) <- dat_group$sample

# 使用线性模型拟合表达数据
fit <- lmFit(dat_expr, design)

#为组间差异创建对照
contrasts <-c('High-Low') #一定要疾病组在前，对照组在后

#创建线性对比矩阵
cont_matrix <- makeContrasts(contrasts = contrasts, levels = design)

#对拟合的线性模型进行再次拟合
fit2 <- contrasts.fit(fit, cont_matrix)

# Bayes调整
fit2 <- eBayes(fit2)

#提取差异分析结果
dat_res_diff <- topTable(fit2, coef = contrasts, n = Inf) %>% na.omit()

# GSEA分析----------------------------------------------------------------------
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggridges)

#将基因名与LogFC对应起来
logFC_all_gene <- rlang::set_names(dat_res_diff$logFC, rownames(dat_res_diff))
#按照LogFC对基因进行排序
logFC_all_gene <- sort(logFC_all_gene, decreasing = T)
#基因集（GSEA一般用C2）
geneset_c2 <- read.gmt('input/c2.all.v2024.1.Hs.symbols.gmt')

#GSEA分析
res_gsea <- GSEA(
  logFC_all_gene,
  # 基因集
  TERM2GENE = geneset_c2,
  seed= 2025,
  # p值矫正方法
  pAdjustMethod = 'BH',
  # p值阈值
  pvalueCutoff= 0.05,
  # 增加置换次数
  nPermSimple = 1000,
  # 更准确地估计极低P值
  eps = 0  
)
# 提取GSEA分析结果
dat_res_gsea <- as.data.frame(res_gsea)
dat_res_gsea_ordered <- dat_res_gsea[order(dat_res_gsea$NES, decreasing = T),]

#输入GSEA分析结果
write.csv(dat_res_gsea, file = 'output/联合分析_COAD_tpm_GSEA_AURKA_result.csv', row.names = F)

# 多个通路经典可视化（UP）
# 可以多个通路画在一张图上，但是不好看，感兴趣可以自行探索
up_id <- dat_res_gsea_ordered[1:5, ]$ID
p<-gseaplot2(
  res_gsea,
  # 通路名
  geneSetID = up_id,
  #是否展示p值表格
  pvalue_table = F,
  color= c('#C22E1D','#E64B35','#E87A54','#FEBC7D','#FFD4A3')
)
p[[1]] <- p[[1]]+theme(legend.position = "top",legend.direction = "vertical")
p
ggsave('output/联合分析_COAD_GSEA_up_AURKA.pdf',p, width = 10,height = 10)

#多个通路经典可视化（DOWN）
# 确保从有效行中提取ID
valid_down_rows <- tail(dat_res_gsea_ordered[!is.na(dat_res_gsea_ordered$ID), ], 5)  # 取最后6个非NA通路
down_id <- valid_down_rows$ID

p <-gseaplot2(
  res_gsea,
  # 通路名
  geneSetID = down_id,
  # 是否展示p值表格
  pvalue_table = F,
  color= c('#104E95','#5E8FC4','#2D7DC8','#4DABD5','#9DC6E0')
)
#在图正上方展示通路名
p[[1]] <- p[[1]]+theme(legend.position = "top",legend.direction = "vertical")
p
ggsave('output/联合分析_COAD_GSEA_down_AURKA.pdf', p, width = 10,height = 10)

# 基因高低分组（TP53）-----------------------------------------------------
# 正确提取TP53表达量（保持矩阵结构）
dat_expr_TP53 <- dat_expr[rownames(dat_expr) == "TP53", , drop = FALSE] %>% 
  t() %>% 
  as.data.frame()
# 高低分组
dat_group <- data.frame(
  row.names = colnames(dat_expr),
  sample = colnames(dat_expr),
  group = ifelse(dat_expr_TP53$TP53 > median(dat_expr_TP53$TP53),'High','Low')
)

# limma差异分析-----------------------------------------------------------------

# 创建模型矩阵
design <- model.matrix(~ 0 + factor(dat_group$group))
colnames(design) <- levels(factor(dat_group$group))
rownames(design) <- dat_group$sample

# 使用线性模型拟合表达数据
fit <- lmFit(dat_expr, design)

#为组间差异创建对照
contrasts <-c('High-Low') #一定要疾病组在前，对照组在后

#创建线性对比矩阵
cont_matrix <- makeContrasts(contrasts = contrasts, levels = design)

#对拟合的线性模型进行再次拟合
fit2 <- contrasts.fit(fit, cont_matrix)

# Bayes调整
fit2 <- eBayes(fit2)

#提取差异分析结果
dat_res_diff <- topTable(fit2, coef = contrasts, n = Inf) %>% na.omit()

# GSEA分析----------------------------------------------------------------------
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggridges)

#将基因名与LogFC对应起来
logFC_all_gene <- rlang::set_names(dat_res_diff$logFC, rownames(dat_res_diff))
#按照LogFC对基因进行排序
logFC_all_gene <- sort(logFC_all_gene, decreasing = T)
#基因集（GSEA一般用C2）
geneset_c2 <- read.gmt('input/c2.all.v2024.1.Hs.symbols.gmt')

#GSEA分析
res_gsea <- GSEA(
  logFC_all_gene,
  # 基因集
  TERM2GENE = geneset_c2,
  seed= 2025,
  # p值矫正方法
  pAdjustMethod = 'BH',
  # p值阈值
  pvalueCutoff= 0.05,
  # 增加置换次数
  nPermSimple = 1000,
  # 更准确地估计极低P值
  eps = 0  
)
# 提取GSEA分析结果
dat_res_gsea <- as.data.frame(res_gsea)
dat_res_gsea_ordered <- dat_res_gsea[order(dat_res_gsea$NES, decreasing = T),]

#输入GSEA分析结果
write.csv(dat_res_gsea, file = 'output/联合分析_COAD_tpm_GSEA_TP53_result.csv', row.names = F)

# 多个通路经典可视化（UP）
# 可以多个通路画在一张图上，但是不好看，感兴趣可以自行探索
up_id <- dat_res_gsea_ordered[1:5, ]$ID
p<-gseaplot2(
  res_gsea,
  # 通路名
  geneSetID = up_id,
  #是否展示p值表格
  pvalue_table = F,
  color= c('#C22E1D','#E64B35','#E87A54','#FEBC7D','#FFD4A3')
)
p[[1]] <- p[[1]]+theme(legend.position = "top",legend.direction = "vertical")
p

ggsave('output/联合分析_COAD_GSEA_up_TP53.pdf',p, width = 10,height = 10)

#多个通路经典可视化（DOWN）
# 确保从有效行中提取ID
valid_down_rows <- tail(dat_res_gsea_ordered[!is.na(dat_res_gsea_ordered$ID), ], 5)  # 取最后6个非NA通路
down_id <- valid_down_rows$ID

p <-gseaplot2(
  res_gsea,
  # 通路名
  geneSetID = down_id,
  # 是否展示p值表格
  pvalue_table = F,
  color= c('#104E95','#5E8FC4','#2D7DC8','#4DABD5','#9DC6E0')
)
#在图正上方展示通路名
p[[1]] <- p[[1]]+theme(legend.position = "top",legend.direction = "vertical")
p
ggsave('output/联合分析_COAD_GSEA_down_TP53.pdf', p, width = 10,height = 10)

# 基因高低分组（PTGS2）-----------------------------------------------------
# 正确提取PTGS2表达量（保持矩阵结构）
dat_expr_PTGS2 <- dat_expr[rownames(dat_expr) == "PTGS2", , drop = FALSE] %>% 
  t() %>% 
  as.data.frame()
# 高低分组
dat_group <- data.frame(
  row.names = colnames(dat_expr),
  sample = colnames(dat_expr),
  group = ifelse(dat_expr_PTGS2$PTGS2 > median(dat_expr_PTGS2$PTGS2),'High','Low')
)

# limma差异分析-----------------------------------------------------------------

# 创建模型矩阵
design <- model.matrix(~ 0 + factor(dat_group$group))
colnames(design) <- levels(factor(dat_group$group))
rownames(design) <- dat_group$sample

# 使用线性模型拟合表达数据
fit <- lmFit(dat_expr, design)

#为组间差异创建对照
contrasts <-c('High-Low') #一定要疾病组在前，对照组在后

#创建线性对比矩阵
cont_matrix <- makeContrasts(contrasts = contrasts, levels = design)

#对拟合的线性模型进行再次拟合
fit2 <- contrasts.fit(fit, cont_matrix)

# Bayes调整
fit2 <- eBayes(fit2)

#提取差异分析结果
dat_res_diff <- topTable(fit2, coef = contrasts, n = Inf) %>% na.omit()

# GSEA分析----------------------------------------------------------------------
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggridges)

#将基因名与LogFC对应起来
logFC_all_gene <- rlang::set_names(dat_res_diff$logFC, rownames(dat_res_diff))
#按照LogFC对基因进行排序
logFC_all_gene <- sort(logFC_all_gene, decreasing = T)
#基因集（GSEA一般用C2）
geneset_c2 <- read.gmt('input/c2.all.v2024.1.Hs.symbols.gmt')

#GSEA分析
res_gsea <- GSEA(
  logFC_all_gene,
  # 基因集
  TERM2GENE = geneset_c2,
  seed= 2025,
  # p值矫正方法
  pAdjustMethod = 'BH',
  # p值阈值
  pvalueCutoff= 0.05,
  # 增加置换次数
  nPermSimple = 1000,
  # 更准确地估计极低P值
  eps = 0  
)
# 提取GSEA分析结果
dat_res_gsea <- as.data.frame(res_gsea)
dat_res_gsea_ordered <- dat_res_gsea[order(dat_res_gsea$NES, decreasing = T),]

#输入GSEA分析结果
write.csv(dat_res_gsea, file = 'output/联合分析_COAD_tpm_GSEA_PTGS2_result.csv', row.names = F)

# 多个通路经典可视化（UP）
# 可以多个通路画在一张图上，但是不好看，感兴趣可以自行探索
up_id <- dat_res_gsea_ordered[1:5, ]$ID
p<-gseaplot2(
  res_gsea,
  # 通路名
  geneSetID = up_id,
  #是否展示p值表格
  pvalue_table = F,
  color= c('#C22E1D','#E64B35','#E87A54','#FEBC7D','#FFD4A3')
)
p[[1]] <- p[[1]]+theme(legend.position = "top",legend.direction = "vertical")
p

ggsave('output/联合分析_COAD_GSEA_up_PTGS2.pdf',p, width = 10,height = 10)

#多个通路经典可视化（DOWN）
# 确保从有效行中提取ID
valid_down_rows <- tail(dat_res_gsea_ordered[!is.na(dat_res_gsea_ordered$ID), ], 5)  # 取最后6个非NA通路
down_id <- valid_down_rows$ID

p <-gseaplot2(
  res_gsea,
  # 通路名
  geneSetID = down_id,
  # 是否展示p值表格
  pvalue_table = F,
  color= c('#104E95','#5E8FC4','#2D7DC8','#4DABD5','#9DC6E0')
)
#在图正上方展示通路名
p[[1]] <- p[[1]]+theme(legend.position = "top",legend.direction = "vertical")
p
ggsave('output/联合分析_COAD_GSEA_down_PTGS2.pdf', p, width = 10,height = 10)

# 基因高低分组（TIMP1为例）-----------------------------------------------------
# 正确提取TIMP1表达量（保持矩阵结构）
dat_expr_TIMP1 <- dat_expr[rownames(dat_expr) == "TIMP1", , drop = FALSE] %>% 
  t() %>% 
  as.data.frame()
# 高低分组
dat_group <- data.frame(
  row.names = colnames(dat_expr),
  sample = colnames(dat_expr),
  group = ifelse(dat_expr_TIMP1$TIMP1 > median(dat_expr_TIMP1$TIMP1),'High','Low')
)

# limma差异分析-----------------------------------------------------------------

# 创建模型矩阵
design <- model.matrix(~ 0 + factor(dat_group$group))
colnames(design) <- levels(factor(dat_group$group))
rownames(design) <- dat_group$sample

# 使用线性模型拟合表达数据
fit <- lmFit(dat_expr, design)

#为组间差异创建对照
contrasts <-c('High-Low') #一定要疾病组在前，对照组在后

#创建线性对比矩阵
cont_matrix <- makeContrasts(contrasts = contrasts, levels = design)

#对拟合的线性模型进行再次拟合
fit2 <- contrasts.fit(fit, cont_matrix)

# Bayes调整
fit2 <- eBayes(fit2)

#提取差异分析结果
dat_res_diff <- topTable(fit2, coef = contrasts, n = Inf) %>% na.omit()

# GSEA分析----------------------------------------------------------------------
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggridges)

#将基因名与LogFC对应起来
logFC_all_gene <- rlang::set_names(dat_res_diff$logFC, rownames(dat_res_diff))
#按照LogFC对基因进行排序
logFC_all_gene <- sort(logFC_all_gene, decreasing = T)
#基因集（GSEA一般用C2）
geneset_c2 <- read.gmt('input/c2.all.v2024.1.Hs.symbols.gmt')

#GSEA分析
res_gsea <- GSEA(
  logFC_all_gene,
  # 基因集
  TERM2GENE = geneset_c2,
  seed= 2025,
  # p值矫正方法
  pAdjustMethod = 'BH',
  # p值阈值
  pvalueCutoff= 0.05,
  # 增加置换次数
  nPermSimple = 1000,
  # 更准确地估计极低P值
  eps = 0  
)
# 提取GSEA分析结果
dat_res_gsea <- as.data.frame(res_gsea)
dat_res_gsea_ordered <- dat_res_gsea[order(dat_res_gsea$NES, decreasing = T),]

#输入GSEA分析结果
write.csv(dat_res_gsea, file = 'output/联合分析_COAD_tpm_GSEA_TIMP1_result.csv', row.names = F)

# 多个通路经典可视化（UP）
# 可以多个通路画在一张图上，但是不好看，感兴趣可以自行探索
up_id <- dat_res_gsea_ordered[1:5, ]$ID
p<-gseaplot2(
  res_gsea,
  # 通路名
  geneSetID = up_id,
  #是否展示p值表格
  pvalue_table = F,
  color= c('#C22E1D','#E64B35','#E87A54','#FEBC7D','#FFD4A3')
)
p[[1]] <- p[[1]]+theme(legend.position = "top",legend.direction = "vertical")
p

ggsave('output/联合分析_COAD_GSEA_up_TIMP1.pdf',p, width = 10,height = 10)

#多个通路经典可视化（DOWN）
# 确保从有效行中提取ID
valid_down_rows <- tail(dat_res_gsea_ordered[!is.na(dat_res_gsea_ordered$ID), ], 5)  # 取最后6个非NA通路
down_id <- valid_down_rows$ID

p <-gseaplot2(
  res_gsea,
  # 通路名
  geneSetID = down_id,
  # 是否展示p值表格
  pvalue_table = F,
  color= c('#104E95','#5E8FC4','#2D7DC8','#4DABD5','#9DC6E0')
)
#在图正上方展示通路名
p[[1]] <- p[[1]]+theme(legend.position = "top",legend.direction = "vertical")
p
ggsave('output/联合分析_COAD_GSEA_down_TIMP1.pdf', p, width = 10,height = 10)