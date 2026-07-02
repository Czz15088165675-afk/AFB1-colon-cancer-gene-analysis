# limma包处理：limma包可分析处理后（对数化、标准化......）的数据
rm(list = ls())
setwd('D:/CZZD/学习/复现材料-ZQN/Fig.2')
library(tidyverse)
library(limma) 
library(ggplot2)
library(ggvenn)
dat_expr <- readRDS('input/combat_tpm.Rds') # tpm（Transcripts Per Million） 是一种标准化后的表达量度量方式
dat_group <- readRDS('input/联合tpm_group.Rds')

# 创建模型矩阵
design <- model.matrix( ~ 0 + factor(dat_group$group))
colnames(design) <- levels(factor(dat_group$group))
rownames(design) <- dat_group$sample

# 使用线性模型拟合表达数据
fit <- lmFit(dat_expr, design)

# 为组间差异创建对照
contrasts <- c('tumor-normal') # 一定要疾病组在前，对照组在后

# 创建线性对比矩阵
cont_matrix <- makeContrasts(contrasts = contrasts, levels = design)

# 对拟合的线性模型进行再次拟合
fit2 <- contrasts.fit(fit, cont_matrix)

# Bayes调整
fit2 <- eBayes(fit2)

# 提取差异分析结果
dat_res_diff <- topTable(fit2, coef = contrasts, n = Inf) %>% na.omit()

# 将为0的p值改成除0外最小的p值，以防止p值为0取不到对数
dat_res_diff$P.Value[dat_res_diff$P.Value == 0] <- min(dat_res_diff$P.Value[dat_res_diff$P.Value != 0])
dat_res_diff$adj.P.Val[dat_res_diff$adj.P.Val == 0] <- min(dat_res_diff$adj.P.Val[dat_res_diff$adj.P.Val != 0])

# 筛选差异基因的阈值（设置为0.5）
logFC_cutoff <- 0.5
dat_res_diff$change <- ifelse(
  dplyr::between(dat_res_diff$logFC, -logFC_cutoff, logFC_cutoff) |
    dat_res_diff$adj.P.Val >= 0.05,
  'Not',
  ifelse(dat_res_diff$logFC >= logFC_cutoff, 'Up', 'Down')
)
table(dat_res_diff$change)

# 差异基因
COAD_DEGs <- dat_res_diff %>%
  dplyr::filter(change != 'Not') %>%
  dplyr::arrange(desc(logFC)) %>%
  rownames()

# 火山图------------------------------------------------------------------------
colnames(dat_res_diff)
# 火山图数据并对值取负对数
dat_vocano <- dat_res_diff[, c('logFC','adj.P.Val','change')]
dat_vocano$logP <- -log10(dat_vocano$adj.P.Val)
dat_vocano$change <- factor(dat_vocano$change, levels = c('Down','Not','Up'))

# 标注top基因火山图
# 差异结果按升序排序
dat_res_diff <- dat_res_diff[order(dat_res_diff$logFC), ]
# 取Logfc最大的10个和最小的10个基因名
gene_top20 <- rownames(dat_res_diff)[c(1:10, (nrow(dat_res_diff)- 9):nrow(dat_res_diff))]
# 创建top20基因的差异表格
diff_top20_genes <- dat_vocano[gene_top20, ]
diff_top20_genes

p <- ggplot(dat_vocano, aes(logFC,logP,color = change))+
  geom_point(alpha = 0.6)+
  theme_bw()+
  labs(x ='LogFC', y ='-Log10(adj.p)',color='Change')+
  # 添加水平线和垂直线，线型均为虚线，位置分别在p值國值（的负对数）和正负LogFC國值
  geom_hline(yintercept = -log10(0.05),lty = 2)+
  geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff),lty = 2)+
  scale_x_continuous(limits = c(-7,7))+
  scale_color_manual(values = c('#005AB5', 'grey90', '#DC3220'))
#+
# 添加top10基因名标签，data为top10基因的差异表格，Label参数为top10基因的基因名向量
#ggrepel::geom_label_repel(data = diff_top20_genes,
#aes(label = gene_top20),
#size = 3,
#seed=2024,
#color="black")
print(p)
ggsave(file ='output/联合分析_vocano_COAD_limma.pdf',p,width = 10,height = 6)

# 数据保存----------------------------------------------------------------------
saveRDS(dat_res_diff, file = 'output/联合分析_tpm_COAD_diff_res.Rds')
saveRDS(COAD_DEGs,file ='output/联合分析_tpm_COAD_DEGs.Rds')
