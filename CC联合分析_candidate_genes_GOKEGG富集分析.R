rm(list = ls())
library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(ggplot2)
library(enrichplot)
library(GOplot)
candidate_genes <- readRDS('output/联合分析AFB1_COAD_tpm_candidate_gene.Rds')
dat_res_diff <- readRDS('output/联合分析_tpm_COAD_diff_res.Rds')

# COAD_GOKEGG分析 ---------------------------------------------------------------

# 基因名转换
dat_genelist <- bitr(candidate_genes,
                      fromType = 'SYMBOL',
                      toType = 'ENTREZID',
                      OrgDb = 'org.Hs.eg.db')

# 找出未映射的基因
unmapped_genes <- setdiff(candidate_genes, dat_genelist$SYMBOL)
print(unmapped_genes)

# 剔除未映射的基因
valid_genes <- setdiff(candidate_genes, unmapped_genes)
print(valid_genes)

# 重新进行基因名转换
dat_genelist <- bitr(valid_genes, fromType = 'SYMBOL', toType = 'ENTREZID', OrgDb = 'org.Hs.eg.db')

# GO分析
res_go_DEGs <- enrichGO(
  gene = dat_genelist$ENTREZID,
  OrgDb = org.Hs.eg.db,
  # BP、CC、MF都要
  ont = 'all',
  # p值矫正方法
  pAdjustMethod = 'BH',
  # p值和q值阈值
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.1,
  # 基因ID转换为基因名
  readable = T
)

# KEGG分析
res_kegg_DEGs <- enrichKEGG(
  gene = dat_genelist$ENTREZID,
  organism = 'hsa',
  # p值矫正方法
  pAdjustMethod = 'BH',
  # p值和q值阈值
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.1
) %>%
  # 基因ID转换为基因名
  setReadable(OrgDb = org.Hs.eg.db, keyType = 'ENTREZID')

# 提取GO分析结果
dat_res_go_DEGs <- as.data.frame(res_go_DEGs)
# BP、CC、MF各取top10的条目（按p值）
dat_res_go_DEGs0 <- rbind(
  dat_res_go_DEGs %>%
    dplyr::filter(ONTOLOGY == 'BP') %>%
    .[1:10, ],
  dat_res_go_DEGs %>%
    dplyr::filter(ONTOLOGY == 'CC') %>%
    .[1:10, ],
  dat_res_go_DEGs %>%
    dplyr::filter(ONTOLOGY == 'MF') %>%
    .[1:10, ]
) %>%
  na.omit()
# 提取KEGG分析结果
dat_res_kegg_DEGs <- as.data.frame(res_kegg_DEGs)
# KEGG取top10的条目（按p值）
dat_res_kegg_DEGs0 <- dat_res_kegg_DEGs[1:10, ] %>%
  na.omit()

# 输出GOKEGG分析结果
write.csv(dat_res_go_DEGs0, file = 'output//联合分析_COAD_tpm_GO_result.csv', row.names = F)
write.csv(dat_res_kegg_DEGs0, file = 'output/联合分析_COAD_tpm_KEGG_result.csv', row.names = F)


# KEGG柱状图 ---------------------------------------------------------------
p <- barplot(
  res_kegg_DEGs,
  showCategory = 10,
  color = 'pvalue',
  label_format = 40
) +
  scale_fill_gradient(
    high = '#0077CC',
    low = '#E64B35'
  ) + 
  labs(fill = '-log10(P Value)')

ggsave(file = 'output/联合分析_COAD_KEGG_barplot.pdf', p, width = 6, height = 4)


# GO气泡图-----------------------------------------------------------------------------
p <- dotplot(
  res_go_DEGs,
  showCategory = 10,
  color = 'p.adjust',
  split = 'ONTOLOGY',
  label_format = 40
) +
  # 分面
  facet_grid(ONTOLOGY ~ ., scales = 'free') +
  scale_fill_gradient(
    high = '#0077CC',
    low = '#E64B35',
    limits = c(0, 0.05)
  )

ggsave(file = 'output/联合分析_COAD_GO_dotplot.pdf', p, width = 8, height = 12)


# GOKEGG联合logFC圈图 ---------------------------------------------------------------

# 将基因名与logFC对应起来
dat_DEGs_logFC <- data.frame(ID = dat_genelist$SYMBOL, logFC = dat_res_diff[dat_genelist$SYMBOL, 'logFC'])

# 提取对应列
dat_circ_go <- dat_res_go_DEGs0[ , c('ONTOLOGY', 'ID', 'Description', 'p.adjust', 'geneID')]
# 将基因的分隔符改为逗号\\,
dat_circ_go$geneID <- str_replace_all(dat_circ_go$geneID, '/', ',')
# 重新命名列名
colnames(dat_circ_go) <- c('Category', 'ID', 'Term', 'adj_pval', 'Genes')
# 计算zscore
dat_circ_go <- circle_dat(dat_circ_go, dat_DEGs_logFC)

# GO圈图
pdf(file = 'output/联合分析_COAD_GO_logFC_circle.pdf', width = 15, height = 8)
GOCircle(
  dat_circ_go,
  title = 'GO',
  # 可以选择是否展示表格
  table.legend = T,
  # zscore颜色
  zsc.col = c('#DC1000', 'white', '#0077CC'),
  # logFC颜色
  lfc.col = c('#DC1000', '#0077CC')
)
dev.off()


