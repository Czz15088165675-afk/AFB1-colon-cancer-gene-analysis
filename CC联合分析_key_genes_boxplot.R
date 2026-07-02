rm(list = ls())
library(tidyverse)
library(ggplot2)
library(ggpubr)
dat_expr <- readRDS('input/combat_tpm.Rds')
dat_group <- readRDS('input/联合tpm_group.Rds')
key_gene <- c('AURKA','TP53','PTGS2','TIMP1')

# COAD分组比较图 ---------------------------------------------------------------
# 确保dat_expr1的行名与key_genes中的基因名匹配
rownames(dat_expr) <- make.names(rownames(dat_expr)) # 确保行名是有效的变量名

# 使用key_gene中的基因名提取dat_expr中的行,需要确保行名完全匹配
dat_expr_key <- dat_expr[key_gene, ] %>%
  na.omit() %>%
  t() %>%
  as.data.frame()

# 添加分组
dat_expr_key$group <- dat_group$group

# 分组比较图数据
long_dat_expr_key <- reshape2::melt(dat_expr_key)
colnames(long_dat_expr_key) <- c('group', 'gene', 'expr')
long_dat_expr_key$group <- factor(long_dat_expr_key$group, levels = c('normal', 'tumor'))

# 分组比较图
p <- ggplot(long_dat_expr_key, aes(gene, expr, fill = group)) +
  # 箱线图，不展示离群值
  geom_boxplot(outlier.color = NA) +
  # 小提琴图
  # geom_violin(scale = 'width') +
  # 添加显著性标志
  stat_compare_means(
    aes(group = group),
    # 显著性标志为星号
    label = 'p.signif',
    # 统计方法
    method = 'wilcox.test',
    # 非配对样本
    paired = F,
    # 显著性的cutoff和symbol
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c('***', '**', '*', 'ns')
    )
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = element_blank(), y = 'Expression', fill = 'Group') +
  scale_fill_manual(values = c('#0077cc', '#DC1000'))
print(p)
ggsave(file = 'output/联合分析_COAD_tpm_4key_boxplot.pdf', p, width = 6, height = 6)
