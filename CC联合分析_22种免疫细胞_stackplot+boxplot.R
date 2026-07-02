rm(list = ls())
library(CIBERSORT)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(ggcorrplot)
library(psych)
dat_expr <- readRDS('input/combat_tpm.Rds')
dat_group <- readRDS('input/联合tpm_group.Rds')
key_gene <- c('AURKA','TP53','PTGS2','TIMP1')

# CIBERSORT免疫浸润分析 ---------------------------------------------------------------

# CIBERSORT分析
dat_res_cibersort <- cibersort(
  # LM22免疫细胞
  LM22,
  as.matrix(dat_expr),
  # 排列次数
  perm = 100,
  # 当输入的表达谱为Count（整数）时选择F，其余情况均用T
  QN = T) %>%
  as.data.frame()

# 取免疫细胞浸润丰度数据
dat_res_cibersort <- dat_res_cibersort[, 1:22]
# 最后三列是p值、相关性和均方根误差，均不取

# 去除丰度均为零的细胞
dat_res_cibersort <- dat_res_cibersort[, colSums(dat_res_cibersort) > 0]


# CIBERSORT免疫浸润叠加柱状图 ---------------------------------------------------------------

# 整理叠加柱状图数据
dat_cibersort_stack <- dat_res_cibersort
dat_cibersort_stack$sample <- rownames(dat_cibersort_stack)
dat_cibersort_stack <- reshape2::melt(dat_cibersort_stack)
colnames(dat_cibersort_stack) <- c('sample', 'cell', 'score')
dat_cibersort_stack$sample <- factor(dat_cibersort_stack$sample,
                                     levels = unique(dat_cibersort_stack$sample))
dat_group$sample <- factor(dat_group$sample, levels = dat_group$sample)

# 叠加柱状图
p <- (
  ggplot(dat_cibersort_stack, aes(sample, score, fill = cell)) +
    geom_col(position = 'fill') +
    theme_classic() +
    theme(
      panel.border = element_blank(),
      panel.grid = element_blank(),
      axis.line = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    ) +
    labs(x = element_blank(), y = 'Relative Percentage', fill = 'Immune Cell') +
    scale_fill_manual(
      values = c(
        '#00A087',
        '#3C5488',
        '#F39B7F',
        '#8491B4',
        '#91D1C2',
        '#DC0000',
        '#7E6148',
        '#B09C85',
        '#0072B5',
        '#BC3C29',
        '#E18727',
        '#20854E',
        '#7876B1',
        '#6F99AD',
        '#FFDC91',
        '#EE4C97',
        '#3B4992',
        '#EE0000',
        '#008B45',
        '#631879',
        '#008280',
        '#BB0021'
      )
    )
) %>%
  aplot::insert_bottom(
    ggplot(dat_group, aes(sample, 'Group', fill = group)) +
      geom_tile() +
      theme_classic() +
      theme(
        panel.border = element_blank(),
        axis.line = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks = element_blank()
      ) +
      labs(x = element_blank(), y = element_blank(), fill = 'Group') +
      scale_fill_manual(values = c('#0077cc', '#DC1000')),
    height = 0.03
  )

ggsave(file = 'output/联合分析_COAD_CIBERSORT_stackplot.pdf', p, width = 15, height = 7)


# CIBERSORT免疫浸润分组比较图 ---------------------------------------------------------------

# 分组比较图数据
long_dat_cibersort <- dat_res_cibersort
long_dat_cibersort$group <- dat_group$group
long_dat_cibersort <- reshape2::melt(long_dat_cibersort)
colnames(long_dat_cibersort) = c('group', 'cell', 'score')
long_dat_cibersort$group <- factor(long_dat_cibersort$group, levels = c('normal', 'tumor'))

# 分组比较图
p <- ggplot(long_dat_cibersort, aes(cell, score, fill = group)) +
  # 箱线图，不显示离群值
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
  labs(x = element_blank(), y = 'Immune Infiltration', fill = 'Group') +
  scale_fill_manual(values = c('#0077cc', '#dc1000'))

ggsave(file = 'output/联合分析_COAD_CIBERSORT_boxplot.pdf', p, width = 12, height = 6)

