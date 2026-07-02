# CIBERSORT免疫浸润相关性棒棒糖图 ----------------------------------------------
dat_group_tumor <- dat_group[dat_group$group == 'tumor', ]
dat_expr_tumor <- dat_expr[, dat_group_tumor$sample] %>% as.data.frame()

# 提取疾病样本的免疫细胞浸润丰度
dat_res_cibersort_tumor <- dat_res_cibersort[colnames(dat_expr_tumor), ]

# 计算AURKA相关性---------------------------------------------------------------
cor_res_cibersort_AURKA <- psych::corr.test(t(dat_expr_tumor['AURKA', ]), 
                                            dat_res_cibersort_tumor,
                                            # 统计方法和p值校正方法
                                            method = 'spearman',
                                            adjust = 'BH')

# 整理相关性数据
cor_res_cibersort_AURKA <- data.frame(
  cell = colnames(dat_res_cibersort_tumor),
  cor = as.vector(cor_res_cibersort_AURKA$r),
  pvalue = as.vector(cor_res_cibersort_AURKA$p),
  row.names = colnames(dat_res_cibersort_tumor)
)
cor_res_cibersort_AURKA <- cor_res_cibersort_AURKA %>%
  # 加一列相关性的绝对值
  dplyr::mutate(cor_abs = abs(cor)) %>%
  dplyr::filter(pvalue < 0.05) %>%
  dplyr::arrange(desc(cor))
cor_res_cibersort_AURKA$cell <- factor(cor_res_cibersort_AURKA$cell, levels = cor_res_cibersort_AURKA$cell)

# 相关性棒棒糖图
p <- ggplot(cor_res_cibersort_AURKA,
            aes(cell, cor, color = pvalue, size = cor_abs)) +
  geom_segment(aes(xend = cell, yend = 0),
               color = 'black',
               linewidth = 0) +
  geom_point(stat = 'identity') +
  # 水平线
  geom_hline(yintercept = 0) +
  theme_bw() +
  # xy轴颠倒
  coord_flip() +
  labs(x = element_blank(), y = 'Correlation', size = '|Correlation|') +
  scale_color_gradient(
    low = '#E64B35',
    high = '#0077CC',
    limits = c(0, 0.05)
  )
p

# 保存图形
ggsave(file = 'output/联合分析_COAD_CIBERSORT_corr_lollipop_AURKA.pdf', p, width = 6, height = 6)

# 计算TP53相关性
cor_res_cibersort_TP53 <- psych::corr.test(t(dat_expr_tumor['TP53', ]), 
                                            dat_res_cibersort_tumor,
                                            # 统计方法和p值校正方法
                                            method = 'spearman',
                                            adjust = 'BH')

# 整理相关性数据
cor_res_cibersort_TP53 <- data.frame(
  cell = colnames(dat_res_cibersort_tumor),
  cor = as.vector(cor_res_cibersort_TP53$r),
  pvalue = as.vector(cor_res_cibersort_TP53$p),
  row.names = colnames(dat_res_cibersort_tumor)
)
cor_res_cibersort_TP53 <- cor_res_cibersort_TP53 %>%
  # 加一列相关性的绝对值
  dplyr::mutate(cor_abs = abs(cor)) %>%
  dplyr::filter(pvalue < 0.05) %>%
  dplyr::arrange(desc(cor))
cor_res_cibersort_TP53$cell <- factor(cor_res_cibersort_TP53$cell, levels = cor_res_cibersort_TP53$cell)

# 相关性棒棒糖图
p <- ggplot(cor_res_cibersort_TP53,
            aes(cell, cor, color = pvalue, size = cor_abs)) +
  geom_segment(aes(xend = cell, yend = 0),
               color = 'black',
               linewidth = 0) +
  geom_point(stat = 'identity') +
  # 水平线
  geom_hline(yintercept = 0) +
  theme_bw() +
  # xy轴颠倒
  coord_flip() +
  labs(x = element_blank(), y = 'Correlation', linewidth = '|Correlation|') +
  scale_color_gradient(
    low = '#E64B35',
    high = '#0077CC',
    limits = c(0, 0.05)
  )
p

# 保存图形
ggsave(file = 'output/联合分析_COAD_CIBERSORT_corr_lollipop_TP53.pdf', p, width = 6, height = 6)

# CIBERSORT免疫浸润相关性棒棒糖图 ---------------------------------------------------------------
dat_group_tumor <- dat_group[dat_group$group == 'tumor', ]
dat_expr_tumor <- dat_expr[, dat_group_tumor$sample] %>% as.data.frame()

# 提取疾病样本的免疫细胞浸润丰度
dat_res_cibersort_tumor <- dat_res_cibersort[colnames(dat_expr_tumor), ]

# 计算PTGS2相关性---------------------------------------------------------------
cor_res_cibersort_PTGS2 <- psych::corr.test(t(dat_expr_tumor['PTGS2', ]), 
                                            dat_res_cibersort_tumor,
                                            # 统计方法和p值校正方法
                                            method = 'spearman',
                                            adjust = 'BH')

# 整理相关性数据
cor_res_cibersort_PTGS2 <- data.frame(
  cell = colnames(dat_res_cibersort_tumor),
  cor = as.vector(cor_res_cibersort_PTGS2$r),
  pvalue = as.vector(cor_res_cibersort_PTGS2$p),
  row.names = colnames(dat_res_cibersort_tumor)
)
cor_res_cibersort_PTGS2 <- cor_res_cibersort_PTGS2 %>%
  # 加一列相关性的绝对值
  dplyr::mutate(cor_abs = abs(cor)) %>%
  dplyr::filter(pvalue < 0.05) %>%
  dplyr::arrange(desc(cor))
cor_res_cibersort_PTGS2$cell <- factor(cor_res_cibersort_PTGS2$cell, levels = cor_res_cibersort_PTGS2$cell)

# 相关性棒棒糖图
p <- ggplot(cor_res_cibersort_PTGS2,
            aes(cell, cor, color = pvalue, size = cor_abs)) +
  geom_segment(aes(xend = cell, yend = 0),
               color = 'black',
               linewidth = 0) +
  geom_point(stat = 'identity') +
  # 水平线
  geom_hline(yintercept = 0) +
  theme_bw() +
  # xy轴颠倒
  coord_flip() +
  labs(x = element_blank(), y = 'Correlation', size = '|Correlation|') +
  scale_color_gradient(
    low = '#E64B35',
    high = '#0077CC',
    limits = c(0, 0.05)
  )
p

# 保存图形
ggsave(file = 'output/联合分析_COAD_CIBERSORT_corr_lollipop_PTGS2.pdf', p, width = 6, height = 6)

# 计算相关性(TIMP1)
cor_res_cibersort_TIMP1 <- psych::corr.test(t(dat_expr_tumor['TIMP1', ]), 
                                            dat_res_cibersort_tumor,
                                            # 统计方法和p值校正方法
                                            method = 'spearman',
                                            adjust = 'BH')

# 整理相关性数据
cor_res_cibersort_TIMP1 <- data.frame(
  cell = colnames(dat_res_cibersort_tumor),
  cor = as.vector(cor_res_cibersort_TIMP1$r),
  pvalue = as.vector(cor_res_cibersort_TIMP1$p),
  row.names = colnames(dat_res_cibersort_tumor)
)
cor_res_cibersort_TIMP1 <- cor_res_cibersort_TIMP1 %>%
  # 加一列相关性的绝对值
  dplyr::mutate(cor_abs = abs(cor)) %>%
  dplyr::filter(pvalue < 0.05) %>%
  dplyr::arrange(desc(cor))
cor_res_cibersort_TIMP1$cell <- factor(cor_res_cibersort_TIMP1$cell, levels = cor_res_cibersort_TIMP1$cell)

# 相关性棒棒糖图
p <- ggplot(cor_res_cibersort_TIMP1,
            aes(cell, cor, color = pvalue, size = cor_abs)) +
  geom_segment(aes(xend = cell, yend = 0),
               color = 'black',
               linewidth = 0) +
  geom_point(stat = 'identity') +
  # 水平线
  geom_hline(yintercept = 0) +
  theme_bw() +
  # xy轴颠倒
  coord_flip() +
  labs(x = element_blank(), y = 'Correlation', size = '|Correlation|') +
  scale_color_gradient(
    low = '#E64B35',
    high = '#0077CC',
    limits = c(0, 0.05)
  )
p

# 保存图形
ggsave(file = 'output/联合分析_COAD_CIBERSORT_corr_lollipop_TIMP1.pdf', p, width = 6, height = 6)
