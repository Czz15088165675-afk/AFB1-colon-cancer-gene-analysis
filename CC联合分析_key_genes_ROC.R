rm(list=ls())
# 加载必要的 R 包
library(pROC)
library(ggplot2)
library(dplyr)

# 训练集------------------------------------------------------------------------
dat_expr_train <- readRDS('input/combat_tpm.Rds')
dat_group_train <- readRDS('input/联合tpm_group.Rds')
key_genes <- c("AURKA","TP53","PTGS2","TIMP1")
dat_expr_train_key <- dat_expr_train[key_genes, ] %>% t() %>% as.data.frame()
dat_expr_train_key$group <- dat_group_train$group

# ROC分析-----------------------------------------------------------------------
# keygene
roc_res_gene <- roc(group ~ AURKA + TP53 + PTGS2 + TIMP1,
                    data = dat_expr_train_key,
                    # 计算AUC和置信区间
                    auc = T,
                    ci = T)

#整理敏感性和特异性数据
dat_roc_plot_gene <- rbind(
  data.frame(
    specificity = roc_res_gene$AURKA$specificities,
    sensitivity = roc_res_gene$AURKA$sensitivities,
    gene = 'AURKA'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TP53$specificities,
    sensitivity = roc_res_gene$TP53$sensitivities,
    gene = 'TP53'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$PTGS2$specificities,
    sensitivity = roc_res_gene$PTGS2$sensitivities,
    gene = 'PTGS2'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TIMP1$specificities,
    sensitivity = roc_res_gene$TIMP1$sensitivities,
    gene = 'TIMP1'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity)
)

#绘制ROC曲线--------------------------------------------------------------------
p <- ggplot(dat_roc_plot_gene,
            aes(1 - specificity, sensitivity, color = gene)) +
  geom_line() +
  # 添加对角线
  geom_abline(
    # 斜率
    slope = 1,
    # 截距
    intercept = 0,
    color = 'grey',
    lty = 'dashed'
  ) +
  # 展示AUC值和置信区间
  annotate(
    'text',
    label = paste0(
      'AUC(AURKA) = ',
      round(roc_res_gene$AURKA$auc, 3),
      ' (',
      round(roc_res_gene$AURKA$ci[1], 3),
      '-',
      round(roc_res_gene$AURKA$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.2,
    color = '#FA7182'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TP53) = ',
      round(roc_res_gene$TP53$auc, 3),
      ' (',
      round(roc_res_gene$TP53$ci[1], 3),
      '-',
      round(roc_res_gene$TP53$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.15,
    color = '#F39B7F'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(PTGS2) = ',
      round(roc_res_gene$PTGS2$auc, 3),
      ' (',
      round(roc_res_gene$PTGS2$ci[1], 3),
      '-',
      round(roc_res_gene$PTGS2$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.1,
    color = '#67CC89'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TIMP1) = ',
      round(roc_res_gene$TIMP1$auc, 3),
      ' (',
      round(roc_res_gene$TIMP1$ci[1], 3),
      '-',
      round(roc_res_gene$TIMP1$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.05,
    color = '#7FA1E5'
  ) +
  theme_bw() +
  # 固定xy轴比例
  coord_fixed() +
  labs(x = '1-Specificity (FPR)', y = 'Sensitivity (TPR)')+
  scale_color_manual(values = c('#FA7182', '#67CC89', '#7FA1E5', '#F39B7F'))

ggsave(file = 'output/联合分析_COAD_train_ROC.pdf', p, height = 6, width = 6)

# 验证集（单独，GSE39582）------------------------------------------------------------------------
dat_expr_vali1 <- read.table('input/COAD_Testing_expr2.txt')
dat_group_vali1 <- read.table('input/COAD_Testing_class2.txt',header = T)
colnames(dat_group_vali1)[3] <- 'group'
dat_group_vali1$group <- ifelse(dat_group_vali1$group == '0', 'normal', 'tumor')
dat_expr_vali1_key <- dat_expr_vali1[key_genes, ] %>% t() %>% as.data.frame()
dat_expr_vali1_key$group <- dat_group_vali1$group

# ROC分析-----------------------------------------------------------------------
# keygene
roc_res_gene <- roc(group ~ AURKA + TP53 + PTGS2 + TIMP1,
                    data = dat_expr_vali1_key,
                    # 计算AUC和置信区间
                    auc = T,
                    ci = T)

#整理敏感性和特异性数据
dat_roc_plot_gene <- rbind(
  data.frame(
    specificity = roc_res_gene$AURKA$specificities,
    sensitivity = roc_res_gene$AURKA$sensitivities,
    gene = 'AURKA'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TP53$specificities,
    sensitivity = roc_res_gene$TP53$sensitivities,
    gene = 'TP53'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$PTGS2$specificities,
    sensitivity = roc_res_gene$PTGS2$sensitivities,
    gene = 'PTGS2'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TIMP1$specificities,
    sensitivity = roc_res_gene$TIMP1$sensitivities,
    gene = 'TIMP1'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity)
)

#绘制ROC曲线--------------------------------------------------------------------
p <- ggplot(dat_roc_plot_gene,
            aes(1 - specificity, sensitivity, color = gene)) +
  geom_line() +
  # 添加对角线
  geom_abline(
    # 斜率
    slope = 1,
    # 截距
    intercept = 0,
    color = 'grey',
    lty = 'dashed'
  ) +
  # 展示AUC值和置信区间
  annotate(
    'text',
    label = paste0(
      'AUC(AURKA) = ',
      round(roc_res_gene$AURKA$auc, 3),
      ' (',
      round(roc_res_gene$AURKA$ci[1], 3),
      '-',
      round(roc_res_gene$AURKA$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.2,
    color = '#FA7182'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TP53) = ',
      round(roc_res_gene$TP53$auc, 3),
      ' (',
      round(roc_res_gene$TP53$ci[1], 3),
      '-',
      round(roc_res_gene$TP53$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.15,
    color = '#F39B7F'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(PTGS2) = ',
      round(roc_res_gene$PTGS2$auc, 3),
      ' (',
      round(roc_res_gene$PTGS2$ci[1], 3),
      '-',
      round(roc_res_gene$PTGS2$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.1,
    color = '#67CC89'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TIMP1) = ',
      round(roc_res_gene$TIMP1$auc, 3),
      ' (',
      round(roc_res_gene$TIMP1$ci[1], 3),
      '-',
      round(roc_res_gene$TIMP1$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.05,
    color = '#7FA1E5'
  ) +
  theme_bw() +
  # 固定xy轴比例
  coord_fixed() +
  labs(x = '1-Specificity (FPR)', y = 'Sensitivity (TPR)')+
  scale_color_manual(values = c('#FA7182', '#67CC89', '#7FA1E5', '#F39B7F'))

ggsave(file = 'output/联合分析_COAD_vali1_ROC.pdf', p, height = 6, width = 6)

# 验证集（单独，GSE37182）------------------------------------------------------------------------
dat_expr_vali1 <- read.table('input/COAD_Testing_expr3.txt')
dat_group_vali1 <- read.table('input/COAD_Testing_class3.txt',header = T)
colnames(dat_group_vali1)[3] <- 'group'
dat_group_vali1$group <- ifelse(dat_group_vali1$group == '0', 'normal', 'tumor')
dat_expr_vali1_key <- dat_expr_vali1[key_genes, ] %>% t() %>% as.data.frame()
dat_expr_vali1_key$group <- dat_group_vali1$group

# ROC分析-----------------------------------------------------------------------
# keygene
roc_res_gene <- roc(group ~ AURKA + TP53 + PTGS2 + TIMP1,
                    data = dat_expr_vali1_key,
                    # 计算AUC和置信区间
                    auc = T,
                    ci = T)

#整理敏感性和特异性数据
dat_roc_plot_gene <- rbind(
  data.frame(
    specificity = roc_res_gene$AURKA$specificities,
    sensitivity = roc_res_gene$AURKA$sensitivities,
    gene = 'AURKA'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TP53$specificities,
    sensitivity = roc_res_gene$TP53$sensitivities,
    gene = 'TP53'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$PTGS2$specificities,
    sensitivity = roc_res_gene$PTGS2$sensitivities,
    gene = 'PTGS2'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TIMP1$specificities,
    sensitivity = roc_res_gene$TIMP1$sensitivities,
    gene = 'TIMP1'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity)
)

#绘制ROC曲线--------------------------------------------------------------------
p <- ggplot(dat_roc_plot_gene,
            aes(1 - specificity, sensitivity, color = gene)) +
  geom_line() +
  # 添加对角线
  geom_abline(
    # 斜率
    slope = 1,
    # 截距
    intercept = 0,
    color = 'grey',
    lty = 'dashed'
  ) +
  # 展示AUC值和置信区间
  annotate(
    'text',
    label = paste0(
      'AUC(AURKA) = ',
      round(roc_res_gene$AURKA$auc, 3),
      ' (',
      round(roc_res_gene$AURKA$ci[1], 3),
      '-',
      round(roc_res_gene$AURKA$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.2,
    color = '#FA7182'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TP53) = ',
      round(roc_res_gene$TP53$auc, 3),
      ' (',
      round(roc_res_gene$TP53$ci[1], 3),
      '-',
      round(roc_res_gene$TP53$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.15,
    color = '#F39B7F'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(PTGS2) = ',
      round(roc_res_gene$PTGS2$auc, 3),
      ' (',
      round(roc_res_gene$PTGS2$ci[1], 3),
      '-',
      round(roc_res_gene$PTGS2$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.1,
    color = '#67CC89'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TIMP1) = ',
      round(roc_res_gene$TIMP1$auc, 3),
      ' (',
      round(roc_res_gene$TIMP1$ci[1], 3),
      '-',
      round(roc_res_gene$TIMP1$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.05,
    color = '#7FA1E5'
  ) +
  theme_bw() +
  # 固定xy轴比例
  coord_fixed() +
  labs(x = '1-Specificity (FPR)', y = 'Sensitivity (TPR)')+
  scale_color_manual(values = c('#FA7182', '#67CC89', '#7FA1E5', '#F39B7F'))

ggsave(file = 'output/联合分析_COAD_vali2_ROC.pdf', p, height = 6, width = 6)

# 验证集（单独，GSE39582）------------------------------------------------------------------------
dat_expr_vali1 <- read.table('input/COAD_Testing_expr4.txt')
dat_group_vali1 <- read.table('input/COAD_Testing_class4.txt',header = T)
colnames(dat_group_vali1)[3] <- 'group'
dat_group_vali1$group <- ifelse(dat_group_vali1$group == '0', 'normal', 'tumor')
dat_expr_vali1_key <- dat_expr_vali1[key_genes, ] %>% t() %>% as.data.frame()
dat_expr_vali1_key$group <- dat_group_vali1$group

# ROC分析-----------------------------------------------------------------------
# keygene
roc_res_gene <- roc(group ~ AURKA + TP53 + PTGS2 + TIMP1,
                    data = dat_expr_vali1_key,
                    # 计算AUC和置信区间
                    auc = T,
                    ci = T)

#整理敏感性和特异性数据
dat_roc_plot_gene <- rbind(
  data.frame(
    specificity = roc_res_gene$AURKA$specificities,
    sensitivity = roc_res_gene$AURKA$sensitivities,
    gene = 'AURKA'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TP53$specificities,
    sensitivity = roc_res_gene$TP53$sensitivities,
    gene = 'TP53'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$PTGS2$specificities,
    sensitivity = roc_res_gene$PTGS2$sensitivities,
    gene = 'PTGS2'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TIMP1$specificities,
    sensitivity = roc_res_gene$TIMP1$sensitivities,
    gene = 'TIMP1'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity)
)

#绘制ROC曲线--------------------------------------------------------------------
p <- ggplot(dat_roc_plot_gene,
            aes(1 - specificity, sensitivity, color = gene)) +
  geom_line() +
  # 添加对角线
  geom_abline(
    # 斜率
    slope = 1,
    # 截距
    intercept = 0,
    color = 'grey',
    lty = 'dashed'
  ) +
  # 展示AUC值和置信区间
  annotate(
    'text',
    label = paste0(
      'AUC(AURKA) = ',
      round(roc_res_gene$AURKA$auc, 3),
      ' (',
      round(roc_res_gene$AURKA$ci[1], 3),
      '-',
      round(roc_res_gene$AURKA$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.2,
    color = '#FA7182'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TP53) = ',
      round(roc_res_gene$TP53$auc, 3),
      ' (',
      round(roc_res_gene$TP53$ci[1], 3),
      '-',
      round(roc_res_gene$TP53$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.15,
    color = '#F39B7F'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(PTGS2) = ',
      round(roc_res_gene$PTGS2$auc, 3),
      ' (',
      round(roc_res_gene$PTGS2$ci[1], 3),
      '-',
      round(roc_res_gene$PTGS2$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.1,
    color = '#67CC89'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TIMP1) = ',
      round(roc_res_gene$TIMP1$auc, 3),
      ' (',
      round(roc_res_gene$TIMP1$ci[1], 3),
      '-',
      round(roc_res_gene$TIMP1$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.05,
    color = '#7FA1E5'
  ) +
  theme_bw() +
  # 固定xy轴比例
  coord_fixed() +
  labs(x = '1-Specificity (FPR)', y = 'Sensitivity (TPR)')+
  scale_color_manual(values = c('#FA7182', '#67CC89', '#7FA1E5', '#F39B7F'))

ggsave(file = 'output/联合分析_COAD_vali3_ROC.pdf', p, height = 6, width = 6)

# 验证集（单独，GSE44076）------------------------------------------------------------------------
dat_expr_vali1 <- read.table('input/COAD_Testing_expr1.txt')
dat_group_vali1 <- read.table('input/COAD_Testing_class1.txt',header = T)
colnames(dat_group_vali1)[3] <- 'group'
dat_group_vali1$group <- ifelse(dat_group_vali1$group == '0', 'normal', 'tumor')
dat_expr_vali1_key <- dat_expr_vali1[key_genes, ] %>% t() %>% as.data.frame()
dat_expr_vali1_key$group <- dat_group_vali1$group

# ROC分析-----------------------------------------------------------------------
# keygene
roc_res_gene <- roc(group ~ AURKA + TP53 + PTGS2 + TIMP1,
                    data = dat_expr_vali1_key,
                    # 计算AUC和置信区间
                    auc = T,
                    ci = T)

#整理敏感性和特异性数据
dat_roc_plot_gene <- rbind(
  data.frame(
    specificity = roc_res_gene$AURKA$specificities,
    sensitivity = roc_res_gene$AURKA$sensitivities,
    gene = 'AURKA'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TP53$specificities,
    sensitivity = roc_res_gene$TP53$sensitivities,
    gene = 'TP53'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$PTGS2$specificities,
    sensitivity = roc_res_gene$PTGS2$sensitivities,
    gene = 'PTGS2'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity),
  data.frame(
    specificity = roc_res_gene$TIMP1$specificities,
    sensitivity = roc_res_gene$TIMP1$sensitivities,
    gene = 'TIMP1'
  ) %>%
    dplyr::arrange(desc(specificity), sensitivity)
)

#绘制ROC曲线--------------------------------------------------------------------
p <- ggplot(dat_roc_plot_gene,
            aes(1 - specificity, sensitivity, color = gene)) +
  geom_line() +
  # 添加对角线
  geom_abline(
    # 斜率
    slope = 1,
    # 截距
    intercept = 0,
    color = 'grey',
    lty = 'dashed'
  ) +
  # 展示AUC值和置信区间
  annotate(
    'text',
    label = paste0(
      'AUC(AURKA) = ',
      round(roc_res_gene$AURKA$auc, 3),
      ' (',
      round(roc_res_gene$AURKA$ci[1], 3),
      '-',
      round(roc_res_gene$AURKA$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.2,
    color = '#FA7182'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TP53) = ',
      round(roc_res_gene$TP53$auc, 3),
      ' (',
      round(roc_res_gene$TP53$ci[1], 3),
      '-',
      round(roc_res_gene$TP53$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.15,
    color = '#F39B7F'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(PTGS2) = ',
      round(roc_res_gene$PTGS2$auc, 3),
      ' (',
      round(roc_res_gene$PTGS2$ci[1], 3),
      '-',
      round(roc_res_gene$PTGS2$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.1,
    color = '#67CC89'
  ) +
  annotate(
    'text',
    label = paste0(
      'AUC(TIMP1) = ',
      round(roc_res_gene$TIMP1$auc, 3),
      ' (',
      round(roc_res_gene$TIMP1$ci[1], 3),
      '-',
      round(roc_res_gene$TIMP1$ci[3], 3),
      ')'
    ),
    x = 0.7,
    y = 0.05,
    color = '#7FA1E5'
  ) +
  theme_bw() +
  # 固定xy轴比例
  coord_fixed() +
  labs(x = '1-Specificity (FPR)', y = 'Sensitivity (TPR)')+
  scale_color_manual(values = c('#FA7182', '#67CC89', '#7FA1E5', '#F39B7F'))

ggsave(file = 'output/联合分析_COAD_vali4_ROC.pdf', p, height = 6, width = 6)