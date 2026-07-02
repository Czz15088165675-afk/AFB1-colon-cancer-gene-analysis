rm(list = ls())
library(tidyverse)
library(glmnet)
library(ggplot2)
train_expr <- read.table('ML/InputData/COAD_Training_expr.txt',
                         header = T, sep = "\t", row.names = 1,check.names = F,stringsAsFactors = F)
train_group <- read.table('ML/InputData/COAD_Training_class.txt',
                          header = T, sep = "\t", row.names = 1,check.names = F,stringsAsFactors = F)
hub_genes <- read.csv('input/联合分析_COAD_tpm_hub_gene.csv')
colnames(train_group)[1] <- 'group'
train_group$group <- ifelse(train_group$group == '0', 'normal', 'tumor')

# 用于LASSO分析的基因不能超过样本数量的一半

# LASSO可视化------------------------------------------------------------------------
# 使用hub_gene中的基因名提取dat_expr中的行,需要确保hub_gene中的基因名与dat_expr的行名完全匹配
hub_gene_names <- hub_genes$Gene_Symbol
train_expr <- train_expr[hub_gene_names, ] %>%
  na.omit() %>% t() %>% as.data.frame()

# LASSO回归分析
set.seed(2025) #种子
fit_lasso <- glmnet(train_expr,
                    train_group$group,
                    # 结局为二分类变量
                    family = 'binomial',
                    prob.model = T,
                    # elasticnet混合参数，为1表示LASSO
                    alpha = 1)

# LASSO变量轨迹图
pdf(file = 'output/COAD_LASSO_track_trainML.pdf', width = 6, height = 5)
plot(
  fit_lasso,
  # x轴为log(lambda)
  xvar = 'lambda',
  # 不展示基因标签
  label = F,
  # 坐标轴标签
  xlab = 'Log lambda',
  ylab = 'Coefficient'
)
dev.off()

# LASSO筛选，交叉验证LASSO回归
fit_cv_lasso <- cv.glmnet(
  as.matrix(train_expr),
  train_group$group,
  nfolds = 10,  # 十折交叉验证
  family = 'binomial'  # 二分类问题
)

# 绘制 LASSO 系数筛选图
pdf(file = 'output/COAD_LASSO_coef_trainML.pdf', width = 6, height = 5)
plot(
  fit_cv_lasso,
  xlab = 'Log lambda',
  ylab = 'Binomial Deviance'
)
dev.off()

# LASSO回归系数
coef_lasso <- coef(fit_cv_lasso, s = 'lambda.min') %>%
  as.matrix() %>%
  as.data.frame() %>%
  filter(s1 != 0)
hub_gene_lasso <- rownames(coef_lasso)[-1]
coef_lasso <- coef_lasso[-1, ]
saveRDS(hub_gene_lasso, file = 'output/COAD_diag_gene_lasso_trainML.Rds')

# LDA可视化---------------------------------------------------------------------
library(MASS)
#install.packages('ggordiplots')
library(ggordiplots)

train_expr <- read.table('ML/InputData/COAD_Training_expr.txt',
                         header = T, sep = "\t", row.names = 1,check.names = F,stringsAsFactors = F)
train_expr_LDA <- train_expr[hub_gene_lasso, ]%>%
  na.omit() %>% t() %>% as.data.frame()

# 定义labels类别标签
class_labels <- factor(train_group$group)
# gene_data <- gene_expression[, -ncol(gene_expression)]
set.seed(2025) # 设置随机种子
# 构造LDA模型
lda_model <- lda(class_labels ~ ., data = train_expr_LDA,prior = rep(1,2)/2)
# 查看模型摘要
summary(lda_model)
lda_model

lda_values <- predict(lda_model)
plot_data <- data.frame(LD1 = lda_values$x[,1],
                        Group = train_group$group)

p <- ggplot(plot_data, aes(x = Group, y = LD1)) +
  geom_jitter(width = 0.2, height = 0, aes(color = Group)) +  # 使用Group变量来映射颜色
  scale_color_manual(values = c("#4DBBD5", "#FE6764")) +  # 手动设置颜色
  theme_bw() +
  theme(axis.text.y = element_text(face = "italic"),  
        plot.title = element_text(hjust = 0.5, size = 14)) +
  labs(x = "Group", 
       y = "LD1 Score",
       title = "Genes' Score Distributions of LDA",
       color = "Group")
print(p)

ggsave(file = 'output/COAD_LDA_jitter_trainML.pdf', p, width = 8, height = 8)

# 获取各基因对应于第一个判别方向上的投影长度绝对值作为衡量标准之一
importance_scores <- abs(coef(lda_model)[ ,1])

# 排序找出最重要的几个基因
top_genes <- names(sort(importance_scores, decreasing = TRUE))[1:21]
print(top_genes)

# 创建数据框方便 ggplot2 绘图
gene_importance <- data.frame(
  Gene = factor(top_genes, levels = rev(top_genes)),  # rev() 使基因按重要性从高到低排列
  Score = importance_scores[top_genes]
)

# 使用 ggplot2 绘制横向条形图
p <- ggplot(gene_importance, aes(x = Score, y = Gene, fill = Score)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_gradient(low = "#FFB3B3", high = "#C22E1D") +  # 颜色渐变
  labs(x = "Importance Score (|LD1 Coefficient|)",
       y = "Gene",
       title = "Gene' Importance by LDA"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(face = "italic"),  # 基因名用斜体
    plot.title = element_text(hjust = 0.5,  # 水平居中 (0=左对齐, 0.5=居中, 1=右对齐)
                              size = 14 )
  )
ggsave(file = 'output/COAD_LDA_barplot_trainML.pdf', p, width = 8, height = 8)

