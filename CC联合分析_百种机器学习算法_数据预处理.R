library(smotefamily)
library(dplyr)
dat_expr_COAD <- readRDS('input/combat_tpm.Rds')
dat_group_COAD <- readRDS('input/联合tpm_group.Rds')
hub_genes <- read.csv('input/联合分析_COAD_tpm_hub_gene.csv')
dat_expr_GSE21815 <- readRDS('input/GSE21815_expr_norm.Rds')
dat_group_GSE21815 <- readRDS('input/GSE21815_group.Rds')
dat_expr_GSE37182 <- readRDS('input/GSE37182_expr_norm.Rds')
dat_group_GSE37182 <- readRDS('input/GSE37182_group.Rds')
dat_expr_GSE44076 <- readRDS('input/GSE44076_expr_norm.Rds')
dat_group_GSE44076 <- readRDS('input/GSE44076_group.Rds')
dat_expr_GSE39582 <- readRDS('input/GSE39582_expr_norm.Rds')
dat_group_GSE39582 <- readRDS('input/GSE39582_group.Rds')

# 提取表达谱--------------------------------------------------------------------

# 将hub_genes转换为字符向量
hub_genes <- unlist(hub_genes)
# 提取存在于 dat_expr_COAD_norm 中的基因表达数据
dat_expr_hub_genes_TCGA <- dat_expr_COAD[hub_genes, ] %>% as.data.frame()
# 提取存在于 dat_expr_GSE21815 中的基因表达数据
dat_expr_hub_genes_GSE21815 <- dat_expr_GSE21815[hub_genes, ] %>% as.data.frame()
# 提取存在于dat_expr_GSE7182
dat_expr_hub_genes_GSE37182 <- dat_expr_GSE37182[hub_genes, ] %>% as.data.frame()
# 提取存在于 dat_expr_GSE39582 中的基因表达数据
dat_expr_hub_genes_GSE39582 <- dat_expr_GSE39582[hub_genes, ] %>% as.data.frame()
# 提取存在于 dat_expr_GSE44076 中的基因表达数据
dat_expr_hub_genes_GSE44076 <- dat_expr_GSE44076[hub_genes, ] %>% as.data.frame()

# 使用 na.omit 去除包含 NA 值的行
dat_expr_hub_genes_GSE21815 <- na.omit(dat_expr_hub_genes_GSE21815)
dat_expr_hub_genes_GSE37182 <- na.omit(dat_expr_hub_genes_GSE37182)
dat_expr_hub_genes_GSE39582 <- na.omit(dat_expr_hub_genes_GSE39582)
dat_expr_hub_genes_GSE44076 <- na.omit(dat_expr_hub_genes_GSE44076)

# 处理分组数据
# 分组转换
dat_group_COAD$group <- ifelse(dat_group_COAD$group == 'normal', '0', '1')
dat_group_GSE21815$group <- ifelse(dat_group_GSE21815$group == 'normal', '0', '1')
dat_group_GSE37182$group <- ifelse(dat_group_GSE37182$group == 'normal', '0', '1')
dat_group_GSE39582$group <- ifelse(dat_group_GSE39582$group == 'normal', '0', '1')
dat_group_GSE44076$group <- ifelse(dat_group_GSE44076$group == 'normal', '0', '1')

# 删去多余列
dat_group_GSE44076 <- dat_group_GSE44076[,-2]

# 添加数据集号列
dat_group_GSE21815$cohort <- 'GSE21815'
dat_group_GSE37182$cohort <- 'GSE37182'
dat_group_GSE39582$cohort <- 'GSE39582'
dat_group_GSE44076$cohort <- 'GSE44076'

# 调整列顺序
dat_group_GSE21815 <- dat_group_GSE21815[, c("sample", "cohort", "group")]
dat_group_GSE37182 <- dat_group_GSE37182[, c("sample", "cohort", "group")]
dat_group_GSE39582 <- dat_group_GSE39582[, c("sample", "cohort", "group")]
dat_group_GSE44076 <- dat_group_GSE44076[, c("sample", "cohort", "group")]

# 重命名列
colnames(dat_group_COAD)[2] <- 'outcome'
colnames(dat_group_GSE21815)[3] <- 'outcome'
colnames(dat_group_GSE37182)[3] <- 'outcome'
colnames(dat_group_GSE39582)[3] <- 'outcome'
colnames(dat_group_GSE44076)[3] <- 'outcome'

# 保存数据
saveRDS(dat_expr_hub_genes_TCGA, file = 'input/dat_expr_hub_genes_COAD.Rds')
saveRDS(dat_expr_hub_genes_GSE21815, file = 'input/dat_expr_hub_genes_GSE21815.Rds')
saveRDS(dat_expr_hub_genes_GSE37182, file = 'input/dat_expr_hub_genes_GES37182.Rds')
saveRDS(dat_expr_hub_genes_GSE44076, file = 'input/dat_expr_hub_genes_GSE44076.Rds')
saveRDS(dat_expr_hub_genes_GSE39582, file = 'input/dat_expr_hub_genes_GSE39582.Rds')

write.table(dat_expr_hub_genes_TCGA, file = '7、机器学习算法/ML/InputData/COAD_Training_expr.txt', quote = F, sep = "\t")
write.table(dat_expr_hub_genes_GSE44076, file = '7、机器学习算法/ML/InputData/COAD_Testing_expr1.txt', quote = F, sep = "\t")
write.table(dat_expr_hub_genes_GSE21815, file = '7、机器学习算法/ML/InputData/COAD_Testing_expr2.txt', quote = F, sep = "\t")
write.table(dat_expr_hub_genes_GSE37182, file = '7、机器学习算法/ML/InputData/COAD_Testing_expr3.txt', quote = F, sep = "\t")
write.table(dat_expr_hub_genes_GSE39582, file = '7、机器学习算法/ML/InputData/COAD_Testing_expr4.txt', quote = F, sep = "\t")

write.table(dat_group_COAD,file = '7、机器学习算法/ML/InputData/COAD_Training_class.txt', quote = F, sep = "\t", row.names = F)
write.table(dat_group_GSE44076,file = '7、机器学习算法/ML/InputData/COAD_Testing_class1.txt', quote = F, sep = "\t", row.names = F)
write.table(dat_group_GSE21815,file = '7、机器学习算法/ML/InputData/COAD_Testing_class2.txt',  quote = F, sep = "\t", row.names = F)
write.table(dat_group_GSE37182,file = '7、机器学习算法/ML/InputData/COAD_Testing_class3.txt',  quote = F, sep = "\t", row.names = F)
write.table(dat_group_GSE39582,file = '7、机器学习算法/ML/InputData/COAD_Testing_class4.txt',  quote = F, sep = "\t", row.names = F)