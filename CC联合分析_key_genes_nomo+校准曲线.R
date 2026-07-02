rm(list = ls())
library(survival)
library(rms)
library(tidyverse)
library(ggplot2)

# 加载用于cox回归的临床数据
tcga_coad_surv <- readRDS("input/联合分析_TCGA-COAD_surv.Rds")
head(tcga_coad_surv)
dat_expr_train <- read.table('input/COAD_Training_expr.txt', 
                           header = T,row.names = 1,check.names = F)
dat_group_train <- read.table('input/COAD_Training_class.txt', 
                              header = T,row.names = 1,check.names = F)
key_genes <- c("AURKA", "TP53", "PTGS2", "TIMP1")

# 整理数据
dat_expr_train_key <- dat_expr_train[key_genes,] %>% na.omit() %>% t() %>% as.data.frame()
# 合并数据（按行名匹配）
tcga_coad_surv_key <- merge(tcga_coad_surv, dat_expr_train_key, by = "row.names")

# 把变量改为适用于计分展示的观测值，方便后面图图里的示例计分展示！也可以不这么干！大家可以都尝试一下！
# tcga_gbmlgg_cli$IDH_status <- ifelse(tcga_gbmlgg_cli$IDH_status == "Mutant", 1, 0)
# tcga_gbmlgg_cli$MGMT_promoter_status <- ifelse(tcga_gbmlgg_cli$MGMT_promoter_status == "Methylated", 1, 0)
# tcga_gbmlgg_cli$Stage <- ifelse(tcga_gbmlgg_cli$Stage == "WHO IV", 4,
#ifelse(tcga_gbmlgg_cli$Stage == "WHO III", 3, 2))

# survival包的coxph函数构造cox回归模型
library(survival)

# 选择做cox回归模型时显著的变量，进行cox回归
mul_cox <- coxph(Surv(OS.time, OS) ~ AURKA + TP53 + PTGS2 + TIMP1, data = tcga_coad_surv_key)
mul_cox
# 定义数据分布
dd <- datadist(tcga_coad_surv_key) 
# 设置为全局选项
options(datadist = "dd")  
# 选择和上面相同的变量，进行cox回归
mul_cox_2 <- cph(Surv(OS.time, OS) ~ AURKA + TP53 + PTGS2 + TIMP1, data = tcga_coad_surv_key, x = TRUE, y = TRUE, surv = TRUE)
mul_cox_2
print(dd)

# rms包中的nomogram函数
library(rms)

# 这里我们依据rms包中的cph函数获得的回归模型绘制列线图，选择1年、2年、3年的风险估计。

# 创建一个与生存分析相关的 Survival 对象
sur <- Survival(mul_cox_2)

# 定义用于不同时间点的生存函数
sur1 <- function(x) sur(365, x)   # 1年生存
sur2 <- function(x) sur(730, x)   # 2年生存
sur3 <- function(x) sur(1095, x)  # 3年生存
sur5 <- function(x) sur(1825, x)  # 5年生存

# 绘制 nomogram，可视化cox比例风险模型的结果
nomo <- nomogram(mul_cox_2, 
                 fun = list(sur1, sur3, sur5,plogis),  # 为每个时间点指定生存函数
                 fun.at = c(0.05, seq(0.1, 0.9, by = 0.05), 0.95),  # 设置诺莫图上的生存概率
                 funlabel = c("1 year survival", "3 years survival", "5 years survival","Risk"))  # 设置生存时间标签

plot(nomo)
pdf(file ='output/联合分析_COAD_key_genes_cox_nomogram.pdf', width = 14, height = 12)
# 网络颜色
plot(nomo,col.grid =c('grey50','lightgrey'))
dev.off()


# 校准曲线（Calibration Curve）-------------------------------------------------

# time.inc参数用于指定风险比计算的时间单位（一年）
mul_cox_2 <- cph(Surv(OS.time, OS) ~ AURKA + TP53 + PTGS2 + TIMP1, data = tcga_coad_surv_key, x = TRUE, y = TRUE, surv = TRUE, time.inc = 365)

# 使用calibrate函数创建一个校准对象cal1
cal1 <- calibrate(mul_cox_2, 
                  cmethod = 'KM',   # 表示使用Kaplan-Meier（KM）估计方法进行校准
                  method = "boot",  # 表示使用自助法（Bootstrap）进行校准，Bootstrap 是一种统计方法，它通过从原始数据中有放回地进行重采样来估计参数的不确定性和分布。在这里，Bootstrap 用于生成多个随机样本来估计校准曲线的分布，以便获得更可靠的校准结果。
                  u = 365,          # 设置时间间隔，需要与之前模型中定义的time.inc一致
                  m = 120,           # 每次抽样的样本量，根据样本量来确定，标准曲线一般将所有样本分为3组（在图中显示3个点）
                  B = 1000)         # 抽样次数
# 计算预测风险
pred_risk <- predict(mul_cox_2, type = "lp")
# 查看分布
hist(pred_risk, breaks = 30, main = "Distribution of Predicted Risk")
summary(pred_risk)

# 绘制校准曲线
pdf(file ='output/联合分析_COAD_key_genes_cox_1years_校正曲线.pdf', width = 7, height = 7)
par(mar = c(6, 6, 3, 3))
plot(cal1,                          # 绘制校准曲线的数据
     lwd=1,                         # 线条宽度为1
     lty=1,                         # 线条类型为1（实线）
     conf.int=T,                    # 是否显示置信区间
     errbar.col="#0077CC",            # 直线和曲线的误差线颜色设置为蓝色
     col="#E64B35",                    # 校准曲线的颜色设置为红色
     xlim=c(0,1),                   # x轴的限制范围，从0到1
     ylim=c(0,1),                   # y轴的限制范围，从0到1
     xlab="Nomogram-Predicted Probability of 1-Year OS",  # x轴标签
     ylab="Actual 1-Year OS (proportion)",                # y轴标签
     subtitles = F)                 # 不显示副标题

# 在校准曲线上添加一条直线
lines(cal1[,c('mean.predicted',"KM")], 
      type = 'b', # 连线的类型，可以是"p","b","o"
      lwd = 2, # 连线的粗细
      pch = 16, # 点的形状，可以是0-20
      col = c("#E64B35")) # 连线的颜色

# 移除默认的标题
mtext("")

# 绘制图形边框
box(lwd = 1) # 边框粗细

# 添加一条虚线表示对角线
abline(0,1, lty = 3, # 对角线为虚线
       lwd = 2, # 对角线的粗细
       col = c("black")) # 对角线的颜色

dev.off()

# time.inc参数用于指定风险比计算的时间单位（三年）
mul_cox_3 <- cph(Surv(OS.time, OS) ~ AURKA + TP53 + PTGS2 + TIMP1, data = tcga_coad_surv_key, x = TRUE, y = TRUE, surv = TRUE, time.inc = 1095)

# 使用calibrate函数创建一个校准对象cal1
cal1 <- calibrate(mul_cox_3, 
                  cmethod = 'KM',   # 表示使用Kaplan-Meier（KM）估计方法进行校准
                  method = "boot",  # 表示使用自助法（Bootstrap）进行校准，Bootstrap 是一种统计方法，它通过从原始数据中有放回地进行重采样来估计参数的不确定性和分布。在这里，Bootstrap 用于生成多个随机样本来估计校准曲线的分布，以便获得更可靠的校准结果。
                  u = 1095,          # 设置时间间隔，需要与之前模型中定义的time.inc一致
                  m = 120,           # 每次抽样的样本量，根据样本量来确定，标准曲线一般将所有样本分为3组（在图中显示3个点）
                  B = 1000)         # 抽样次数
# 计算预测风险
pred_risk <- predict(mul_cox_3, type = "lp")
# 查看分布
hist(pred_risk, breaks = 30, main = "Distribution of Predicted Risk")
summary(pred_risk)

# 绘制校准曲线
pdf(file ='output/联合分析_COAD_key_genes_cox_3years_校正曲线.pdf', width = 7, height = 7)
par(mar = c(6, 6, 3, 3))
plot(cal1,                          # 绘制校准曲线的数据
     lwd=1,                         # 线条宽度为1
     lty=1,                         # 线条类型为1（实线）
     conf.int=T,                    # 是否显示置信区间
     errbar.col="#0077CC",            # 直线和曲线的误差线颜色设置为蓝色
     col="#E64B35",                    # 校准曲线的颜色设置为红色
     xlim=c(0,1),                   # x轴的限制范围，从0到1
     ylim=c(0,1),                   # y轴的限制范围，从0到1
     xlab="Nomogram-Predicted Probability of 3-Year OS",  # x轴标签
     ylab="Actual 3-Year OS (proportion)",                # y轴标签
     subtitles = F)                 # 不显示副标题

# 在校准曲线上添加一条直线
lines(cal1[,c('mean.predicted',"KM")], 
      type = 'b', # 连线的类型，可以是"p","b","o"
      lwd = 2, # 连线的粗细
      pch = 16, # 点的形状，可以是0-20
      col = c("#E64B35")) # 连线的颜色

# 移除默认的标题
mtext("")

# 绘制图形边框
box(lwd = 1) # 边框粗细

# 添加一条虚线表示对角线
abline(0,1, lty = 3, # 对角线为虚线
       lwd = 2, # 对角线的粗细
       col = c("black")) # 对角线的颜色

dev.off()

# time.inc参数用于指定风险比计算的时间单位（5年）
mul_cox_4 <- cph(Surv(OS.time, OS) ~ AURKA + TP53 + PTGS2 + TIMP1, data = tcga_coad_surv_key, x = TRUE, y = TRUE, surv = TRUE, time.inc = 1825)

# 使用calibrate函数创建一个校准对象cal1
cal1 <- calibrate(mul_cox_4, 
                  cmethod = 'KM',   # 表示使用Kaplan-Meier（KM）估计方法进行校准
                  method = "boot",  # 表示使用自助法（Bootstrap）进行校准，Bootstrap 是一种统计方法，它通过从原始数据中有放回地进行重采样来估计参数的不确定性和分布。在这里，Bootstrap 用于生成多个随机样本来估计校准曲线的分布，以便获得更可靠的校准结果。
                  u = 1825,          # 设置时间间隔，需要与之前模型中定义的time.inc一致
                  m = 120,           # 每次抽样的样本量，根据样本量来确定，标准曲线一般将所有样本分为3组（在图中显示3个点）
                  B = 1000)         # 抽样次数
# 计算预测风险
pred_risk <- predict(mul_cox_4, type = "lp")
# 查看分布
hist(pred_risk, breaks = 30, main = "Distribution of Predicted Risk")
summary(pred_risk)

# 绘制校准曲线
pdf(file ='output/联合分析_COAD_key_genes_cox_5years_校正曲线.pdf', width = 7, height = 7)
par(mar = c(6, 6, 3, 3))
plot(cal1,                          # 绘制校准曲线的数据
     lwd=1,                         # 线条宽度为1
     lty=1,                         # 线条类型为1（实线）
     conf.int=T,                    # 是否显示置信区间
     errbar.col="#0077CC",            # 直线和曲线的误差线颜色设置为蓝色
     col="#E64B35",                    # 校准曲线的颜色设置为红色
     xlim=c(0,1),                   # x轴的限制范围，从0到1
     ylim=c(0,1),                   # y轴的限制范围，从0到1
     xlab="Nomogram-Predicted Probability of 5-Year OS",  # x轴标签
     ylab="Actual 5-Year OS (proportion)",                # y轴标签
     subtitles = F)                 # 不显示副标题

# 在校准曲线上添加一条直线
lines(cal1[,c('mean.predicted',"KM")], 
      type = 'b', # 连线的类型，可以是"p","b","o"
      lwd = 2, # 连线的粗细
      pch = 16, # 点的形状，可以是0-20
      col = c("#E64B35")) # 连线的颜色

# 移除默认的标题
mtext("")

# 绘制图形边框
box(lwd = 1) # 边框粗细

# 添加一条虚线表示对角线
abline(0,1, lty = 3, # 对角线为虚线
       lwd = 2, # 对角线的粗细
       col = c("black")) # 对角线的颜色

dev.off()

