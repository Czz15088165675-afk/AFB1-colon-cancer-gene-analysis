rm(list = ls())
library(tidyverse)
library(ggvenn)
CC_targets <- read.csv('input/COAD靶点并集.csv',
                         check.names = F)$targets_gene
summary(CC_targets)
COAD_DEGs <- readRDS('output/联合分析_tpm_COAD_DEGs.Rds')
AFB1_targets <- read.csv('input/AFB1毒物靶点.csv',
                         check.names = F)$AFB1_targets_gene

# 交集韦恩图 ---------------------------------------------------------------
p <- ggvenn(
  list(CC_targets = CC_targets, AFB1_targets = AFB1_targets, COAD_DEGs = COAD_DEGs),
  # 下面要与列表中的命名一致
  c('CC_targets', 'AFB1_targets', 'COAD_DEGs'),
  # 不展示比例
  show_percentage = F,
  fill_alpha = 0.8,
  stroke_color = NA,
  fill_color = c("#4E79A7", "#F28E2B", "#E15759")
)
print(p)

ggsave(file = 'output/联合分析AFB1_COAD_tpm_candidate_venn.pdf', p, width = 6, height = 8)

candidate_gene <- Reduce(intersect, list(CC_targets, AFB1_targets, COAD_DEGs))
candidate_gene

saveRDS(candidate_gene, file = 'output/联合分析AFB1_COAD_tpm_candidate_gene.Rds')
write.csv(candidate_gene,file = 'input/联合分析AFB1_COAD_tpm_candidate_gene.csv')