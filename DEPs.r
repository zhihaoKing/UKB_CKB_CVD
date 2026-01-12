#setwd("/Users/zhihaojin/Documents/neuroscience_PhD_in_FDU/PhD_project/bioinformatics/UKBiobank_version_2")

rm(list=ls())
gc()
setwd("~/Desktop/CKB")
library(limma)
library(tidyverse)
library(readr)
library(magrittr)
library(dplyr)
library(BioAge)
library(haven)
library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggvenn)
library(grid)
library(gridExtra)
library(psych)
library(splines) # for natural spline model to calculate BA residuals
library(ggeffects)
library(ggpubr)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggview)
library(ReactomePA)
library(Metrics)
library(pathview)
library(biomaRt)
library(doMC)
registerDoMC(cores = 8)
########## upload data
## female
p <- read.csv("UKB/processed_data/UKB_dat_female.csv",row.names = 1,check.names = F)
m <- read.csv("UKB/processed_data/UKB_group_female.csv")
m$sample <- as.character(m$sample)
m$group <- ifelse(m$group == "1","Disease","Control")

identical(colnames(p),m$sample)

m$group <- factor(m$group,levels = c("Disease","Control"))
design <- model.matrix(~0 + group,data = m)
fit <- lmFit(p, design)
contr <- makeContrasts(groupDisease - groupControl, levels = design)
tmp <- contrasts.fit(fit, contr)
tmp <- eBayes(tmp)
top.table <- topTable(tmp, sort.by = "P", n = Inf)
results_f <-  as.data.frame(top.table) %>% dplyr::rename(FDR = `adj.P.Val`,
                                                         Pvalue = `P.Value`)
range(results_f$logFC)
results_f$Sig = ifelse(results_f$FDR < 0.05 & 
                         abs(results_f$logFC) >= 0.2, 
                       ifelse(results_f$logFC > 0.2,'Up','Down'),'None')
table(results_f$Sig)

sig <- as.data.frame(table(results_f$Sig))
#total <- sig[1,2] + sig[3,2]
#subti <- paste0("Down(",sig[1,2],") UP(",sig[3,2],") Total(",total,")")
results_f$lab <- rownames(results_f)
select_lab <- filter(results_f,!Sig == "None")
select_lab <- arrange(select_lab,logFC)
lab <- select_lab[c(1:5,815:834),8]
keyvals_f <- ifelse(
  results_f$Sig == "Down", '#3E90BF',
  ifelse(results_f$Sig == "Up", '#E3625D',
         'gray74'))
#keyvals[is.na(keyvals)] <- 'black'
names(keyvals_f)[keyvals_f == '#E3625D'] <- 'high'
names(keyvals_f)[keyvals_f == 'gray74'] <- 'mid'
names(keyvals_f)[keyvals_f == '#3E90BF'] <- 'low'
EnhancedVolcano(results_f,lab = rownames(results_f),
                x = 'logFC',
                y = 'FDR',
                xlab = bquote(~Log[2] ~ "FC"),
                ylab = bquote(~-Log[10] ~ italic(FDR)),
                title = "DEPs of Female Cohort",
                subtitle = "None(70) up(18)", 
                #legendPosition = 'none',
                pCutoff = 0.05,
                FCcutoff = 0.2,
                labSize = 3.4,
                #selectLab = female_lab
                pointSize = 1.5,
                #labFace = 'italic',
                titleLabSize = 10,
                colCustom = keyvals_f,
                colAlpha = 1.2,
                drawConnectors = TRUE) +
  ggplot2::coord_cartesian(xlim=c(-0.5, 0.5)) + 
  theme_classic(base_size = 14) + 
  theme(legend.position="none",
        plot.title = element_text(size = 20,hjust = 0.5,face = "bold"))
#ggview(w = 4.5,h = 6)
ggsave("UKB/DEPs/female_DEPs.pdf",w = 5,h = 6.5,dpi = 300)
write.csv(results_f,"UKB/DEPs/female_DEPs.csv")

## male
p <- read.csv("UKB/processed_data/UKB_dat_male.csv",row.names = 1,check.names = F)
m <- read.csv("UKB/processed_data/UKB_group_male.csv")
m$sample <- as.character(m$sample)
m$group <- ifelse(m$group == "1","Disease","Control")

identical(colnames(p),m$sample)

m$group <- factor(m$group,levels = c("Disease","Control"))
design <- model.matrix(~0 + group,data = m)
fit <- lmFit(p, design)
contr <- makeContrasts(groupDisease - groupControl, levels = design)
tmp <- contrasts.fit(fit, contr)
tmp <- eBayes(tmp)
top.table <- topTable(tmp, sort.by = "P", n = Inf)
results_f <-  as.data.frame(top.table) %>% dplyr::rename(FDR = `adj.P.Val`,
                                                         Pvalue = `P.Value`)
range(results_f$logFC)
results_f$Sig = ifelse(results_f$FDR < 0.05 & 
                         abs(results_f$logFC) >= 0.2, 
                       ifelse(results_f$logFC > 0.2,'Up','Down'),'None')
table(results_f$Sig)

sig <- as.data.frame(table(results_f$Sig))
#total <- sig[1,2] + sig[3,2]
#subti <- paste0("Down(",sig[1,2],") UP(",sig[3,2],") Total(",total,")")
#results_f$lab <- rownames(results_f)
#select_lab <- filter(results_f,!Sig == "None")
#select_lab <- arrange(select_lab,logFC)
#lab <- select_lab[c(1:5,815:834),8]
keyvals_f <- ifelse(
  results_f$Sig == "Down", '#3E90BF',
  ifelse(results_f$Sig == "Up", '#E3625D',
         'gray74'))
#keyvals[is.na(keyvals)] <- 'black'
names(keyvals_f)[keyvals_f == '#E3625D'] <- 'high'
names(keyvals_f)[keyvals_f == 'gray74'] <- 'mid'
names(keyvals_f)[keyvals_f == '#3E90BF'] <- 'low'
EnhancedVolcano(results_f,lab = rownames(results_f),
                x = 'logFC',
                y = 'FDR',
                xlab = bquote(~Log[2] ~ "FC"),
                ylab = bquote(~-Log[10] ~ italic(FDR)),
                title = "DEPs of Male Cohort",
                subtitle = "None(76) up(12)", 
                #legendPosition = 'none',
                pCutoff = 0.05,
                FCcutoff = 0.2,
                labSize = 3.4,
                #selectLab = female_lab
                pointSize = 1.5,
                #labFace = 'italic',
                titleLabSize = 10,
                colCustom = keyvals_f,
                colAlpha = 1.2,
                drawConnectors = TRUE) +
  ggplot2::coord_cartesian(xlim=c(-0.5, 0.5)) + 
  theme_classic(base_size = 14) + 
  theme(legend.position="none",
        plot.title = element_text(size = 20,hjust = 0.5,face = "bold"))
#ggview(w = 4.5,h = 6)
ggsave("UKB/DEPs/male_DEPs.pdf",w = 5,h = 6.5,dpi = 300)

write.csv(results_f,"UKB/DEPs/male_DEPs.csv")










