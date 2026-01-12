rm(list = ls())
gc()

library(rms)
library(tidyverse)
library(regplot)
library(calibrate)
library(pROC)
library(rmda)

setwd("~/Desktop/CKB")

questionnaires <- read.csv("CKB/processed_data/questionnaires.csv",row.names = 1)
rownames(questionnaires) <- questionnaires$csid
questionnaires$csid <- NULL

disease <- read.csv("CKB/processed_data/disease.info.csv",row.names = 1,check.names = F)

protein <- read.csv("CKB/processed_data/ckb_processed_data.csv",row.names = 1)
for (p in colnames(protein)) {
  protein[[p]][is.na(protein[[p]])] <- median(protein[[p]], na.rm = TRUE)
}
protein <- protein/100000
protein <- log2(protein)

final_features <- read.csv("UKB/Machine_learning/male/optimal_features.csv",row.names = 1, check.names = F)
final_features <- final_features$x

protein <- protein[,final_features]

data <- cbind(questionnaires,disease)
data <- cbind(data,protein)

data_m <- data %>% filter(is_female == "0")

final_lda_model <- readRDS("UKB/Machine_learning/male_LDA_model.rds")
lda_pred <- predict(final_lda_model, newdata = data_m[,c(19:28)])
pred_class <- lda_pred$class
pred_prob <- lda_pred$posterior[, 2]

### Vascular disease### 
true_label <- data_m$`Vascular disease`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Vascular disease.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Vascular disease)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()


### Ischaemic heart disease### 
true_label <- data_m$`Ischaemic heart disease`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Ischaemic heart disease.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Ischaemic heart disease)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()



### Cerebrovascular disease ### 
true_label <- data_m$`Cerebrovascular disease`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Cerebrovascular disease.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Cerebrovascular disease)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()



### Any stroke ### 
true_label <- data_m$`Any stroke`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Any stroke.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Any stroke)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

### Cardiovascular disease excluding non-fatal hypertension ### 
true_label <- data_m$`Cardiovascular disease excluding non-fatal hypertension`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Cardiovascular disease excluding non-fatal hypertension.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Cardiovascular disease\nexcluding non-fatal hypertension)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

### Major adverse cardiovascular events (MACE) ### 
true_label <- data_m$`Major adverse cardiovascular events (MACE)`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Major adverse cardiovascular events.MACE.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Major adverse cardiovascular events)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

### Ischaemic stroke, including sequelae ### 
true_label <- data_m$`Haemorrhagic stroke, including sequelae`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Haemorrhagic stroke, including sequelae.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Haemorrhagic stroke, including sequelae)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

### Any stroke, including sequelae ### 
true_label <- data_m$`Ischaemic stroke, including sequelae`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Ischaemic stroke, including sequelae.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Ischaemic stroke, including sequelae)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

### Any stroke, including sequelae ### 
true_label <- data_m$`Any stroke, including sequelae`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Any stroke, including sequelae.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Any stroke, including sequelae)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

### Heart failure ### 
true_label <- data_m$`Heart failure`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Heart failure.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Heart failure)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()


### Hypertension ### 
true_label <- data_m$Hypertension

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Hypertension.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Hypertension)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

### Chronic heart failure ### 
true_label <- data_m$`Chronic heart failure`

roc_obj <- roc(
  response = true_label,
  predictor = pred_prob
)
pdf("CKB/model validation/male/ROC.Chronic heart failure.CKB.male.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#1874CD",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate",
       y = "True Positive Rate",
       title = paste0("Male cohort in CKB\n(Chronic heart failure)"))+
  annotate("text", x = 0.70, y = 0.30, 
           label = sprintf("AUC = %.2f", auc(roc_obj)), 
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()
