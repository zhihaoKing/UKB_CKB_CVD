rm(list = ls())
gc()

library(rms)
library(tidyverse)
library(regplot)
library(calibrate)
library(pROC)
library(rmda)
setwd("~/Desktop/CKB")

### load disease data
## myocardial_infartion
d5 <- read.csv("UKB/myocardial_infartion_participant.csv")
d5$myocardial_infartion <- ifelse(d5$Date.I21.first.reported..acute.myocardial.infarction. == '','0','1')
d5$myocardial_infartion <- ifelse(d5$Date.I22.first.reported..subsequent.myocardial.infarction. == "",d5$myocardial_infartion,"1")
d5$myocardial_infartion <- ifelse(d5$Date.I23.first.reported..certain.current.complications.following.acute.myocardial.infarction. == "",d5$myocardial_infartion,"1")
d5$myocardial_infartion <- ifelse(d5$Date.I24.first.reported..other.acute.ischaemic.heart.diseases. == "",d5$myocardial_infartion,"1")
d5$myocardial_infartion <- ifelse(d5$Date.I25.first.reported..chronic.ischaemic.heart.disease. == "",d5$myocardial_infartion,"1")
d5$myocardial_infartion <- as.numeric(d5$myocardial_infartion)

## hypertension
d4 <- read.csv("UKB/Hypertension_20251201_participant.csv")
d4$hypertension <- ifelse(d4$Date.I10.first.reported..essential..primary..hypertension. == '','0','1')
d4$hypertension <- ifelse(d4$Date.I11.first.reported..hypertensive.heart.disease. == "",d4$hypertension,"1")
d4$hypertension <- ifelse(d4$Date.I12.first.reported..hypertensive.renal.disease. == "",d4$hypertension,"1")
d4$hypertension <- ifelse(d4$Date.I13.first.reported..hypertensive.heart.and.renal.disease. == "",d4$hypertension,"1")
d4$hypertension <- ifelse(d4$Date.I15.first.reported..secondary.hypertension. == "",d4$hypertension,"1")
d4$hypertension <- as.numeric(d4$hypertension)

## heart_failure
d3 <- read.csv("UKB/heart_failure_participant.csv")
d3$Date.J81.first.reported..pulmonary.oedema. <- NULL
d3$hear_failure <- ifelse(d3$Date.I50.first.reported..heart.failure. == "","0","1")
d3$hear_failure <- as.numeric(d3$hear_failure)

disease <- merge(d5,d4,by = "Participant.ID")
disease <- merge(disease,d3,by = "Participant.ID")
disease <- disease[,c("Participant.ID","myocardial_infartion",'hypertension','hear_failure')]
rownames(disease) <- disease$Participant.ID
disease$Participant.ID <- NULL
### load proteomics data
data <- read.csv('UKB/processed_data/UKB_dat_train_female.csv', header = T,check.names = F,row.names = 1)
data <- as.data.frame(t(data))

final_features <- read.csv("UKB/Machine_learning/female/optimal_features.csv",row.names = 1, check.names = F)
final_features <- final_features$x
data <- data[,final_features]

group <- read.csv("UKB/processed_data/UKB_group_train_female.csv",row.names = 1,check.names = F)

train_data <- cbind(data,group)
train_data$sex <- NULL

ddsit <- datadist(train_data)
options(datadist = "ddsit")

formula <- as.formula(group ~ LGALS9 + MMP7 + TNFRSF12A + ADGRG1 + HGF + IL6 + CCL17 + MMP12 + IL12A_IL12B + CCL19 + CCL3 + CCL7 + CXCL10 + LAMP3 + VEGFA)  
f <- lrm(formula, 
         data = train_data, 
         #penalty = 1e-5, 
         maxit=1000,
         x = TRUE, 
         y = TRUE) 
f
saveRDS(f,"UKB/Machine_learning/female_LR_model.rds")
data2 <- read.csv("UKB/processed_data/UKB_dat_test_female.csv",header = T,check.names = F,row.names = 1)
data2 <- as.data.frame(t(data2))
data2 <- data2[,final_features]

group2 <- read.csv("UKB/processed_data/UKB_group_test_female.csv",row.names = 1,check.names = F)
test_data <- cbind(data2,group2)
test_data$sex <- NULL

test_pred_prob <- predict(f, test_data, type = "fitted")

# 二分类预测（0.5阈值）
#test_pred_class <- ifelse(test_pred_prob > 0.5, 1, 0)

## myocardial_infartion
disease_female_test <- disease[rownames(group2),]
disease_female_test <- cbind(disease_female_test,group2)
true_label1 <- disease_female_test$myocardial_infartion

roc_obj <- roc(
  response = true_label1,
  predictor = test_pred_prob
)

pdf("UKB/model validation/ROC.myocardial_infartion.UKB.female.test.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#EE6A50",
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
       title = paste0("Female cohort in UKB (Myocardial infartion)"))+
  annotate("text",x = 0.70,y = 0.30,
           label = paste("AUC =",signif(auc(roc_obj),3)),
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

library(rms)

cal_data <- data.frame(
  outcome = true_label1,
  pred = test_pred_prob
)

lrm_fit <- lrm(
  outcome ~ pred,
  data = cal_data,
  x = TRUE,
  y = TRUE
)

cal <- rms::calibrate(lrm_fit, method = "boot", B = 1000)

pdf("UKB/model validation/calibration.myocardial_infartion.UKB.female.test.pdf",w = 6.8,h = 5)
par(mar = c(6,5,2,2))
plot(cal, lwd=2, lty=1, 
     cex.lab=1.5, cex.axis=1.2, cex.main=1.5, cex.sub=1.2, 
     xlim=c(0,1), ylim= c(0,1), 
     xlab = "Predicted Probability",
     ylab = "Observed Probability", 
     main = "Female cohort in UKB (Myocardial infartion)",
     col=c("#EE6A50"),
     legend=FALSE)
lines(cal[, c(1:3)], type ="l", lwd=2, pch=16, col=c("#EE6A50"))
abline(0, 1, lty=3, lwd=2) 
legend(x=.2, y=.2, legend=c("Apparent", "Bias-corrected", "Ideal"),
       lty=c(1, 1, 2), lwd = 2, col=c("#EE6A50", "black", "black"), bty="n", cex =1)
dev.off()

library(rmda)

dca_model <- decision_curve(
  group ~ pred_prob,
  data = data.frame(group = true_label1, pred_prob = test_pred_prob),
  family = binomial(link = "logit"),
  thresholds = seq(0, 1, by = 0.01)
)

pdf("UKB/model validation/DCA.myocardial_infartion.UKB.female.test.pdf",w = 5,h = 5)
plot_decision_curve(dca_model,
                    curve.names = "LR",
                    cost.benefit.axis =FALSE,
                    col= c("#EE6A50"),
                    confidence.intervals=FALSE,
                    standardize = FALSE,
                    legend.position = "bottomleft",
                    xlab = paste0("Female cohort in UKB (Myocardial infartion)")
)
dev.off()


## hypertension
disease_female_test <- disease[rownames(group2),]
disease_female_test <- cbind(disease_female_test,group2)
true_label2 <- disease_female_test$hypertension

roc_obj <- roc(
  response = true_label2,
  predictor = test_pred_prob
)

pdf("UKB/model validation/ROC.hypertension.UKB.female.test.pdf",w = 3.3,h = 3.3)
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
       title = paste0("Female cohort in UKB (Hypertension)"))+
  annotate("text",x = 0.70,y = 0.30,
           label = paste("AUC =",signif(auc(roc_obj),3)),
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

library(rms)

cal_data <- data.frame(
  outcome = true_label2,
  pred = test_pred_prob
)

lrm_fit <- lrm(
  outcome ~ pred,
  data = cal_data,
  x = TRUE,
  y = TRUE
)

cal <- rms::calibrate(lrm_fit, method = "boot", B = 1000)

pdf("UKB/model validation/calibration.hypertension.UKB.female.test.pdf",w = 6.8,h = 5)
par(mar = c(6,5,2,2))
plot(cal, lwd=2, lty=1, 
     cex.lab=1.5, cex.axis=1.2, cex.main=1.5, cex.sub=1.2, 
     xlim=c(0,1), ylim= c(0,1), 
     xlab = "Predicted Probability",
     ylab = "Observed Probability", 
     main = "Female cohort in UKB (Hypertension)",
     col=c("#1874CD"),
     legend=FALSE)
lines(cal[, c(1:3)], type ="l", lwd=2, pch=16, col=c("#1874CD"))
abline(0, 1, lty=3, lwd=2) 
legend(x=.2, y=.2, legend=c("Apparent", "Bias-corrected", "Ideal"),
       lty=c(1, 1, 2), lwd = 2, col=c("#1874CD", "black", "black"), bty="n", cex =1)
dev.off()

library(rmda)

dca_model <- decision_curve(
  group ~ pred_prob,
  data = data.frame(group = true_label2, pred_prob = test_pred_prob),
  family = binomial(link = "logit"),
  thresholds = seq(0, 1, by = 0.01)
)

pdf("UKB/model validation/DCA.hypertension.UKB.female.test.pdf",w = 5,h = 5)
plot_decision_curve(dca_model,
                    curve.names = "LR",
                    cost.benefit.axis =FALSE,
                    col= c("#1874CD"),
                    confidence.intervals=FALSE,
                    standardize = FALSE,
                    legend.position = "bottomleft",
                    xlab = paste0("Female cohort in UKB (Hypertension)")
)
dev.off()


## heart_failure
disease_female_test <- disease[rownames(group2),]
disease_female_test <- cbind(disease_female_test,group2)
true_label3 <- disease_female_test$hear_failure

roc_obj <- roc(
  response = true_label3,
  predictor = test_pred_prob
)

pdf("UKB/model validation/ROC.heart_failure.UKB.female.test.pdf",w = 3.3,h = 3.3)
ggroc(roc_obj,color = "#EE6AA7",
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
       title = paste0("Female cohort in UKB (Heart failure)"))+
  annotate("text",x = 0.70,y = 0.30,
           label = paste("AUC =",signif(auc(roc_obj),3)),
           size = 5)+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 10),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black"))
dev.off()

library(rms)

cal_data <- data.frame(
  outcome = true_label3,
  pred = test_pred_prob
)

lrm_fit <- lrm(
  outcome ~ pred,
  data = cal_data,
  x = TRUE,
  y = TRUE
)

cal <- rms::calibrate(lrm_fit, method = "boot", B = 1000)

pdf("UKB/model validation/calibration.heart_failure.UKB.female.test.pdf",w = 6.8,h = 5)
par(mar = c(6,5,2,2))
plot(cal, lwd=2, lty=1, 
     cex.lab=1.5, cex.axis=1.2, cex.main=1.5, cex.sub=1.2, 
     xlim=c(0,1), ylim= c(0,1), 
     xlab = "Predicted Probability",
     ylab = "Observed Probability", 
     main = "Female cohort in UKB (Heart failure)",
     col=c("#EE6AA7"),
     legend=FALSE)
lines(cal[, c(1:3)], type ="l", lwd=2, pch=16, col=c("#EE6AA7"))
abline(0, 1, lty=3, lwd=2) 
legend(x=.2, y=.2, legend=c("Apparent", "Bias-corrected", "Ideal"),
       lty=c(1, 1, 2), lwd = 2, col=c("#EE6AA7", "black", "black"), bty="n", cex =1)
dev.off()

library(rmda)

dca_model <- decision_curve(
  group ~ pred_prob,
  data = data.frame(group = true_label3, pred_prob = test_pred_prob),
  family = binomial(link = "logit"),
  thresholds = seq(0, 1, by = 0.01)
)

pdf("UKB/model validation/DCA.heart_failure.UKB.female.test.pdf",w = 5,h = 5)
plot_decision_curve(dca_model,
                    curve.names = "LR",
                    cost.benefit.axis =FALSE,
                    col= c("#EE6AA7"),
                    confidence.intervals=FALSE,
                    standardize = FALSE,
                    legend.position = "bottomleft",
                    xlab = paste0("Female cohort in UKB (Heart Failure)")
)
dev.off()

