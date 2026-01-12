rm(list=ls())
gc()
setwd("~/Desktop/CKB")

library(data.table)
library(caret)

###### UKB database ########
#protein_list <- read.csv("olink_immuno_oncology_protein_list.csv")
protein_list <- read.csv("ckb_ukb_common_protein.csv")
f <- read.csv("UKB/protein_data.csv",row.names = 1)
colnames(f) <- toupper(colnames(f))
f <- f[,protein_list$Gene]
f <- as.data.frame(t(f))

d <- read.csv("UKB/disease_info.csv")
colnames(d) <- c("eid","age","sex","Diabetes","Vascular/heart problems","Cancer")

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

group <- merge(d5[,c("Participant.ID",'myocardial_infartion')],d4[,c("Participant.ID",'hypertension')],by = "Participant.ID")
group <- merge(group,d3[,c("Participant.ID",'hear_failure')],by = "Participant.ID")
group <- merge(group,d[,c("eid","sex")],by.x = "Participant.ID",by.y = "eid")

group$disease_status <- ifelse(group$myocardial_infartion == "1","1","0")
group$disease_status <- ifelse(group$hypertension == "1","1",group$disease_status)
group$disease_status <- ifelse(group$hear_failure == "1","1",group$disease_status)
rownames(group) <- group$Participant.ID
group$myocardial_infartion <- NULL
group$hypertension <- NULL
group$hear_failure <- NULL

colnames(group) <- c("sample","sex","group")
group$sample <- as.character(group$sample)
f <- f[,rownames(group)] 
preProcess_model <- preProcess(f, method = "medianImpute")
f <- predict(preProcess_model, f)

write.csv(group,"UKB/processed_data/UKB_group.csv",row.names = FALSE)
write.csv(f,"UKB/processed_data/UKB_dat.csv")

### female cohort
group_female <- group %>% filter(sex == "Female")
f_female <- f[,group_female$sample]
write.csv(group_female,"UKB/processed_data/UKB_group_female.csv",row.names = FALSE)
write.csv(f_female,"UKB/processed_data/UKB_dat_female.csv")

### male cohort
group_male <- group %>% filter(sex == "Male")
f_male <- f[,group_male$sample]
write.csv(group_male,"UKB/processed_data/UKB_group_male.csv",row.names = FALSE)
write.csv(f_male,"UKB/processed_data/UKB_dat_male.csv")

### female cohort
library(caret)
set.seed(123)
train_indices <- createDataPartition(
  group_female$group, 
  p = 0.7, 
  list = FALSE, 
  times = 1
)

train_group_female <- group_female[train_indices, ]
test_group_female <- group_female[-train_indices, ]

train_dat_female <- f_female[, train_indices]
test_dat_female <- f_female[, -train_indices]

write.csv(train_group_female,"UKB/processed_data/UKB_group_train_female.csv",row.names = FALSE)
write.csv(train_dat_female,"UKB/processed_data/UKB_dat_train_female.csv")

write.csv(test_group_female,"UKB/processed_data/UKB_group_test_female.csv",row.names = FALSE)
write.csv(test_dat_female,"UKB/processed_data/UKB_dat_test_female.csv")


### male cohort
library(caret)
set.seed(123)
train_indices <- createDataPartition(
  group_male$group, 
  p = 0.7, 
  list = FALSE, 
  times = 1
)

train_group_male <- group_male[train_indices, ]
test_group_male <- group_male[-train_indices, ]

train_dat_male <- f_male[, train_indices]
test_dat_male <- f_male[, -train_indices]

write.csv(train_group_male,"UKB/processed_data/UKB_group_train_male.csv",row.names = FALSE)
write.csv(train_dat_male,"UKB/processed_data/UKB_dat_train_male.csv")

write.csv(test_group_male,"UKB/processed_data/UKB_group_test_male.csv",row.names = FALSE)
write.csv(test_dat_male,"UKB/processed_data/UKB_dat_test_male.csv")

###### CKB database ########
rm(list=ls())
gc()
library(tidyverse)
library(data.table)
setwd("~/Desktop/CKB")

endpoints <- read.csv("DAR-2025-00210-V1/endpoints.csv")
endpoints_definitions <- read.csv("DAR-2025-00210-V1/endpoint_definitions.csv")
#questionnaires <- read.csv("DAR-2025-00210-V1/data_baseline_questionnaires.csv")


ckb <- read.csv("DAR-2025-00210-V1/data_baseline_olink.csv")
ckb$plate_id <- NULL
ckb$qc_warning <- NULL
ckb$precipitation <- NULL

ckb <- ckb %>%
  rename_with(~ sub("_x100000$", "", .x))

ukb_protein_list <- read.csv("olink_immuno_oncology_protein_list.csv")
ckb_protein_list <- read.csv("DAR-2025-00210-V1/olink_meta.csv")
ckb_protein_list$uniprot_id <- gsub(",", "_", ckb_protein_list$uniprot_id)
ckb_protein_list$uniprot_id[
  ckb_protein_list$uniprot_id == "Q29983_Q29980"
] <- "Q29980_Q29983"

common_protein <- merge(ckb_protein_list,ukb_protein_list,by.x = "uniprot_id",by.y = "UniProt.ID")
write.csv(common_protein,"ckb_ukb_common_protein.csv")
colnames(ckb)[-1] <- toupper(colnames(ckb)[-1])
colnames(ckb) <- gsub("_", "-", colnames(ckb))


ckb1 <- unique(colnames(ckb)[-1])
ckb2 <- unique(na.omit(common_protein$assay))

common      <- intersect(ckb1, ckb2)     # 两者都有
ckb1_only    <- setdiff(ckb1, ckb2)        # 只在 CKB
ckb2_only    <- setdiff(ckb2, ckb1)        # 只在 UKB

all_ids <- sort(unique(c(ckb1, ckb2)))

compare_table <- data.frame(
  uniprot_id = all_ids,
  in_CKB1 = all_ids %in% ckb1,
  in_CKB2 = all_ids %in% ckb2
)

compare_table$source <- with(compare_table,
                             ifelse(in_CKB1 & in_CKB2, "CKB1 & CKB2",
                                    ifelse(in_CKB1, "CKB1 only", "CKB2 only"))
)
compare_table  <- compare_table %>% arrange(source)

colnames(ckb)[colnames(ckb) == "GAL-1"] <- "Gal-1"
colnames(ckb)[colnames(ckb) == "GAL-9"] <- "Gal-9"
colnames(ckb)[colnames(ckb) == "IFN-GAMMA"] <- "IFN-gamma"
colnames(ckb)[colnames(ckb) == "IL-1-ALPHA"] <- "IL-1 alpha"
colnames(ckb)[colnames(ckb) == "LAP-TGF-BETA-1"] <- "LAP TGF-beta-1"
colnames(ckb)[colnames(ckb) == "MIC-A-B"] <- "MIC-A/B"
colnames(ckb)[colnames(ckb) == "PDGF-SUBUNIT-B"] <- "PDGF subunit B"

common1 <- intersect(colnames(ckb)[-1], common_protein$assay)
ckb <- ckb[,c("csid",common_protein$assay)]
rownames(ckb) <- ckb$csid
ckb$csid <- NULL
colnames(ckb) <- common_protein$Gene

write.csv(ckb,"CKB/processed_data/ckb_processed_data.csv")

ckb <- read.csv("CKB/processed_data/ckb_processed_data.csv",row.names = 1)
endpoints_olink <- endpoints %>% filter(csid %in% rownames(ckb))

colnames(endpoints_olink) <- gsub("CKB0002", "Vascular disease", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0003", "Ischaemic heart disease", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0006", "Cerebrovascular disease", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0070", "Any stroke", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0071", "Cardiovascular disease excluding non-fatal hypertension", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0072", "Major adverse cardiovascular events (MACE)", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0074", "Haemorrhagic stroke, including sequelae", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0075", "Ischaemic stroke, including sequelae", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0078", "Any stroke, including sequelae", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0080", "Heart failure", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0085", "Hypertension", colnames(endpoints_olink))
colnames(endpoints_olink) <- gsub("CKB0220", "Chronic heart failure", colnames(endpoints_olink))

endpoints_olink <- endpoints_olink[,c('csid','ep_Vascular disease_combined_ep','ep_Ischaemic heart disease_combined_ep',
                                      'ep_Cerebrovascular disease_combined_ep','ep_Any stroke_combined_ep','ep_Cardiovascular disease excluding non-fatal hypertension_combined_ep',
                                      'ep_Major adverse cardiovascular events (MACE)_combined_ep','ep_Haemorrhagic stroke, including sequelae_combined_ep',
                                      'ep_Ischaemic stroke, including sequelae_combined_ep','ep_Any stroke, including sequelae_combined_ep','ep_Heart failure_combined_ep',
                                      'ep_Hypertension_combined_ep','ep_Chronic heart failure_combined_ep')]
colnames(endpoints_olink) <- c('csid','Vascular disease','Ischaemic heart disease','Cerebrovascular disease',
                               'Any stroke','Cardiovascular disease excluding non-fatal hypertension','Major adverse cardiovascular events (MACE)',
                               'Haemorrhagic stroke, including sequelae','Ischaemic stroke, including sequelae','Any stroke, including sequelae',
                               'Heart failure','Hypertension','Chronic heart failure')
rownames(endpoints_olink) <- endpoints_olink$csid
endpoints_olink$csid <- NULL
write.csv(endpoints_olink,'CKB/processed_data/disease.info.csv')

#questionnaires <- read.csv("DAR-2025-00210-V1/data_baseline_questionnaires.csv")
questionnaires <- fread("DAR-2025-00210-V1/data_baseline_questionnaires.csv")
questionnaires <- questionnaires[,c('csid','is_female','age_at_study_date_x100','study_date','dob_anon')]
questionnaires_olink <- questionnaires %>% filter(csid %in% rownames(ckb))
questionnaires_olink <- separate(questionnaires_olink,study_date,into = c("study_date","time"),sep = " ")
questionnaires_olink$study_date <- as.Date(questionnaires_olink$study_date)
questionnaires_olink$dob_anon   <- as.Date(questionnaires_olink$dob_anon)
questionnaires_olink$age <- as.numeric(questionnaires_olink$study_date - questionnaires_olink$dob_anon) / 365.25

write.csv(questionnaires_olink,'CKB/processed_data/questionnaires.csv')
