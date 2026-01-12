#setwd("/Users/zhihaojin/Documents/neuroscience_PhD_in_FDU/PhD_project/bioinformatics/UKBiobank_version_2")
rm(list=ls());gc()
library(tidyverse)
library(ggplot2)
library(cowplot)     
library(ggforestplot)
library(psych)
library(broom)        
library(gtsummary)
library(htmlTable)
library(tableone)   
library(survival)    
library(Hmisc)
library(rms)
library(splines) 
library(lubridate)
library(ggsurvfit)
library(tidycmprsk)
library(condsurv)
library(survival)
library(survminer)
library(BioAge)
library(haven)
library(readxl)
library(tidyr)
library(patchwork)
library(grid)
library(gridExtra)
library(splines)
library(ggeffects)
library(ggpubr)
library(Metrics)
library(Hmisc)
library(reshape2)
library(RColorBrewer)
library(ggsci)
library(ggview)
library(smplot2)
library(scales)
library(cardx)
library(openxlsx)
library(huxtable)
library(flextable)

################ UKB ###################
yrs <- read.csv("~/Desktop/Aging clock/data/protein_cohort_follow_up_information.csv")
colnames(yrs) <- c("eid","Date_lost_to_follow_up","Date_of_attending_assessment_centre",
                 "Date_of_death","Age_when_attended_assessment_centre","Age_at_recruitment")
yrs$'Death record' <- ifelse(yrs$Date_of_death == "","No","Yes")
yrs$'Death record' <- ifelse(!yrs$Date_lost_to_follow_up == "","Lost to follow up",yrs$'Death record')
yrs$censored <- ifelse(yrs$Date_lost_to_follow_up == "" & yrs$Date_of_death == "", "","Censored")
#yrs <- yrs[,c(1,7)]

age_info <- read.csv("~/Desktop/Aging clock/data/protein_cohort_age_info_20250429.csv")
age_info <- age_info %>% dplyr::rename(eid = Participant.ID,Date.of.attending.assessment.centre = Date.of.attending.assessment.centre...Instance.0,
                                       sex = Sex)
age_info$month_of_birth <- match(age_info$Month.of.birth, month.name)
age_info$attend_year <- year(age_info$Date.of.attending.assessment.centre)
age_info$attend_month <- month(age_info$Date.of.attending.assessment.centre)
age_info$age_in_months <- (age_info$attend_year - age_info$Year.of.birth) * 12 + (age_info$attend_month - age_info$month_of_birth)
age_info$age_in_years <- age_info$age_in_months/12
age_sex <- age_info[,c("eid","sex","age_in_years")]
colnames(age_sex) <- c("eid","sex","age")
#age_sex <- age_sex %>% filter(age >= 40,age <= 70)
rm(age_info)
#p <- read.csv("data/protein_data.csv")[,c(1,2)]

d <- read.csv("~/Desktop/Aging clock/data/disease_info.csv")
colnames(d) <- c("eid","age","sex","Diabetes","Vascular/heart problems","Cancer")
table(d$`Vascular/heart problems`)
d[d == "Prefer not to answer"] <- "Do not know"
d[d == ""] <- "Do not know"

d$`High blood pressure` <- ifelse(d$`Vascular/heart problems` == "Angina|High blood pressure"|
                                    d$`Vascular/heart problems` == "Angina|Stroke|High blood pressure"|
                                    d$`Vascular/heart problems` == "Heart attack|Angina|High blood pressure"|
                                    d$`Vascular/heart problems` == "Heart attack|Angina|Stroke|High blood pressure"|
                                    d$`Vascular/heart problems` == "Heart attack|High blood pressure"|
                                    d$`Vascular/heart problems` == "Heart attack|Stroke|High blood pressure"|
                                    d$`Vascular/heart problems` == "High blood pressure"|
                                    d$`Vascular/heart problems` == "Stroke|High blood pressure",
                                  "Yes","No")
d$`High blood pressure` <- ifelse(d$`Vascular/heart problems` == "Do not know","Do not know",d$`High blood pressure`)
table(d$`High blood pressure`)
d$`Heart attack` <- ifelse(d$`Vascular/heart problems` == "Heart attack"|
                             d$`Vascular/heart problems` == "Heart attack|Angina"|
                             d$`Vascular/heart problems` == "Heart attack|Angina|High blood pressure"|
                             d$`Vascular/heart problems` == "Heart attack|Angina|Stroke"|
                             d$`Vascular/heart problems` == "Heart attack|Angina|Stroke|High blood pressure"|
                             d$`Vascular/heart problems` == "Heart attack|High blood pressure"|
                             d$`Vascular/heart problems` == "Heart attack|Stroke"|
                             d$`Vascular/heart problems` == "Heart attack|Stroke|High blood pressure",
                             "Yes","No")

d$`Heart attack` <- ifelse(d$`Vascular/heart problems` == "Do not know","Do not know",d$`Heart attack`)
d$Stroke <- ifelse(d$`Vascular/heart problems` == "Angina|Stroke"|
                     d$`Vascular/heart problems` == "Angina|Stroke|High blood pressure"|
                     d$`Vascular/heart problems` == "Heart attack|Angina|Stroke"|
                     d$`Vascular/heart problems` == "Heart attack|Angina|Stroke|High blood pressure"|
                     d$`Vascular/heart problems` == "Heart attack|Stroke"|
                     d$`Vascular/heart problems` == "Heart attack|Stroke|High blood pressure"|
                     d$`Vascular/heart problems` == "Stroke"|
                     d$`Vascular/heart problems` == "Stroke|High blood pressure","Yes","No")
d$Stroke <- ifelse(d$`Vascular/heart problems` == "Do not know","Do not know",d$Stroke)
d$Cancer <- ifelse(d$Cancer == "Yes - you will be asked about this later by an interviewer","Yes",d$Cancer)


cli <- read.csv("~/Desktop/Aging clock/data/protein_cohort_clinical_table.csv")
cli <- cli %>% rename(eid = `Participant.ID`,
                      `Townsend deprivation index` = `Townsend.deprivation.index.at.recruitment`,
                      `Smoking Status` = `Smoking.status...Instance.0`,
                      `Alcohol Drinker Status` = `Alcohol.drinker.status...Instance.0`,
                      BMI = `Body.mass.index..BMI....Instance.0`,
                      Ethnic = `Ethnic.background...Instance.0`)
cli$Ethnic <- ifelse(cli$Ethnic == "","Do not know",cli$Ethnic)
cli$`Smoking Status` <- ifelse(cli$`Smoking Status` == "","Do not know",cli$`Smoking Status`)
cli$`Alcohol Drinker Status` <- ifelse(cli$`Alcohol Drinker Status` == "","Do not know",cli$`Alcohol Drinker Status`)

cli[cli == "British"] <- "White"
cli[cli == "Irish"] <- "White"
cli[cli == "Any other white backgroud"] <- "White"

cli[cli == "White and Black Caribbean"] <- "Mixed"
cli[cli == "White and Black African"] <- "Mixed"
cli[cli == "White and Asian"] <- "Mixed"
cli[cli == "Any other mixed background"] <- "Mixed"

cli[cli == "Indian"] <- "Asian or Asian British"
cli[cli == "Pakistani"] <- "Asian or Asian British"
cli[cli == "Bangladeshi"] <- "Asian or Asian British"
cli[cli == "Any other Asian background"] <- "Asian or Asian British"


cli[cli == "Caribbean"] <- "Black or Black British"
cli[cli == "African"] <- "Black or Black British"
cli[cli == "Any other Black background"] <- "Black or Black British"

f <- read.csv("~/Desktop/Aging clock/data/protein_cohort_follow_up_20250429.csv")
colnames(f) <- c("eid","Date.of.attending.assessment.centre","Date.of.death",
                 "Date.of.cancer.diagnosis","Date.lost.to.follow.up","Death.record.origin")
f$Date.of.attending.assessment.centre <- as.Date(f$Date.of.attending.assessment.centre)
f$Date.of.death <- as.Date(f$Date.of.death)
f$duration_of_follow_up <- as.numeric(f$Date.of.death - f$Date.of.attending.assessment.centre)
f$duration_of_follow_up <- f$duration_of_follow_up/365.25

death_info <- read.csv("~/Desktop/Aging clock/data/protein_cohort_death_info_20250501.csv")
death_info <- death_info %>% dplyr::rename(eid = Participant.ID,Date_of_death = Date.of.death...Instance.0,
                                           Primary_date_of_death_ICD10 = Underlying..primary..cause.of.death..ICD10...Instance.0,
                                           Description_of_cause_of_death = Description.of.cause.of.death...Instance.0)
#death_info <- separate(death_info,`Underlying..primary..cause.of.death..ICD10...Instance.0`,into = c("number","disease"),sep = " ")
#cancer_codes <- death_info$number[grepl("^C(0[0-9]|[1-8][0-9]|9[0-7])", death_info$number)]

s <- read.csv("~/Desktop/Aging clock/data/protein_cohort_sex_hormone_20250430.csv") %>% 
  dplyr::rename(eid = Participant.ID,Oestradiol = Oestradiol...Instance.0,Testosterone = Testosterone...Instance.0,
                SHBG = SHBG...Instance.0,Age.at.menopause = Age.at.menopause..last.menstrual.period....Instance.0)
s$menopause_status <- ifelse(s$Age.at.menopause == '',"Postmenopause","Premenopause")


t1 <- merge(age_sex,cli,by = "eid") 
t1$Qualifications...Instance.0 <- NULL
t1$Duration.of.moderate.physical.activity..pilot....Instance.0 <- NULL

d$age <- NULL
d$sex <- NULL
t2 <- merge(t1,d,by = "eid")

t3 <- merge(t2,death_info,by = "eid")
t4 <- merge(t3,s,by = "eid")
f01 <- merge(t4,f,by = "eid")

f01$`Death record` <- ifelse(is.na(f01$Date.of.death),"Not dead","Dead")
f01$`Death record` <- ifelse(f01$Date.lost.to.follow.up == '',f01$`Death record`,"Lost to follow up")


f01$`Age group` <- ifelse(f01$age < 51,"39-50 years old","yeas")
f01$`Age group` <- ifelse(f01$age >= 51 & f01$age < 61,"50-60 years old",f01$`Age group`)
f01$`Age group` <- ifelse(f01$age >= 61,"60-71 years old",f01$`Age group`)
f01 <- f01 %>% dplyr::rename(Sex = sex)
write.csv(f01,"~/Desktop/Aging clock/Figures JZH 20250429/Supplemental Table 1.csv")

## heart_failure
d3 <- read.csv("Documents/博士毕业/data/disease_data/heart_failure_participant.csv")
d3$Date.J81.first.reported..pulmonary.oedema. <- NULL
d3$hear_failure <- ifelse(d3$Date.I50.first.reported..heart.failure. == "","No","Yes")
#d3$hear_failure <- as.numeric(d3$hear_failure)
d3 <- d3[,c("Participant.ID","hear_failure")]
colnames(d3) <- c("eid","Heart failure")

## hypertension
d4 <- read.csv("Documents/博士毕业/data/disease_data/Hypertension_20251201_participant.csv")
d4$hypertension <- ifelse(d4$Date.I10.first.reported..essential..primary..hypertension. == '',"No","Yes")
d4$hypertension <- ifelse(d4$Date.I11.first.reported..hypertensive.heart.disease. == "",d4$hypertension,"Yes")
d4$hypertension <- ifelse(d4$Date.I12.first.reported..hypertensive.renal.disease. == "",d4$hypertension,"Yes")
d4$hypertension <- ifelse(d4$Date.I13.first.reported..hypertensive.heart.and.renal.disease. == "",d4$hypertension,"Yes")
d4$hypertension <- ifelse(d4$Date.I15.first.reported..secondary.hypertension. == "",d4$hypertension,"Yes")
#d4$hypertension <- as.numeric(d4$hypertension)
d4 <- d4[,c("Participant.ID","hypertension")]
colnames(d4) <- c("eid","Hypertension")

## myocardial_infartion
d5 <- read.csv("Documents/博士毕业/data/disease_data/myocardial_infartion_participant.csv")
d5$myocardial_infartion <- ifelse(d5$Date.I21.first.reported..acute.myocardial.infarction. == '',"No","Yes")
d5$myocardial_infartion <- ifelse(d5$Date.I22.first.reported..subsequent.myocardial.infarction. == "",d5$myocardial_infartion,"Yes")
d5$myocardial_infartion <- ifelse(d5$Date.I23.first.reported..certain.current.complications.following.acute.myocardial.infarction. == "",d5$myocardial_infartion,"Yes")
d5$myocardial_infartion <- ifelse(d5$Date.I24.first.reported..other.acute.ischaemic.heart.diseases. == "",d5$myocardial_infartion,"Yes")
d5$myocardial_infartion <- ifelse(d5$Date.I25.first.reported..chronic.ischaemic.heart.disease. == "",d5$myocardial_infartion,"Yes")
#d5$myocardial_infartion <- as.numeric(d5$myocardial_infartion)
d5 <- d5[,c("Participant.ID","myocardial_infartion")]
colnames(d5) <- c("eid","Myocardial infartion")


f01 <- merge(f01,d3,by = "eid")
f01 <- merge(f01,d4,by = "eid")
f01 <- merge(f01,d5,by = "eid")
#theme_gtsummary_compact()
#theme_gtsummary(
#  pvalue_fun = function(x) style_pvalue(x, digits = 3)
#)
colnames(f01)[3] <- "Age"
table3 <- f01 %>%
  select(Age,`Townsend deprivation index`,Sex,BMI,`Smoking Status`,`Alcohol Drinker Status`,`Heart failure`,`Hypertension`,`Myocardial infartion`) %>%
  tbl_summary(digits = list(Age = c(0, 2),
                            `Townsend deprivation index` = c(0, 2),
                            Sex = c(0, 2),
                            BMI = c(0, 2),
                            `Smoking Status` = c(0, 2),
                            `Alcohol Drinker Status` = c(0, 2),
                            `Heart failure` = c(0, 2),
                            `Hypertension` = c(0, 2),
                            `Myocardial infartion` = c(0, 2)),
              by = Sex,
              missing = "no",
              statistic = all_continuous() ~ c("{mean} ({sd})",
                                     "{median} ({p25}, {p75})", 
                                     "{min}, {max}"),
              type = list(Age = "continuous2",`Townsend deprivation index` = "continuous2",BMI = "continuous2")) %>%
  #tbl_summary(type = list(age ~ "categorical", gender ~ "categorical")) %>%
  bold_labels() %>%
  add_p(pvalue_fun = label_style_pvalue(digits = 3)) %>%
  modify_header(label = "")
  

table3 %>%
  as_hux_xlsx(file = 'Desktop/CKB/Table/Table 1.xlsx')

table3 %>%
  as_flex_table() %>%
  flextable::save_as_docx(table3, path = 'Desktop/CKB/Table/Table 1.docx')

#f01 <- separate(f01,`Primary_date_of_death_ICD10`,into = c("number","disease"),sep = " ")
#cancer_codes <- f01$number[grepl("^C(0[0-9]|[1-8][0-9]|9[0-7])", f01$number)]


################ CKB ###################
rm(list=ls())
gc()
library(data.table)
questionnaires <- fread("Desktop/CKB/DAR-2025-00210-V1/data_baseline_questionnaires.csv")
questionnaires$smoking_category
f <- questionnaires[,c("csid","is_female","age_at_study_date_x100","bmi_calc","smoking_category",'alcohol_category')]
#rownames(f) <- f$csid
#f$csid <- NULL
colnames(f) <- c("csid","Sex","Age","BMI","Smoking Status","Alcohol Drinker Status")
f$Sex <- ifelse(f$Sex == "1","Female","Male")
f$Age <- f$Age/100
f$`Smoking Status` <- ifelse(f$`Smoking Status` == "1","Never smoker",f$`Smoking Status`)
f$`Smoking Status` <- ifelse(f$`Smoking Status` == "2","Occasional smoker",f$`Smoking Status`)
f$`Smoking Status` <- ifelse(f$`Smoking Status` == "3","Ex regular smoker",f$`Smoking Status`)
f$`Smoking Status` <- ifelse(f$`Smoking Status` == "4","Smoker",f$`Smoking Status`)
f$`Alcohol Drinker Status` <- ifelse(f$`Alcohol Drinker Status` == "1","Never regular",f$`Alcohol Drinker Status`)
f$`Alcohol Drinker Status` <- ifelse(f$`Alcohol Drinker Status` == "2","Ex-regular",f$`Alcohol Drinker Status`)
f$`Alcohol Drinker Status` <- ifelse(f$`Alcohol Drinker Status` == "3","Occasional",f$`Alcohol Drinker Status`)
f$`Alcohol Drinker Status` <- ifelse(f$`Alcohol Drinker Status` == "4","Monthly",f$`Alcohol Drinker Status`)
f$`Alcohol Drinker Status` <- ifelse(f$`Alcohol Drinker Status` == "5","Reduced intake",f$`Alcohol Drinker Status`)
f$`Alcohol Drinker Status` <- ifelse(f$`Alcohol Drinker Status` == "6","Weekly",f$`Alcohol Drinker Status`)

disease <- read.csv("Desktop/CKB/CKB/processed_data/disease.info.csv",row.names = 1,check.names = F)
disease[disease == 0] <- "No"
disease[disease == 1] <- "Yes"
disease$csid <- rownames(disease)

f0 <- merge(f,disease,by = 'csid')

table3 <- f0 %>%
  select(Age,Sex,BMI,`Smoking Status`,`Alcohol Drinker Status`,`Hypertension`,`Vascular disease`,`Ischaemic heart disease`,`Heart failure`,`Any stroke`,`Haemorrhagic stroke, including sequelae`,`Ischaemic stroke, including sequelae`,`Cerebrovascular disease`) %>%
  tbl_summary(digits = list(Age = c(0, 2),
                            Sex = c(0, 2),
                            BMI = c(0, 2),
                            `Smoking Status` = c(0, 2),
                            `Alcohol Drinker Status` = c(0, 2),
                            `Hypertension` = c(0, 2),
                            `Vascular disease` = c(0,2),
                            `Ischaemic heart disease` = c(0, 2),
                            `Heart failure` = c(0, 2),
                            `Any stroke`  = c(0, 2),
                            `Haemorrhagic stroke, including sequelae` = c(0, 2),
                            `Ischaemic stroke, including sequelae` = c(0, 2),
                            `Cerebrovascular disease` = c(0, 2)),
              by = Sex,
              missing = "no",
              statistic = all_continuous() ~ c("{mean} ({sd})",
                                               "{median} ({p25}, {p75})", 
                                               "{min}, {max}"),
              type = list(Age = "continuous2",BMI = "continuous2")) %>%
  #tbl_summary(type = list(age ~ "categorical", gender ~ "categorical")) %>%
  bold_labels() %>%
  add_p(pvalue_fun = label_style_pvalue(digits = 3)) %>%
  modify_header(label = "")


table3 %>%
  as_hux_xlsx(file = 'Desktop/CKB/Table/Table 2.xlsx')

table3 %>%
  as_flex_table() %>%
  flextable::save_as_docx(table3, path = 'Desktop/CKB/Table/Table 2.docx')
