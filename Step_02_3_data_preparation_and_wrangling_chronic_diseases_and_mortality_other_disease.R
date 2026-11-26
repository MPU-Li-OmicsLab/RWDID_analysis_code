rm(list = ls())
## -------------------- Step 0 Loading Packages. --------------------
library(tidyr)
library(dplyr)
library(readr)
library(Hmisc)
library(glue)
library(stringr)

## -------------------- Step 1 住院诊断信息 --------------------
# date
date <- Sys.Date()

### -------------------- Step 1.1 ICD-9/10 import和代码转换工具 --------------------
# 加载ICD诊断代码
source("./function/icd9_codings.R")
source("./function/icd10_codings.R")
# load read code conversion tables, gp_clinical中的代码转换工具
read_v2_icd9 <- read.csv('./data/read_v2_icd9.csv')
read_v3_icd9 <- read.csv('./data/read_v3_icd9.csv')
read_v2_icd10 <- read.csv('./data/read_v2_icd10.csv')
read_v3_icd10 <- read.csv('./data/read_v3_icd10.csv')


# make empty list
read_codes <- as.list(rep(1,length(icd10_include)))

# get all read codee equivalents of ICD9/10 codes
for (i in seq_along(icd10_include)) {
  icd10_v2 <- read_v2_icd10$read_code[which(read_v2_icd10$icd10_code %in% icd10_include[[i]])]
  icd10_v3 <- read_v3_icd10$read_code[which(read_v3_icd10$icd10_code %in% icd10_include[[i]])]
  icd9_v2 <- read_v2_icd9$read_code[which(read_v2_icd9$icd9_code %in% icd9_include[[i]])]
  icd9_v3 <- read_v3_icd9$read_code[which(read_v3_icd9$icd9_code %in% icd9_include[[i]])]
  
  read_codes[[i]] <- c(icd10_v2, icd10_v3, icd9_v2, icd9_v3)
}

paste(depression_icd10, collapse = ", ")
paste(depression_icd9, collapse = ", ")

# list of diseases
events <- c(
  Cs(
    depression,
    t1diabetes,
    t2diabetes,
    all_stroke,
    hypertension,
    dyslipidemia,
    all_dementia,
    AF, 
    HF,
    MI,
    IBD,
    IHD,
    emphysema_COPD,
    liver, 
    kidney,
    alzheimers,
    parkinsons,
    rheumatoid,
    macular_degen,
    osteoporosis,
    osteoarthritis
  )
)

### -------------------- Step 1.2 Records in HES inpatient main dataset 数据导入与整理 --------------------
####### 以下注释部分仅运行一次即可
# # https://biobank.ndph.ox.ac.uk/ukb/field.cgi?id=42040
# # https://biobank.ndph.ox.ac.uk/ukb/field.cgi?id=41259
# # Data-Field 41259
# # Description:	Records in HES inpatient main dataset
# # import HES diagnoses
# hesin <- read.csv("/UK Biobank/data_hesin/hesin.csv")
# head(hesin)
# hesin_diag <- read.csv("/UK Biobank/data_hesin/hesin_diag.csv")
# head(hesin_diag)
# 
# # join by eid and ins_index
# hesin_table <- merge(
#   hesin,
#   hesin_diag,
#   by = c('eid', 'ins_index')
# )
# 
# # remove large objects from memory
# rm(hesin, hesin_diag)
# gc()
# 
# ### -------------------- Step 1.3 GP clinical events 数据导入与整理 --------------------
# # https://biobank.ndph.ox.ac.uk/ukb/field.cgi?id=42040
# # Data-Field 42040
# # Description:	GP clinical event records
# 
# # GP diagnoses 是另外一种编码模式，文章仅采用ICD-10即可
# 
# # import GP diagnoses
# # gp_clinical <- read.csv("/UK Biobank/data_gp/gp_clinical_data.csv")
# # 
# # colnames(gp_clinical)
# # head(gp_clinical)
# 
# 
# 
# #### 其他部分完成
# # import cause of death (COD) data. 
# 
# ### -------------------- Step 1.4 合并二者数据，生成汇总表 --------------------
# #### -------------------- Step 1.4.1 hesin data筛选整理 --------------------
# 
# # subset hesin data to those who have a matching diagnosis
# data <- hesin_table %>%
#   mutate(date_hes = if_else(is.na(epistart) | epistart == "", admidate, epistart)) %>%
#   # code date column as Date
#   mutate(date_hes = as.Date(date_hes, format = "%Y-%m-%d")) %>%
#   # Order the dataframe by eid and date
#   arrange(eid, date_hes) %>%
#   select(eid, date_hes, diag_icd10, diag_icd9) %>%
#   mutate(diag_icd10 = str_extract(diag_icd10, "^[A-Z0-9.]+")) %>%
#   mutate(diag_icd9 = str_extract(diag_icd9, "^[A-Z0-9.]+"))
# 
# # 筛选出每个诊断对应的最小的时间
# # icd-10
# data_icd10 <- data %>%
#   group_by(eid, diag_icd10) %>%
#   summarise(date_hes = min(date_hes)) %>%
#   ungroup() %>%
#   mutate(diag_icd9 = NA)
# 
# # icd-9
# data_icd9 <- data %>%
#   group_by(eid, diag_icd9) %>%
#   summarise(date_hes = min(date_hes)) %>%
#   ungroup() %>%
#   mutate(diag_icd10 = NA)
# 
# length(unique(data$eid))
# 
# 
# # # 以下部分用作数据验证
# # 诊断的结果一致，补充了41270和41280中缺失的时间部分，以及补充icd9的信息
# # # 与41270和41280的结果比对
# # load("./data/dat_long_icd10.RData")
# # test_data <- data %>%
# #   filter(eid == 5237105)
# # # test_data <- data %>%
# # #   filter(eid == 2083293)
# # 
# # test_data2 <- dat_long_icd10 %>%
# #   filter(eid == 5237105) %>%
# #   filter(!is.na(icd10_diagnosis))
# 
# #### -------------------- Step 1.4.2 数据合并 --------------------
# diag_dat_long <- data_icd10 %>%
#   bind_rows(data_icd9) %>%
#   # Order the dataframe by eid
#   arrange(eid)
# 
# 
# save(diag_dat_long, file = './data/hesin_long_icd10_icd9_data.RData')

load('./data/hesin_long_icd10_icd9_data_0603.RData')

# 生成新的icd10和icd9，带点号，diag_icd10和diag_icd9不带点
diag_dat_long <- diag_dat_long %>%
  mutate(icd10 = diag_icd10,
         icd9 = diag_icd9,
         diag_icd10 = if_else(is.na(diag_icd10), diag_icd10, str_replace_all(diag_icd10, "\\.", "")),
         diag_icd9 = if_else(is.na(diag_icd9), diag_icd9, str_replace_all(diag_icd9, "\\.", ""))
  )

## -------------------- Step 2 Build disease status and times --------------------
# 取出eid这一列
load("./data/ukb_data_diagnosis.RData")
ukb_data_icd_disease <- as.data.frame(ukb_data$eid)
colnames(ukb_data_icd_disease) <- "eid"

# Censoring dates
# https://biobank.ndph.ox.ac.uk/ukb/exinfo.cgi?src=Data_providers_and_dates
endtime <- as.Date("2022-10-31", format = "%Y-%m-%d")

### -------------------- Step 2.1 单一的疾病COPD诊断 --------------------
# 以生成好的COPD诊断ICD数据为例。
# COPD_data <- diag_dat_long %>%
#   mutate(COPD_status = if_else(diag_icd10 %in% COPD_icd10 | diag_icd9 %in% COPD_icd9, 1, 0)) %>%
#   filter(COPD_status == 1) %>%
#   group_by(eid) %>%
#   # 筛选最小的诊断时间
#   slice_min(date_hes, with_ties = FALSE) %>%
#   ungroup() %>%
#   mutate(COPD_time = date_hes) %>%
#   select(eid, COPD_status, COPD_time)
# 
# table(COPD_data$COPD_status)

### -------------------- Step 2.2 events中的疾病统一生成 --------------------
for (event in events) {
  event_icd10 <- get(paste0(event, "_icd10"))
  event_icd9 <- get(paste0(event, "_icd9"))
  
  event_data <- diag_dat_long %>%
    mutate(!!paste0(event, "_status") := if_else(diag_icd10 %in% event_icd10 | diag_icd9 %in% event_icd9, 1, 0)) %>%
    filter(get(paste0(event, "_status")) == 1) %>%
    group_by(eid) %>%
    # 筛选最小的诊断时间
    slice_min(date_hes, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(!!paste0(event, "_time") := date_hes) %>%
    select(eid, !!paste0(event, "_status"), !!paste0(event, "_time"))
  
  # 左连接
  ukb_data_icd_disease <- ukb_data_icd_disease %>%
    left_join(event_data, by = "eid") %>%
    mutate(
      !!paste0(event, "_status") := if_else(is.na(get(paste0(event, "_status"))), 0, get(paste0(event, "_status"))),
      !!paste0(event, "_time") := if_else(is.na(get(paste0(event, "_time"))), endtime, get(paste0(event, "_time")))
    )
}

ukb_data_icd_disease %>% count(t2diabetes_status)

## -------------------- Step 3 基线回答疾病信息 --------------------
### -------------------- Step 3.1 Non-cancer illness code, self-reported数据导入与整理 --------------------
# https://biobank.ndph.ox.ac.uk/ukb/field.cgi?id=20002
# Data-Field 20002
# Description:	Non-cancer illness code, self-reported

# depression
depression_dx <- c(
  # depression
  "1286", "1291", "1531")

# type I diabetes (E11)
t1diabetes_dx <- c(
  # type 2 diabetes
  "1220", "1221", "1222", "1521")

# type II diabetes (E11)
t2diabetes_dx <- c(
  # type 2 diabetes
  "1223")

all_stroke_dx <- c(
  # stroke
  "1081", 
  # subarachnoid haemorrhage
  "1086", 
  # brain haemorrhage
  "1491", 
  # ischaemic stroke
  "1583")

# hypertension (I10–I15)
hypertension_dx <- c(
  # hypertension
  "1065", 
  # essential hypertension
  "1072")

# all-cause dementia (A81.0, F00-F03, F05.1, F10.6, G30-G31, I67.3)
all_dementia_dx <- c(
  # dementia/alzheimers/cognitive impairment
  "1263")

AF_dx <- c(
  # Atrial fibrillation
  "1471",
  "1483")

HF_dx <- c(
  # Heart Failure
  "1076",
  "1079")

MI_dx <- c(
  # Heart Failure
  "1075")


# IBD (irritable bowel syndrome),此处的1154为field 20002内部的代码
IBD_dx <- c(
  # IBD
  "1154")

# Endometriosis
endometriosis_dx <- c(
  # endometriosis
  "1402")

# type II diabetes (E11)
t2diabetes_dx <- c(
  # type 2 diabetes
  "1223")

# ischemic heart diseases (I20–I25)
IHD_dx <- c(
  # angina
  "1074", 
  # heart attack/myocardial infarction
  "1075")

ischemic_stroke_dx <- c(
  # ischaemic stroke
  "1583")

SH_stroke_dx <- c(
  # subarachnoid haemorrhage
  "1086")

IH_stroke_dx <- c(
  # brain haemorrhage
  "1491")

all_stroke_dx <- c(
  # stroke
  "1081", 
  # subarachnoid haemorrhage
  "1086", 
  # brain haemorrhage
  "1491", 
  # ischaemic stroke
  "1583")

# COPD and emphysema (J40–J47)
emphysema_COPD_dx <- c(
  # chronic obstructive airways disease/COPD
  "1112", 
  # Emphysema/chronic bronchitis
  "1113",
  # emphysema
  "1472") 

# COPD and emphysema (J40–J47)
COPD_dx <- c(
  # chronic obstructive airways disease/COPD
  "1112") 

# COPD and emphysema (J40–J47)
emphysema_dx <- c(
  # Emphysema/chronic bronchitis
  "1113",
  # emphysema
  "1472") 

# chronic liver disease (K70, K73-K74)
liver_dx <- c(
  # non-infective hepatitis
  "1157", 
  # liver failure/cirrhosis
  "1158", 
  # alcoholic liver disease / alcoholic cirrhosis
  "1604")

# chronic kidney disease (N18)
kidney_dx <- c(
  # renal/kidney failure
  "1192", 
  # renal failure requiring dialysis
  "1193", 
  # renal failure not requiring dialysis
  "1194")

# all-cause dementia (A81.0, F00-F03, F05.1, F10.6, G30-G31, I67.3)
all_dementia_dx <- c(
  # dementia/alzheimers/cognitive impairment
  "1263")

# vascular dementia (F01, I67.3)
vasc_dementia_dx <- NULL

# Alzheimer's (F00, G30)
alzheimers_dx <- NULL

# Parkinsons (G20-G22)
parkinsons_dx <- c(
  # parkinsons disease
  "1262")

# rheumatoid arthritis (M05-06)
rheumatoid_dx <- c(
  # rheumatoid arthritis
  "1464")

# macular degeneration (H35.3)
macular_dx <- c(
  # macular degeneration
  "1528")

# osteoporosis (M80-M81)
osteoporosis_dx <- c(
  # osteoporosis
  "1309")

# osteoarthritis (M15-M19)
osteoarthritis_dx <- c(
  # osteoarthritis
  "1465")

# hypertension (I10–I15)
hypertension_dx <- c(
  # hypertension
  "1065", 
  # essential hypertension
  "1072")

# create list of all codes
dx_codes <- list(
  depression_dx,
  t1diabetes_dx,
  t2diabetes_dx,
  all_stroke_dx,
  hypertension_dx,
  # empty for dyslipidemia
  NULL,
  all_dementia_dx,
  AF_dx,
  HF_dx,
  MI_dx,
  IBD_dx,
  IHD_dx,
  emphysema_COPD_dx,
  liver_dx,
  kidney_dx,
  alzheimers_dx,
  parkinsons_dx,
  rheumatoid_dx,
  macular_dx,
  osteoporosis_dx,
  osteoarthritis_dx
)

colnames(ukb_data %>% select(starts_with('p20002')))

# non-cancer codes
prefix <- "p20002_i0_a"
suffix <- seq(0,33)
illness_all <- paste0(prefix, suffix)


# 筛选出以"p20002"为开头的列和eid一起，构建单独的数据框
# subset to just clinical iterview ukb_dataa
ukb_data_dx <- ukb_data[c("eid", illness_all)]

# loop to code baseline dx variables
for (i in seq_along(events)) {
  
  # set column name and dx list per iteration
  # 生成列名
  dx_col <- glue("{events[i]}_baseline_dx")
  # 选择上面构建好的疾病诊断代码
  code_list <- dx_codes[[i]]
  
  # code diagnosis
  # 循环判断是否有疾病诊断，即TRUE和FALSE的数量
  ukb_data_dx[dx_col] <- as.numeric(
    rowSums(
      sapply(ukb_data_dx[illness_all], "%in%", code_list),
      na.rm = TRUE) > 0)
  
  # progress
  cat('Completed:', i, '/', length(events), '\r')
  
}

# list of column names for baseline clinical iterview
# 生成要取出的列名
baseline_dx_columns <- paste0(events, "_baseline_dx")

# 数据筛选出
ukb_data_dx <- subset(
  ukb_data_dx,
  select = c(
    "eid",
    baseline_dx_columns
  )
)

ukb_data_dx %>% count(t2diabetes_baseline_dx)

### -------------------- Step 3.2 基线患病用药的情况 --------------------
# recode_medications
# medication intake information was asked separately in men and women:
## https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=6177
## https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=6153

colnames(ukb_data %>% select(starts_with('p6177')))
colnames(ukb_data %>% select(starts_with('p6153')))
ukb_data %>% count(p6177_i0)
ukb_data %>% count(p6153_i0)

#### -------------------- Step 3.2.1 列的处理 --------------------
#### 6153
# 1. 使用gsub去除字符串中的方括号，然后用strsplit分割成向量
ukb_data$c6153_i0 <- lapply(ukb_data$p6153_i0, function(x) as.numeric(unlist(strsplit(gsub("\\[|\\]", "", x), ", "))))

# 2. 找到最大长度的列表
max_length <- max(sapply(ukb_data$c6153_i0, length))

# 3. 创建新的列
for (i in 0:(max_length - 1)) {
  ukb_data[[paste0("p6153_i0_a", i)]] <- sapply(ukb_data$c6153_i0, function(x) if (length(x) > i) x[i + 1] else NA)
}

# 4. 删除中间生成的变量
ukb_data <- ukb_data %>%
  select(-c6153_i0)

#### 6177
# 1. 使用gsub去除字符串中的方括号，然后用strsplit分割成向量
ukb_data$c6177_i0 <- lapply(ukb_data$p6177_i0, function(x) as.numeric(unlist(strsplit(gsub("\\[|\\]", "", x), ", "))))

# 2. 找到最大长度的列表
max_length <- max(sapply(ukb_data$c6177_i0, length))

# 3. 创建新的列
for (i in 0:(max_length - 1)) {
  ukb_data[[paste0("p6177_i0_a", i)]] <- sapply(ukb_data$c6177_i0, function(x) if (length(x) > i) x[i + 1] else NA)
}

# 4. 删除中间生成的变量
ukb_data <- ukb_data %>%
  select(-c6177_i0)

#### -------------------- Step 3.2.2 变量生成 --------------------
ukb_data_med <- ukb_data %>%
  mutate(cholesterol_meds = if_else(rowSums(
    select(., starts_with("p6177_i0_a") |
             starts_with("p6153_i0_a")) == 1, na.rm = TRUE
  ) > 0, 1, 0)) %>%
  mutate(blood_pressure_meds = if_else(rowSums(
    select(., starts_with("p6177_i0_a") |
             starts_with("p6153_i0_a")) == 2, na.rm = TRUE
  ) > 0, 1, 0)) %>%
  mutate(insulin = if_else(rowSums(
    select(., starts_with("p6177_i0_a") |
             starts_with("p6153_i0_a")) == 3, na.rm = TRUE
  ) > 0, 1, 0)) %>%
  select(eid, cholesterol_meds, blood_pressure_meds, insulin)


ukb_data %>% count(p31)
ukb_data_med %>% count(cholesterol_meds)

ukb_data %>% count(p6177_i0_a0)
ukb_data %>% count(p6153_i0_a0)
ukb_data %>% count(p6153_i0_a0 == 1 | p6177_i0_a0 == 1)


## -------------------- Step 4 Build all-cause mortality --------------------
### -------------------- Step 4.1 death_cause数据导入与整理 --------------------
dat_COD <- read.csv("/UK Biobank/data_death/death_cause_data.csv")

# 长数据转换为宽数据，将每个诊断和ins转化为列名，这样做法方便后续时间的合并
dat_COD <-
  pivot_wider(dat_COD,
              # any new value in "ins_index" or "arr_index" becomes a new column
              names_from = c(ins_index,
                             arr_index),
              # populate new columns with corresponding value from COD column
              values_from = cause_icd10) 

# remove level variable (it's redundant to the arr_index information)
dat_COD <- subset(dat_COD,
                  select = -c(level))


### the dataset now has two rows for each eid: 
### instance index = 0 data are all in one row and instance = 1 are all on second
### now we collapse the two rows for each eid into one row
### 数据集现在每个 eid 有两行：
### 实例索引 = 0 数据都在一行中，实例 = 1 都在第二行
### 现在我们将每个 eid 的两行折叠为一行

# prepare dataset
dat_COD <- sapply(dat_COD, as.character) # data need to be character class for transpose function
dat_COD[is.na(dat_COD)] <- "" # NA values will cause errors in the transpose
dat_COD <- as.data.frame(dat_COD) # convert back to df

# transpose dataset by merging all rows with a unique eid into one row
dat_COD <- dat_COD %>%
  group_by(eid) %>%
  summarise_all(funs(trimws(paste(., collapse = ""))))

dat_COD[dat_COD == ""] <- NA # convert empty cells back to NA

### replace column names

# new column names
prefix <- "cause_icd_0_"
suffix <- seq(0,14)
ICD10_0 <- paste0(prefix, suffix)

# old names to replace
prefix <- "0_"
suffix <- seq(0,14)
replace1 <- paste0(prefix, suffix)

# new column names
prefix <- "cause_icd_1_"
suffix <- seq(0,9)
ICD10_1 <- paste0(prefix, suffix)

# old names to replace
prefix <- "1_"
suffix <- seq(0,9)
replace2 <- paste0(prefix, suffix)

# loop to replace instance = 0 column names
for(j in seq_along(replace1)){
  names(dat_COD)[names(dat_COD) == replace1[j]] <- ICD10_0[j]
}

# loop to replace instance = 1 column names
for(j in seq_along(replace2)){
  names(dat_COD)[names(dat_COD) == replace2[j]] <- ICD10_1[j] 
}

# reorder columns in ascending order
col_order <- c("eid", ICD10_0, ICD10_1)
dat_COD <- dat_COD[, col_order]


### -------------------- Step 4.2 dead数据导入与整理 --------------------
# import mortality data
mort <- read.csv("/UK Biobank/data_death/death_data.csv")

### prepare death date data 

# remove duplicate date of death record row for any participant (e.g., where "ins_index = 1"). 
# date in ins_index = 1 shows the same date so it is redundant
mort <- mort[which(mort$ins_index == '0'), ]

# check how date is formatted for correct as.Date formatting
head(mort$date_of_death) 

# set as date
mort <- mort %>%
  mutate(date_of_death = as.Date(date_of_death, format="%Y-%m-%d"))


# check for any formatting errors
head(mort$date_of_death) 


### -------------------- Step 4.3 合并mort和dat_COD两个数据框 --------------------
### merge date and cause of death data 
# Note: some participants have a date of death but not cause
mort <- merge(
  mort,
  dat_COD, 
  by = "eid", 
  all.x = TRUE
) 

### create mortality event indicators by primary or secondary cause of death
mort_ICD <- c(ICD10_0, ICD10_1)

### 列的拆分
# "S62.00 Fracture"这样的字符串，拆分成S6200
mort <- mort %>%
  mutate_at(vars(starts_with("cause_icd")), 
            ~ if_else(is.na(.), ., str_replace_all(str_extract(., "^[A-Z0-9.]+"), "\\.", "")))

# 时间转换
mort <- mort %>% 
  mutate(date_of_death = as.Date(date_of_death , format = "%Y-%m-%d"))

### -------------------- Step 4.4 生成疾病相关的死亡时间 --------------------
# 创建eid列
ukb_data_mort <- as.data.frame(ukb_data$eid)
colnames(ukb_data_mort) <- "eid"

# 死亡的最终节点和诊断的最终节点不一致
# https://biobank.ndph.ox.ac.uk/ukb/exinfo.cgi?src=Data_providers_and_dates
endtime <- as.Date("2022-11-30", format = "%Y-%m-%d")

#### -------------------- Step 4.4.1 all_cause_mortality --------------------
all_cause_mortality <- mort %>%
  mutate(all_cause_mortality_status = 1) %>%
  select(eid, date_of_death, all_cause_mortality_status)

ukb_data_mort <- ukb_data_mort %>%
  left_join(all_cause_mortality) %>%
  mutate(date_of_death = ifelse(is.na(date_of_death), endtime, date_of_death)) %>%
  mutate(all_cause_mortality_status = ifelse(is.na(all_cause_mortality_status), 0, all_cause_mortality_status)) %>% 
  mutate(date_of_death = as.Date(date_of_death , format = "%Y-%m-%d", origin = "1970-01-01"))

# 查看数量
ukb_data_mort %>% count(all_cause_mortality_status)

#### -------------------- Step 4.4.2 detailed list of diseases --------------------
# list of diseases
events <- c(
  Cs(
    depression,
    t1diabetes,
    t2diabetes,
    all_stroke,
    hypertension,
    dyslipidemia,
    all_dementia,
    AF, 
    HF,
    MI,
    IBD,
    IHD,
    emphysema_COPD,
    liver, 
    kidney,
    alzheimers,
    parkinsons,
    rheumatoid,
    macular_degen,
    osteoporosis,
    osteoarthritis
  )
)


# 循环生成events中疾病相关死亡状态的列
# 根据 events 数据生成 icd_codes_list
icd_codes_list <- lapply(events, function(event) get(paste0(event, "_icd10")))
names(icd_codes_list) <- events

# 初始化状态列
for (event in events) {
  icd_codes <- icd_codes_list[[event]]
  column_name <- paste(event, "mortality_status", sep = "_")
  mort <- mort %>%
    mutate(!!column_name := if_else(
      rowSums(sapply(select(., starts_with("cause_icd")), `%in%`, icd_codes), na.rm = TRUE) > 0, 
      1, 
      0
    ))
}

colnames(mort)
# 筛选出结果列
mort_detail <- mort %>%
  select(eid, ends_with("_status"))

mort_detail %>% count(depression_mortality_status)
# 合并到ukb_data_mort数据集上
ukb_data_mort <- ukb_data_mort %>%
  left_join(mort_detail) %>%
  # 将以'_status'结尾的列中的NA替换为0
  mutate(across(ends_with("_status"), ~replace_na(., 0)))

# 验证
ukb_data_mort %>% count(depression_mortality_status)


## -------------------- Step 5 生成随访信息以及时间的信息 --------------------
### -------------------- Step 5.1 三部分数据合并，方便后续时间的合并 --------------------
ukb_data_outcomes <- ukb_data_icd_disease %>%
  left_join(ukb_data_med) %>%
  left_join(ukb_data_dx) %>%
  left_join(ukb_data_mort)

### -------------------- Step 5.2 Build the lost-to-follow-up --------------------
# ############################################################################ #
# 190: Reason lost to follow-up.
# 1	Death reported to UK Biobank by a relative
# 2	NHS records indicate they are lost to follow-up
# 3	NHS records indicate they have left the UK
# 4	UK Biobank sources report they have left the UK
# 5	Participant has withdrawn consent for future linkage
# ############################################################################ #

head(ukb_data %>% select(starts_with('p190')))
ukb_data %>% count(p190)

# Categorizing lost-to-follow-up based on p190 values
# 1 lost follow up
# 0 not lost follow up
ukb_data_lost_follow <- ukb_data %>%
  mutate(lost_follow_up_status = ifelse(p190 %in% 2:5, 1, 0)) %>%
  select(eid, lost_follow_up_status)

# 合并到ukb_data_outcomes数据上
ukb_data_outcomes <- ukb_data_outcomes %>%
  left_join(ukb_data_lost_follow)

ukb_data_outcomes %>% count(lost_follow_up_status)

### -------------------- Step 5.3 Build the numeric disease time and date of death --------------------
# 生成基线时间
# 默认的基线时间
# # ############################################################################ #
# # 53: Date of attending assessment centre.
# # ############################################################################ #
# 
# head(ukb_data %>% select(starts_with('p53')))
# 
# ukb_data_baseline_time <- ukb_data %>%
#   mutate(baseline_time = as.Date(p53_i0)) %>%
#   select(eid, baseline_time)
# 
# # 筛选诊断的时间的列名，并删除最后的baseline_time
# time_colname <- head(colnames(ukb_data_outcomes %>% select(date_of_death, ends_with('_time'))), -1)
# time_colname
# 
# # 时间转换
# ukb_data_outcomes <- ukb_data_outcomes %>%
#   mutate(across(all_of(time_colname), ~ as.numeric(. - baseline_time))) %>%
#   mutate(follow_up_years = date_of_death / 365.24)
# 
# # 查看时间是否有负值
# ukb_data_outcomes %>% select(ends_with('_time')) %>% summary()


# # ############################################################################ #
# # food time 时间标定
# # ############################################################################ #
# 加载food的最后的调查时间
load('./data/ukb_data_food_date_group.RData')
head(ukb_data_food_date_group)

ukb_data_food_date_group <- ukb_data_food_date_group %>%
  mutate(baseline_time = as.Date(date_food_baseline))

table(is.na(ukb_data_food_date_group$baseline_time))

# 合并到ukb_data_outcomes数据上
ukb_data_outcomes <- ukb_data_outcomes %>%
  left_join(ukb_data_food_date_group) %>%
  # 过滤掉未提供food的人群
  filter(!is.na(baseline_time))

# 筛选诊断的时间的列名，并删除最后的baseline_time
time_colname <- head(colnames(ukb_data_outcomes %>% select(date_of_death, ends_with('_time'))), -1)
time_colname

# 时间转换
ukb_data_outcomes <- ukb_data_outcomes %>%
  mutate(across(all_of(time_colname), ~ as.numeric(. - baseline_time))) %>%
  mutate(follow_up_years = date_of_death / 365.24)

# 查看时间是否有负值
ukb_data_outcomes %>% select(ends_with('_time')) %>% summary()


# # ############################################################################ #
# # 90011	End time of wear
# # ############################################################################ #
# 
# # 但是本研究的基线时间应采用acc wear end time
# head(ukb_data %>% select(starts_with('p90011')))
# 
# 
# ukb_data_baseline_time <- ukb_data %>%
#   mutate(baseline_time = as.Date(p90011)) %>%
#   select(eid, baseline_time)
# 
# # 合并到ukb_data_outcomes数据上
# ukb_data_outcomes <- ukb_data_outcomes %>%
#   left_join(ukb_data_baseline_time) %>%
#   # 过滤掉未有穿戴设备的人群
#   filter(!is.na(baseline_time))
# 
# # 筛选诊断的时间的列名，并删除最后的baseline_time
# time_colname <- head(colnames(ukb_data_outcomes %>% select(date_of_death, ends_with('_time'))), -1)
# time_colname
# 
# # 时间转换
# ukb_data_outcomes <- ukb_data_outcomes %>%
#   mutate(across(all_of(time_colname), ~ as.numeric(. - baseline_time))) %>%
#   mutate(follow_up_years = date_of_death / 365.24)
# 
# # 查看时间是否有负值
# ukb_data_outcomes %>% select(ends_with('_time')) %>% summary()

## -------------------- Step 6 生成协变量基线时状态 --------------------
colnames(ukb_data_outcomes)

events_covariates <- c(
  Cs(
    depression,
    t1diabetes,
    t2diabetes,
    all_stroke,
    hypertension,
    dyslipidemia,
    all_dementia,
    AF, 
    HF,
    MI,
    IBD,
    IHD,
    emphysema_COPD,
    liver, 
    kidney,
    alzheimers,
    parkinsons,
    rheumatoid,
    macular_degen,
    osteoporosis,
    osteoarthritis
  )
)


for (event in events_covariates) {
  ukb_data_outcomes <- ukb_data_outcomes %>%
    mutate(!!paste0(event, "_baseline_status") := ifelse(!!sym(paste0(event, "_time")) < 0, 1, 0))
}

# 结果查看
table(ukb_data_outcomes$AF_baseline_status)
table(ukb_data_outcomes$HF_baseline_status)
summary(ukb_data_outcomes$AF_time)
summary(ukb_data_outcomes$MI_time)

## -------------------- Step 7 保存数据 --------------------
# 保存诊断信息，基线疾病信息，基线用药信息，死亡相关数据
save(ukb_data_outcomes, file = './data/ukb_data_outcomes_other_disease.RData')

table(ukb_data_outcomes$depression_status)


table(ukb_data_outcomes$depression_status)


