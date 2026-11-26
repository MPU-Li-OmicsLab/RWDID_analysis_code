rm(list = ls())
## -------------------- Step 0 Loading Packages. --------------------
library(tidyverse)
library(survival)
library(survivalAnalysis)
library(ggsci)
library(table1)
library(survminer)
library(MatchIt)
library(gtsummary)
library(jstable)
library(forestplot)
library(stringr)


## -------------------- Step 1 Data Construction and Cleaning (WEEKLY-CHANGE) --------------------
# ukb_data <- read.csv('./results/ukb_data.csv')
load("./data/ukb_data_cancer_org.RData")

# -----------------------------------------------------------------------------
# WEEKLY-CHANGE VERSION
# Keep the original cancer registry extract, but define the analysis cohort and
# survival time origin from the weekly-change dietary baseline file.
# EID keys are standardized only for joins; original EID values are retained.
# -----------------------------------------------------------------------------
if (!exists("ukb_data", inherits = FALSE) || !is.data.frame(ukb_data)) {
  stop("ukb_data_cancer_org.RData must contain data.frame object 'ukb_data'.", call. = FALSE)
}
if (!"eid" %in% names(ukb_data)) {
  stop("The original cancer source does not contain 'eid'.", call. = FALSE)
}

normalize_eid_key <- function(x) {
  z <- trimws(as.character(x))
  z[z == ""] <- NA_character_
  z <- sub("\\.0+$", "", z)
  z
}

as_date_safe <- function(x, variable_name = "date") {
  if (inherits(x, "Date")) return(as.Date(x))
  if (inherits(x, c("POSIXct", "POSIXlt"))) return(as.Date(x))
  if (is.numeric(x)) return(as.Date(x, origin = "1970-01-01"))
  z <- trimws(as.character(x))
  z[z == ""] <- NA_character_
  out <- suppressWarnings(as.Date(z))
  bad <- !is.na(z) & is.na(out)
  if (any(bad)) {
    stop(
      "Could not parse ", sum(bad), " value(s) in ", variable_name,
      " as Date. Check the weekly-change date source.",
      call. = FALSE
    )
  }
  out
}

if (anyNA(normalize_eid_key(ukb_data$eid))) {
  stop("The original cancer source contains missing/blank EIDs.", call. = FALSE)
}
if (anyDuplicated(normalize_eid_key(ukb_data$eid))) {
  stop("The original cancer source contains duplicated EIDs.", call. = FALSE)
}

colnames(ukb_data)

## -------------------- Step 2 Build the factor cancer outcome --------------------
### -------------------- Step 2.1 ICD 10 code --------------------
source("./function/icd10_cancer_codings.R")

# ICD 10 codes
prefix <- "p40006_i"
suffix <- seq(0,21)
ICD10_all <- paste0(prefix, suffix)

all_cancer_icd10 <- ukb_data %>%
  select(all_of(ICD10_all)) %>%         # 选择指定列
  pivot_longer(cols = everything(),    # 将列转为长表格格式
               names_to = "column", 
               values_to = "ICD10") %>%
  filter(!is.na(ICD10)) %>%            # 过滤掉缺失值
  distinct(ICD10) %>%                  # 剔除重复的ICD10诊断
  pull(ICD10)                          # 提取为向量

length(all_cancer_icd10)

### -------------------- Step 2.2 ICD 9 code --------------------
icd9list <- read_delim("./data/icd9_coding87.tsv", 
                       "\t", 
                       escape_double = FALSE, 
                       trim_ws = TRUE)

# ICD 9 codes
prefix <- "p40013_i"
suffix <- seq(0,14)
ICD9_all <- paste0(prefix, suffix)

all_cancer_icd9 <- ukb_data %>%
  select(all_of(ICD9_all)) %>%         # 选择指定列
  pivot_longer(cols = everything(),    # 将列转为长表格格式
               names_to = "column", 
               values_to = "ICD9") %>%
  filter(!is.na(ICD9)) %>%            # 过滤掉缺失值
  distinct(ICD9) %>%                  # 剔除重复的ICD9诊断
  pull(ICD9)                          # 提取为向量

length(all_cancer_icd9)

# breast cancer
code <- "174"
breast_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# lung cancer
code <- "162"
lung_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# prostate cancer
code <- "185"
prostate_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# colorectal cancer
codes <- c("153", "154")
colorectal_cancer_icd9 <- as.vector(
  unlist(
    sapply(codes, function(x) icd9list$coding[which(startsWith(icd9list$coding, x))])
  )
)

# skin cancer
codes <- c("172","173")
skin_cancer_icd9 <- as.vector(
  unlist(
    sapply(codes, function(x) icd9list$coding[which(startsWith(icd9list$coding, x))])
  )
)

# non-hodgkin lymphoma
codes <- c("200", "202")
nh_lymphoma_icd9 <- as.vector(
  unlist(
    sapply(codes, function(x) icd9list$coding[which(startsWith(icd9list$coding, x))])
  )
)

# pancreatic cancer
code <- "157"
pancreatic_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# Kidney cancer
code <- "189"
kidney_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# bladder cancer
code <- "188"
bladder_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# oral
codes <- c("140", "141", "143", "144", "145", "146", "147", "148", "149")
oral_cancer_icd9 <- as.vector(
  unlist(
    sapply(codes, function(x) icd9list$coding[which(startsWith(icd9list$coding, x))])
  )
)

# uterus
code <- "179"
uterus_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# leukemia
codes <- c("204", "205", "206", "207", "208")
leukemia_icd9 <- as.vector(
  unlist(
    sapply(codes, function(x) icd9list$coding[which(startsWith(icd9list$coding, x))])
  )
)

# esophageal
code <- "150"
eso_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# ovarian
code <- "183"
ovarian_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# liver
code <- "155"
liver_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# stomach
codes <- c("151", "152")
stomach_cancer_icd9 <- as.vector(
  unlist(
    sapply(codes, function(x) icd9list$coding[which(startsWith(icd9list$coding, x))])
  )
)

# myeloma
code <- "203"
myeloma_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# secondary malignant neoplasm
codes <- c("196", "198")
secondary_cancer_icd9 <- as.vector(
  unlist(
    sapply(codes, function(x) icd9list$coding[which(startsWith(icd9list$coding, x))])
  )
)

# brain
code <- "191"
brain_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# thyroid
code <- "193"
thyroid_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# cervical
code <- "180"
cervical_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# Mesothelioma
code <- "163"
mesothelioma_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# Testis
code <- "186"
testicular_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# Hodgkin lymphoma
code <- "201"
h_lymphoma_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# Larynx
code <- "161"
larynx_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]

# Cancer of unknown primary (CUP)
code <- "199"
CUP_cancer_icd9 <- icd9list$coding[which(startsWith(icd9list$coding, code))]



### -------------------- Step 2.3 创建ICD 9，ICD 10，event向量 --------------------
# create list of all NCD codes
icd9_include <- list(
  all_cancer_icd9,
  breast_cancer_icd9,
  lung_cancer_icd9,
  prostate_cancer_icd9,
  colorectal_cancer_icd9,
  skin_cancer_icd9,
  nh_lymphoma_icd9,
  pancreatic_cancer_icd9,
  kidney_cancer_icd9,
  bladder_cancer_icd9,
  oral_cancer_icd9,
  uterus_cancer_icd9,
  leukemia_icd9,
  eso_cancer_icd9,
  ovarian_cancer_icd9,
  liver_cancer_icd9,
  stomach_cancer_icd9,
  myeloma_icd9,
  secondary_cancer_icd9,
  brain_cancer_icd9,
  thyroid_cancer_icd9,
  cervical_cancer_icd9,
  mesothelioma_icd9,
  testicular_cancer_icd9,
  h_lymphoma_icd9,
  larynx_cancer_icd9,
  CUP_cancer_icd9
)

icd10_include <- list(
  all_cancer_icd10,
  breast_cancer_icd10,
  lung_cancer_icd10,
  prostate_cancer_icd10,
  colorectal_cancer_icd10,
  skin_cancer_icd10,
  nh_lymphoma_icd10,
  pancreatic_cancer_icd10,
  kidney_cancer_icd10,
  bladder_cancer_icd10,
  oral_cancer_icd10,
  uterus_cancer_icd10,
  leukemia_icd10,
  eso_cancer_icd10,
  ovarian_cancer_icd10,
  liver_cancer_icd10,
  stomach_cancer_icd10,
  myeloma_icd10,
  secondary_cancer_icd10,
  brain_cancer_icd10,
  thyroid_cancer_icd10,
  cervical_cancer_icd10,
  mesothelioma_icd10,
  testicular_cancer_icd10,
  h_lymphoma_icd10,
  larynx_cancer_icd10,
  CUP_cancer_icd10
)

# list of diseases
events <- c(
  Cs(
    all_cancer,
    breast_cancer,
    lung_cancer,
    prostate_cancer,
    colorectal_cancer,
    skin_cancer,
    nh_lymphoma,
    pancreatic_cancer,
    kidney_cancer,
    bladder_cancer,
    oral_cancer,
    uterus_cancer,
    leukemia,
    eso_cancer,
    ovarian_cancer,
    liver_cancer,
    stomach_cancer,
    myeloma,
    secondary_cancer,
    brain_cancer,
    thyroid_cancer,
    cervical_cancer,
    mesothelioma,
    testicular_cancer,
    h_lymphoma,
    larynx_cancer,
    CUP_cancer
  )
)

## -------------------- Step 3 数据格式转换，宽表转化为长表，用于筛选诊断与日期 --------------------
colnames(ukb_data %>% select(starts_with("p40006")))

# ICD 10 codes
prefix <- "p40006_i"
suffix <- seq(0,21)
ICD10_all <- paste0(prefix, suffix)

# ICD 9 codes
prefix <- "p40013_i"
suffix <- seq(0,14)
ICD9_all <- paste0(prefix, suffix)

# ICD 9/10 combined
ICD_all <- c(ICD9_all, ICD10_all)

# ICD 9/10 dates
prefix <- "p40005_i"
suffix <- seq(0,21)
ICD_dates <- paste0(prefix, suffix)


# Pivot the ICD10 diagnosis columns
dat_long1 <- ukb_data %>%
  pivot_longer(cols = all_of(ICD10_all),
               names_to = "index",
               values_to = "icd10_diagnosis",
               values_drop_na = FALSE) %>%
  select(eid, index, icd10_diagnosis)

# make empty values NA
dat_long1$icd10_diagnosis[which(dat_long1$icd10_diagnosis == "")] <- NA

# Remove "p40013_" from the col names to just get index
dat_long1$index <- str_remove(dat_long1$index, "p40006_")

# Pivot the ICD9 diagnosis columns
dat_long2 <- ukb_data %>%
  pivot_longer(cols = all_of(ICD9_all),
               names_to = "index",
               values_to = "icd9_diagnosis",
               values_drop_na = FALSE) %>%
  select(eid, index, icd9_diagnosis)

# Remove "p40013_" from the col names to just get index
dat_long2 <- dat_long2 %>%
  mutate(index = str_remove(index, "p40013_"))

# Pivot the ICD diagnosis date columns
dat_long3 <- ukb_data %>%
  pivot_longer(cols = all_of(ICD_dates),
               names_to = "index",
               values_to = "diagnosis_date",
               values_drop_na = FALSE) %>%
  select(eid, index, diagnosis_date)

# Remove "p40005_" from the col names to just get index
dat_long3 <- dat_long3 %>%
  mutate(index = str_remove(index, "p40005_"))

# 合并数据集
cancer_dat_long <- dat_long1 %>%
  left_join(dat_long2, by = c("eid", "index")) %>%
  left_join(dat_long3, by = c("eid", "index"))


## -------------------- Step 3.1 Load weekly-change dietary baseline cohort --------------------
# Generated by Step_02_1_3_data_preparation_and_wrangling_food_group_irregular.R.
# The RData object is named ukb_data_food_date_group and contains eid and
# date_food_baseline. Do not use the ordinary food-date file in this script.
WEEKLY_BASELINE_FILE <- "./data/ukb_data_food_date_group_weekly_changes.RData"
if (!file.exists(WEEKLY_BASELINE_FILE)) {
  stop(
    "Weekly-change baseline file not found: ", WEEKLY_BASELINE_FILE,
    "\nRun Step_02_1_3_data_preparation_and_wrangling_food_group_irregular.R first.",
    call. = FALSE
  )
}

weekly_baseline_env <- new.env(parent = globalenv())
weekly_baseline_objects <- load(WEEKLY_BASELINE_FILE, envir = weekly_baseline_env)
if (!"ukb_data_food_date_group" %in% weekly_baseline_objects) {
  stop(
    "The weekly-change RData does not contain object 'ukb_data_food_date_group'. ",
    "Objects found: ", paste(weekly_baseline_objects, collapse = ", "),
    call. = FALSE
  )
}
weekly_baseline_raw <- get(
  "ukb_data_food_date_group",
  envir = weekly_baseline_env,
  inherits = FALSE
)
required_weekly_baseline_columns <- c("eid", "date_food_baseline")
missing_weekly_baseline_columns <- setdiff(
  required_weekly_baseline_columns,
  names(weekly_baseline_raw)
)
if (length(missing_weekly_baseline_columns) > 0L) {
  stop(
    "Weekly-change baseline data are missing required column(s): ",
    paste(missing_weekly_baseline_columns, collapse = ", "),
    call. = FALSE
  )
}

ukb_data_baseline_time_all <- weekly_baseline_raw %>%
  transmute(
    eid = eid,
    .eid_key = normalize_eid_key(eid),
    baseline_time = as_date_safe(date_food_baseline, "date_food_baseline")
  )
if (anyNA(ukb_data_baseline_time_all$.eid_key)) {
  stop("Weekly-change baseline source contains missing/blank EIDs.", call. = FALSE)
}
if (anyDuplicated(ukb_data_baseline_time_all$.eid_key)) {
  stop("Weekly-change baseline source contains duplicated EIDs.", call. = FALSE)
}

weekly_baseline_missing_date_n <- sum(is.na(ukb_data_baseline_time_all$baseline_time))
ukb_data_baseline_time <- ukb_data_baseline_time_all %>%
  filter(!is.na(baseline_time))
if (nrow(ukb_data_baseline_time) == 0L) {
  stop("No valid date_food_baseline values were found in the weekly-change source.", call. = FALSE)
}

# Require every valid-date weekly participant to exist in the original cancer
# extract. Otherwise an absent source row could be misclassified as no cancer.
raw_cancer_eid_keys <- unique(normalize_eid_key(ukb_data$eid))
weekly_eid_not_in_cancer_source <- setdiff(
  ukb_data_baseline_time$.eid_key,
  raw_cancer_eid_keys
)
if (length(weekly_eid_not_in_cancer_source) > 0L) {
  stop(
    "The original cancer registry source does not cover ",
    length(weekly_eid_not_in_cancer_source), " of ",
    nrow(ukb_data_baseline_time),
    " weekly-change participants with valid baseline dates. ",
    "Do not interpret absent registry-source EIDs as cancer-free. ",
    "Resolve original cancer-source coverage before proceeding.",
    call. = FALSE
  )
}

WEEKLY_CANCER_AUDIT_DIR <- "./results/Step_02/Step_02_4_weekly_change_cancer_audit"
dir.create(WEEKLY_CANCER_AUDIT_DIR, recursive = TRUE, showWarnings = FALSE)
weekly_baseline_source_audit <- tibble(
  item = c(
    "weekly_baseline_source_rows",
    "weekly_baseline_unique_eids",
    "weekly_baseline_missing_dates",
    "weekly_baseline_valid_dates",
    "valid_weekly_eids_missing_from_original_cancer_source"
  ),
  n = c(
    nrow(ukb_data_baseline_time_all),
    n_distinct(ukb_data_baseline_time_all$.eid_key),
    weekly_baseline_missing_date_n,
    nrow(ukb_data_baseline_time),
    length(weekly_eid_not_in_cancer_source)
  )
)
write.csv(
  weekly_baseline_source_audit,
  file.path(WEEKLY_CANCER_AUDIT_DIR, "weekly_change_cancer_baseline_source_audit.csv"),
  row.names = FALSE
)


## -------------------- Step 4 循环生成最终的宽表诊断数据框 --------------------

# 循环生成相应的cancer event和相应的日期代码
# # 用于验证结果
# ukb_data_cancer_outcomes <- ukb_data %>%
#   select(eid)
# 
# # Event indicators and diagnosis dates
# for (i in seq_along(events[1])) {
#   
#   # Set event column name
#   event_col <- paste0(events[i], "_event")
#   date_col <- paste0(events[i], "_date")
#   diagnosis_col <- paste0(events[i], "_diagnosis")
#   
#   # Subset hesin data to those who have a matching diagnosis
#   data <- cancer_dat_long %>%
#     filter(icd10_diagnosis %in% icd10_include[[i]] | icd9_diagnosis %in% icd9_include[[i]])
#   
#   # Code date column as Date
#   data$diagnosis_date <- as.Date(data$diagnosis_date, format = "%Y-%m-%d")
#   
#   # Order the dataframe by eid and date
#   data <- data[order(data$eid, data$diagnosis_date), ]
#   
#   # Remove duplicates, keeping only the first occurrence (earliest date) for each eid
#   data <- data[!duplicated(data$eid), ]
#   
#   # Combine icd10 and icd9 diagnosis columns
#   data <- data %>% 
#     unite("diagnosis", 
#           icd10_diagnosis:icd9_diagnosis, 
#           sep = "", 
#           remove = FALSE, 
#           na.rm = TRUE)
#   
#   # Subset to diagnosis and date columns
#   data <- data[c('eid', 'diagnosis_date', 'diagnosis')]
#   
#   # Change column names
#   colnames(data) <- c('eid', date_col, diagnosis_col)
#   
#   # Add the event column with 1 for matches, 0 otherwise
#   ukb_data_cancer_outcomes <- ukb_data_cancer_outcomes %>%
#     left_join(data, by = "eid") %>%
#     mutate(!!event_col := ifelse(!is.na(!!sym(date_col)), 1, 0))
#   
#   # Progress update
#   cat('completed', i, '/', length(events), '\r')
# }
# 
# # 验证用
# table(ukb_data_cancer_outcomes$breast_cancer_event)
# # 0      1 
# # 482407  19725 
# 
# table(is.na(ukb_data_cancer_outcomes$breast_cancer_date))
# # FALSE   TRUE 
# # 19725 482407 
# 
# table(is.na(ukb_data_cancer_outcomes$breast_cancer_diagnosis))
# # FALSE   TRUE 
# # 19725 482407 


# 正式生成，将缺失的cancer_date补充为endtime
endtime <- as.Date("2022-10-31", format = "%Y-%m-%d")
if (any(ukb_data_baseline_time$baseline_time > endtime, na.rm = TRUE)) {
  stop(
    "At least one weekly-change baseline date is later than the fixed cancer follow-up end date (2022-10-31).",
    call. = FALSE
  )
}

# The output cohort is explicitly the weekly-change baseline cohort.
ukb_data_cancer_outcomes <- ukb_data_baseline_time %>%
  select(eid, .eid_key, baseline_time)

# Event indicators and diagnosis dates
for (i in seq_along(events)) {
  
  # Set event column name
  event_col <- paste0(events[i], "_event")
  date_col <- paste0(events[i], "_date")
  diagnosis_col <- paste0(events[i], "_diagnosis")
  
  # Subset registry data to participants with a matching cancer diagnosis.
  data <- cancer_dat_long %>%
    filter(icd10_diagnosis %in% icd10_include[[i]] | icd9_diagnosis %in% icd9_include[[i]]) %>%
    mutate(.eid_key = normalize_eid_key(eid))
  
  # Code date column as Date
  data$diagnosis_date <- as.Date(data$diagnosis_date, format = "%Y-%m-%d")
  
  # Order by standardized EID and date; retain the earliest diagnosis.
  data <- data[order(data$.eid_key, data$diagnosis_date), ]
  
  # Remove duplicates, keeping only the first occurrence (earliest date) for each EID.
  data <- data[!duplicated(data$.eid_key), ]
  
  # Combine icd10 and icd9 diagnosis columns
  data <- data %>% 
    unite("diagnosis", 
          icd10_diagnosis:icd9_diagnosis, 
          sep = "", 
          remove = FALSE, 
          na.rm = TRUE)
  
  # Subset and rename diagnosis date/code to the event-specific column names.
  data <- data %>%
    select(.eid_key, diagnosis_date, diagnosis)
  colnames(data) <- c(".eid_key", date_col, diagnosis_col)
  
  # Add the event column with 1 for registry diagnoses, 0 otherwise.
  ukb_data_cancer_outcomes <- ukb_data_cancer_outcomes %>%
    left_join(data, by = ".eid_key") %>%
    mutate(
      !!event_col := ifelse(!is.na(!!sym(date_col)), 1, 0),
      !!sym(date_col) := ifelse(!!sym(event_col) == 0, as.Date(endtime), !!sym(date_col))
    )
  
  # Convert numeric date values back to Date format
  ukb_data_cancer_outcomes <- ukb_data_cancer_outcomes %>%
    mutate(!!sym(date_col) := as.Date(!!sym(date_col), origin = "1970-01-01"))
  
  # Progress update
  cat('completed', i, '/', length(events), '\r')
}

ukb_data_cancer_outcomes %>% count(all_cancer_event)

## -------------------- Step 5 计算发病时间与基线时间的差异 --------------------

### -------------------- Step 5.1 生成基线时间 --------------------
# Weekly-change baseline source:
# ./data/ukb_data_food_date_group_weekly_changes.RData
# Object: ukb_data_food_date_group; date variable: date_food_baseline.
# baseline_time was attached to the weekly cohort before event construction.
# The ordinary ukb_data_food_date_group.RData is intentionally not used.

if (!"baseline_time" %in% names(ukb_data_cancer_outcomes)) {
  stop("baseline_time was not carried forward from the weekly-change cohort.", call. = FALSE)
}
if (anyNA(ukb_data_cancer_outcomes$baseline_time)) {
  stop("Missing weekly-change baseline_time values remain in the cancer outcome cohort.", call. = FALSE)
}
if (anyDuplicated(ukb_data_cancer_outcomes$.eid_key)) {
  stop("Duplicate EIDs were introduced during cancer event construction.", call. = FALSE)
}

# 循环生成cancer time
colnames(ukb_data_cancer_outcomes)

for (event in events) {
  ukb_data_cancer_outcomes <- ukb_data_cancer_outcomes %>%
    mutate(
      !!paste0(event, "_time") := as.numeric(!!sym(paste0(event, "_date")) - baseline_time)
    )
}

### -------------------- Step 5.3 计算基线时患癌症的情况 --------------------

for (event in events) {
  ukb_data_cancer_outcomes <- ukb_data_cancer_outcomes %>%
    mutate(!!paste0(event, "_baseline_status") := ifelse(!!sym(paste0(event, "_time")) < 0, 1, 0))
}

## -------------------- Step 6 基线回答癌症状态 --------------------
# https://biobank.ndph.ox.ac.uk/ukb/field.cgi?id=20001
# Data-Field 20001
# Description:	Cancer code, self-reported
cancer_coding <- read.csv('./data/coding3.tsv', sep = "\t", header = TRUE, stringsAsFactors = FALSE)

cancer_coding <- cancer_coding %>%
  filter(selectable == "Y")

# 根据20001，构建癌症诊断编码
all_cancer_dx <- as.numeric(cancer_coding$coding)
breast_cancer_dx <- c(1002)
lung_cancer_dx <- c(1001, 1027, 1028)
prostate_cancer_dx <- NULL
colorectal_cancer_dx <- NULL
skin_cancer_dx <- NULL
nh_lymphoma_dx <- NULL
pancreatic_cancer_dx <- NULL
kidney_cancer_dx <- NULL
bladder_cancer_dx <- NULL
oral_cancer_dx <- NULL
uterus_cancer_dx <- NULL
leukemia_dx <- NULL
eso_cancer_dx <- NULL
ovarian_cancer_dx <- NULL
liver_cancer_dx <- NULL
stomach_cancer_dx <- NULL
myeloma_dx <- NULL
secondary_cancer_dx <- NULL
brain_cancer_dx <- NULL
thyroid_cancer_dx <- NULL
cervical_cancer_dx <- NULL
mesothelioma_dx <- NULL
testicular_cancer_dx <- NULL
h_lymphoma_dx <- NULL
larynx_cancer_dx <- NULL
CUP_cancer_dx <- NULL

dx_codes <- c(
  Cs(
    all_cancer_dx,
    breast_cancer_dx,
    lung_cancer_dx,
    prostate_cancer_dx,
    colorectal_cancer_dx,
    skin_cancer_dx,
    nh_lymphoma_dx,
    pancreatic_cancer_dx,
    kidney_cancer_dx,
    bladder_cancer_dx,
    oral_cancer_dx,
    uterus_cancer_dx,
    leukemia_dx,
    eso_cancer_dx,
    ovarian_cancer_dx,
    liver_cancer_dx,
    stomach_cancer_dx,
    myeloma_dx,
    secondary_cancer_dx,
    brain_cancer_dx,
    thyroid_cancer_dx,
    cervical_cancer_dx,
    mesothelioma_dx,
    testicular_cancer_dx,
    h_lymphoma_dx,
    larynx_cancer_dx,
    CUP_cancer_dx
  )
)

colnames(ukb_data %>% select(starts_with('p20001')))

# non-cancer codes
prefix <- "p20001_i0_a"
suffix <- seq(0,5)
cancer_dx_all <- paste0(prefix, suffix)

# 筛选出以"p20001"为开头的列和eid一起，构建单独的数据框
# subset to just clinical iterview ukb_dataa
ukb_data_dx <- ukb_data[c("eid", cancer_dx_all)] %>%
  mutate(.eid_key = normalize_eid_key(eid))

# loop to code baseline dx variables
for (i in seq_along(events)) {
  
  # set column name and dx list per iteration
  # 生成列名
  dx_col <- glue("{events[i]}_baseline_dx")
  # 选择上面构建好的疾病诊断代码
  code_list <- get(dx_codes[i])
  
  # code diagnosis
  # 循环判断是否有疾病诊断，即TRUE和FALSE的数量
  ukb_data_dx[dx_col] <- as.numeric(
    rowSums(
      sapply(ukb_data_dx[cancer_dx_all], "%in%", code_list),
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
    ".eid_key",
    baseline_dx_columns
  )
)

ukb_data_dx %>% count(all_cancer_baseline_dx)
ukb_data_dx %>% count(breast_cancer_baseline_dx)


## -------------------- Step 7 合并40006和基线回答癌症的结果 --------------------
ukb_data_cancer_outcomes <- ukb_data_cancer_outcomes %>%
  left_join(ukb_data_dx, by = ".eid_key")

## -------------------- Step 6 save the results --------------------
colnames(ukb_data_cancer_outcomes)
# 筛选具体的癌症
ukb_data_cancer_outcomes_detial <- ukb_data_cancer_outcomes %>%
  select(
    eid,
    
    # ===== 饮食相关性最强 =====
    colorectal_cancer_event, colorectal_cancer_time,   # 结直肠癌：红肉/加工肉↑，膳食纤维/全谷物/乳制品↓
    stomach_cancer_event, stomach_cancer_time,         # 胃癌：咸食/腌制品↑，新鲜蔬果↓
    eso_cancer_event, eso_cancer_time,                 # 食管癌：烈酒/烫食/腌制品↑，水果蔬菜↓
    liver_cancer_event, liver_cancer_time,             # 肝癌：黄曲霉毒素/酒精↑，咖啡↓
    pancreatic_cancer_event, pancreatic_cancer_time,   # 胰腺癌：高脂肪/高糖饮食↑
    oral_cancer_event, oral_cancer_time,               # 口腔癌：酒精/槟榔/烟草↑，蔬果↓
    larynx_cancer_event, larynx_cancer_time,           # 喉癌：酒精/烟草↑，蔬果↓
    breast_cancer_event, breast_cancer_time,           # 乳腺癌：酒精/肥胖↑，大豆/膳食纤维↓
    
    # ===== 饮食相关性中等 =====
    lung_cancer_event, lung_cancer_time,               # 肺癌：烹饪油烟/烧烤煎炸↑（吸烟为主因）
    kidney_cancer_event, kidney_cancer_time,           # 肾癌：肥胖/高盐饮食↑
    bladder_cancer_event, bladder_cancer_time,         # 膀胱癌：饮水不足/膳食致癌物↑
    thyroid_cancer_event, thyroid_cancer_time          # 甲状腺癌：碘摄入过多或不足↑
  )

save(
  ukb_data_cancer_outcomes_detial,
  file = "./data/ukb_data_cancer_outcomes_detial_weekly_change.RData"
)

# Retain the all-cancer variables required by the weekly-change analysis.
ukb_data_cancer_outcomes <- ukb_data_cancer_outcomes %>%
  select(
    eid,
    all_cancer_baseline_status,
    all_cancer_baseline_dx,
    all_cancer_time,
    all_cancer_date,
    all_cancer_diagnosis,
    all_cancer_event
  )

# Final QC: one row per valid-date weekly-change participant.
if (nrow(ukb_data_cancer_outcomes) != nrow(ukb_data_baseline_time)) {
  stop(
    "Final weekly-change cancer outcome row count does not match the valid-date ",
    "weekly-change baseline cohort.",
    call. = FALSE
  )
}
if (anyDuplicated(normalize_eid_key(ukb_data_cancer_outcomes$eid))) {
  stop("Final weekly-change cancer outcome contains duplicated EIDs.", call. = FALSE)
}
if (anyNA(ukb_data_cancer_outcomes$all_cancer_event) ||
    any(!ukb_data_cancer_outcomes$all_cancer_event %in% c(0, 1))) {
  stop("Final all_cancer_event must be complete and coded 0/1.", call. = FALSE)
}
if (anyNA(ukb_data_cancer_outcomes$all_cancer_time)) {
  stop("Final all_cancer_time contains missing values.", call. = FALSE)
}

save(
  ukb_data_cancer_outcomes,
  file = "./data/ukb_data_cancer_outcomes_weekly_change.RData"
)

weekly_cancer_final_audit <- tibble(
  item = c(
    "weekly_change_baseline_valid_n",
    "final_cancer_outcome_n",
    "final_unique_eid_n",
    "all_cancer_event_n",
    "all_cancer_non_event_n",
    "all_cancer_baseline_status_yes_n",
    "all_cancer_baseline_dx_yes_n",
    "all_cancer_time_missing_n"
  ),
  n = c(
    nrow(ukb_data_baseline_time),
    nrow(ukb_data_cancer_outcomes),
    dplyr::n_distinct(normalize_eid_key(ukb_data_cancer_outcomes$eid)),
    sum(ukb_data_cancer_outcomes$all_cancer_event == 1),
    sum(ukb_data_cancer_outcomes$all_cancer_event == 0),
    sum(ukb_data_cancer_outcomes$all_cancer_baseline_status == 1, na.rm = TRUE),
    sum(ukb_data_cancer_outcomes$all_cancer_baseline_dx == 1, na.rm = TRUE),
    sum(is.na(ukb_data_cancer_outcomes$all_cancer_time))
  )
)
write.csv(
  weekly_cancer_final_audit,
  file.path(WEEKLY_CANCER_AUDIT_DIR, "weekly_change_cancer_final_outcome_audit.csv"),
  row.names = FALSE
)

cat("\n============================================================\n")
cat("STEP_02_4 WEEKLY-CHANGE CANCER OUTCOME CONSTRUCTION COMPLETED\n")
cat("Weekly baseline source: ", WEEKLY_BASELINE_FILE, "\n", sep = "")
cat("Valid weekly baseline cohort N: ", nrow(ukb_data_baseline_time), "\n", sep = "")
cat("Weekly baseline records with missing date (excluded): ", weekly_baseline_missing_date_n, "\n", sep = "")
cat("Final cancer outcome N: ", nrow(ukb_data_cancer_outcomes), "\n", sep = "")
cat("All-cancer events: ", sum(ukb_data_cancer_outcomes$all_cancer_event == 1), "\n", sep = "")
cat("All-cancer non-events: ", sum(ukb_data_cancer_outcomes$all_cancer_event == 0), "\n", sep = "")
cat("Output: ./data/ukb_data_cancer_outcomes_weekly_change.RData\n")
cat("Audit: ", WEEKLY_CANCER_AUDIT_DIR, "\n", sep = "")
cat("============================================================\n")

ukb_data_cancer_outcomes %>% count(all_cancer_baseline_status)
