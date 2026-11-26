rm(list = ls())
## -------------------- Step 0.1 Loading Packages. --------------------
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
library(lubridate)
library(ggplot2)
library(cols4all)

## -------------------- Step 1 Data Construction and Cleaning --------------------
load("./data/ukb_data_dietary_org.RData")
colnames(ukb_data)

## -------------------- Step 2 数据质控与排除 --------------------
### -------------------- Step 2.1 with completion period less than the 5th percentile --------------------
# we invalidated questionnaires with completion period less than the 5th percentile (Field ID 20082) 
head(ukb_data %>% select(starts_with('p20082')))
table(is.na(ukb_data$p20082_i0))

# 生成回答问题的平均时间，因后续需要求平均值，此处也求平均值p20082_mean
# 删除p20082_mean为NA的行
# 删除less than the 5th percentile的人群
ukb_data <- ukb_data %>%
  # 选出以 p20082_ 开头的列
  mutate(p20082_mean = rowMeans(select(., starts_with("p20082_")), na.rm = TRUE)) %>%
  
  # 删除均值为 NA 的行
  filter(!is.na(p20082_mean)) %>% # 210839，数量对的上
  
  # 计算第5百分位数并过滤
  filter(p20082_mean > quantile(p20082_mean, probs = 0.05))


### -------------------- Step 2.2 who self-reported weekly changes in daily diet --------------------
# who self-reported weekly changes in daily diet (Field ID 1548)
# Data-Field 1548
# Description:	Variation in diet
# 1	Never/rarely
# 2	Sometimes
# 3	Often
# -1	Do not know
# -3	Prefer not to answer

head(ukb_data %>% select(starts_with('p1548')))

ukb_data %>% count(p1548_i0)

# 保留p1548_i0为1或2的行
ukb_data <- ukb_data %>%
  filter(p1548_i0 %in% c(1, 2)) # 排除15752，数量对的上

### -------------------- Step 2.3 Energy intake QC --------------------
# UK Biobank Field 26002 is recorded in kJ, whereas the exclusion
# thresholds below are defined in kcal/day.
# Convert kJ to kcal before applying the sex-specific thresholds.
#
# Sex coding:
#   p31 == 0: Female
#   p31 == 1: Male
#
# Retain:
#   Female: 500-3500 kcal/day (inclusive)
#   Male:   800-4200 kcal/day (inclusive)

energy_cols <- names(ukb_data)[
  startsWith(names(ukb_data), "p26002_")
]

if (length(energy_cols) == 0L) {
  stop(
    "No Field 26002 dietary energy columns (p26002_*) were found.",
    call. = FALSE
  )
}

N_before_energy_qc <- nrow(ukb_data)

# This is the frozen expected cohort immediately before energy QC.
if (N_before_energy_qc != 181888L) {
  stop(
    "Unexpected cohort size before energy QC: ",
    N_before_energy_qc,
    "; expected 181888. Check the preceding Step 2.1-2.2 filters.",
    call. = FALSE
  )
}

ukb_data <- ukb_data %>%
  mutate(
    # Mean energy intake across available 24-hour dietary recall instances.
    # Keep this original variable in kJ, as in the source scripts.
    energy_intake_mean = rowMeans(
      dplyr::select(., dplyr::all_of(energy_cols)),
      na.rm = TRUE
    ),

    # Convert the mean from kJ to kcal for applying the published thresholds.
    energy_intake_mean_kcal = energy_intake_mean / 4.184,

    energy_status = dplyr::case_when(
      is.na(p31) | !is.finite(energy_intake_mean_kcal) ~
        "Missing_or_other",

      p31 == 0 &
        dplyr::between(energy_intake_mean_kcal, 500, 3500) ~
        "Valid",

      p31 == 1 &
        dplyr::between(energy_intake_mean_kcal, 800, 4200) ~
        "Valid",

      p31 == 0 &
        (energy_intake_mean_kcal < 500 |
           energy_intake_mean_kcal > 3500) ~
        "Doubtful",

      p31 == 1 &
        (energy_intake_mean_kcal < 800 |
           energy_intake_mean_kcal > 4200) ~
        "Doubtful",

      TRUE ~ "Missing_or_other"
    )
  )

# Print the detailed energy-QC classification.
energy_qc_audit <- ukb_data %>%
  count(energy_status, name = "N") %>%
  arrange(energy_status)

print(energy_qc_audit)

N_valid_energy <- sum(ukb_data$energy_status == "Valid", na.rm = TRUE)
N_doubtful_energy <- sum(ukb_data$energy_status == "Doubtful", na.rm = TRUE)
N_missing_other_energy <- sum(
  ukb_data$energy_status == "Missing_or_other",
  na.rm = TRUE
)

cat("\nEnergy intake QC summary\n")
cat("Before energy QC:", N_before_energy_qc, "\n")
cat("Valid:", N_valid_energy, "\n")
cat("Doubtful:", N_doubtful_energy, "\n")
cat("Missing/other:", N_missing_other_energy, "\n")

# Frozen QC expectations based on the verified current dataset.
if (N_valid_energy != 179898L ||
    N_doubtful_energy != 1990L ||
    N_missing_other_energy != 0L) {
  stop(
    "Energy-QC counts do not match the verified cohort. Expected: ",
    "Valid=179898, Doubtful=1990, Missing/other=0; observed: Valid=",
    N_valid_energy, ", Doubtful=", N_doubtful_energy,
    ", Missing/other=", N_missing_other_energy,
    ". Do not proceed until the input data and energy-QC classifications ",
    "have been checked.",
    call. = FALSE
  )
}

# Retain only participants with valid sex-specific energy intake.
# Keep energy_intake_mean in kJ; remove temporary kcal/status variables.
ukb_data <- ukb_data %>%
  filter(energy_status == "Valid") %>%
  select(-energy_intake_mean_kcal, -energy_status)

if (nrow(ukb_data) != 179898L) {
  stop(
    "Final cohort after energy QC is ", nrow(ukb_data),
    "; expected 179898.",
    call. = FALSE
  )
}

cat(
  "Final sample after energy QC:",
  nrow(ukb_data),
  "\n"
)

# Data QC completed; baseline disease exclusions are handled downstream.

## -------------------- Step 3 回答问题的基线时间数据 --------------------

# 110001	Invitation to complete online 24-hour recall dietary questionnaire, acceptance
# 0	No response
# 1	Partial
# 2	Completed

# 110002	Invitation to complete online 24-hour recall dietary questionnaire, date sent

head(ukb_data %>% select(starts_with(c('p110002', 'p110001'))))

ukb_data_date <- ukb_data %>% 
  select(eid, starts_with(c('p110002', 'p110001'))) %>%
  # 转为长格式：value 和 date 成对展开
  pivot_longer(
    cols = starts_with("p110001_"),
    names_to = "value_var",
    values_to = "value"
  ) %>%
  pivot_longer(
    cols = starts_with("p110002_"),
    names_to = "date_var",
    values_to = "date"
  ) %>%
  # 保证 instance 对应（例如 i1 对应 i1）
  filter(substr(value_var, 10, 12) == substr(date_var, 10, 12)) %>%
  # 筛选值为 2 的记录
  filter(value == 2) %>%
  # 按 eid 分组，提取最大时间
  group_by(eid) %>%
  summarise(date_food_baseline = max(date, na.rm = TRUE)) %>%
  ungroup()

# 合并结果回原始数据框
ukb_data <- ukb_data %>%
  left_join(ukb_data_date, by = "eid")

## -------------------- Step 4 疾病诊断时间，用于排除基线患病人群 --------------------
# load('./data/ukb_data_outcomes.RData')




## -------------------- Step 5 Food Groups 前期数据整理与函数设定 --------------------
### -------------------- Step 5.1 分组处理每组的变量，连续型不用替换，而80和其他的需要替换 --------------------
# Group数据读取
dietary_id <- read.csv("./data/Step_01_1_file_id_and_description_dietary.csv")
dietary_id <- dietary_id %>%
  filter(food_group != "") %>%
  filter(food_group != "FFQ") %>%
  filter(food_group != "date")

colnames(dietary_id)
dietary_id <- dietary_id %>%
  select(field_id, description, category, food_group)

field_data <- read.csv("./data/field.csv")
field_data <- field_data %>%
  select(field_id, encoding_id)


dietary_id <- dietary_id %>%
  left_join(field_data)


unique(dietary_id$encoding_id)

# 第一种情况的替换
dietary_id_1 <- dietary_id %>%
  filter(!encoding_id %in% c(0, 80))

field_ids <- dietary_id_1$field_id

# 生成 pXXXXXX 前缀向量
p_cols <- paste0("p", field_ids)

# 第一步：值替换
ukb_data <- ukb_data %>%
  mutate(
    across(
      .cols = starts_with(p_cols),
      .fns = ~ case_when(
        . == 444 ~ 0.25,
        . == 555 ~ 0.5,
        . == 200 ~ 2,
        . == 300 ~ 3,
        . == 400 ~ 4,
        . == 600 ~ 6,
        TRUE ~ .
      )
    )
  )


# 第二情况的替换，category == 80
ukb_data %>% select(starts_with(c('p20090')))
# 如果有值，则赋值为1，没有值赋值还为NA
ukb_data <- ukb_data %>%
  mutate(across(starts_with("p20090"),
                ~ ifelse(is.na(.), NA, 1)))


# 第三种情况的替换，category == 0的连续型，本步骤只区分是否为0，不用替换

# 第四种情况white食物转化
# field_id n
# 1   100950 2
# 2   101020 2
# 3   101090 2
# 4   101160 2

# 20091	Type of sliced bread eaten

# Coding	Meaning
# 1	white
# 2	mixed
# 3	wholemeal
# 4	seeded
# 5	other

# 20092	Type of baguette eaten
# 20093	Type of large bap eaten
# 20094	Type of bread roll eaten

ukb_data %>% select(starts_with(c('p20092', 'p100950')))

table(ukb_data$p20092_i0)

ukb_data <- ukb_data %>%
  mutate(
    pw100950_i0 = if_else(p20091_i0 == "[1]", p100950_i0, NA_real_),
    pw100950_i1 = if_else(p20091_i1 == "[1]", p100950_i1, NA_real_),
    pw100950_i2 = if_else(p20091_i2 == "[1]", p100950_i2, NA_real_),
    pw100950_i3 = if_else(p20091_i3 == "[1]", p100950_i3, NA_real_),
    pw100950_i4 = if_else(p20091_i4 == "[1]", p100950_i4, NA_real_)
  ) %>%
  mutate(
    pw100950_i0 = if_else(p20092_i0 == "[1]", p101020_i0, NA_real_),
    pw100950_i1 = if_else(p20092_i1 == "[1]", p101020_i1, NA_real_),
    pw100950_i2 = if_else(p20092_i2 == "[1]", p101020_i2, NA_real_),
    pw100950_i3 = if_else(p20092_i3 == "[1]", p101020_i3, NA_real_),
    pw100950_i4 = if_else(p20092_i4 == "[1]", p101020_i4, NA_real_)
  ) %>%
  mutate(
    pw100950_i0 = if_else(p20093_i0 == "[1]", p101090_i0, NA_real_),
    pw100950_i1 = if_else(p20093_i1 == "[1]", p101090_i1, NA_real_),
    pw100950_i2 = if_else(p20093_i2 == "[1]", p101090_i2, NA_real_),
    pw100950_i3 = if_else(p20093_i3 == "[1]", p101090_i3, NA_real_),
    pw100950_i4 = if_else(p20093_i4 == "[1]", p101090_i4, NA_real_)
  ) %>%
  mutate(
    pw100950_i0 = if_else(p20094_i0 == "[1]", p101160_i0, NA_real_),
    pw100950_i1 = if_else(p20094_i1 == "[1]", p101160_i1, NA_real_),
    pw100950_i2 = if_else(p20094_i2 == "[1]", p101160_i2, NA_real_),
    pw100950_i3 = if_else(p20094_i3 == "[1]", p101160_i3, NA_real_),
    pw100950_i4 = if_else(p20094_i4 == "[1]", p101160_i4, NA_real_)
  )

## -------------------- Step 6 Food 衍生 --------------------

### -------------------- Step 6.1 单个ID操作 --------------------
# 单个ID操作
fid <- 104470
p_prefix <- paste0("p", fid)
ave_col <- paste0("food_ave_", fid)
grp_col <- paste0("food_group_", fid)

ukb_data <- ukb_data %>%
  mutate(
    # 生成均值列（NA 赋值为 0）
    !!ave_col := replace_na(
      rowMeans(select(., starts_with(p_prefix)), na.rm = TRUE),
      0
    ),
    # 生成分组列并转为因子
    !!grp_col := factor(
      if_else(.data[[ave_col]] > 0, "intake", "non-intake"),
      levels = c("non-intake", "intake")
    )
  )


ukb_data %>% count(food_group_104470)


dietary_id$field_id

### -------------------- Step 6.2 循环ID操作 --------------------
field_ids <- c(dietary_id$field_id, 'w100950', 'w101020', 'w101090', 'w101160')


for (fid in field_ids) {
  
  p_prefix <- paste0("p", fid)
  ave_col  <- paste0("food_ave_", fid)
  grp_col  <- paste0("food_group_", fid)
  
  ukb_data <- ukb_data %>%
    mutate(
      # 生成均值列（NA 赋值为 0）
      !!ave_col := replace_na(
        rowMeans(select(., starts_with(p_prefix)), na.rm = TRUE),
        0
      ),
      # 生成分组列并转为因子
      !!grp_col := factor(
        if_else(.data[[ave_col]] > 0, "intake", "non-intake"),
        levels = c("non-intake", "intake")
      )
    )
}

## -------------------- Step 7 结果保存 --------------------
colnames(ukb_data)

col_str <- paste(names(ukb_data), collapse = ", ")
col_str

ukb_data_food <- ukb_data %>%
  select(eid, date_food_baseline, starts_with(c('food_ave_', 'food_group_')))

head(ukb_data_food %>% select(starts_with('food_ave_w')))
head(ukb_data_food %>% select(starts_with('food_group_w')))

table(ukb_data$food_ave_w100950)
table(ukb_data$food_group_w100950)

# 结果保存
save(ukb_data_food, file = './data/ukb_data_food.RData')

