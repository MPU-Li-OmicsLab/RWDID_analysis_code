rm(list = ls())
## -------------------- Step 0.1 Loading Packages. --------------------
library(tidyverse)
library(survival)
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
options(max.print = 999999)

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
  filter(p20082_mean > quantile(p20082_mean, probs = 0.05)) #197640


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

# i0的时间就是基线时间
head(ukb_data %>% select(starts_with('p53')))

head(ukb_data %>% select(starts_with(c('p110002', 'p110001'))))

# 时间为p53_i0和starts_with("p110002_")的列
ukb_data_date <- ukb_data %>%
  # 1. 先把 p53_i0 和所有 p110002_ 列转换成 Date 格式
  mutate(across(c(p53_i0, starts_with("p110002_")), ~ as.Date(.))) %>%
  
  # 2. 宽表转长表
  pivot_longer(
    cols = c(p53_i0, starts_with("p110002_")),
    names_to = "var",
    values_to = "date"
  ) %>%
  
  # 3. 按 eid 分组取最大日期
  group_by(eid) %>%
  summarise(
    date_food_baseline = if (all(is.na(date))) NA_Date_ else max(date, na.rm = TRUE),
    .groups = "drop"
  )


# 合并结果回原始数据框
ukb_data <- ukb_data %>%
  left_join(ukb_data_date, by = "eid")

# ukb_data <- ukb_data %>%
#   mutate(p110001_max = do.call(pmax, c(select(., starts_with("p110001")), na.rm = TRUE)))
# 
# table(ukb_data$p110001_max)
# 
# 
# ukb_data_test <- ukb_data %>%
#   filter(p110001_max == 0)
# 
# head(ukb_data_test %>% select(starts_with(c('p110002', 'p110001'))))

## -------------------- Step 4 疾病诊断时间，用于排除基线患病人群 --------------------
# load('./data/ukb_data_outcomes.RData')

# 该步骤放后面做


## -------------------- Step 5 Food Groups 前期数据整理与函数设定 --------------------
### -------------------- Step 5.1 分组处理每组的变量，连续型不用替换，而80和其他的需要替换 --------------------
# Group数据读取
dietary_id <- read.csv("./data/Step_01_1_file_id_and_description_dietary.csv")
dietary_portion_id <- read.csv("./data/Step_01_1_file_id_and_description_dietary_portion_data.csv")

# 试剂上是202种
length(unique(dietary_id$field_id))
# [1] 202

# 去重，用于后面的合并
dietary_portion_id <- dietary_portion_id %>% 
  distinct(field_id, .keep_all = TRUE)

# 查看哪些重复
dietary_portion_id %>%
  count(field_id) %>%
  filter(n >= 2)

# field_id n
# 1   100950 2
# 2   101020 2
# 3   101090 2
# 4   101160 2

### 数据清洗，合并与整理
dietary_id <- dietary_id %>%
  filter(food_group != "") %>%
  filter(food_group != "FFQ") %>%
  filter(food_group != "date")

colnames(dietary_id)
dietary_id <- dietary_id %>%
  select(field_id, description, category, food_group)

# 用于判断替换的编码，还有是否为连续型
field_data <- read.csv("./data/field.csv")
field_data <- field_data %>%
  select(field_id, encoding_id)

# 合并数据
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
        . == 500 ~ 5,
        . == 600 ~ 6,
        TRUE ~ .
      )
    )
  )


# 第二情况的替换，category == 80
ukb_data %>% select(starts_with(c('p20090')))
# 这部分进用来判断是否食用，适用于单个食用油的种类
ukb_data <- ukb_data %>%
  mutate(across(
    starts_with("p20090"),
    ~ ifelse(
      is.na(.),
      NA_real_,
      str_count(., ",") + 1
    )
  ))

# 第三种情况的替换，category == 0的连续型不用替换
dietary_id_3 <- dietary_id %>%
  filter(encoding_id == 0)

field_ids <- dietary_id_3$field_id

# 生成 pXXXXXX 前缀向量
p_cols <- paste0("p", field_ids)

ukb_data %>% select(starts_with(c('p26106')))

dietary_portion_id %>%
  filter(field_id %in% field_ids)

# 连续型变量数据转化，除以相应的蛋白质含量，构建统一的片为单位的数据
summary(ukb_data$p26106_i1)
summary(ukb_data$p26138_i1)

# 遍历 p_cols 中的每个前缀
for (p in p_cols) {
  # 从 p 去掉前缀 p，得到 field_id
  field_id <- as.integer(str_remove(p, "^p"))
  
  # 找到对应的 portion_grams
  portion <- dietary_portion_id %>%
    filter(field_id == !!field_id) %>%
    pull(portion_grams)
  
  # 如果找到了 portion_grams
  if (length(portion) == 1) {
    # 找出所有以该 p 开头的列
    cols_to_update <- grep(paste0("^", p), names(ukb_data), value = TRUE)
    
    # 对这些列做除法
    ukb_data <- ukb_data %>%
      mutate(across(all_of(cols_to_update), ~ .x / portion))
  }
}

# 结果验证
summary(ukb_data$p26106_i1)
summary(ukb_data$p26138_i1)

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


### -------------------- Step 5.2 定义饮食数据的处理函数 --------------------
# 定义饮食数据的处理函数
# 通用函数：处理任意食物组
process_food_group <- function(data, prefix, field_ids) {
  library(dplyr)
  library(tidyr)
  
  # Step 1: 生成 pXXXXXX 前缀向量
  p_cols <- paste0("p", field_ids)
  
  # Step 2: 生成均值列
  for (fid in field_ids) {
    colname <- paste0(prefix, "_p", fid)
    data[[colname]] <- rowMeans(select(data, starts_with(paste0("p", fid))), na.rm = TRUE)
    data[[colname]] <- replace_na(data[[colname]], 0)
  }
  
  # Step 3: 生成总和列
  sum_col <- paste0(prefix)
  data[[sum_col]] <- rowSums(select(data, starts_with(paste0(prefix, "_p"))), na.rm = TRUE)
  
  # Step 5: 五分位分组
  quintile_col <- paste0(prefix, "_quintile")
  data[[quintile_col]] <- paste0("Q", ntile(data[[sum_col]], 5))
  
  # Step 6: 中位数分组（按中位数升序编号）
  quintile_medians <- data %>%
    group_by(.data[[quintile_col]]) %>%
    summarise(median_val = median(.data[[sum_col]], na.rm = TRUE), .groups = "drop") %>%
    arrange(median_val) %>%
    mutate(group = paste0("G", row_number()))
  
  group_col <- paste0(prefix, "_group")
  data <- data %>%
    left_join(quintile_medians %>% select(!!quintile_col, group),
              by = setNames(quintile_col, quintile_col)) %>%
    rename(!!group_col := group)
  
  # Step 6: 生成范围列（按中位数排序）
  group_stats <- data %>%
    group_by(.data[[group_col]]) %>%
    summarise(
      median_val = median(.data[[sum_col]], na.rm = TRUE),
      min_val = min(.data[[sum_col]], na.rm = TRUE),
      max_val = max(.data[[sum_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(median_val) %>%
    mutate(range = paste0(round(median_val, 2), " (", round(min_val, 2), "-", round(max_val, 2), ")"))
  
  range_col <- paste0(prefix, "_group_range")
  data <- data %>%
    left_join(group_stats %>% select(!!group_col, range),
              by = setNames(group_col, group_col)) %>%
    rename(!!range_col := range)
  
  # Step 7: 生成数值型范围分组列（去重后按中位数顺序）
  range_num_col <- paste0(prefix, "_group_range_num")
  unique_levels <- unique(group_stats$range)  # 按中位数顺序且去重
  data[[range_num_col]] <- match(data[[range_col]], unique_levels)
  
  return(data)
}


## -------------------- Step 6 Food Groups 衍生 -------------------
### -------------------- Step 6.1 Berries -------------------
data <- dietary_id %>% filter(food_group == "Berries")
head(ukb_data %>% select(starts_with(c('p104470', 'p104480'))))

ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "berries",
  field_ids = data$field_id
)

ukb_data %>% count(berries_group_range)
ukb_data %>% count(berries_group_range, berries_group_range_num)
ukb_data %>% count(berries_quintile)
ukb_data %>% count(berries_group)



### -------------------- Step 6.2 Citrus fruits -------------------
data <- dietary_id %>% filter(food_group == "Citrus fruits")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "citrus_fruits",
  field_ids = data$field_id
)

### -------------------- Step 6.3 Other fruits -------------------
data <- dietary_id %>% filter(food_group == "Other fruits")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "other_fruits",
  field_ids = data$field_id
)

### -------------------- Step 6.4 Green leafy vegetables -------------------
data <- dietary_id %>% filter(food_group == "Green leafy vegetables")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "green_leafy_veg",
  field_ids = data$field_id
)

### -------------------- Step 6.5 Red/Orange vegetables -------------------
data <- dietary_id %>% filter(food_group == "Red/Orange vegetables")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "red_orange_veg",
  field_ids = data$field_id
)

### -------------------- Step 6.6 Other vegetables -------------------
data <- dietary_id %>% filter(food_group == "Other vegetables")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "other_veg",
  field_ids = data$field_id
)

### -------------------- Step 6.7 Potatoes -------------------
data <- dietary_id %>% filter(food_group == "Potatoes")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "potatoes",
  field_ids = data$field_id
)

### -------------------- Step 6.8 Refined grains -------------------
data <- dietary_id %>% filter(food_group == "Refined grains")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "refined_grains",
  field_ids = c(data$field_id, 'w100950', 'w101020', 'w101090', 'w101160') # 包含白面包的变量
)

### -------------------- Step 6.9 Whole grains -------------------
data <- dietary_id %>% filter(food_group == "Whole grains")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "whole_grains",
  field_ids = data$field_id
)

### -------------------- Step 6.10 Legumes -------------------
data <- dietary_id %>% filter(food_group == "Legumes")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "legumes",
  field_ids = data$field_id
)

### -------------------- Step 6.11 Nuts -------------------
data <- dietary_id %>% filter(food_group == "Nuts")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "nuts",
  field_ids = data$field_id
)

### -------------------- Step 6.12 Eggs -------------------
data <- dietary_id %>% filter(food_group == "Eggs")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "eggs",
  field_ids = data$field_id
)

### -------------------- Step 6.13 High-fat dairy products -------------------
data <- dietary_id %>% filter(food_group == "High-fat dairy products")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "high_fat_dairy",
  field_ids = data$field_id
)

### -------------------- Step 6.14 Low-fat dairy products -------------------
data <- dietary_id %>% filter(food_group == "Low-fat dairy products")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "low_fat_dairy",
  field_ids = data$field_id
)

### -------------------- Step 6.15 Red meats -------------------
data <- dietary_id %>% filter(food_group == "Red meats")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "red_meats",
  field_ids = data$field_id
)

### -------------------- Step 6.16 Processed meats -------------------
data <- dietary_id %>% filter(food_group == "Processed meats")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "processed_meats",
  field_ids = data$field_id
)

### -------------------- Step 6.17 Poultry -------------------
data <- dietary_id %>% filter(food_group == "Poultry")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "poultry",
  field_ids = data$field_id
)

### -------------------- Step 6.18 Fish and other seafood -------------------
data <- dietary_id %>% filter(food_group == "Fish and other seafood")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "fish_seafood",
  field_ids = data$field_id
)

### -------------------- Step 6.19 Organ meats -------------------
data <- dietary_id %>% filter(food_group == "Organ meats")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "organ_meats",
  field_ids = data$field_id
)

ukb_data %>% select(starts_with(c("organ_meats"))) %>% head(20)

max(ukb_data$organ_meats)
test_data <- ukb_data %>% select(eid, starts_with(c("p103090", "p103100", "organ_meats"))) %>% filter(organ_meats > 10)


### -------------------- Step 6.20 Butter -------------------
data <- dietary_id %>% filter(food_group == "Butter")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "butter",
  field_ids = data$field_id
)

### -------------------- Step 6.21 Margarine -------------------
data <- dietary_id %>% filter(food_group == "Margarine")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "margarine",
  field_ids = data$field_id
)

### -------------------- Step 6.22 Olive oil -------------------
data <- dietary_id %>% filter(food_group == "Olive oil")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "olive_oil",
  field_ids = data$field_id
)

### -------------------- Step 6.23 Other oil -------------------
data <- dietary_id %>% filter(food_group == "Other oil")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "other_oil",
  field_ids = data$field_id
)

ukb_data %>% count(other_oil_group_range, other_oil_group_range_num)

### -------------------- Step 6.24 Beer -------------------
data <- dietary_id %>% filter(food_group == "Beer")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "beer",
  field_ids = data$field_id
)

### -------------------- Step 6.25 Coffee -------------------
data <- dietary_id %>% filter(food_group == "Coffee")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "coffee",
  field_ids = data$field_id
)

### -------------------- Step 6.26 Fruit juices -------------------
data <- dietary_id %>% filter(food_group == "Fruit juices")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "fruit_juices",
  field_ids = data$field_id
)

### -------------------- Step 6.27 Liquor -------------------
data <- dietary_id %>% filter(food_group == "Liquor")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "liquor",
  field_ids = data$field_id
)

### -------------------- Step 6.28 Sweetened beverages -------------------
data <- dietary_id %>% filter(food_group == "Sweetened beverages")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "sweetened_bev",
  field_ids = data$field_id
)

### -------------------- Step 6.29 Tea -------------------
data <- dietary_id %>% filter(food_group == "Tea")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "tea",
  field_ids = data$field_id
)

### -------------------- Step 6.30 Water -------------------
data <- dietary_id %>% filter(food_group == "Water")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "water",
  field_ids = data$field_id
)

### -------------------- Step 6.31 Wine -------------------
data <- dietary_id %>% filter(food_group == "Wine")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "wine",
  field_ids = data$field_id
)

### -------------------- Step 6.32 Pizza -------------------
data <- dietary_id %>% filter(food_group == "Pizza")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "pizza",
  field_ids = data$field_id
)

### -------------------- Step 6.33 Snacks and pastries -------------------
data <- dietary_id %>% filter(food_group == "Snacks and pastries")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "snacks_pastries",
  field_ids = data$field_id
)

### -------------------- Step 6.34 Fried and fast foods -------------------
data <- dietary_id %>% filter(food_group == "Fried and fast foods")
ukb_data <- process_food_group(
  data = ukb_data,
  prefix = "fried_fast_foods",
  field_ids = data$field_id
)


## -------------------- Step 7 结果保存 -------------------
colnames(ukb_data)

### -------------------- Step 7.1 饮食结果保存 -------------------
col_str <- paste(names(ukb_data), collapse = ", ")
col_str

unique(dietary_id$food_group)

ukb_data_food_group <- ukb_data %>%
  select(eid, date_food_baseline,
         berries, berries_quintile, berries_group, berries_group_range, berries_group_range_num,
         citrus_fruits, citrus_fruits_quintile, citrus_fruits_group, citrus_fruits_group_range, citrus_fruits_group_range_num,
         other_fruits, other_fruits_quintile, other_fruits_group, other_fruits_group_range, other_fruits_group_range_num,
         green_leafy_veg, green_leafy_veg_quintile, green_leafy_veg_group, green_leafy_veg_group_range, green_leafy_veg_group_range_num,
         red_orange_veg, red_orange_veg_quintile, red_orange_veg_group, red_orange_veg_group_range, red_orange_veg_group_range_num,
         other_veg, other_veg_quintile, other_veg_group, other_veg_group_range, other_veg_group_range_num,
         potatoes, potatoes_quintile, potatoes_group, potatoes_group_range, potatoes_group_range_num,
         refined_grains, refined_grains_quintile, refined_grains_group, refined_grains_group_range, refined_grains_group_range_num,
         whole_grains, whole_grains_quintile, whole_grains_group, whole_grains_group_range, whole_grains_group_range_num,
         legumes, legumes_quintile, legumes_group, legumes_group_range, legumes_group_range_num,
         nuts, nuts_quintile, nuts_group, nuts_group_range, nuts_group_range_num,
         eggs, eggs_quintile, eggs_group, eggs_group_range, eggs_group_range_num,
         high_fat_dairy, high_fat_dairy_quintile, high_fat_dairy_group, high_fat_dairy_group_range, high_fat_dairy_group_range_num,
         low_fat_dairy, low_fat_dairy_quintile, low_fat_dairy_group, low_fat_dairy_group_range, low_fat_dairy_group_range_num,
         red_meats, red_meats_quintile, red_meats_group, red_meats_group_range, red_meats_group_range_num,
         processed_meats, processed_meats_quintile, processed_meats_group, processed_meats_group_range, processed_meats_group_range_num,
         poultry, poultry_quintile, poultry_group, poultry_group_range, poultry_group_range_num,
         fish_seafood, fish_seafood_quintile, fish_seafood_group, fish_seafood_group_range, fish_seafood_group_range_num,
         organ_meats, organ_meats_quintile, organ_meats_group, organ_meats_group_range, organ_meats_group_range_num,
         butter, butter_quintile, butter_group, butter_group_range, butter_group_range_num,
         margarine, margarine_quintile, margarine_group, margarine_group_range, margarine_group_range_num,
         olive_oil, olive_oil_quintile, olive_oil_group, olive_oil_group_range, olive_oil_group_range_num,
         other_oil, other_oil_quintile, other_oil_group, other_oil_group_range, other_oil_group_range_num,
         beer, beer_quintile, beer_group, beer_group_range, beer_group_range_num,
         coffee, coffee_quintile, coffee_group, coffee_group_range, coffee_group_range_num,
         fruit_juices, fruit_juices_quintile, fruit_juices_group, fruit_juices_group_range, fruit_juices_group_range_num,
         liquor, liquor_quintile, liquor_group, liquor_group_range, liquor_group_range_num,
         sweetened_bev, sweetened_bev_quintile, sweetened_bev_group, sweetened_bev_group_range, sweetened_bev_group_range_num,
         tea, tea_quintile, tea_group, tea_group_range, tea_group_range_num,
         water, water_quintile, water_group, water_group_range, water_group_range_num,
         wine, wine_quintile, wine_group, wine_group_range, wine_group_range_num,
         pizza, pizza_quintile, pizza_group, pizza_group_range, pizza_group_range_num,
         snacks_pastries, snacks_pastries_quintile, snacks_pastries_group, snacks_pastries_group_range, snacks_pastries_group_range_num,
         fried_fast_foods, fried_fast_foods_quintile, fried_fast_foods_group, fried_fast_foods_group_range, fried_fast_foods_group_range_num)


# 结果保存
save(ukb_data_food_group, file = './data/ukb_data_food_group.RData')

### -------------------- Step 7.2 随访时间结果保存 -------------------

ukb_data_food_date_group <- ukb_data %>%
  select(eid, date_food_baseline)

# 结果保存
save(ukb_data_food_date_group, file = './data/ukb_data_food_date_group.RData')
