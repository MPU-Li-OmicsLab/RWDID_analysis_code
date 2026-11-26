rm(list = ls())
## -------------------- Step 0 Loading Packages. --------------------
library(tidyverse)
library(survival)
library(survivalAnalysis)
library(ggsci)
library(cols4all) # 新的颜色包
library(table1)
library(survminer)
library(gtsummary)
library(jstable)
library(forestplot)
library(glue)
library(Hmisc)
# table 1
library(gtsummary)
library(forestplot)
library(EValue)

## -------------------- Step 1 Data prepare --------------------
### -------------------- Step 1.1 loading data --------------------
# food
load('./data/ukb_data_food.RData')
# prs
# load('./data/ukb_data_prs.RData')
# outcomes: diseases
load('./data/ukb_data_outcomes.RData')
# outcomes: cancers
load('./data/ukb_data_cancer_outcomes.RData')
# covariates
load("./data/ukb_data_covariates.RData")
# 读取field_id转Food name的数据
field_id_description <- read.csv("./data/food_item_field_id.csv")

### -------------------- Step 1.2 data combination --------------------
ukb_data <- ukb_data_food %>%
  left_join(ukb_data_outcomes) %>%
  left_join(ukb_data_cancer_outcomes) %>%
  left_join(ukb_data_covariates)

colnames(ukb_data)

table(ukb_data$depression_status)

### -------------------- Step 1.3 缺失值处理和疾病状态生成 --------------------
# 查看缺失值情况
data.frame(colSums(is.na(ukb_data[, -1])))

#### -------------------- Step 1.3.1 删除协变量缺失值 --------------------
ukb_data <- ukb_data %>%
  filter(!is.na(twnsend)) %>%
  filter(!is.na(career)) %>%
  filter(!is.na(smoking_status)) %>%
  filter(!is.na(drink_status)) %>%
  filter(!is.na(bmi)) %>%
  filter(!is.na(education_attainment)) %>%
  filter(!is.na(physical_activity_proup)) %>%
  filter(!is.na(sedentary_group)) %>%
  filter(!is.na(central_obesity)) %>%
  filter(!is.na(triglycerides)) %>%
  filter(!is.na(hdl_cholesterol)) %>%
  filter(!is.na(household_income)) %>%
  filter(!is.na(energy_intake))

dim(ukb_data)

#### -------------------- Step 1.3.2 协变量诊断衍生 --------------------
colnames(ukb_data)

# 整个随访时间出现的疾病状态
ukb_data %>% select(HF_status)
# accelerometry 90011	End time of wear时间前出现的疾病状态
ukb_data %>% select(HF_baseline_status)

# 所有的诊断时间都减去基线时间，即90011	End time of wear

# 协变量中的疾病状态生成
ukb_data <- ukb_data %>%
  mutate(
    t2diabetes_status_final = pmax(t2diabetes_baseline_status, t2diabetes_baseline_dx, na.rm = TRUE),
    all_stroke_status_final = pmax(all_stroke_baseline_status, all_stroke_baseline_dx, na.rm = TRUE),
    hypertension_status_final = pmax(hypertension_baseline_status, hypertension_baseline_dx, na.rm = TRUE),
    dyslipidemia_status_final = pmax(dyslipidemia_baseline_status, dyslipidemia_baseline_dx, na.rm = TRUE),
    AF_status_final = pmax(AF_baseline_status, AF_baseline_dx, na.rm = TRUE),
    HF_status_final = pmax(HF_baseline_status, HF_baseline_dx, na.rm = TRUE),
    MI_status_final = pmax(MI_baseline_status, MI_baseline_dx, na.rm = TRUE),
    all_cancer_status_final = pmax(all_cancer_baseline_status, all_cancer_baseline_dx, na.rm = TRUE),
    cvd_status_final = pmax(all_stroke_status_final, AF_status_final, HF_status_final, MI_status_final, na.rm = TRUE)
  )
# 肿瘤状态的NA值替换为0
ukb_data <- ukb_data %>%
  mutate(
    all_cancer_status_final = ifelse(is.na(all_cancer_status_final), 0, all_cancer_status_final)
  )

ukb_data %>% count(all_cancer_status_final)
ukb_data %>% count(HF_status_final)

## -------------------- Step 2 Data filter --------------------
### -------------------- Step 2.1 lost to follow up --------------------
ukb_data %>% count(lost_follow_up_status)
ukb_data <- ukb_data %>% 
  filter(lost_follow_up_status == 0)

### -------------------- Step 2.2 基线状态过滤 --------------------
colnames(ukb_data %>% select(ends_with("_time")))
colnames(ukb_data %>% select(ends_with("_dx")))
colnames(ukb_data %>% select(ends_with("_meds")))


# list of diseases
events <- c(
  Cs(
    depression
  )
)


table(ukb_data$depression_status)

### -------------------- Step 2.3 depression基线ICD和自我报告状态过滤 --------------------

for (event in events) {
  assign(paste0("ukb_data_", event), ukb_data %>%
           filter(eval(parse(text = paste0(event, "_time > 0")))) %>%
           filter(eval(parse(text = paste0(event, "_baseline_dx != 1")))))
}


## -------------------- Step 2.4 Reuse frozen 70/30 split --------------------
# Only addition to the original Step_03_2 workflow:
# reuse the already frozen participant-level split; do not generate a new split.

SPLIT_MANIFEST_FILE <- "./results/Step_03/ukb_70_30_split/ukb_70_30_split_manifest.csv"
EXPECTED_SPLIT_SEED <- 20261103L
OUTPUT_DIR <- "./results/Step_03/Step_03_3"

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(SPLIT_MANIFEST_FILE)) {
  stop(
    "Frozen 70/30 split manifest not found: ",
    SPLIT_MANIFEST_FILE,
    ". No new split will be generated.",
    call. = FALSE
  )
}

split_manifest <- read.csv(
  SPLIT_MANIFEST_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  colClasses = c(
    participant_id = "character",
    split = "character",
    id_column = "character",
    split_seed = "integer",
    training_fraction = "numeric"
  )
)

required_manifest_columns <- c(
  "participant_id", "split", "id_column",
  "split_seed", "training_fraction"
)

if (!all(required_manifest_columns %in% names(split_manifest))) {
  stop("The frozen split manifest has an unexpected column structure.")
}

split_manifest$participant_id <- trimws(as.character(split_manifest$participant_id))
split_manifest$split <- trimws(as.character(split_manifest$split))

if (anyNA(split_manifest$participant_id) ||
    any(split_manifest$participant_id == "") ||
    anyDuplicated(split_manifest$participant_id) > 0L) {
  stop("The frozen split manifest contains missing or duplicated participant IDs.")
}

if (!all(split_manifest$split %in% c("training", "test"))) {
  stop("The frozen split manifest contains invalid split labels.")
}

if (length(unique(split_manifest$id_column)) != 1L ||
    is.na(unique(split_manifest$id_column)[1]) ||
    unique(split_manifest$id_column)[1] == "") {
  stop("The frozen split manifest does not identify one participant ID column.")
}

ID_COL <- unique(split_manifest$id_column)[1]

if (!ID_COL %in% names(ukb_data_depression)) {
  stop(
    "The participant ID column specified by the manifest is absent from ",
    "ukb_data_depression: ", ID_COL
  )
}

if (length(unique(split_manifest$split_seed)) != 1L ||
    unique(split_manifest$split_seed)[1] != EXPECTED_SPLIT_SEED) {
  stop("The frozen split manifest does not use seed 20261103.")
}

if (length(unique(split_manifest$training_fraction)) != 1L ||
    abs(unique(split_manifest$training_fraction)[1] - 0.70) > 1e-12) {
  stop("The frozen split manifest is not the 70/30 split.")
}

eligible_ids <- trimws(as.character(ukb_data_depression[[ID_COL]]))

if (anyNA(eligible_ids) ||
    any(eligible_ids == "") ||
    anyDuplicated(eligible_ids) > 0L) {
  stop("The current eligible depression cohort has missing or duplicated IDs.")
}

# The original Step_03_2 cohort may be a subset of the frozen split cohort.
# Apply the existing labels to the current IDs; do not require the two ID
# collections to be identical and do not generate new random assignments.
ids_not_in_manifest <- setdiff(
  eligible_ids,
  split_manifest$participant_id
)

if (length(ids_not_in_manifest) > 0L) {
  stop(
    "Some current eligible participants are absent from the frozen manifest. ",
    "Number of unmatched IDs = ", length(ids_not_in_manifest),
    ". First unmatched IDs: ",
    paste(head(ids_not_in_manifest, 20), collapse = ", "),
    ". No new split will be generated."
  )
}

split_lookup <- setNames(
  split_manifest$split,
  split_manifest$participant_id
)

ukb_data_depression$analysis_split <- unname(
  split_lookup[eligible_ids]
)

if (anyNA(ukb_data_depression$analysis_split)) {
  stop("Some current participants could not be assigned using the frozen split.")
}

# Three analysis datasets. Full is the original eligible cohort;
# Training/Test are its subsets under the existing frozen manifest.
cohort_data_list <- list(
  Full = ukb_data_depression,
  Training = ukb_data_depression %>%
    filter(analysis_split == "training"),
  Test = ukb_data_depression %>%
    filter(analysis_split == "test")
)

cohort_qc <- tibble(
  Cohort = names(cohort_data_list),
  N = vapply(cohort_data_list, nrow, integer(1)),
  Events = vapply(
    cohort_data_list,
    function(dat) as.integer(sum(dat$depression_status == 1, na.rm = TRUE)),
    integer(1)
  )
)

print(cohort_qc)

if (sum(cohort_qc$N[cohort_qc$Cohort %in% c("Training", "Test")]) !=
    cohort_qc$N[cohort_qc$Cohort == "Full"]) {
  stop("Training and Test do not reconstruct the Full cohort.")
}

if (sum(cohort_qc$Events[cohort_qc$Cohort %in% c("Training", "Test")]) !=
    cohort_qc$Events[cohort_qc$Cohort == "Full"]) {
  stop("Training and Test event counts do not reconstruct the Full cohort.")
}

write.csv(
  cohort_qc,
  file.path(OUTPUT_DIR, "cohort_QC_Full_Training_Test.csv"),
  row.names = FALSE
)

message(
  "Frozen split applied. Current Full N = ", cohort_qc$N[1],
  "; Training N = ", cohort_qc$N[2],
  "; Test N = ", cohort_qc$N[3],
  ". Extra manifest participants outside the current Step_03_2 cohort are ignored."
)


## -------------------- Step 3 model 1 (original single-food check on Full cohort) --------------------
ukb_data_depression <- cohort_data_list$Full
food <- colnames(ukb_data_depression %>% select(starts_with("food_group_")))
food

## -------------------- Step 3 model 1 --------------------
# 查看组别情况
head(ukb_data_depression %>% select(starts_with("food_group_")))

### -------------------- Step 3.1 单个的结果输出 --------------------
# 单个的结果输出
# data analysis
food_group_104470_model1 <- coxph(Surv(depression_time, depression_status) ~ food_group_104470 + age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake, data = ukb_data_depression)
summary(food_group_104470_model1)

# data export
food_group_104470_model1_result <- as.data.frame(exp(food_group_104470_model1$coefficients[1])) %>% 
  bind_cols(t(as.data.frame(summary(food_group_104470_model1)$conf.int[1, 3:4]))) %>% 
  bind_cols(as.data.frame(summary(food_group_104470_model1)$coef[1, 5])) %>% 
  rename(hazard_ratio = 1, ci_low = 2, ci_high = 3, p_value = 4) %>%
  # 保留小数点后三位
  mutate(
    hazard_ratio1 = formatC(hazard_ratio, format = "f", digits = 2),
    ci_low1 = formatC(ci_low, format = "f", digits = 2),
    ci_high1 = formatC(ci_high, format = "f", digits = 2),
    p_value = ifelse(p_value < 0.001, '< 0.001', formatC(p_value, format = "f", digits = 3))
  ) %>%
  # 生成合并的格式
  mutate(hr_ci = paste0(hazard_ratio1, " (", ci_low1, ", ", ci_high1, ")")) %>%
  # 将行名转化为列，并新命名为 variable
  mutate(variable = "food_group_104470", 
         model = 'model1') %>%
  select(variable, model, hr_ci, p_value, hazard_ratio, ci_low, ci_high) %>%
  { rownames(.) <- NULL; . } # 清除行名

# Events/Total数量数据生成
food_group_104470_count <- ukb_data_depression %>%
  group_by(food_group_104470) %>%
  summarise(
    total  = n(),
    events = sum(depression_status == 1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    variable = "food_group_104470",
    # 千位加逗号
    total_fmt  = formatC(total, format = "d", big.mark = ","),
    events_fmt = formatC(events, format = "d", big.mark = ","),
    # 生成 events_total 列
    Events_Total = paste0(events_fmt, "/", total_fmt)
  ) %>%
  select(
    variable,
    food_group_104470,
    total,
    events,
    Events_Total
  ) %>%
  rename(group = food_group_104470) %>%
  filter(group == 'intake')


food_group_104470_model1_result <- food_group_104470_model1_result %>%
  left_join(food_group_104470_count) %>%
  select(variable, model, group, Events_Total, total,
         events, hr_ci, p_value, hazard_ratio, ci_low, ci_high)



## -------------------- Step 3-4 Run original models in three cohorts --------------------

cohort_suffixes <- c(
  Full = "full",
  Training = "training",
  Test = "test"
)

for (cohort_name in names(cohort_data_list)) {

  message(
    "\n============================================================\n",
    "Running original Step_03_2 analyses: ", cohort_name,
    " cohort; N = ", nrow(cohort_data_list[[cohort_name]]),
    "; events = ",
    sum(cohort_data_list[[cohort_name]]$depression_status == 1, na.rm = TRUE),
    "\n============================================================"
  )

  ukb_data_depression <- cohort_data_list[[cohort_name]]
  cohort_suffix <- unname(cohort_suffixes[cohort_name])


### -------------------- Step 3.2 循环代码 --------------------
# 创建一个空数据框，用于存放所有结果
model1_final_food_results <- tibble()

# 循环每个 food 变量
for (var in food) {
  
  # 1. 构建公式
  fml <- as.formula(
    paste0("Surv(depression_time, depression_status) ~ ",
           var,
           " + age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake")
  )
  
  # 2. 拟合 Cox 模型
  fit <- coxph(fml, data = ukb_data_depression)
  fit_sum <- summary(fit)
  
  # 3. 提取 HR、CI、p 值
  model_result <- as.data.frame(exp(fit$coefficients[1])) %>%
    bind_cols(t(as.data.frame(fit_sum$conf.int[1, 3:4]))) %>%
    bind_cols(as.data.frame(fit_sum$coef[1, 5])) %>%
    rename(hazard_ratio = 1, ci_low = 2, ci_high = 3, p_value_num = 4) %>%
    mutate(
      hazard_ratio1 = formatC(hazard_ratio, format = "f", digits = 2),
      ci_low1 = formatC(ci_low, format = "f", digits = 2),
      ci_high1 = formatC(ci_high, format = "f", digits = 2),
      p_value = ifelse(p_value_num < 0.001, "< 0.001", formatC(p_value_num, format = "f", digits = 3)),
      hr_ci = paste0(hazard_ratio1, " (", ci_low1, ", ", ci_high1, ")"),
      variable = var,
      model = "model1"
    ) %>%
    select(variable, model, hr_ci, p_value, p_value_num, hazard_ratio, ci_low, ci_high) %>%
    { rownames(.) <- NULL; . }
  
  # 4. 计算 Events / Total
  count_df <- ukb_data_depression %>%
    group_by(.data[[var]]) %>%
    summarise(
      total  = n(),
      events = sum(depression_status == 1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      variable = var,
      total_fmt = formatC(total, format = "d", big.mark = ","),
      events_fmt = formatC(events, format = "d", big.mark = ","),
      Events_Total = paste0(events_fmt, "/", total_fmt)
    ) %>%
    rename(group = !!var) %>%
    filter(group == "intake")
  
  # 5. 合并模型结果和事件数
  final_df <- model_result %>%
    left_join(count_df, by = "variable") %>%
    select(variable, model, group, Events_Total, total, events,
           hr_ci, p_value, p_value_num, hazard_ratio, ci_low, ci_high)
  
  # 6. 追加到总结果表
  model1_final_food_results <- bind_rows(model1_final_food_results, final_df)
}

# 查看结果
model1_final_food_results

### -------------------- Step 3.3 计算FDR --------------------

model1_final_food_results <- model1_final_food_results %>%
  mutate(
    
    # BH 方法（FDR）
    fdr_BH = ifelse(!is.na(p_value_num),
                    p.adjust(p_value_num, method = "BH"),
                    NA_real_),
    
    # Bonferroni 方法
    fdr_bonf = ifelse(!is.na(p_value_num),
                      p.adjust(p_value_num, method = "bonferroni"),
                      NA_real_)
  )

### -------------------- Step 3.4 结果整理 --------------------

# 数据整理
model1_final_food_results <- model1_final_food_results %>%
  mutate(variable = str_remove(variable, "^food_group_")) %>%
  left_join(field_id_description) %>%
  select(Food, Events_Total, hr_ci, p_value, fdr_BH, fdr_bonf)


write.csv(
  model1_final_food_results,
  file.path(OUTPUT_DIR, paste0("model1_food_and_depression_", cohort_suffix, ".csv")),
  row.names = FALSE
)


## -------------------- Step 4 model 2 --------------------
### -------------------- Step 4.1 循环代码 --------------------
# 创建一个空数据框，用于存放所有结果
model2_final_food_results <- tibble()

# 循环每个 food 变量
for (var in food) {
  
  # 1. 构建公式
  fml <- as.formula(
    paste0("Surv(depression_time, depression_status) ~ ",
           var,
           " + age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake + central_obesity + triglycerides + hdl_cholesterol + t2diabetes_status_final + hypertension_status_final + dyslipidemia_status_final + cvd_status_final + all_cancer_status_final")
  )
  
  # 2. 拟合 Cox 模型
  fit <- coxph(fml, data = ukb_data_depression)
  fit_sum <- summary(fit)
  
  # 3. 提取 HR、CI、p 值
  model_result <- as.data.frame(exp(fit$coefficients[1])) %>%
    bind_cols(t(as.data.frame(fit_sum$conf.int[1, 3:4]))) %>%
    bind_cols(as.data.frame(fit_sum$coef[1, 5])) %>%
    rename(hazard_ratio = 1, ci_low = 2, ci_high = 3, p_value_num = 4) %>%
    mutate(
      hazard_ratio1 = formatC(hazard_ratio, format = "f", digits = 2),
      ci_low1 = formatC(ci_low, format = "f", digits = 2),
      ci_high1 = formatC(ci_high, format = "f", digits = 2),
      p_value = ifelse(p_value_num < 0.001, "< 0.001", formatC(p_value_num, format = "f", digits = 3)),
      hr_ci = paste0(hazard_ratio1, " (", ci_low1, ", ", ci_high1, ")"),
      variable = var,
      model = "model2"
    ) %>%
    select(variable, model, hr_ci, p_value, p_value_num, hazard_ratio, ci_low, ci_high) %>%
    { rownames(.) <- NULL; . }
  
  # 4. 计算 Events / Total
  count_df <- ukb_data_depression %>%
    group_by(.data[[var]]) %>%
    summarise(
      total  = n(),
      events = sum(depression_status == 1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      variable = var,
      total_fmt = formatC(total, format = "d", big.mark = ","),
      events_fmt = formatC(events, format = "d", big.mark = ","),
      Events_Total = paste0(events_fmt, "/", total_fmt)
    ) %>%
    rename(group = !!var) %>%
    filter(group == "intake")
  
  # 5. 合并模型结果和事件数
  final_df <- model_result %>%
    left_join(count_df, by = "variable") %>%
    select(variable, model, group, Events_Total, total, events,
           hr_ci, p_value, p_value_num, hazard_ratio, ci_low, ci_high)
  
  # 6. 追加到总结果表
  model2_final_food_results <- bind_rows(model2_final_food_results, final_df)
}

# 查看结果
model2_final_food_results

### -------------------- Step 4.2 计算FDR --------------------

model2_final_food_results <- model2_final_food_results %>%
  mutate(
    
    # BH 方法（FDR）
    fdr_BH = ifelse(!is.na(p_value_num),
                    p.adjust(p_value_num, method = "BH"),
                    NA_real_),
    
    # Bonferroni 方法
    fdr_bonf = ifelse(!is.na(p_value_num),
                      p.adjust(p_value_num, method = "bonferroni"),
                      NA_real_)
  )

### -------------------- Step 4.3 结果整理 --------------------

# 数据整理
model2_final_food_results <- model2_final_food_results %>%
  mutate(variable = str_remove(variable, "^food_group_")) %>%
  left_join(field_id_description) %>%
  select(Food, Events_Total, hr_ci, p_value, fdr_BH, fdr_bonf)


write.csv(
  model2_final_food_results,
  file.path(OUTPUT_DIR, paste0("model2_food_and_depression_", cohort_suffix, ".csv")),
  row.names = FALSE
)


}

message(
  "\nStep_03_3 completed: original Model 1 and Model 2 analyses ",
  "were run separately in Full, Training and Test cohorts.\n",
  "Output directory: ", normalizePath(OUTPUT_DIR, mustWork = FALSE)
)
