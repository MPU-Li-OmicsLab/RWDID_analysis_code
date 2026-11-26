
rm(list = ls())
## -------------------- Step 0 Loading Packages. --------------------
library(tidyverse)
library(survival)
# library(survivalAnalysis)
library(ggsci)
library(table1)
library(survminer)
library(MatchIt)
library(gtsummary)
library(jstable)
library(forestplot)
library(mice)

## -------------------- Step 1 Data Construction and Cleaning --------------------
# ukb_data <- read.csv('./results/ukb_data.csv')
load("./data/ukb_data_covariates_org.RData")
load('./data/ukb_data_food_date_group.RData')

head(ukb_data_food_date_group)

ukb_data <- ukb_data %>% 
  left_join(ukb_data_food_date_group, by = 'eid') %>% 
  filter(!is.na(date_food_baseline))

## -------------------- Step 2 Build covariates --------------------

### -------------------- Step 2.1 Build the factor "baseline age" --------------------
# ############################################################################ #
# 21003: Age when attended assessment centre
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p21022')))
head(ukb_data %>% select(starts_with('p21003')))
table(ukb_data$p21022 == ukb_data$p21003_i0)
# 查看取值，多个取值合并为一个字符串，因此需要拆分
ukb_data %>% count(is.na(p21022))
ukb_data %>% select(p21003_i0) %>% summary()

ukb_data <- ukb_data %>%
  mutate(age = p21003_i0)

### -------------------- Step 2.2 Build the factor date of attending assessment centre --------------------
# ############################################################################ #
# 53	Date of attending assessment centre
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p53')))
ukb_data <- ukb_data %>%
  mutate(date_assessment_centre = p53_i0)

### -------------------- Step 2.3 Build the factor date of birth --------------------
# ############################################################################ #
# 33	Date of birth 没有值
# 34	Year of birth
# 52	Month of birth
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p33')))
head(ukb_data %>% select(starts_with('p34')))
head(ukb_data %>% select(starts_with('p52')))
class(ukb_data$p34)
class(ukb_data$p52)

# 生成Date of birth
ukb_data <- ukb_data %>%
  mutate(date_of_birth = paste0(p34, '-', p52, '-01')) %>%
  mutate(date_of_birth = as.Date(date_of_birth, format = "%Y-%m-%d"))

ukb_data %>% select(date_of_birth)


#### -------------------- Step 2.3.1 age_food --------------------
head(ukb_data$date_food_baseline)
head(ukb_data$date_of_birth)

class(ukb_data$date_food_baseline)
class(ukb_data$date_of_birth)

ukb_data <- ukb_data %>%
  mutate(age_food = round(as.numeric(difftime(date_food_baseline, date_of_birth, units = "days")) / 365.25))

head(ukb_data %>% select(age, age_food))

### -------------------- Step 2.4 Build the factor Sex --------------------
# ############################################################################ #
# 31: Sex
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p31')))
# 查看取值，多个取值合并为一个字符串，因此需要拆分
ukb_data %>% count(p31)

ukb_data <- ukb_data %>%
  mutate(sex = ifelse(p31 == 1, 'Male',
                      ifelse(p31 == 0, 'Female', NA)))

ukb_data %>% count(sex)

### -------------------- Step 2.5 Build the Ethnicity categorization --------------------

# ############################################################################ #
# 21000: Ethnic background

# 1	    White 
# 1001	British 
# 2001	White and Black Caribbean 
# 3001	Indian 
# 4001	Caribbean 
# 2	    Mixed 
# 1002	Irish 
# 2002	White and Black African 
# 3002	Pakistani 
# 4002	African 
# 3	    Asian or Asian British 
# 1003	Any other white background 
# 2003	White and Asian 
# 3003	Bangladeshi 
# 4003	Any other Black background 
# 4	    Black or Black British 
# 2004	Any other mixed background 
# 3004	Any other Asian background 
# 5	    Chinese 
# 6	    Other ethnic group 
# -1  	Do not know 
# -3	  Prefer not to answer 

# ############################################################################ #

head(ukb_data %>% select(starts_with('p21000')))
ukb_data %>% count(p21000_i0)

# Ethnicity categorization based on n_21000_0_0 values
# 1: White
# 0: Others
ukb_data <- ukb_data %>%
  mutate(p21000_i0 = replace(p21000_i0, p21000_i0 %in% c(-1, -3), NA)) %>%
  mutate(ethnicity = if_else(p21000_i0 %in% c(1, 1001, 1002, 1003), 'White', 'Non-white'))

ukb_data %>% count(ethnicity)


### -------------------- Step 2.6 Build the factor education --------------------
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p6138')))
# 查看取值，多个取值合并为一个字符串，因此需要拆分
ukb_data %>% count(p6138_i0)

# 1. 使用gsub去除字符串中的方括号，然后用strsplit分割成向量
ukb_data$c6138_i0 <- lapply(ukb_data$p6138_i0, function(x) as.numeric(unlist(strsplit(gsub("\\[|\\]", "", x), ", "))))

# 2. 找到最大长度的列表
max_length <- max(sapply(ukb_data$c6138_i0, length))

# 3. 创建新的列
for (i in 0:(max_length - 1)) {
  ukb_data[[paste0("p6138_i0_", i)]] <- sapply(ukb_data$c6138_i0, function(x) if (length(x) > i) x[i + 1] else NA)
}

# 4. 删除中间生成的变量
ukb_data <- ukb_data %>%
  select(-c6138_i0)

# 查看结果
ukb_data %>% count(p6138_i0_0)

# ############################################################################ #
# n_6138_0_0: Qualifications.
# 1  大学学位
# 2  A级/AS级或同等学历
# 3  O级/GCSE或同等学历
# 4  CSE或同等学历
# 5  NVQ或HND或HNC或同等学历
# 6  其他专业资格证书,例如:护理、教学
# -7 以上都不是
# -3 宁可不回答
# ############################################################################ #

# 数据处理
ukb_data <- ukb_data %>%
  # 删除p6138_i0_0中包含-3和NA的行
  mutate(p6138_i0_0 = replace(p6138_i0_0, p6138_i0_0 %in% c(-1, -3), NA)) %>%
  mutate(education = ifelse(is.na(p6138_i0_0), NA,
                            ifelse(p6138_i0_0 %in% c(1), 'College/university', 
                                   ifelse(p6138_i0_0 %in% c(2, 5, 6), 'A/NVQ/professional or equivalent',
                                          ifelse(p6138_i0_0 %in% c(3, 4), 'O/CSE or equivalent', 'Other')))))

# Educational attainment
# 数据处理
ukb_data <- ukb_data %>%
  # 删除p6138_i0_0中包含-3和NA的行
  mutate(p6138_i0_0 = replace(p6138_i0_0, p6138_i0_0 %in% c(-1, -3), NA)) %>%
  mutate(education_attainment = ifelse(is.na(p6138_i0_0), NA,
                            ifelse(p6138_i0_0 %in% c(1), 20, 
                                   ifelse(p6138_i0_0 %in% c(2), 13,
                                          ifelse(p6138_i0_0 %in% c(3, 4), 10, 
                                                 ifelse(p6138_i0_0 %in% c(5), 0, 
                                                       ifelse(p6138_i0_0 %in% c(6), 15, 7)))))))


# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p845')))

ukb_data <- ukb_data %>%
  mutate(education_age = ifelse(p845_i0 < 0, NA, p845_i0)) %>%
  mutate(education_attainment = ifelse(education_attainment == 0, education_age, education_attainment))



ukb_data %>% count(education_attainment)

table(is.na(ukb_data$education_attainment))

table(is.na(ukb_data$education))
      
### -------------------- Step 2.7 Build the Townsend deprivation index --------------------
# ############################################################################ #
# 22189: Townsend deprivation index at recruitment
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p22189')))
# 查看数据分布
ukb_data %>% select(p22189) %>% summary()

ukb_data <- ukb_data %>%
  mutate(twnsend = p22189)

ukb_data %>% select(twnsend) %>% summary()


### -------------------- Step 2.8 Build the factor household income --------------------
# ############################################################################ #
# 738:	Average total household income before tax
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p738')))

# 将-3和-1替换为NA
ukb_data <- ukb_data %>%
  mutate(p738_i0 = replace(p738_i0, p738_i0 %in% c(-1, -3), NA)) %>%
  mutate(household_income = p738_i0)


### -------------------- Step 2.9 Build the factor "smoking" --------------------

# ############################################################################ #
# 20116 Smoking status

# -3	Prefer not to answer
# 0	Never
# 1	Previous
# 2	Current
# ############################################################################ #
head(ukb_data %>% select(starts_with('p20116')))
ukb_data %>% count(p20116_i0)

ukb_data <- ukb_data %>%
  mutate(p20116_i0 = replace(p20116_i0, p20116_i0 %in% c(-1, -3), NA)) %>%
  mutate(smoking_status = ifelse(is.na(p20116_i0), NA,
                                 ifelse(p20116_i0 == 0, 'Never',
                                        ifelse(p20116_i0 == 1, 'Previous', 'Current'))))
ukb_data %>% count(smoking_status)



### -------------------- Step 2.10 Build the factor drink --------------------

# ############################################################################ #
# 20117 Alcohol drinker status

# -3	Prefer not to answer
# 0	Never
# 1	Previous
# 2	Current
# ############################################################################ #
head(ukb_data %>% select(starts_with('p20117')))
ukb_data %>% count(p20117_i0)

ukb_data <- ukb_data %>%
  mutate(p20117_i0 = replace(p20117_i0, p20117_i0 %in% c(-1, -3), NA)) %>%
  mutate(drink_status = ifelse(is.na(p20117_i0), NA,
                               ifelse(p20117_i0 == 0, 'Never',
                                      ifelse(p20117_i0 == 1, 'Previous', 'Current'))))

ukb_data %>% count(drink_status)


### -------------------- Step 2.11 Build the factor SBP --------------------
# ############################################################################ #
# 4080	Systolic blood pressure, automated reading
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p4080')))
# 查看数据情况
ukb_data %>% count(p4080_i0_a1)
ukb_data %>% select(p4080_i0_a1) %>% summary()

ukb_data <- ukb_data %>% 
  mutate(sbp = rowMeans(select(., p4080_i0_a0, p4080_i0_a1), na.rm = TRUE))

ukb_data %>% select(sbp) %>% summary()

### -------------------- Step 2.12 Build the factor DBP --------------------
# ############################################################################ #
# 4079	Diastolic blood pressure, automated reading
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p4079')))
# 查看数据情况
ukb_data %>% count(p4079_i0_a1)
ukb_data %>% select(p4079_i0_a1) %>% summary()

ukb_data <- ukb_data %>% 
  mutate(dbp = rowMeans(select(., p4079_i0_a0, p4079_i0_a1), na.rm = TRUE))

ukb_data %>% select(dbp) %>% summary()

### -------------------- Step 2.13 Build the factor PM 2.5 --------------------
# ############################################################################ #
# 24006 Particulate matter air pollution (pm2.5); 2010
# ############################################################################ #

# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p24006')))
# 查看数据情况
ukb_data %>% count(p24006)
ukb_data %>% select(p24006) %>% summary()

ukb_data <- ukb_data %>%
  mutate(pm2.5 = p24006)

### -------------------- Step 2.14 Build the factor WHR --------------------
# ############################################################################ #
# 48	Waist circumference	Body size measures  
# 49	Hip circumference	Body size measures
# ############################################################################ #
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p48')))
head(ukb_data %>% select(starts_with('p49')))

ukb_data <- ukb_data %>% 
  mutate(whr = p48_i0 / p49_i0)

### -------------------- Step 2.15 Build the bmi group --------------------
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p21001')))
ukb_data %>% select(p21001_i0) %>% summary()

# ############################################################################ #
# 21001: Body mass index (BMI) 
# Continuous, Kg/m2
# ############################################################################ #

# BMI categorization based on 21001 values
ukb_data <- ukb_data %>%
  mutate(bmi = p21001_i0) %>%
  mutate(bmi_group = case_when(
    p21001_i0 < 18.5 ~ 'Underweight (<18.5)',
    p21001_i0 < 25 ~ 'Normal weight (18.5 to <25)',
    p21001_i0 < 30 ~ 'Overweight (25 to <30)',
    p21001_i0 >= 30 ~ 'Obese (>=30)',
    TRUE ~ NA
  ))


### -------------------- Step 2.16 Physical Activity --------------------
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p22040')))

ukb_data %>% count(p22040_i0)

ukb_data %>% select(p22040_i0) %>% summary()

ukb_data <- ukb_data %>%
  mutate(
    physical_activity = p22040_i0,
    physical_activity_proup = ifelse(is.na(p22040_i0), NA,
                                    ifelse(p22040_i0 >= 3000, "High physical activity", "Low physical activity"))
    )

ukb_data %>% count(physical_activity_proup)

ukb_data %>% count(physical_activity_proup)

### -------------------- Step 2.17 Build the factor sedentary behavior --------------------
head(ukb_data %>% select(starts_with('p1070')))
ukb_data %>% count(p1070_i0)
head(ukb_data %>% select(starts_with('p1080')))
ukb_data %>% count(p1080_i0)

# -1和-3表示缺失值，需要进行数据清理
sedentary_variables <- c(
  "p1070_i0",
  "p1080_i0"
)

ukb_data <- ukb_data %>% 
  mutate(across(all_of(sedentary_variables), ~ na_if(.x, -1))) %>%
  mutate(across(all_of(sedentary_variables), ~ na_if(.x, -3))) %>%
  mutate(across(all_of(sedentary_variables), ~ replace(.x, .x == -10, 0))) %>%
  mutate(
    sedentary_score = if_else(
      rowSums(!is.na(across(all_of(sedentary_variables)))) == 0,
      NA_real_,
      rowSums(across(all_of(sedentary_variables)), na.rm = TRUE)
    ),
    sedentary_group = if_else(
      is.na(sedentary_score),
      NA,
      if_else(sedentary_score <= 4, 'Not sedentary', 'Sedentary')
    )
  )

ukb_data %>% count(sedentary_group)


### -------------------- Step 2.18 Build metabolic syndrome --------------------
#### -------------------- Step 2.18.1 Build the central obesity --------------------
# central obesity [waist circumference greater than 88 and 102 cm in women and men, respectively],
ukb_data <- ukb_data %>%
  mutate(central_obesity = ifelse(p48_i0 >= 88 & p31 == 0 | p48_i0 >= 102 & p31 == 1, 'yes', 'no'))

ukb_data %>% count(central_obesity)


#### -------------------- Step 2.18.2 triglycerides --------------------
head(ukb_data %>% select(starts_with('p30870')))

ukb_data <- ukb_data %>%
  mutate(
    triglycerides = case_when(
      is.na(p30870_i0) ~ NA,
      p30870_i0 >= 1.7 ~ 1,
      p30870_i0 < 1.7  ~ 0
    )
  )

ukb_data %>% count(triglycerides)

#### -------------------- Step 2.18.3 hdl_cholesterol --------------------
head(ukb_data %>% select(starts_with('p31')))
head(ukb_data %>% select(starts_with('p30760')))

ukb_data <- ukb_data %>%
  mutate(
    hdl_cholesterol = case_when(
      is.na(p30760_i0) ~ NA,
      p31 == 0 & p30760_i0 < 1.3 ~ 1,  # 女性低HDL
      p31 == 1 & p30760_i0 < 1.0 ~ 1,  # 男性低HDL
      TRUE ~ 0                             # 正常HDL
    )
  )

ukb_data %>% count(hdl_cholesterol)

### -------------------- Step 2.19 physical activity --------------------
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p22040')))

ukb_data %>% count(p22040_i0)

ukb_data %>% select(p22040_i0) %>% summary()

ukb_data <- ukb_data %>%
  mutate(
    physical_activity = p22040_i0
  )

### -------------------- Step 2.20 Build the factor career --------------------
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p826')))
ukb_data %>% select(p826_i0) %>% summary()
ukb_data %>% count(p826_i0)

head(ukb_data %>% select(starts_with('p6142')))
ukb_data %>% select(p6142_i0) %>% summary()
ukb_data %>% count(p6142_i0)

ukb_data %>% count(is.na(p6142_i0))

# ############################################################################ #
# 826 Job involves shift work
# 6142 Current employment status
# ############################################################################ #

# 查看取值，多个取值合并为一个字符串，因此需要拆分
ukb_data %>% count(p6142_i0)

# Step 1.1.2.1 列预处理
# 1. 使用gsub去除字符串中的方括号，然后用strsplit分割成向量
ukb_data$c6142_i0 <- lapply(ukb_data$p6142_i0, function(x) as.numeric(unlist(strsplit(gsub("\\[|\\]", "", x), ", "))))

# 2. 找到最大长度的列表
max_length <- max(sapply(ukb_data$c6142_i0, length))

# 3. 创建新的列
for (i in 0:(max_length - 1)) {
  ukb_data[[paste0("p6142_i0_", i)]] <- sapply(ukb_data$c6142_i0, function(x) if (length(x) > i) x[i + 1] else NA)
}

# 4. 删除中间生成的变量
ukb_data <- ukb_data %>%
  select(-c6142_i0)

# 5. 查看结果
ukb_data %>% count(p6142_i0_0)

# Step 1.1.2.2 变量衍生
# ############################################################################ #
# n_6142_0_0: Current employment status.
# 1  有薪酬的工作或自雇
# 2  退休
# 3  照顾家庭和/或子女
# 4  因病或残疾无法工作
# 5  失业
# 6  从事非薪酬或志愿性工作
# 7  全日制或非全日制学生
# -7 以上都不属于
# ############################################################################ #

# 数据处理, 过滤掉p6142_i0_0列中等于-3, -7或NaN的行
ukb_data <- ukb_data %>%
  mutate(career = ifelse(p6142_i0_0 %in% c(-3, -7) | is.na(p6142_i0_0), NA, 
                         ifelse(p6142_i0_0 %in% c(1, 6, 7), 'Employed', 'Retired/other')))

ukb_data %>% count(p6142_i0_0)
ukb_data %>% count(career)


### -------------------- Step 2.21 Self-reported health --------------------
#******************************************************
# 2178: Overall health rating
# 1	Excellent
# 2	Good
# 3	Fair
# 4	Poor
# -1	Do not know
# -3	Prefer not to answer
#******************************************************
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p2178')))
ukb_data %>%count(p2178_i0)


ukb_data <- ukb_data %>%
  mutate(health_status = ifelse(p2178_i0 %in% c(-1, -3) | is.na(p2178_i0), NA, 
                                ifelse(p2178_i0 == 1, 'Excellent', 
                                       ifelse(p2178_i0 == 2, 'Good', 
                                              ifelse(p2178_i0 == 3, 'Fair', 'Poor')))))

### -------------------- Step 2.22 Build the factor household income --------------------
# ############################################################################ #
# 738:	Average total household income before tax
# ############################################################################ #

# Average total household income was self-reported and categorized as low (<£51,999), middle (£52,000–£100,000), and high (>£100,00) 2. Since participants reporting “prefer not to answer” accounted for a large proportion of samples (9.43%), we created a separate ‘Unknown’ group for these individuals to maximize power.


# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p738')))
# 查看数量
ukb_data %>% count(p738_i0)

# 将-3和-1替换为NA
# ukb_data <- ukb_data %>%
#   mutate(p738_i0 = replace(p738_i0, p738_i0 %in% c(-1, -3), NA)) %>%
#   mutate(household_income = p738_i0)

ukb_data <- ukb_data %>%
  mutate(household_income = case_when(
    p738_i0 %in% c(1, 2, 3) ~ "Low",
    p738_i0 == 4 ~ "Middle",
    p738_i0 == 5 ~ "High",
    p738_i0 %in% c(-1, -3) ~ "Unknown",
    TRUE ~ NA
  ))

ukb_data %>% count(household_income)


### -------------------- Step 2.23 energy intake --------------------
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p26002')))

ukb_data %>% count(p22040_i0)

ukb_data %>% select(p22040_i0) %>% summary()

ukb_data <- ukb_data %>%
  mutate(
    energy_intake = if_else(
      rowSums(!is.na(across(starts_with("p26002")))) == 0,  # 全部 NA
      NA,                                             # 返回 NA
      rowMeans(across(starts_with("p26002")), na.rm = TRUE) # 否则取平均
    )
  )

### -------------------- Step 2.24 assessment_centre --------------------
# 查看数据结构，和调查的cycle
head(ukb_data %>% select(starts_with('p54')))

ukb_data %>% count(p54_i0)

ukb_data %>% select(p54_i0) %>% summary()

ukb_data <- ukb_data %>%
  mutate(
    assessment_centre = p54_i0
  )


## -------------------- Step 3 save covariates --------------------
colnames(ukb_data)

ukb_data_covariates <- ukb_data %>%
  select(eid, age, age_food, date_food_baseline, date_of_birth, sex, ethnicity, education, education_attainment, twnsend, career, health_status, smoking_status, drink_status, sbp, dbp, pm2.5, whr, bmi, bmi_group, physical_activity, physical_activity_proup, sedentary_group, household_income, energy_intake, central_obesity, triglycerides, hdl_cholesterol, triglycerides, assessment_centre)


save(ukb_data_covariates, file = './data/ukb_data_covariates.RData')










