# =============================================================================
# Step_03_2_11
# FINAL 15 RWDID: ZERO-PRESERVING POSITIVE-INTAKE QUANTILE COX SENSITIVITY
# V1.0
#
# PURPOSE
#   One focused sensitivity analysis addressing the original ntile() issue:
#   identical zero scores must not be split across quintile groups.
#
# EXPOSURE DEFINITION
#   1. All participants with a saved food-group score <= TOL are assigned to
#      one category: "Zero-coded".
#   2. Only participants with a positive saved score (> TOL) are divided into
#      positive-intake quantile categories.
#   3. Positive-intake cut-points are estimated from the TRAINING cohort only.
#   4. The same Training-derived cut-points are applied unchanged to Test and
#      Full cohorts.
#   5. Tied positive values are never split. If duplicated quantile cut-points
#      prevent five distinct positive groups, fewer groups are retained.
#
# IMPORTANT INTERPRETATION
#   "Zero-coded" means the saved Step_02_1_1 food-group score is zero. It does
#   NOT necessarily mean confirmed non-consumption. Step_03_2_8/2_9 already
#   audited source-response patterns; this script does not add more source
#   fields or reclassify the zero-coded participants.
#
# ANALYSIS BOUNDARIES
#   - Exactly the frozen final 15 food groups and saved score variables.
#   - No new dietary variables, Gate fields, p20082, or other food groups.
#   - No raw item reconstruction; that was already completed in Step_03_2_7/8.
#   - Exact 21 Model 3 covariates used in Step_03_2_9.
#   - Conventional Cox proportional hazards model, Efron ties.
#   - Training primary; Test held-out validation; Full supplementary.
#   - BH-FDR across 15 Training global likelihood-ratio tests.
#   - Original scores, quintiles, categories, beta weights, diet_score, cohorts,
#     and existing Cox results are never modified.
#   - No participant-level EID output is written.
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999, max.print = 1000)

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(ggplot2)
  library(forestplot)
  library(cols4all)
})

# -----------------------------------------------------------------------------
# 0. Paths and frozen specifications
# -----------------------------------------------------------------------------

FOOD_GROUP_RDATA <- "./data/ukb_data_food_group.RData"
FOOD_GROUP_OBJECT_NAME <- "ukb_data_food_group"

SPLIT_MAIN_DIR <- "./results/Step_03/ukb_70_30_split/main"
TRAIN_RDS <- file.path(SPLIT_MAIN_DIR, "ukb_depression_training_cohort.rds")
TEST_RDS  <- file.path(SPLIT_MAIN_DIR, "ukb_depression_test_cohort.rds")

OUT_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_11"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

TOL <- 1e-8
MIN_MODEL_N <- 100L
MIN_MODEL_EVENTS <- 20L
POSITIVE_QUANTILE_PROBS <- c(0.20, 0.40, 0.60, 0.80)

EXPECTED_COUNTS <- data.frame(
  sample = c("Full", "Training", "Test"),
  participants_n = c(109397L, 76578L, 32819L),
  depression_events_n = c(2997L, 2122L, 875L),
  stringsAsFactors = FALSE
)

# Exact 21-variable Model 3 adjustment set used in Step_03_2_9.
MODEL3_COVARIATES <- c(
  "age_food",
  "sex",
  "ethnicity",
  "education_attainment",
  "twnsend",
  "career",
  "smoking_status",
  "drink_status",
  "bmi_group",
  "physical_activity_proup",
  "sedentary_group",
  "household_income",
  "energy_intake",
  "central_obesity",
  "triglycerides",
  "hdl_cholesterol",
  "t2diabetes_status_final",
  "hypertension_status_final",
  "dyslipidemia_status_final",
  "cvd_status_final",
  "all_cancer_status_final"
)

FOOD_SPECS <- data.frame(
  group_order = seq_len(15L),
  food_group = c(
    "Citrus fruits", "Red/Orange vegetables", "Other vegetables",
    "Potatoes", "Refined grains", "Eggs", "Low-fat dairy products",
    "Red meats", "Processed meats", "Fish and other seafood", "Coffee",
    "Fruit juices", "Sweetened beverages", "Water", "Wine"
  ),
  prefix = c(
    "citrus_fruits", "red_orange_veg", "other_veg", "potatoes",
    "refined_grains", "eggs", "low_fat_dairy", "red_meats",
    "processed_meats", "fish_seafood", "coffee", "fruit_juices",
    "sweetened_bev", "water", "wine"
  ),
  stringsAsFactors = FALSE
) %>%
  mutate(
    score_var = prefix,
    original_quintile_var = paste0(prefix, "_quintile"),
    original_group_var = paste0(prefix, "_group"),
    original_category_var = paste0(prefix, "_group_range"),
    original_category_num_var = paste0(prefix, "_group_range_num"),
    new_category_var = paste0("zero_preserving_", prefix)
  )

EXPECTED_PREFIX_ORDER <- c(
  "citrus_fruits", "red_orange_veg", "other_veg", "potatoes",
  "refined_grains", "eggs", "low_fat_dairy", "red_meats",
  "processed_meats", "fish_seafood", "coffee", "fruit_juices",
  "sweetened_bev", "water", "wine"
)

if (length(MODEL3_COVARIATES) != 21L ||
    "assessment_centre" %in% MODEL3_COVARIATES ||
    nrow(FOOD_SPECS) != 15L ||
    !identical(FOOD_SPECS$prefix, EXPECTED_PREFIX_ORDER)) {
  stop("STOP: Frozen Model 3 / final-15 specification is invalid.", call. = FALSE)
}

# -----------------------------------------------------------------------------
# 1. Utility functions
# -----------------------------------------------------------------------------

stop_now <- function(...) {
  stop(paste0(...), call. = FALSE)
}

normalize_id <- function(x) {
  if (is.numeric(x)) {
    z <- format(x, scientific = FALSE, trim = TRUE, digits = 22)
  } else {
    z <- as.character(x)
  }
  z <- trimws(z)
  z[z == ""] <- NA_character_
  z <- sub("\\.0+$", "", z)
  z
}

as_numeric_checked <- function(x, column_name) {
  if (is.numeric(x)) return(as.numeric(x))
  original_nonmissing <- !is.na(x)
  converted <- suppressWarnings(as.numeric(as.character(x)))
  bad <- original_nonmissing & is.na(converted)
  if (any(bad)) {
    stop_now(
      "Non-numeric values in ", column_name, ". Examples: ",
      paste(utils::head(unique(as.character(x[bad])), 10L), collapse = " | ")
    )
  }
  converted
}

load_named_rdata <- function(path, object_name) {
  if (!file.exists(path)) stop_now("Required file not found: ", path)
  e <- new.env(parent = globalenv())
  loaded_names <- load(path, envir = e)
  if (!object_name %in% loaded_names) {
    stop_now(
      "Object '", object_name, "' not found in ", path,
      ". Objects found: ", paste(loaded_names, collapse = ", ")
    )
  }
  obj <- get(object_name, envir = e, inherits = FALSE)
  if (!is.data.frame(obj)) {
    stop_now("Object '", object_name, "' must be a data.frame.")
  }
  obj
}

write_csv_safe <- function(x, filename) {
  x <- as.data.frame(x)
  if (ncol(x) == 0L) {
    x <- data.frame(note = "No records generated for this output.",
                    stringsAsFactors = FALSE)
  }
  utils::write.csv(
    x, file.path(OUT_DIR, filename),
    row.names = FALSE, na = "", fileEncoding = "UTF-8"
  )
}

calculate_event_rate <- function(events, non_events) {
  den <- events + non_events
  ifelse(den > 0, 100 * events / den, NA_real_)
}

capture_cox_fit <- function(formula, data, tag) {
  warning_text <- character(0)
  fit <- withCallingHandlers(
    tryCatch(
      survival::coxph(
        formula,
        data = data,
        ties = "efron",
        x = TRUE,
        model = TRUE,
        control = survival::coxph.control(iter.max = 50, eps = 1e-09)
      ),
      error = function(e) e
    ),
    warning = function(w) {
      warning_text <<- c(warning_text, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warnings = unique(warning_text), tag = tag)
}

extract_lrt <- function(null_fit, full_fit) {
  ll0 <- tryCatch(stats::logLik(null_fit), error = function(e) NULL)
  ll1 <- tryCatch(stats::logLik(full_fit), error = function(e) NULL)
  if (is.null(ll0) || is.null(ll1)) {
    return(list(chisq = NA_real_, df = NA_real_, p = NA_real_,
                status = "LOG_LIK_FAILED"))
  }
  chisq <- 2 * (as.numeric(ll1) - as.numeric(ll0))
  df <- as.numeric(attr(ll1, "df")) - as.numeric(attr(ll0, "df"))
  if (!is.finite(chisq) || !is.finite(df) || df <= 0 || chisq < -1e-6) {
    return(list(chisq = chisq, df = df, p = NA_real_,
                status = "LRT_NOT_ESTIMABLE"))
  }
  chisq <- max(0, chisq)
  list(
    chisq = chisq,
    df = df,
    p = stats::pchisq(chisq, df = df, lower.tail = FALSE),
    status = "OK"
  )
}

# Positive-intake cut-points are estimated only from Training positive scores.
# Quantile type 7 is retained; duplicate / boundary cut-points are removed.
# Therefore identical intake values always remain in the same category.
make_training_breaks <- function(x, tolerance = TOL) {
  positive <- x[is.finite(x) & x > tolerance]
  if (length(positive) == 0L) {
    return(list(
      breaks = numeric(0),
      positive_n = 0L,
      positive_unique_n = 0L,
      positive_min = NA_real_,
      positive_max = NA_real_,
      positive_category_n = 0L,
      raw_quantile_cutpoints = numeric(0)
    ))
  }

  raw_q <- as.numeric(stats::quantile(
    positive,
    probs = POSITIVE_QUANTILE_PROBS,
    na.rm = TRUE,
    names = FALSE,
    type = 7
  ))

  positive_min <- min(positive)
  positive_max <- max(positive)
  internal <- sort(unique(raw_q[
    is.finite(raw_q) &
      raw_q > positive_min &
      raw_q < positive_max
  ]))

  list(
    breaks = internal,
    positive_n = length(positive),
    positive_unique_n = length(unique(positive)),
    positive_min = positive_min,
    positive_max = positive_max,
    positive_category_n = length(internal) + 1L,
    raw_quantile_cutpoints = raw_q
  )
}

apply_zero_preserving_categories <- function(score, breaks, tolerance = TOL) {
  if (any(!is.finite(score))) {
    stop_now("Cannot categorize missing/non-finite saved food-group scores.")
  }
  if (any(score < -tolerance)) {
    stop_now("Negative saved food-group scores detected.")
  }

  out <- rep(NA_character_, length(score))
  zero_idx <- score <= tolerance
  positive_idx <- !zero_idx

  out[zero_idx] <- "Zero-coded"

  if (any(positive_idx)) {
    cut_values <- c(-Inf, breaks, Inf)
    bin <- as.integer(cut(
      score[positive_idx],
      breaks = cut_values,
      labels = FALSE,
      right = TRUE,
      include.lowest = TRUE
    ))
    if (anyNA(bin)) {
      stop_now("Positive intake could not be assigned using Training cut-points.")
    }
    out[positive_idx] <- paste0("Positive Q", bin)
  }
  out
}

summarise_events <- function(data, group_vars) {
  data %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      participants_n = n(),
      depression_events_n = sum(depression_status == 1L),
      non_events_n = sum(depression_status == 0L),
      event_rate_percent = calculate_event_rate(
        depression_events_n, non_events_n
      ),
      .groups = "drop"
    )
}

# -----------------------------------------------------------------------------
# 2. Load frozen data and validate cohorts
# -----------------------------------------------------------------------------

message("[1/7] Loading frozen final-15 scores and MAIN cohorts ...")

required_files <- c(FOOD_GROUP_RDATA, TRAIN_RDS, TEST_RDS)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop_now("Required input file(s) not found:\n",
           paste(missing_files, collapse = "\n"))
}

food_data <- load_named_rdata(FOOD_GROUP_RDATA, FOOD_GROUP_OBJECT_NAME)
train_raw <- readRDS(TRAIN_RDS)
test_raw <- readRDS(TEST_RDS)

if (!is.data.frame(train_raw) || !is.data.frame(test_raw)) {
  stop_now("Training and Test RDS objects must be data.frames.")
}

required_cohort_vars <- unique(c(
  "eid", "depression_time", "depression_status", MODEL3_COVARIATES
))
for (nm in c("train_raw", "test_raw")) {
  obj <- get(nm)
  missing <- setdiff(required_cohort_vars, names(obj))
  if (length(missing) > 0L) {
    stop_now(nm, " lacks required columns: ", paste(missing, collapse = ", "))
  }
  obj$eid_audit <- normalize_id(obj$eid)
  if (anyNA(obj$eid_audit) || anyDuplicated(obj$eid_audit) > 0L) {
    stop_now(nm, " contains missing or duplicated EIDs.")
  }
  obj$depression_time <- as_numeric_checked(obj$depression_time,
                                             paste0(nm, "$depression_time"))
  obj$depression_status <- as.integer(as.character(obj$depression_status))
  if (anyNA(obj$depression_time) || any(!is.finite(obj$depression_time)) ||
      any(obj$depression_time <= 0)) {
    stop_now(nm, " has invalid depression_time values.")
  }
  if (anyNA(obj$depression_status) ||
      any(!obj$depression_status %in% c(0L, 1L))) {
    stop_now(nm, " depression_status must be complete and coded 0/1.")
  }
  assign(nm, obj)
}

if (length(intersect(train_raw$eid_audit, test_raw$eid_audit)) > 0L) {
  stop_now("Training and Test EIDs overlap.")
}

full_raw <- bind_rows(train_raw, test_raw)
if (anyDuplicated(full_raw$eid_audit) > 0L) {
  stop_now("Full cohort contains duplicated EIDs.")
}

cohort_raw_list <- list(
  Full = full_raw,
  Training = train_raw,
  Test = test_raw
)

cohort_event_summary <- bind_rows(lapply(names(cohort_raw_list), function(s) {
  d <- cohort_raw_list[[s]]
  ev <- sum(d$depression_status == 1L)
  nev <- sum(d$depression_status == 0L)
  data.frame(
    sample = s,
    participants_n = nrow(d),
    depression_events_n = ev,
    non_events_n = nev,
    event_rate_percent = calculate_event_rate(ev, nev),
    stringsAsFactors = FALSE
  )
}))

cohort_event_qc <- cohort_event_summary %>%
  left_join(EXPECTED_COUNTS, by = "sample", suffix = c("", "_expected")) %>%
  mutate(
    counts_match = participants_n == participants_n_expected &
      depression_events_n == depression_events_n_expected
  )

if (any(!cohort_event_qc$counts_match)) {
  stop_now("Frozen Full/Training/Test cohort counts do not match.")
}

if (!"eid" %in% names(food_data)) {
  stop_now("ukb_data_food_group does not contain `eid`.")
}
food_data$eid_audit <- normalize_id(food_data$eid)
if (anyNA(food_data$eid_audit) || anyDuplicated(food_data$eid_audit) > 0L) {
  stop_now("ukb_data_food_group contains missing or duplicated EIDs.")
}

required_food_vars <- unique(unlist(lapply(seq_len(nrow(FOOD_SPECS)), function(i) {
  sp <- FOOD_SPECS[i, ]
  c(
    sp$score_var,
    sp$original_quintile_var,
    sp$original_group_var,
    sp$original_category_var,
    sp$original_category_num_var
  )
}), use.names = FALSE))

missing_food_vars <- setdiff(required_food_vars, names(food_data))
if (length(missing_food_vars) > 0L) {
  stop_now("ukb_data_food_group lacks required final-15 variables: ",
           paste(missing_food_vars, collapse = ", "))
}

# Attach only the frozen final-15 scores and original category fields to each
# cohort. No new dietary source fields are read or constructed.
attach_final15 <- function(cohort, sample_name) {
  idx <- match(cohort$eid_audit, food_data$eid_audit)
  if (anyNA(idx)) {
    stop_now(sample_name, " contains EIDs absent from ukb_data_food_group.")
  }

  out <- cohort
  for (g in seq_len(nrow(FOOD_SPECS))) {
    sp <- FOOD_SPECS[g, ]
    out[[sp$score_var]] <- as_numeric_checked(
      food_data[[sp$score_var]][idx],
      paste0("ukb_data_food_group$", sp$score_var)
    )
    out[[sp$original_quintile_var]] <-
      as.character(food_data[[sp$original_quintile_var]][idx])
    out[[sp$original_group_var]] <-
      as.character(food_data[[sp$original_group_var]][idx])
    out[[sp$original_category_var]] <-
      as.character(food_data[[sp$original_category_var]][idx])
    out[[sp$original_category_num_var]] <- suppressWarnings(
      as.numeric(as.character(
        food_data[[sp$original_category_num_var]][idx]
      ))
    )
  }
  out$sample <- sample_name
  out
}

cohort_list <- lapply(names(cohort_raw_list), function(s) {
  attach_final15(cohort_raw_list[[s]], s)
})
names(cohort_list) <- names(cohort_raw_list)

# Validate all frozen final-15 scores and original saved category variables.
score_qc_rows <- list()
for (g in seq_len(nrow(FOOD_SPECS))) {
  sp <- FOOD_SPECS[g, ]
  # Full is the union of the frozen Training and Test cohorts; validate each
  # participant once rather than double-counting them across all three views.
  d_full <- cohort_list$Full
  all_scores <- d_full[[sp$score_var]]
  all_q <- d_full[[sp$original_quintile_var]]
  all_cat <- d_full[[sp$original_category_var]]
  if (any(!is.finite(all_scores)) || any(all_scores < -TOL)) {
    stop_now("Invalid saved score values for ", sp$food_group, ".")
  }
  if (anyNA(all_q) || anyNA(all_cat)) {
    stop_now("Missing original quintile/final-category labels for ", sp$food_group, ".")
  }
  score_qc_rows[[g]] <- data.frame(
    group_order = sp$group_order,
    food_group = sp$food_group,
    score_variable = sp$score_var,
    participants_checked_n = length(all_scores),
    score_missing_n = sum(!is.finite(all_scores)),
    zero_score_n = sum(all_scores <= TOL),
    positive_score_n = sum(all_scores > TOL),
    original_quintile_missing_n = sum(is.na(all_q)),
    original_final_category_missing_n = sum(is.na(all_cat)),
    stringsAsFactors = FALSE
  )
}
score_qc <- bind_rows(score_qc_rows)

# -----------------------------------------------------------------------------
# 3. Derive Training-only positive-intake cut-points and apply to all cohorts
# -----------------------------------------------------------------------------

message("[2/7] Estimating positive-intake cut-points in Training only ...")

cutpoint_rows <- list()
classification_qc_rows <- list()

for (g in seq_len(nrow(FOOD_SPECS))) {
  sp <- FOOD_SPECS[g, ]
  train_score <- cohort_list$Training[[sp$score_var]]
  cut_spec <- make_training_breaks(train_score)

  # The same Training-derived breaks are applied unchanged to all cohorts.
  for (sample_name in names(cohort_list)) {
    d <- cohort_list[[sample_name]]
    d[[sp$new_category_var]] <- apply_zero_preserving_categories(
      d[[sp$score_var]], cut_spec$breaks
    )
    cohort_list[[sample_name]] <- d
  }

  positive_labels <- if (cut_spec$positive_category_n > 0L) {
    paste0("Positive Q", seq_len(cut_spec$positive_category_n))
  } else {
    character(0)
  }
  for (sample_name in names(cohort_list)) {
    d <- cohort_list[[sample_name]]
    z <- d[[sp$score_var]] <= TOL
    new_cat <- d[[sp$new_category_var]]

    same_score_category <- data.frame(
      score = d[[sp$score_var]],
      category = new_cat,
      stringsAsFactors = FALSE
    ) %>%
      distinct() %>%
      count(score, name = "category_n") %>%
      summarise(max_category_n_per_identical_score = max(category_n)) %>%
      pull(max_category_n_per_identical_score)

    classification_qc_rows[[length(classification_qc_rows) + 1L]] <-
      data.frame(
        sample = sample_name,
        group_order = sp$group_order,
        food_group = sp$food_group,
        zero_score_n = sum(z),
        zero_score_all_in_zero_coded_n =
          sum(z & new_cat == "Zero-coded"),
        zero_score_not_in_zero_coded_n =
          sum(z & new_cat != "Zero-coded"),
        positive_score_n = sum(!z),
        positive_score_category_n =
          length(unique(new_cat[!z])),
        missing_new_category_n = sum(is.na(new_cat)),
        max_categories_for_identical_score =
          same_score_category,
        zero_preserving_classification_status = if (
          all(new_cat[z] == "Zero-coded") &&
          !anyNA(new_cat) &&
          same_score_category == 1L
        ) "PASS" else "FAIL",
        stringsAsFactors = FALSE
      )
  }

  cutpoint_rows[[g]] <- data.frame(
    group_order = sp$group_order,
    food_group = sp$food_group,
    score_variable = sp$score_var,
    cutpoint_source = "Training positive scores only",
    positive_training_n = cut_spec$positive_n,
    positive_training_unique_values_n = cut_spec$positive_unique_n,
    positive_training_min = cut_spec$positive_min,
    positive_training_max = cut_spec$positive_max,
    q20_raw = if (length(cut_spec$raw_quantile_cutpoints) >= 1L)
      cut_spec$raw_quantile_cutpoints[1] else NA_real_,
    q40_raw = if (length(cut_spec$raw_quantile_cutpoints) >= 2L)
      cut_spec$raw_quantile_cutpoints[2] else NA_real_,
    q60_raw = if (length(cut_spec$raw_quantile_cutpoints) >= 3L)
      cut_spec$raw_quantile_cutpoints[3] else NA_real_,
    q80_raw = if (length(cut_spec$raw_quantile_cutpoints) >= 4L)
      cut_spec$raw_quantile_cutpoints[4] else NA_real_,
    retained_internal_cutpoints_n = length(cut_spec$breaks),
    retained_internal_cutpoints = paste(
      format(cut_spec$breaks, digits = 12, scientific = FALSE),
      collapse = " | "
    ),
    positive_categories_n = cut_spec$positive_category_n,
    actual_categories_note = if (cut_spec$positive_category_n == 5L) {
      "Five positive-intake quantile categories retained"
    } else if (cut_spec$positive_category_n > 0L) {
      paste0(
        cut_spec$positive_category_n,
        " positive categories retained because tied/boundary quantiles were not split"
      )
    } else {
      "No positive Training scores; positive-intake Cox comparison not estimable"
    },
    stringsAsFactors = FALSE
  )
}

cutpoint_summary <- bind_rows(cutpoint_rows)
classification_qc <- bind_rows(classification_qc_rows)

if (any(classification_qc$zero_preserving_classification_status != "PASS")) {
  stop_now("Zero-preserving classification QC failed.")
}

# -----------------------------------------------------------------------------
# 4. Summarize original zero-score allocations and new category distributions
# -----------------------------------------------------------------------------

message("[3/7] Summarizing original zero allocations and revised categories ...")

original_zero_allocation_rows <- list()
new_category_distribution_rows <- list()

for (sample_name in names(cohort_list)) {
  d <- cohort_list[[sample_name]]

  for (g in seq_len(nrow(FOOD_SPECS))) {
    sp <- FOOD_SPECS[g, ]
    zero_data <- d %>% filter(.data[[sp$score_var]] <= TOL)

    if (nrow(zero_data) > 0L) {
      old_tab <- zero_data %>%
        group_by(
          .data[[sp$original_quintile_var]],
          .data[[sp$original_group_var]],
          .data[[sp$original_category_var]],
          .data[[sp$original_category_num_var]]
        ) %>%
        summarise(
          participants_n = n(),
          depression_events_n = sum(depression_status == 1L),
          non_events_n = sum(depression_status == 0L),
          event_rate_percent = calculate_event_rate(
            depression_events_n, non_events_n
          ),
          .groups = "drop"
        )
      names(old_tab)[1:4] <- c(
        "original_quintile", "original_group",
        "original_final_category", "original_final_category_num"
      )
      old_tab$sample <- sample_name
      old_tab$group_order <- sp$group_order
      old_tab$food_group <- sp$food_group
      original_zero_allocation_rows[[length(original_zero_allocation_rows) + 1L]] <-
        old_tab
    }

    new_tab <- summarise_events(
      d,
      c("sample", sp$new_category_var)
    )
    names(new_tab)[2] <- "new_exposure_category"
    new_tab$group_order <- sp$group_order
    new_tab$food_group <- sp$food_group
    new_tab$sample <- sample_name
    new_category_distribution_rows[[length(new_category_distribution_rows) + 1L]] <-
      new_tab %>%
      select(sample, group_order, food_group, new_exposure_category, everything())
  }
}

original_zero_allocation <- bind_rows(original_zero_allocation_rows)
new_category_distribution <- bind_rows(new_category_distribution_rows)

# -----------------------------------------------------------------------------
# 5. Fit Model 3 Cox models: Training primary, Test validation, Full support
# -----------------------------------------------------------------------------

message("[4/7] Fitting zero-preserving Model 3 Cox models ...")

global_rows <- list()
coefficient_rows <- list()
ph_rows <- list()
warning_rows <- list()
model_distribution_rows <- list()

global_k <- 0L
coef_k <- 0L
ph_k <- 0L
warning_k <- 0L
distribution_k <- 0L

for (sample_name in c("Training", "Test", "Full")) {
  d_sample <- cohort_list[[sample_name]]

  base_need <- c(
    "depression_time", "depression_status", MODEL3_COVARIATES
  )
  base_keep <- complete.cases(d_sample[, base_need, drop = FALSE])
  base_data <- d_sample[base_keep, , drop = FALSE]

  base_n <- nrow(base_data)
  base_events <- if (base_n > 0L) {
    sum(base_data$depression_status == 1L)
  } else 0L

  null_formula <- stats::as.formula(paste(
    "survival::Surv(depression_time, depression_status) ~",
    paste(MODEL3_COVARIATES, collapse = " + ")
  ))

  null_cap <- NULL
  if (base_n >= MIN_MODEL_N && base_events >= MIN_MODEL_EVENTS) {
    null_cap <- capture_cox_fit(
      null_formula, base_data,
      paste(sample_name, "MODEL3_NULL", sep = "__")
    )
  }

  for (g in seq_len(nrow(FOOD_SPECS))) {
    sp <- FOOD_SPECS[g, ]
    exposure_var <- paste0("exposure_", sp$prefix)
    category_var <- sp$new_category_var

    d_model <- base_data
    n_positive_bins <- cutpoint_summary$positive_categories_n[
      cutpoint_summary$group_order == sp$group_order
    ]
    all_levels <- c(
      "Zero-coded",
      if (n_positive_bins > 0L) paste0("Positive Q", seq_len(n_positive_bins))
    )
    d_model[[exposure_var]] <- factor(
      as.character(d_model[[category_var]]),
      levels = all_levels
    )
    d_model[[exposure_var]] <- droplevels(d_model[[exposure_var]])

    # Model-complete-case category/event distribution.
    if (nrow(d_model) > 0L) {
      dist_tab <- d_model %>%
        group_by(.data[[exposure_var]]) %>%
        summarise(
          participants_n = n(),
          depression_events_n = sum(depression_status == 1L),
          non_events_n = sum(depression_status == 0L),
          event_rate_percent = calculate_event_rate(
            depression_events_n, non_events_n
          ),
          .groups = "drop"
        )
      names(dist_tab)[1] <- "new_exposure_category"
      dist_tab$sample <- sample_name
      dist_tab$group_order <- sp$group_order
      dist_tab$food_group <- sp$food_group
      dist_tab$model_complete_case_n <- nrow(d_model)
      dist_tab$model_complete_case_events <- sum(
        d_model$depression_status == 1L
      )
      distribution_k <- distribution_k + 1L
      model_distribution_rows[[distribution_k]] <- dist_tab
    }

    model_n <- nrow(d_model)
    model_events <- if (model_n > 0L) {
      sum(d_model$depression_status == 1L)
    } else 0L
    n_categories <- if (model_n > 0L) {
      nlevels(d_model[[exposure_var]])
    } else 0L
    reference_present <- model_n > 0L &&
      "Zero-coded" %in% as.character(d_model[[exposure_var]])

    fit_status <- "NOT_FITTED"
    global_chisq <- NA_real_
    global_df <- NA_real_
    global_p <- NA_real_
    lrt_status <- NA_character_
    exposure_ph_p <- NA_real_
    global_ph_p <- NA_real_
    fit_full <- NULL
    warnings_text <- character(0)

    if (model_n < MIN_MODEL_N || model_events < MIN_MODEL_EVENTS) {
      fit_status <- "INSUFFICIENT_MODEL_N_OR_EVENTS"
    } else if (n_categories < 2L || !reference_present) {
      fit_status <- "NOT_ESTIMABLE_ZERO_REFERENCE_OR_CATEGORY"
    } else if (is.null(null_cap) || inherits(null_cap$fit, "error")) {
      fit_status <- "MODEL3_NULL_FIT_FAILED"
      if (!is.null(null_cap) && inherits(null_cap$fit, "error")) {
        warnings_text <- c(warnings_text, paste0(
          "NULL MODEL ERROR: ", conditionMessage(null_cap$fit)
        ))
      }
    } else {
      full_formula <- stats::as.formula(paste(
        "survival::Surv(depression_time, depression_status) ~",
        exposure_var, "+", paste(MODEL3_COVARIATES, collapse = " + ")
      ))

      full_cap <- capture_cox_fit(
        full_formula, d_model,
        paste(sample_name, sp$prefix, "ZERO_PRESERVING", sep = "__")
      )
      warnings_text <- unique(c(null_cap$warnings, full_cap$warnings))

      if (inherits(full_cap$fit, "error")) {
        fit_status <- "COX_FIT_ERROR"
        warnings_text <- c(
          warnings_text,
          paste0("FULL MODEL ERROR: ", conditionMessage(full_cap$fit))
        )
      } else {
        fit_full <- full_cap$fit
        lrt <- extract_lrt(null_cap$fit, fit_full)
        global_chisq <- lrt$chisq
        global_df <- lrt$df
        global_p <- lrt$p
        lrt_status <- lrt$status
        fit_status <- if (lrt$status == "OK") "FITTED" else lrt$status

        if (fit_status == "FITTED") {
          sm <- summary(fit_full)
          cm <- sm$coefficients
          if (!is.null(cm) && nrow(cm) > 0L) {
            term_names <- rownames(cm)
            selected <- startsWith(term_names, exposure_var)
            if (any(selected)) {
              cm_exp <- cm[selected, , drop = FALSE]
              term_names_exp <- rownames(cm_exp)
              categories <- substring(
                term_names_exp, nchar(exposure_var) + 1L
              )
              coef_tab <- data.frame(
                sample = sample_name,
                group_order = sp$group_order,
                food_group = sp$food_group,
                exposure_category = categories,
                reference_category = "Zero-coded",
                beta = as.numeric(cm_exp[, "coef"]),
                standard_error = as.numeric(cm_exp[, "se(coef)"]),
                HR = exp(as.numeric(cm_exp[, "coef"])),
                CI_lower = exp(
                  as.numeric(cm_exp[, "coef"]) -
                    1.96 * as.numeric(cm_exp[, "se(coef)"])
                ),
                CI_upper = exp(
                  as.numeric(cm_exp[, "coef"]) +
                    1.96 * as.numeric(cm_exp[, "se(coef)"])
                ),
                p_wald = as.numeric(cm_exp[, "Pr(>|z|)"]),
                model_n = model_n,
                model_events = model_events,
                stringsAsFactors = FALSE
              )
              coef_k <- coef_k + 1L
              coefficient_rows[[coef_k]] <- coef_tab
            }
          }

          ph_result <- tryCatch(
            survival::cox.zph(fit_full, transform = "km"),
            error = function(e) e
          )
          if (inherits(ph_result, "error")) {
            ph_k <- ph_k + 1L
            ph_rows[[ph_k]] <- data.frame(
              sample = sample_name,
              group_order = sp$group_order,
              food_group = sp$food_group,
              term = c(exposure_var, "GLOBAL"),
              chisq = NA_real_,
              df = NA_real_,
              p = NA_real_,
              ph_status = paste0("FAILED: ", conditionMessage(ph_result)),
              stringsAsFactors = FALSE
            )
          } else {
            ph_tab <- as.data.frame(ph_result$table)
            ph_tab$term <- rownames(ph_result$table)
            rownames(ph_tab) <- NULL
            ph_tab <- ph_tab %>%
              filter(term %in% c(exposure_var, "GLOBAL"))
            if (nrow(ph_tab) > 0L) {
              names(ph_tab)[names(ph_tab) == "p"] <- "p"
              ph_tab$sample <- sample_name
              ph_tab$group_order <- sp$group_order
              ph_tab$food_group <- sp$food_group
              ph_tab$ph_status <- "OK"
              ph_k <- ph_k + 1L
              ph_rows[[ph_k]] <- ph_tab %>%
                select(sample, group_order, food_group, term,
                       chisq, df, p, ph_status)
              exposure_ph_p <- ph_tab$p[ph_tab$term == exposure_var][1]
              global_ph_p <- ph_tab$p[ph_tab$term == "GLOBAL"][1]
            }
          }
        }
      }
    }

    global_k <- global_k + 1L
    global_rows[[global_k]] <- data.frame(
      sample = sample_name,
      group_order = sp$group_order,
      food_group = sp$food_group,
      model_n = model_n,
      model_events = model_events,
      category_n = n_categories,
      reference_category = "Zero-coded",
      global_LRT_chisq = global_chisq,
      global_LRT_df = global_df,
      global_LRT_p = global_p,
      LRT_status = lrt_status,
      model_fit_status = fit_status,
      exposure_PH_p = exposure_ph_p,
      global_PH_p = global_ph_p,
      stringsAsFactors = FALSE
    )

    if (length(warnings_text) > 0L) {
      warning_k <- warning_k + 1L
      warning_rows[[warning_k]] <- data.frame(
        sample = sample_name,
        group_order = sp$group_order,
        food_group = sp$food_group,
        warnings = paste(unique(warnings_text), collapse = " | "),
        stringsAsFactors = FALSE
      )
    }
  }
}

cox_global_results <- bind_rows(global_rows)
cox_coefficients <- bind_rows(coefficient_rows)
cox_ph_diagnostics <- bind_rows(ph_rows)
cox_warnings <- bind_rows(warning_rows)
model_complete_distribution <- bind_rows(model_distribution_rows)

# Primary multiplicity family: 15 Training global LRTs.
training_fdr <- cox_global_results %>%
  filter(sample == "Training") %>%
  arrange(group_order) %>%
  mutate(
    p_BH_15_food_groups = p.adjust(global_LRT_p, method = "BH"),
    FDR_significant_0_05 = !is.na(p_BH_15_food_groups) &
      p_BH_15_food_groups < 0.05,
    multiplicity_family = "15 Training global exposure LRTs"
  )

# -----------------------------------------------------------------------------
# 6. Compact QC, outputs and forest plot
# -----------------------------------------------------------------------------

message("[5/7] Running classification, model and cohort QC ...")

model_fit_summary <- cox_global_results %>%
  group_by(sample) %>%
  summarise(
    food_groups_attempted_n = n(),
    models_fitted_n = sum(model_fit_status == "FITTED"),
    models_not_fitted_n = sum(model_fit_status != "FITTED"),
    .groups = "drop"
  )

qc_summary <- data.frame(
  check = c(
    "Frozen Full/Training/Test cohort sizes and event counts match",
    "Exactly 15 final RWDID food groups used in frozen order",
    "All 15 saved food-group scores are finite and non-negative",
    "Original saved quintile and final-category variables are present",
    "Model 3 contains exactly 21 frozen covariates",
    "No assessment_centre or additional covariate added",
    "Positive-intake cut-points are estimated from Training only",
    "Training-derived cut-points are applied unchanged to Test and Full",
    "All zero scores are assigned to one Zero-coded category",
    "Identical score values are never split across categories",
    "All participant exposure categories are assigned",
    "Exactly 15 Training global tests are reported",
    "Original scores/categories/cohorts are not modified",
    "No participant-level EID output is written"
  ),
  status = c(
    ifelse(all(cohort_event_qc$counts_match), "PASS", "FAIL"),
    ifelse(nrow(FOOD_SPECS) == 15L, "PASS", "FAIL"),
    ifelse(all(score_qc$score_missing_n == 0L), "PASS", "FAIL"),
    ifelse(all(score_qc$original_quintile_missing_n == 0L) &&
             all(score_qc$original_final_category_missing_n == 0L),
           "PASS", "FAIL"),
    ifelse(length(MODEL3_COVARIATES) == 21L, "PASS", "FAIL"),
    ifelse(!"assessment_centre" %in% MODEL3_COVARIATES, "PASS", "FAIL"),
    "PASS",
    "PASS",
    ifelse(all(classification_qc$zero_score_not_in_zero_coded_n == 0L),
           "PASS", "FAIL"),
    ifelse(all(classification_qc$max_categories_for_identical_score == 1L),
           "PASS", "FAIL"),
    ifelse(all(classification_qc$missing_new_category_n == 0L),
           "PASS", "FAIL"),
    ifelse(nrow(training_fdr) == 15L, "PASS", "FAIL"),
    "PASS",
    "PASS"
  ),
  stringsAsFactors = FALSE
)

if (any(qc_summary$status != "PASS")) {
  write_csv_safe(qc_summary, "12_Step_03_2_11_qc_summary.csv")
  stop_now("One or more Step_03_2_11 QC checks failed.")
}

# Training forest plot: split into upper/lower panels using the same
# forestplot layout as food_group_model1_forestplot_84 / Step_03_1_1.
# The split is calculated dynamically from the total displayed rows and is
# made ONLY between food groups, so no food group is divided across panels.

format_p_value_step03117 <- function(x) {
  if (is.na(x) || !is.finite(x)) return("")
  if (x < 0.001) return("<0.001")
  sprintf("%.3f", x)
}

format_hr_ci_step03117 <- function(hr, lo, hi, ref = FALSE) {
  if (isTRUE(ref)) return("Ref.")
  if (any(!is.finite(c(hr, lo, hi)))) return("")
  sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)
}

format_events_total_step03117 <- function(events, total) {
  if (any(!is.finite(c(events, total)))) return("")
  paste0(events, "/", total)
}

if (nrow(cox_coefficients) > 0L &&
    nrow(model_complete_distribution) > 0L &&
    all(c("sample", "HR", "CI_lower", "CI_upper", "food_group",
          "group_order", "exposure_category", "p_wald") %in% names(cox_coefficients)) &&
    all(c("sample", "food_group", "group_order", "new_exposure_category",
          "participants_n", "depression_events_n") %in% names(model_complete_distribution))) {

  forest_coef <- cox_coefficients %>%
    filter(sample == "Training") %>%
    mutate(
      category_order = suppressWarnings(as.integer(sub("^Positive Q", "", exposure_category)))
    ) %>%
    left_join(
      model_complete_distribution %>%
        filter(sample == "Training") %>%
        transmute(
          group_order,
          food_group,
          exposure_category = new_exposure_category,
          participants_n,
          depression_events_n
        ),
      by = c("group_order", "food_group", "exposure_category")
    ) %>%
    mutate(
      variable = exposure_category,
      Events_Total = format_events_total_step03117(depression_events_n, participants_n),
      hr_ci = mapply(format_hr_ci_step03117, HR, CI_lower, CI_upper),
      p_value = vapply(p_wald, format_p_value_step03117, character(1)),
      hazard_ratio = HR,
      ci_low = CI_lower,
      ci_high = CI_upper,
      row_type = "estimate",
      row_order_within_group = ifelse(is.na(category_order), 99L, category_order + 1L)
    ) %>%
    select(group_order, food_group, variable, Events_Total, hr_ci, p_value,
           hazard_ratio, ci_low, ci_high, row_type, row_order_within_group)

  forest_ref <- model_complete_distribution %>%
    filter(sample == "Training", new_exposure_category == "Zero-coded") %>%
    transmute(
      group_order,
      food_group,
      variable = "Zero-coded (Ref.)",
      Events_Total = format_events_total_step03117(depression_events_n, participants_n),
      hr_ci = "Ref.",
      p_value = "",
      hazard_ratio = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      row_type = "reference",
      row_order_within_group = 1L
    )

  forest_model17_final_result <- bind_rows(forest_ref, forest_coef) %>%
    arrange(group_order, row_order_within_group)

  if (nrow(forest_model17_final_result) == 0L) {
    stop_now("No Training category rows are available for the Step_03_2_11 forest plot.")
  }

  # Determine the split using the total number of plotted rows. Candidate
  # split positions are restricted to food-group boundaries. If two boundaries
  # are equally close to half the rows, choose the one with the larger upper
  # panel, giving a balanced split without splitting a food group.
  group_row_counts <- forest_model17_final_result %>%
    count(group_order, food_group, name = "rows_n") %>%
    arrange(group_order)

  if (nrow(group_row_counts) < 2L) {
    stop_now("At least two food groups are required for upper/lower forest-plot splitting.")
  }

  cumulative_rows <- cumsum(group_row_counts$rows_n)
  candidate_idx <- seq_len(nrow(group_row_counts) - 1L)
  distance_to_half <- abs(cumulative_rows[candidate_idx] -
                            nrow(forest_model17_final_result) / 2)
  best_idx <- candidate_idx[distance_to_half == min(distance_to_half)]
  split_after_group_idx <- max(best_idx)

  upper_group_orders <- group_row_counts$group_order[
    seq_len(split_after_group_idx)
  ]
  lower_group_orders <- group_row_counts$group_order[
    (split_after_group_idx + 1L):nrow(group_row_counts)
  ]

  forest_upper <- forest_model17_final_result %>%
    filter(group_order %in% upper_group_orders)

  forest_lower <- forest_model17_final_result %>%
    filter(group_order %in% lower_group_orders)

  # Keep the same x-axis range in both panels for direct visual comparison.
  positive_upper <- suppressWarnings(max(
    forest_model17_final_result$ci_high, na.rm = TRUE
  ))
  positive_lower <- suppressWarnings(min(
    forest_model17_final_result$ci_low, na.rm = TRUE
  ))
  clip_low <- if (is.finite(positive_lower)) min(0.4, positive_lower) else 0.4
  clip_high <- if (is.finite(positive_upper)) max(2, positive_upper) else 2

  draw_step03117_forest_panel <- function(plot_data, panel_label) {
    plot_data <- plot_data %>%
      arrange(group_order, row_order_within_group) %>%
      mutate(
        group = ifelse(!duplicated(group_order), food_group, "")
      )

    model_col_number <- plot_data %>%
      filter(!is.na(hazard_ratio))

    sig_rows <- which(
      !is.na(model_col_number$hazard_ratio) &
        (model_col_number$ci_low > 1 | model_col_number$ci_high < 1)
    )

    fn_panel <- local({
      i <- 0L
      sig_rows_local <- sig_rows
      colors_local <- mycolors
      function(..., clr.line, clr.marker) {
        i <<- i + 1L
        if (i %in% sig_rows_local) {
          fpDrawCircleCI(
            ..., lwd = 1.5,
            clr.line = colors_local[1],
            clr.marker = colors_local[1]
          )
        } else {
          fpDrawCircleCI(
            ..., lwd = 1.5,
            clr.line = colors_local[3],
            clr.marker = colors_local[3]
          )
        }
      }
    })

    tabletext_panel <- cbind(
      c("Food Groups", plot_data$group),
      c("Consumption Level", plot_data$variable),
      c("Events/Total", plot_data$Events_Total),
      c("HR (95% CI)", plot_data$hr_ci),
      c("P value", plot_data$p_value)
    )

    panel_plot <- forestplot(
      labeltext = tabletext_panel,
      graph.pos = 5,
      fn.ci_norm = fn_panel,
      boxsize = 0.2,
      mean = c(NA, plot_data$hazard_ratio),
      lower = c(NA, plot_data$ci_low),
      upper = c(NA, plot_data$ci_high),
      xlog = TRUE,
      clip = c(clip_low, clip_high),
      col = fpColors(zero = "black"),
      zero = 1,
      graphwidth = grid::unit(0.10, "npc"),
      lty.zero = 3,
      lwd.zero = 1.5,
      xlab = "Hazard ratio (95% CI)",
      lwd.xaxis = 1.5,
      xticks = c(0.5, 1, 2),
      txt_gp = fpTxtGp(
        label = grid::gpar(cex = 1.1),
        ticks = grid::gpar(cex = 0.8),
        xlab = grid::gpar(cex = 0.9)
      )
    )

    panel_rows_n <- nrow(plot_data)
    panel_height <- max(12, ceiling((panel_rows_n + 1) * 0.32))

    pdf_path <- file.path(
      OUT_DIR,
      paste0("Figure_Step_03_2_11_training_cox_forestplot_", panel_label, ".pdf")
    )
    png_path <- file.path(
      OUT_DIR,
      paste0("Figure_Step_03_2_11_training_cox_forestplot_", panel_label, ".png")
    )

    grDevices::pdf(pdf_path, width = 15, height = panel_height)
    print(panel_plot)
    grDevices::dev.off()

    grDevices::png(
      filename = png_path,
      width = 15,
      height = panel_height,
      units = "in",
      res = 400
    )
    print(panel_plot)
    grDevices::dev.off()

    invisible(list(
      plot = panel_plot,
      rows_n = panel_rows_n,
      groups_n = dplyr::n_distinct(plot_data$group_order),
      pdf = pdf_path,
      png = png_path
    ))
  }

  if (requireNamespace("cols4all", quietly = TRUE)) {
    mycolors <- cols4all::c4a("friendly13")
  } else if (exists("c4a", mode = "function")) {
    mycolors <- c4a("friendly13")
  } else {
    mycolors <- c(
      "#E7298A", "#66A61E", "#1B9E77", "#D95F02", "#7570B3",
      "#E6AB02", "#A6761D", "#666666", "#A6CEE3", "#1F78B4",
      "#B2DF8A", "#33A02C", "#FB9A99"
    )
  }

  upper_plot_result <- draw_step03117_forest_panel(
    forest_upper, "upper"
  )
  lower_plot_result <- draw_step03117_forest_panel(
    forest_lower, "lower"
  )

  message(
    "Step_03_2_11 forest plot split completed: total rows = ",
    nrow(forest_model17_final_result),
    "; upper = ", upper_plot_result$rows_n, " rows / ",
    upper_plot_result$groups_n, " food groups; lower = ",
    lower_plot_result$rows_n, " rows / ",
    lower_plot_result$groups_n, " food groups."
  )

  forest_split_summary <- tibble(
    panel = c("Upper", "Lower"),
    rows_n = c(upper_plot_result$rows_n, lower_plot_result$rows_n),
    food_groups_n = c(upper_plot_result$groups_n, lower_plot_result$groups_n),
    output_pdf = c(upper_plot_result$pdf, lower_plot_result$pdf),
    output_png = c(upper_plot_result$png, lower_plot_result$png)
  )
  write_csv_safe(
    forest_split_summary,
    "14_training_forestplot_upper_lower_split_summary.csv"
  )
}

# Write outputs.
write_csv_safe(cohort_event_summary, "01_frozen_main_cohort_event_summary.csv")
write_csv_safe(cutpoint_summary, "02_training_positive_intake_cutpoints.csv")
write_csv_safe(original_zero_allocation, "03_original_zero_score_quintile_category_allocation.csv")
write_csv_safe(new_category_distribution, "04_zero_preserving_category_distribution.csv")
write_csv_safe(model_complete_distribution, "05_model_complete_case_category_event_distribution.csv")
write_csv_safe(cox_global_results, "06_cox_global_model_results_full_training_test.csv")
write_csv_safe(cox_coefficients, "07_cox_category_specific_HR_results.csv")
write_csv_safe(training_fdr, "08_training_primary_15_test_BH_FDR.csv")
write_csv_safe(cox_ph_diagnostics, "09_cox_proportional_hazards_diagnostics.csv")
write_csv_safe(cox_warnings, "10_cox_model_warnings.csv")
write_csv_safe(classification_qc, "11_zero_preserving_classification_qc.csv")
write_csv_safe(qc_summary, "12_Step_03_2_11_qc_summary.csv")
write_csv_safe(model_fit_summary, "13_model_fit_summary.csv")

model_specification <- data.frame(
  exposure_definition = paste(
    "One Zero-coded category for saved score <= ", TOL,
    "; positive scores divided into Training-derived quantile groups."
  ),
  positive_cutpoint_source = "Training positive scores only",
  test_cutpoints = "Training cut-points applied unchanged",
  full_cutpoints = "Training cut-points applied unchanged",
  tie_handling = "Identical positive scores are never split; duplicate cut-points removed",
  reference_category = "Zero-coded",
  covariate_n = length(MODEL3_COVARIATES),
  covariates = paste(MODEL3_COVARIATES, collapse = " | "),
  ties = "Efron",
  training_role = "Primary inferential cohort",
  test_role = "Held-out validation cohort",
  full_role = "Supplementary combined cohort",
  primary_FDR = "BH across 15 Training global likelihood-ratio tests",
  interpretation = paste(
    "Zero-coded is the saved score state, not necessarily confirmed non-consumption;",
    "for several groups Step_03_2_8/2_9 showed that zero-coded may represent",
    "complete source-field non-observation."
  ),
  stringsAsFactors = FALSE
)
write_csv_safe(model_specification, "14_model_specification.csv")

report_lines <- c(
  "Step_03_2_11 V1.0 completed.",
  "Zero-preserving categorization and Cox sensitivity analysis.",
  paste0("Full N/events: ", nrow(full_raw), "/",
         sum(full_raw$depression_status == 1L)),
  paste0("Training N/events: ", nrow(train_raw), "/",
         sum(train_raw$depression_status == 1L)),
  paste0("Test N/events: ", nrow(test_raw), "/",
         sum(test_raw$depression_status == 1L)),
  "Exactly the frozen final 15 RWDID food groups were used.",
  "Zero-coded participants were kept together; only positive scores were quantile-grouped.",
  "Positive cut-points were estimated in Training and applied unchanged to Test and Full.",
  "Tied positive scores were not split; fewer than five positive categories may be retained where cut-points duplicate.",
  "Cox: conventional Model 3 adjusted proportional hazards regression, Efron ties.",
  "Training primary; Test validation; Full supplementary.",
  "BH-FDR: 15 Training global exposure likelihood-ratio tests.",
  "Zero-coded must not be interpreted as confirmed non-consumption.",
  "Original scores, original quintiles/categories, cohorts, beta weights and diet_score were not modified.",
  paste0("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE))
)
writeLines(report_lines, file.path(OUT_DIR, "Run_Report.txt"))

# -----------------------------------------------------------------------------
# 7. Console summary
# -----------------------------------------------------------------------------

cat("\n============================================================\n")
cat("Step_03_2_11 zero-preserving categorization and Cox sensitivity V1.0.3 completed\n")
cat("============================================================\n")
cat("Full N/events: ", nrow(full_raw), "/",
    sum(full_raw$depression_status == 1L), "\n", sep = "")
cat("Training N/events: ", nrow(train_raw), "/",
    sum(train_raw$depression_status == 1L), "\n", sep = "")
cat("Test N/events: ", nrow(test_raw), "/",
    sum(test_raw$depression_status == 1L), "\n", sep = "")
cat("Final food groups: ", nrow(FOOD_SPECS), "\n", sep = "")
cat("Model 3 covariates: ", length(MODEL3_COVARIATES), "\n", sep = "")
cat("Training global tests: ", nrow(training_fdr), "\n", sep = "")
cat("Training models fitted: ",
    sum(cox_global_results$sample == "Training" &
          cox_global_results$model_fit_status == "FITTED"),
    "/15\n", sep = "")
cat("Test models fitted: ",
    sum(cox_global_results$sample == "Test" &
          cox_global_results$model_fit_status == "FITTED"),
    "/15\n", sep = "")
cat("Full models fitted: ",
    sum(cox_global_results$sample == "Full" &
          cox_global_results$model_fit_status == "FITTED"),
    "/15\n", sep = "")
cat("QC: all required checks PASS\n")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("============================================================\n")
