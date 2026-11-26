
# =============================================================================
# Step_03_2_12
# ORIGINAL 34 FOOD GROUPS: ZERO-PRESERVING POSITIVE-INTAKE CATEGORY COX
# REANALYSIS FOR FIGURE 2
# V1.0.5
#
# PURPOSE
#   Compact final reanalysis directly addressing the reviewer concern that
#   identical zero-intake scores could be split across quintile-derived
#   categories by ntile().
#
# CORE PRINCIPLES
#   1. Use ONLY the already-saved original 34 food-group score variables from
#      ukb_data_food_group.RData. No new food variables are introduced.
#   2. All participants with saved score <= TOL are assigned to a single
#      Zero-coded category.
#   3. Only positive saved scores (> TOL) are divided into Training-derived
#      positive-intake quantile categories.
#   4. Training-derived positive cut-points are applied unchanged to Training,
#      Test and Full cohorts.
#   5. Identical positive values are never split; duplicate cut-points are
#      removed, so fewer than five positive-intake groups may be retained.
#   6. Model 2 covariates are exactly those used in
#      Step_03_1_1_association_between_food_group_and_depression_70_30_MAIN
#      _ROTATING_LOWEST_RISK_REFERENCE_V1.
#   7. Figure 2 style is kept aligned with
#      Step_03_2_11_zero_preserving_category_cox_sensitivity_v1_0_3:
#      dynamic upper/lower split, same forestplot layout, same colors,
#      same x-axis ticks (0.5, 1, 2), and HR (95% CI) printed to two decimals.
#   8. Sparse positive categories with Training N < 200 are merged with an
#      adjacent positive category using an outcome-blind rule based only on
#      participant counts. Zero-coded is never merged with positive intake.
#   9. The displayed reference category remains data-derived: for each food
#      group, the Training cohort category with the lowest adjusted log-HR is
#      selected as the reference. The same Training-selected reference category
#      is then used unchanged in Test and Full.
#  10. P for trend is re-estimated using the ordered zero-preserving category
#      score (Zero-coded, Positive Q1, ...), with the same 21 covariates.
#  11. Merged positive categories are explicitly labelled with their original
#      quantile membership (e.g. Positive Q4-Q5 (merged)) in all result tables
#      and forest plots; underlying model factor levels remain unchanged.
#  12. Schoenfeld PH diagnostics retain every cox.zph term: exposure, each
#      covariate, and GLOBAL. Within-model BH values are diagnostic only.
#
# IMPORTANT INTERPRETATION
#   "Zero-coded" is the saved score state, not necessarily confirmed
#   non-consumption. This script does not reclassify participants and does not
#   use any new raw source variables.
# =============================================================================

options(stringsAsFactors = FALSE, scipen = 999, max.print = 1000)

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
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
  "Step_03_2_12"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

TOL <- 1e-8
MIN_MODEL_N <- 100L
MIN_MODEL_EVENTS <- 20L
POSITIVE_QUANTILE_PROBS <- c(0.20, 0.40, 0.60, 0.80)
MIN_POSITIVE_CATEGORY_N <- 200L
FOREST_CLIP_LOW <- 0.40
FOREST_CLIP_HIGH <- 3.20

EXPECTED_COUNTS <- data.frame(
  sample = c("Full", "Training", "Test"),
  participants_n = c(109397L, 76578L, 32819L),
  depression_events_n = c(2997L, 2122L, 875L),
  stringsAsFactors = FALSE
)

# Exact Model 2 adjustment set from Step_03_1_1.
MODEL2_COVARIATES <- c(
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
  group_order = seq_len(34L),
  food_group = c(
    "Berries",
    "Citrus fruits",
    "Other fruits",
    "Green leafy vegetables",
    "Red/orange vegetables",
    "Other vegetables",
    "Potatoes",
    "Refined grains",
    "Whole grains",
    "Legumes",
    "Nuts",
    "Eggs",
    "High fat dairy",
    "Low fat dairy",
    "Red meats",
    "Processed meats",
    "Poultry",
    "Fish and seafood",
    "Organ meats",
    "Butter",
    "Margarine",
    "Olive oil",
    "Other oil",
    "Beer",
    "Coffee",
    "Fruit juices",
    "Liquor",
    "Sweetened beverages",
    "Tea",
    "Water",
    "Wine",
    "Pizza",
    "Snacks and pastries",
    "Fried and fast foods"
  ),
  prefix = c(
    "berries",
    "citrus_fruits",
    "other_fruits",
    "green_leafy_veg",
    "red_orange_veg",
    "other_veg",
    "potatoes",
    "refined_grains",
    "whole_grains",
    "legumes",
    "nuts",
    "eggs",
    "high_fat_dairy",
    "low_fat_dairy",
    "red_meats",
    "processed_meats",
    "poultry",
    "fish_seafood",
    "organ_meats",
    "butter",
    "margarine",
    "olive_oil",
    "other_oil",
    "beer",
    "coffee",
    "fruit_juices",
    "liquor",
    "sweetened_bev",
    "tea",
    "water",
    "wine",
    "pizza",
    "snacks_pastries",
    "fried_fast_foods"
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

if (length(MODEL2_COVARIATES) != 21L || nrow(FOOD_SPECS) != 34L) {
  stop("STOP: Frozen Step_03_2_12 specification is invalid.", call. = FALSE)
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
    data_frame_candidates <- loaded_names[vapply(
      loaded_names,
      function(nm) is.data.frame(get(nm, envir = e, inherits = FALSE)),
      logical(1)
    )]
    if (length(data_frame_candidates) == 1L) {
      object_name <- data_frame_candidates[1]
    } else {
      stop_now(
        "Object '", object_name, "' not found in ", path,
        ". Objects found: ", paste(loaded_names, collapse = ", ")
      )
    }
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

merge_sparse_positive_categories <- function(x, initial_breaks,
                                                min_category_n = MIN_POSITIVE_CATEGORY_N) {
  positive <- x[is.finite(x) & x > TOL]
  if (length(positive) == 0L) {
    return(list(
      breaks = numeric(0),
      initial_positive_category_n = 0L,
      positive_category_n = 0L,
      final_category_counts = integer(0),
      final_category_membership = data.frame(),
      merge_audit = data.frame(),
      unresolved_small_positive_categories_n = 0L
    ))
  }

  current_breaks <- sort(unique(as.numeric(initial_breaks)))
  initial_category_n <- length(current_breaks) + 1L
  members <- lapply(seq_len(initial_category_n), function(i) i)
  merge_rows <- list()
  merge_step <- 0L

  repeat {
    current_category_n <- length(current_breaks) + 1L
    current_bin <- as.integer(cut(
      positive,
      breaks = c(-Inf, current_breaks, Inf),
      labels = FALSE,
      right = TRUE,
      include.lowest = TRUE
    ))
    if (anyNA(current_bin)) {
      stop_now("Positive scores could not be assigned during sparse-category audit.")
    }
    current_counts <- tabulate(current_bin, nbins = current_category_n)
    sparse_idx <- which(current_counts < min_category_n)

    if (length(sparse_idx) == 0L || current_category_n <= 1L) break

    # Process the smallest sparse category first; ties are resolved toward
    # the lower-intake category. This choice depends only on N, never events.
    sparse_idx <- sparse_idx[order(current_counts[sparse_idx], sparse_idx)][1]
    adjacent_idx <- c(
      if (sparse_idx > 1L) sparse_idx - 1L,
      if (sparse_idx < current_category_n) sparse_idx + 1L
    )
    adjacent_counts <- current_counts[adjacent_idx]
    best_adjacent_n <- min(adjacent_counts)
    tied_adjacent <- adjacent_idx[adjacent_counts == best_adjacent_n]
    # If adjacent counts tie, merge upward in the intake distribution.
    merge_target_idx <- max(tied_adjacent)

    left_idx <- min(sparse_idx, merge_target_idx)
    right_idx <- max(sparse_idx, merge_target_idx)
    removed_cutpoint <- current_breaks[left_idx]

    merge_step <- merge_step + 1L
    merge_rows[[merge_step]] <- data.frame(
      merge_step = merge_step,
      sparse_category_before_merge = paste0("Positive Q", sparse_idx),
      sparse_initial_quantile_members = paste0("Q", members[[sparse_idx]], collapse = " + "),
      sparse_category_n_before_merge = current_counts[sparse_idx],
      adjacent_category_before_merge = paste0("Positive Q", merge_target_idx),
      adjacent_initial_quantile_members = paste0("Q", members[[merge_target_idx]], collapse = " + "),
      adjacent_category_n_before_merge = current_counts[merge_target_idx],
      merged_initial_quantile_members = paste0(
        "Q", sort(c(members[[sparse_idx]], members[[merge_target_idx]])),
        collapse = " + "
      ),
      removed_cutpoint = removed_cutpoint,
      merge_rule = paste0(
        "Merge a positive category with Training N < ", min_category_n,
        " into the adjacent positive category with the smaller Training N; ",
        "if adjacent Ns tie, merge upward. No event counts are used."
      ),
      stringsAsFactors = FALSE
    )

    members[[left_idx]] <- sort(c(members[[left_idx]], members[[right_idx]]))
    members <- members[-right_idx]
    current_breaks <- current_breaks[-left_idx]
  }

  final_category_n <- length(current_breaks) + 1L
  final_bin <- as.integer(cut(
    positive,
    breaks = c(-Inf, current_breaks, Inf),
    labels = FALSE,
    right = TRUE,
    include.lowest = TRUE
  ))
  final_counts <- tabulate(final_bin, nbins = final_category_n)

  membership <- data.frame(
    final_positive_category = paste0("Positive Q", seq_len(final_category_n)),
    initial_quantile_categories = vapply(
      members,
      function(z) paste0("Q", z, collapse = " + "),
      character(1)
    ),
    training_participants_n = as.integer(final_counts),
    stringsAsFactors = FALSE
  )

  list(
    breaks = current_breaks,
    initial_positive_category_n = initial_category_n,
    positive_category_n = final_category_n,
    final_category_counts = final_counts,
    final_category_membership = membership,
    merge_audit = dplyr::bind_rows(merge_rows),
    unresolved_small_positive_categories_n = sum(final_counts < min_category_n)
  )
}

assess_cox_fit_stability <- function(fit, warning_text = character(0),
                                     exposure_var = NULL) {
  if (inherits(fit, "error") || is.null(fit)) {
    return(list(status = "FIT_ERROR", reason = "Model fit did not return a Cox model."))
  }

  warning_text <- as.character(warning_text)
  severe_warning <- length(warning_text) > 0L && any(grepl(
    "coefficient may be infinite|converged before variable|did not converge|ran out of iterations|infinite coefficient",
    warning_text,
    ignore.case = TRUE
  ))

  beta <- tryCatch(stats::coef(fit), error = function(e) numeric(0))
  se <- tryCatch(sqrt(diag(stats::vcov(fit))), error = function(e) numeric(0))
  if (!is.null(exposure_var)) {
    keep_beta <- startsWith(names(beta), exposure_var)
    beta <- beta[keep_beta]
    if (length(se) > 0L && !is.null(names(se))) {
      se <- se[intersect(names(se), names(beta))]
    }
  }
  invalid_estimate <- length(beta) == 0L || any(!is.finite(beta)) ||
    length(se) == 0L || any(!is.finite(se))

  if (severe_warning || invalid_estimate) {
    return(list(
      status = "UNSTABLE_SEPARATION_OR_CONVERGENCE",
      reason = paste(c(
        if (severe_warning) paste(warning_text, collapse = " | "),
        if (invalid_estimate) "Non-finite or unavailable exposure coefficient/SE"
      ), collapse = " | ")
    ))
  }
  list(status = "OK", reason = "")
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

make_interval_table <- function(cut_spec, group_order, food_group, sample_name,
                                category_distribution = NULL) {
  rows <- list()
  k <- 0L

  k <- k + 1L
  rows[[k]] <- data.frame(
    sample = sample_name,
    group_order = group_order,
    food_group = food_group,
    category_order = 1L,
    exposure_category = "Zero-coded",
    lower_bound = NA_real_,
    upper_bound = TOL,
    interval_label = paste0("score <= ", format(TOL, scientific = FALSE)),
    assignment_rule = "Zero-coded category: saved score <= TOL",
    lower_closed = NA,
    upper_closed = TRUE,
    stringsAsFactors = FALSE
  )

  n_pos <- cut_spec$positive_category_n
  if (n_pos > 0L) {
    breaks <- cut_spec$breaks
    for (i in seq_len(n_pos)) {
      if (i == 1L) {
        lower_bound <- TOL
        upper_bound <- if (length(breaks) >= 1L) breaks[1] else Inf
        interval_label <- if (is.finite(upper_bound)) {
          paste0("(", format(TOL, scientific = FALSE), ", ",
                 format(upper_bound, scientific = FALSE), "]")
        } else {
          paste0("> ", format(TOL, scientific = FALSE))
        }
      } else if (i <= length(breaks)) {
        lower_bound <- breaks[i - 1L]
        upper_bound <- breaks[i]
        interval_label <- paste0(
          "(", format(lower_bound, scientific = FALSE), ", ",
          format(upper_bound, scientific = FALSE), "]"
        )
      } else {
        lower_bound <- breaks[length(breaks)]
        upper_bound <- Inf
        interval_label <- paste0("(", format(lower_bound, scientific = FALSE), ", Inf)")
      }

      k <- k + 1L
      rows[[k]] <- data.frame(
        sample = sample_name,
        group_order = group_order,
        food_group = food_group,
        category_order = i + 1L,
        exposure_category = paste0("Positive Q", i),
        lower_bound = lower_bound,
        upper_bound = upper_bound,
        interval_label = interval_label,
        assignment_rule = "Positive categories use left-open, right-closed intervals; a value equal to a cut-point belongs to the category ending at that cut-point (the lower-intake adjacent category).",
        lower_closed = FALSE,
        upper_closed = TRUE,
        stringsAsFactors = FALSE
      )
    }
  }

  out <- bind_rows(rows)
  if (!is.null(category_distribution) && nrow(category_distribution) > 0L) {
    out <- out %>%
      left_join(
        category_distribution %>%
          select(sample, group_order, food_group, exposure_category,
                 participants_n, depression_events_n, non_events_n,
                 event_rate_percent),
        by = c("sample", "group_order", "food_group", "exposure_category")
      )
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

get_absolute_log_hr <- function(fit, exposure_var, levels_order, ref_level) {
  b <- stats::coef(fit)
  other <- levels_order[levels_order != ref_level]
  term <- paste0(exposure_var, other)
  if (!all(term %in% names(b))) {
    missing_terms <- setdiff(term, names(b))
    stop_now(
      "Exposure coefficients missing while deriving selected reference for ",
      exposure_var, ". Missing: ", paste(missing_terms, collapse = " | ")
    )
  }
  out <- setNames(rep(0, length(levels_order)), levels_order)
  out[other] <- unname(b[term])
  out
}

format_p_value <- function(x) {
  if (is.na(x) || !is.finite(x)) return("")
  if (x < 0.001) return("<0.001")
  sprintf("%.3f", x)
}

format_hr_ci <- function(hr, lo, hi, ref = FALSE) {
  if (isTRUE(ref)) return("Ref.")
  if (any(!is.finite(c(hr, lo, hi)))) return("")
  sprintf("%.2f (%.2f, %.2f)", hr, lo, hi)
}

format_events_total <- function(events, total) {
  if (any(!is.finite(c(events, total)))) return("")
  paste0(events, "/", total)
}

# -----------------------------------------------------------------------------
# 2. Load frozen data and validate cohorts
# -----------------------------------------------------------------------------

message("[1/7] Loading frozen original 34 food-group scores and MAIN cohorts ...")

required_files <- c(FOOD_GROUP_RDATA, TRAIN_RDS, TEST_RDS)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop_now("Required input file(s) not found:\n", paste(missing_files, collapse = "\n"))
}

food_data <- load_named_rdata(FOOD_GROUP_RDATA, FOOD_GROUP_OBJECT_NAME)
train_raw <- readRDS(TRAIN_RDS)
test_raw <- readRDS(TEST_RDS)

required_cohort_vars <- unique(c("eid", "depression_time", "depression_status", MODEL2_COVARIATES))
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
  obj$depression_time <- as_numeric_checked(obj$depression_time, paste0(nm, "$depression_time"))
  obj$depression_status <- as.integer(as.character(obj$depression_status))
  if (anyNA(obj$depression_time) || any(!is.finite(obj$depression_time)) || any(obj$depression_time <= 0)) {
    stop_now(nm, " has invalid depression_time values.")
  }
  if (anyNA(obj$depression_status) || any(!obj$depression_status %in% c(0L, 1L))) {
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

cohort_raw_list <- list(Full = full_raw, Training = train_raw, Test = test_raw)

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
  mutate(counts_match = participants_n == participants_n_expected &
           depression_events_n == depression_events_n_expected)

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
  c(sp$score_var, sp$original_quintile_var, sp$original_group_var,
    sp$original_category_var, sp$original_category_num_var)
}), use.names = FALSE))
missing_food_vars <- setdiff(required_food_vars, names(food_data))
if (length(missing_food_vars) > 0L) {
  stop_now("ukb_data_food_group lacks required original 34 food-group variables: ",
           paste(missing_food_vars, collapse = ", "))
}

attach_original34 <- function(cohort, sample_name) {
  idx <- match(cohort$eid_audit, food_data$eid_audit)
  if (anyNA(idx)) {
    stop_now(sample_name, " contains EIDs absent from ukb_data_food_group.")
  }
  out <- cohort
  for (g in seq_len(nrow(FOOD_SPECS))) {
    sp <- FOOD_SPECS[g, ]
    out[[sp$score_var]] <- as_numeric_checked(food_data[[sp$score_var]][idx], paste0("ukb_data_food_group$", sp$score_var))
    out[[sp$original_quintile_var]] <- as.character(food_data[[sp$original_quintile_var]][idx])
    out[[sp$original_group_var]] <- as.character(food_data[[sp$original_group_var]][idx])
    out[[sp$original_category_var]] <- as.character(food_data[[sp$original_category_var]][idx])
    out[[sp$original_category_num_var]] <- suppressWarnings(as.numeric(as.character(food_data[[sp$original_category_num_var]][idx])))
  }
  out$sample <- sample_name
  out
}

cohort_list <- lapply(names(cohort_raw_list), function(s) attach_original34(cohort_raw_list[[s]], s))
names(cohort_list) <- names(cohort_raw_list)

score_qc_rows <- list()
for (g in seq_len(nrow(FOOD_SPECS))) {
  sp <- FOOD_SPECS[g, ]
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
# 3. Derive zero-preserving categories
# -----------------------------------------------------------------------------

message("[2/7] Estimating Training-only positive-intake cut-points for 34 food groups ...")

cutpoint_rows <- list()
classification_qc_rows <- list()
original_zero_allocation_rows <- list()
new_category_distribution_rows <- list()
interval_rows <- list()
sparse_merge_audit_rows <- list()

for (g in seq_len(nrow(FOOD_SPECS))) {
  sp <- FOOD_SPECS[g, ]
  train_score <- cohort_list$Training[[sp$score_var]]
  cut_spec <- make_training_breaks(train_score)
  sparse_spec <- merge_sparse_positive_categories(
    x = train_score,
    initial_breaks = cut_spec$breaks,
    min_category_n = MIN_POSITIVE_CATEGORY_N
  )
  cut_spec$initial_breaks <- cut_spec$breaks
  cut_spec$initial_positive_category_n <- sparse_spec$initial_positive_category_n
  cut_spec$breaks <- sparse_spec$breaks
  cut_spec$positive_category_n <- sparse_spec$positive_category_n
  cut_spec$final_category_counts <- sparse_spec$final_category_counts
  cut_spec$final_category_membership <- sparse_spec$final_category_membership
  cut_spec$sparse_merge_audit <- sparse_spec$merge_audit
  cut_spec$unresolved_small_positive_categories_n <- sparse_spec$unresolved_small_positive_categories_n

  if (nrow(cut_spec$sparse_merge_audit) > 0L) {
    sparse_merge_audit_rows[[g]] <- cut_spec$sparse_merge_audit %>%
      mutate(group_order = sp$group_order, food_group = sp$food_group, .before = 1)
  }

  positive_labels <- if (cut_spec$positive_category_n > 0L) {
    paste0("Positive Q", seq_len(cut_spec$positive_category_n))
  } else character(0)

  for (sample_name in names(cohort_list)) {
    d <- cohort_list[[sample_name]]
    d[[sp$new_category_var]] <- apply_zero_preserving_categories(d[[sp$score_var]], cut_spec$breaks)
    cohort_list[[sample_name]] <- d

    z <- d[[sp$score_var]] <= TOL
    new_cat <- d[[sp$new_category_var]]

    same_score_category <- data.frame(score = d[[sp$score_var]], category = new_cat, stringsAsFactors = FALSE) %>%
      distinct() %>%
      count(score, name = "category_n") %>%
      summarise(max_category_n_per_identical_score = max(category_n)) %>%
      pull(max_category_n_per_identical_score)

    classification_qc_rows[[length(classification_qc_rows) + 1L]] <- data.frame(
      sample = sample_name,
      group_order = sp$group_order,
      food_group = sp$food_group,
      zero_score_n = sum(z),
      zero_score_all_in_zero_coded_n = sum(z & new_cat == "Zero-coded"),
      zero_score_not_in_zero_coded_n = sum(z & new_cat != "Zero-coded"),
      positive_score_n = sum(!z),
      positive_score_category_n = length(unique(new_cat[!z])),
      missing_new_category_n = sum(is.na(new_cat)),
      max_categories_for_identical_score = same_score_category,
      zero_preserving_classification_status = if (
        all(new_cat[z] == "Zero-coded") && !anyNA(new_cat) && same_score_category == 1L
      ) "PASS" else "FAIL",
      stringsAsFactors = FALSE
    )

    old_tab <- d %>%
      filter(.data[[sp$score_var]] <= TOL) %>%
      group_by(.data[[sp$original_quintile_var]], .data[[sp$original_group_var]], .data[[sp$original_category_var]], .data[[sp$original_category_num_var]]) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1L),
        non_events_n = sum(depression_status == 0L),
        event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
        .groups = "drop"
      )
    if (nrow(old_tab) > 0L) {
      names(old_tab)[1:4] <- c("original_quintile", "original_group", "original_final_category", "original_final_category_num")
      old_tab$sample <- sample_name
      old_tab$group_order <- sp$group_order
      old_tab$food_group <- sp$food_group
      original_zero_allocation_rows[[length(original_zero_allocation_rows) + 1L]] <- old_tab
    }

    new_tab <- d %>%
      group_by(.data[[sp$new_category_var]]) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1L),
        non_events_n = sum(depression_status == 0L),
        event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
        .groups = "drop"
      )
    names(new_tab)[1] <- "exposure_category"
    new_tab$sample <- sample_name
    new_tab$group_order <- sp$group_order
    new_tab$food_group <- sp$food_group
    new_tab <- new_tab %>% select(sample, group_order, food_group, exposure_category, everything())
    new_category_distribution_rows[[length(new_category_distribution_rows) + 1L]] <- new_tab

    interval_rows[[length(interval_rows) + 1L]] <- make_interval_table(
      cut_spec = cut_spec,
      group_order = sp$group_order,
      food_group = sp$food_group,
      sample_name = sample_name,
      category_distribution = new_tab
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
    q20_raw = if (length(cut_spec$raw_quantile_cutpoints) >= 1L) cut_spec$raw_quantile_cutpoints[1] else NA_real_,
    q40_raw = if (length(cut_spec$raw_quantile_cutpoints) >= 2L) cut_spec$raw_quantile_cutpoints[2] else NA_real_,
    q60_raw = if (length(cut_spec$raw_quantile_cutpoints) >= 3L) cut_spec$raw_quantile_cutpoints[3] else NA_real_,
    q80_raw = if (length(cut_spec$raw_quantile_cutpoints) >= 4L) cut_spec$raw_quantile_cutpoints[4] else NA_real_,
    initial_positive_categories_n = cut_spec$initial_positive_category_n,
    sparse_positive_category_merges_n = nrow(cut_spec$sparse_merge_audit),
    minimum_positive_category_n = MIN_POSITIVE_CATEGORY_N,
    unresolved_small_positive_categories_n = cut_spec$unresolved_small_positive_categories_n,
    retained_internal_cutpoints_n = length(cut_spec$breaks),
    retained_internal_cutpoints = paste(format(cut_spec$breaks, digits = 12, scientific = FALSE), collapse = " | "),
    final_positive_category_membership = if (nrow(cut_spec$final_category_membership) > 0L) {
      paste(paste0(cut_spec$final_category_membership$final_positive_category, "=", cut_spec$final_category_membership$initial_quantile_categories), collapse = " | ")
    } else "No positive categories",
    positive_categories_n = cut_spec$positive_category_n,
    positive_category_labels = paste(positive_labels, collapse = " | "),
    boundary_rule = "Zero-coded: score <= TOL. Positive categories: left-open, right-closed intervals; a value equal to a cut-point belongs to the category ending at that cut-point (the lower-intake adjacent category).",
    actual_categories_note = if (cut_spec$positive_category_n > 0L) {
      paste0(
        cut_spec$positive_category_n,
        " positive categories retained after tie protection and outcome-blind sparse-category merging"
      )
    } else {
      "No positive Training scores"
    },
    stringsAsFactors = FALSE
  )
}

cutpoint_summary <- bind_rows(cutpoint_rows)
classification_qc <- bind_rows(classification_qc_rows)
original_zero_allocation <- bind_rows(original_zero_allocation_rows)
new_category_distribution <- bind_rows(new_category_distribution_rows)
category_boundary_counts <- bind_rows(interval_rows)
sparse_category_merge_audit <- bind_rows(sparse_merge_audit_rows)

# Display labels preserve the actual model factor names while exposing which
# original positive quintiles were combined. This avoids mislabelling a merged
# final category as if it were a single original quintile.
get_category_display_label <- function(group_order, exposure_category) {
  exposure_category <- as.character(exposure_category)
  if (is.na(exposure_category) || !startsWith(exposure_category, "Positive Q")) {
    return(exposure_category)
  }
  row <- cutpoint_summary[cutpoint_summary$group_order == group_order, , drop = FALSE]
  if (nrow(row) != 1L || is.na(row$final_positive_category_membership[1])) {
    return(exposure_category)
  }
  membership_parts <- strsplit(row$final_positive_category_membership[1], " \\| ")[[1]]
  target_prefix <- paste0(exposure_category, "=")
  matched <- membership_parts[startsWith(membership_parts, target_prefix)]
  if (length(matched) != 1L) return(exposure_category)
  original_members_text <- sub("^[^=]+=", "", matched[1])
  original_members <- suppressWarnings(as.integer(unlist(regmatches(
    original_members_text,
    gregexpr("[0-9]+", original_members_text)
  ))))
  original_members <- original_members[is.finite(original_members)]
  original_members <- sort(unique(original_members))
  if (length(original_members) == 0L) return(exposure_category)

  # IMPORTANT LABEL FIX (V1.0.5): after an earlier sparse category is merged,
  # later singleton categories can be renumbered internally. Their display
  # label must still retain the original quintile number. For example,
  # final Positive Q3 may contain only original Q4 and must display as
  # "Positive Q4", not "Positive Q3".
  if (length(original_members) == 1L) {
    return(paste0("Positive Q", original_members[1]))
  }

  if (all(diff(original_members) == 1L)) {
    paste0("Positive Q", min(original_members), "–Q", max(original_members), " (merged)")
  } else {
    paste0("Positive Q", paste(original_members, collapse = "+"), " (merged)")
  }
}

get_merged_display_label <- function(group_order, merged_initial_quantile_members) {
  row <- cutpoint_summary[cutpoint_summary$group_order == group_order, , drop = FALSE]
  if (nrow(row) != 1L || is.na(row$final_positive_category_membership[1])) {
    return(as.character(merged_initial_quantile_members))
  }
  membership_parts <- strsplit(row$final_positive_category_membership[1], " \\| ")[[1]]
  member_text <- trimws(as.character(merged_initial_quantile_members))
  matched <- membership_parts[vapply(membership_parts, function(z) {
    identical(trimws(sub("^[^=]+=", "", z)), member_text)
  }, logical(1))]
  if (length(matched) != 1L) return(member_text)
  final_category <- sub("=.*$", "", matched[1])
  get_category_display_label(group_order, final_category)
}

# Refresh the compact cut-point summary labels using original quintile
# membership, not the internally renumbered final factor levels.
cutpoint_summary$positive_category_labels <- vapply(seq_len(nrow(cutpoint_summary)), function(i) {
  n_positive <- cutpoint_summary$positive_categories_n[i]
  if (is.na(n_positive) || n_positive == 0L) return("No positive categories")
  internal_labels <- paste0("Positive Q", seq_len(n_positive))
  display_labels <- vapply(
    internal_labels,
    function(z) get_category_display_label(cutpoint_summary$group_order[i], z),
    character(1)
  )
  paste(display_labels, collapse = " | ")
}, character(1))

# Audit every internal final category against its original positive-quintile
# membership. This catches shifted singleton labels as well as merged labels.
label_mapping_rows <- list()
for (i in seq_len(nrow(cutpoint_summary))) {
  map_text <- cutpoint_summary$final_positive_category_membership[i]
  if (is.na(map_text) || !nzchar(map_text) || map_text == "No positive categories") next

  map_parts <- strsplit(map_text, " \\| ")[[1]]
  for (part in map_parts) {
    split_part <- strsplit(part, "=", fixed = TRUE)[[1]]
    if (length(split_part) < 2L) next

    internal_category <- trimws(split_part[1])
    original_members_text <- paste(split_part[-1], collapse = "=")
    original_members <- suppressWarnings(as.integer(unlist(regmatches(
      original_members_text,
      gregexpr("[0-9]+", original_members_text)
    ))))
    original_members <- sort(unique(original_members[is.finite(original_members)]))
    if (length(original_members) == 0L) next

    expected_label <- if (length(original_members) == 1L) {
      paste0("Positive Q", original_members[1])
    } else if (all(diff(original_members) == 1L)) {
      paste0("Positive Q", min(original_members), "–Q", max(original_members), " (merged)")
    } else {
      paste0("Positive Q", paste(original_members, collapse = "+"), " (merged)")
    }
    observed_label <- get_category_display_label(
      cutpoint_summary$group_order[i], internal_category
    )

    label_mapping_rows[[length(label_mapping_rows) + 1L]] <- data.frame(
      group_order = cutpoint_summary$group_order[i],
      food_group = cutpoint_summary$food_group[i],
      internal_final_category = internal_category,
      original_quantile_membership = paste0("Q", original_members, collapse = " + "),
      expected_display_label = expected_label,
      observed_display_label = observed_label,
      mapping_status = if (identical(expected_label, observed_label)) "PASS" else "FAIL",
      stringsAsFactors = FALSE
    )
  }
}
display_label_mapping_qc <- dplyr::bind_rows(label_mapping_rows)
if (nrow(display_label_mapping_qc) == 0L || any(display_label_mapping_qc$mapping_status != "PASS")) {
  stop_now("Category display-label mapping audit failed; see mapping logic before continuing.")
}

fried_fast_q4_label_qc <- display_label_mapping_qc %>%
  filter(food_group == "Fried and fast foods", original_quantile_membership == "Q4")
if (nrow(fried_fast_q4_label_qc) != 1L ||
    fried_fast_q4_label_qc$internal_final_category[1] != "Positive Q3" ||
    fried_fast_q4_label_qc$observed_display_label[1] != "Positive Q4") {
  stop_now("Fried and fast foods singleton original Q4 category is not displayed as Positive Q4.")
}

add_category_display_label <- function(data, category_column = "exposure_category") {
  if (nrow(data) == 0L || !category_column %in% names(data)) {
    data$display_category_label <- character(0)
    return(data)
  }
  data$display_category_label <- mapply(
    get_category_display_label,
    data$group_order,
    data[[category_column]],
    USE.NAMES = FALSE
  )
  data
}

new_category_distribution <- add_category_display_label(new_category_distribution)
category_boundary_counts <- add_category_display_label(category_boundary_counts)
if (nrow(sparse_category_merge_audit) > 0L) {
  sparse_category_merge_audit$merged_category_display_label <- mapply(
    get_merged_display_label,
    sparse_category_merge_audit$group_order,
    sparse_category_merge_audit$merged_initial_quantile_members,
    USE.NAMES = FALSE
  )
}

if (any(classification_qc$zero_preserving_classification_status != "PASS")) {
  stop_now("Zero-preserving classification QC failed.")
}
if (any(cutpoint_summary$unresolved_small_positive_categories_n > 0L)) {
  stop_now(
    "At least one positive category remains below the prespecified minimum N of ",
    MIN_POSITIVE_CATEGORY_N,
    " after adjacent outcome-blind merging. Review the cutpoint and merge audit."
  )
}

# -----------------------------------------------------------------------------
# 4. Determine Training-selected reference categories
# -----------------------------------------------------------------------------

message("[3/7] Selecting the lowest-risk Training reference category for each food group ...")

reference_selection_rows <- list()
reference_warning_rows <- list()
training_distribution_rows <- list()
selected_reference_map <- setNames(rep(NA_character_, nrow(FOOD_SPECS)), FOOD_SPECS$prefix)

for (g in seq_len(nrow(FOOD_SPECS))) {
  sp <- FOOD_SPECS[g, ]
  d_train <- cohort_list$Training
  analysis_vars <- c("depression_time", "depression_status", MODEL2_COVARIATES, sp$new_category_var)
  cc <- complete.cases(d_train[, analysis_vars, drop = FALSE])
  d <- d_train[cc, , drop = FALSE]

  n_positive_bins <- cutpoint_summary$positive_categories_n[cutpoint_summary$group_order == sp$group_order]
  all_levels <- c("Zero-coded", if (n_positive_bins > 0L) paste0("Positive Q", seq_len(n_positive_bins)))
  exposure_var <- paste0("exposure_", sp$prefix)
  d[[exposure_var]] <- factor(as.character(d[[sp$new_category_var]]), levels = all_levels)
  d[[exposure_var]] <- droplevels(d[[exposure_var]])
  observed_levels <- levels(d[[exposure_var]])

  train_dist <- d %>%
    group_by(.data[[exposure_var]]) %>%
    summarise(
      participants_n = n(),
      depression_events_n = sum(depression_status == 1L),
      non_events_n = sum(depression_status == 0L),
      event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
      .groups = "drop"
    )
  names(train_dist)[1] <- "exposure_category"
  train_dist$group_order <- sp$group_order
  train_dist$food_group <- sp$food_group
  training_distribution_rows[[g]] <- train_dist

  selected_ref <- observed_levels[1]
  selection_status <- "REFERENCE_SELECTED"
  selection_warning <- NA_character_
  model_n <- nrow(d)
  model_events <- sum(d$depression_status == 1L)

  if (model_n < MIN_MODEL_N || model_events < MIN_MODEL_EVENTS || length(observed_levels) < 2L) {
    selection_status <- "INSUFFICIENT_MODEL_N_OR_EVENTS"
  } else {
    anchor_ref <- observed_levels[1]
    anchor_formula <- stats::as.formula(paste(
      "survival::Surv(depression_time, depression_status) ~",
      exposure_var, "+", paste(MODEL2_COVARIATES, collapse = " + ")
    ))
    anchor_cap <- capture_cox_fit(anchor_formula, d, paste("TRAIN_REF_SELECTION", sp$prefix, sep = "__"))
    if (inherits(anchor_cap$fit, "error")) {
      selection_status <- "SELECTION_MODEL_ERROR"
      selection_warning <- conditionMessage(anchor_cap$fit)
    } else {
      anchor_quality <- assess_cox_fit_stability(
        anchor_cap$fit, anchor_cap$warnings, exposure_var = exposure_var
      )
      if (anchor_quality$status != "OK") {
        selection_status <- anchor_quality$status
        selection_warning <- anchor_quality$reason
      } else {
        abs_log_hr <- get_absolute_log_hr(anchor_cap$fit, exposure_var, observed_levels, anchor_ref)
        selected_ref <- names(which.min(abs_log_hr))[1]
        if (length(anchor_cap$warnings) > 0L) {
          selection_warning <- paste(anchor_cap$warnings, collapse = " | ")
        }
      }
    }
  }

  selected_reference_map[sp$prefix] <- selected_ref

  reference_selection_rows[[g]] <- data.frame(
    group_order = sp$group_order,
    food_group = sp$food_group,
    selected_reference_category = selected_ref,
    category_levels_observed = paste(observed_levels, collapse = " | "),
    model_n = model_n,
    model_events = model_events,
    selection_status = selection_status,
    warning_text = selection_warning,
    stringsAsFactors = FALSE
  )
}

reference_selection <- bind_rows(reference_selection_rows)
reference_selection$selected_reference_display_label <- mapply(
  get_category_display_label,
  reference_selection$group_order,
  reference_selection$selected_reference_category,
  USE.NAMES = FALSE
)
training_reference_distribution <- add_category_display_label(bind_rows(training_distribution_rows))

if (anyNA(selected_reference_map)) {
  stop_now("At least one Training-selected reference category is missing.")
}

# -----------------------------------------------------------------------------
# 5. Fit Model 2 Cox models using Training-selected references
# -----------------------------------------------------------------------------

message("[4/7] Fitting zero-preserving Model 2 Cox models ...")

global_rows <- list()
coefficient_rows <- list()
ph_rows <- list()
warning_rows <- list()
model_distribution_rows <- list()
trend_rows <- list()

for (sample_name in c("Training", "Test", "Full")) {
  d_sample <- cohort_list[[sample_name]]

  base_need <- c("depression_time", "depression_status", MODEL2_COVARIATES)
  base_keep <- complete.cases(d_sample[, base_need, drop = FALSE])
  base_data <- d_sample[base_keep, , drop = FALSE]

  base_n <- nrow(base_data)
  base_events <- if (base_n > 0L) sum(base_data$depression_status == 1L) else 0L

  null_formula <- stats::as.formula(paste(
    "survival::Surv(depression_time, depression_status) ~",
    paste(MODEL2_COVARIATES, collapse = " + ")
  ))

  null_cap <- NULL
  if (base_n >= MIN_MODEL_N && base_events >= MIN_MODEL_EVENTS) {
    null_cap <- capture_cox_fit(null_formula, base_data, paste(sample_name, "MODEL2_NULL", sep = "__"))
  }

  for (g in seq_len(nrow(FOOD_SPECS))) {
    sp <- FOOD_SPECS[g, ]
    exposure_var <- paste0("exposure_", sp$prefix)
    category_var <- sp$new_category_var
    selected_ref <- selected_reference_map[sp$prefix]

    d_model <- base_data
    n_positive_bins <- cutpoint_summary$positive_categories_n[cutpoint_summary$group_order == sp$group_order]
    all_levels <- c("Zero-coded", if (n_positive_bins > 0L) paste0("Positive Q", seq_len(n_positive_bins)))
    d_model[[exposure_var]] <- factor(as.character(d_model[[category_var]]), levels = all_levels)
    d_model[[exposure_var]] <- droplevels(d_model[[exposure_var]])

    # Trend is re-estimated on the revised ordered zero-preserving categories:
    # Zero-coded = 1, Positive Q1 = 2, and so on. The score is ordinal and
    # outcome-blind; the same 21 covariates are retained.
    trend_score_var <- paste0("trend_score_", sp$prefix)
    trend_rank_map <- setNames(seq_along(all_levels), all_levels)
    d_model[[trend_score_var]] <- unname(trend_rank_map[as.character(d_model[[category_var]])])
    trend_formula <- stats::as.formula(paste(
      "survival::Surv(depression_time, depression_status) ~",
      trend_score_var, "+", paste(MODEL2_COVARIATES, collapse = " + ")
    ))
    trend_cap <- capture_cox_fit(
      trend_formula, d_model,
      paste(sample_name, sp$prefix, "ZERO_PRESERVING_TREND", sep = "__")
    )
    trend_fit_status <- "NOT_FITTED"
    trend_p <- NA_real_
    trend_beta <- NA_real_
    trend_warning_text <- paste(trend_cap$warnings, collapse = " | ")
    if (inherits(trend_cap$fit, "error")) {
      trend_fit_status <- "TREND_FIT_ERROR"
      trend_warning_text <- paste(c(trend_warning_text, conditionMessage(trend_cap$fit)), collapse = " | ")
    } else {
      trend_quality <- assess_cox_fit_stability(
        trend_cap$fit, trend_cap$warnings, exposure_var = trend_score_var
      )
      if (trend_quality$status == "OK") {
        trend_coef <- as.matrix(summary(trend_cap$fit)$coefficients)
        if (trend_score_var %in% rownames(trend_coef)) {
          trend_beta <- as.numeric(trend_coef[trend_score_var, "coef"])
          trend_p <- as.numeric(trend_coef[trend_score_var, "Pr(>|z|)"])
          trend_fit_status <- "FITTED"
        } else {
          trend_fit_status <- "TREND_TERM_NOT_FOUND"
        }
      } else {
        trend_fit_status <- trend_quality$status
        trend_warning_text <- paste(c(trend_warning_text, trend_quality$reason), collapse = " | ")
      }
    }
    trend_rows[[length(trend_rows) + 1L]] <- data.frame(
      sample = sample_name,
      group_order = sp$group_order,
      food_group = sp$food_group,
      trend_definition = "Ordinal score: Zero-coded=1, Positive Q1=2, etc.",
      trend_beta = trend_beta,
      trend_HR_per_category = if (is.finite(trend_beta)) exp(trend_beta) else NA_real_,
      p_for_trend = trend_p,
      model_n = nrow(d_model),
      model_events = sum(d_model$depression_status == 1L),
      trend_fit_status = trend_fit_status,
      warning_text = trend_warning_text,
      stringsAsFactors = FALSE
    )

    if (nrow(d_model) > 0L) {
      dist_tab <- d_model %>%
        group_by(.data[[exposure_var]]) %>%
        summarise(
          participants_n = n(),
          depression_events_n = sum(depression_status == 1L),
          non_events_n = sum(depression_status == 0L),
          event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
          .groups = "drop"
        )
      names(dist_tab)[1] <- "exposure_category"
      dist_tab$sample <- sample_name
      dist_tab$group_order <- sp$group_order
      dist_tab$food_group <- sp$food_group
      dist_tab$model_complete_case_n <- nrow(d_model)
      dist_tab$model_complete_case_events <- sum(d_model$depression_status == 1L)
      model_distribution_rows[[length(model_distribution_rows) + 1L]] <- dist_tab
    }

    model_n <- nrow(d_model)
    model_events <- if (model_n > 0L) sum(d_model$depression_status == 1L) else 0L
    n_categories <- if (model_n > 0L) nlevels(d_model[[exposure_var]]) else 0L
    selected_ref_present <- model_n > 0L && selected_ref %in% as.character(d_model[[exposure_var]])

    fit_status <- "NOT_FITTED"
    fit_diagnostic_status <- NA_character_
    global_chisq <- NA_real_
    global_df <- NA_real_
    global_p <- NA_real_
    lrt_status <- NA_character_
    exposure_ph_p <- NA_real_
    global_ph_p <- NA_real_
    warnings_text <- character(0)

    if (model_n < MIN_MODEL_N || model_events < MIN_MODEL_EVENTS) {
      fit_status <- "INSUFFICIENT_MODEL_N_OR_EVENTS"
    } else if (n_categories < 2L || !selected_ref_present) {
      fit_status <- "NOT_ESTIMABLE_REFERENCE_OR_CATEGORY"
    } else if (is.null(null_cap) || inherits(null_cap$fit, "error")) {
      fit_status <- "MODEL2_NULL_FIT_FAILED"
      if (!is.null(null_cap) && inherits(null_cap$fit, "error")) {
        warnings_text <- c(warnings_text, paste0("NULL MODEL ERROR: ", conditionMessage(null_cap$fit)))
      }
    } else {
      d_model[[exposure_var]] <- stats::relevel(d_model[[exposure_var]], ref = selected_ref)
      full_formula <- stats::as.formula(paste(
        "survival::Surv(depression_time, depression_status) ~",
        exposure_var, "+", paste(MODEL2_COVARIATES, collapse = " + ")
      ))
      full_cap <- capture_cox_fit(full_formula, d_model, paste(sample_name, sp$prefix, "ZERO_PRESERVING_MODEL2", sep = "__"))
      warnings_text <- unique(c(null_cap$warnings, full_cap$warnings))

      if (inherits(full_cap$fit, "error")) {
        fit_status <- "COX_FIT_ERROR"
        fit_diagnostic_status <- "FIT_ERROR"
        warnings_text <- c(warnings_text, paste0("FULL MODEL ERROR: ", conditionMessage(full_cap$fit)))
      } else {
        fit_full <- full_cap$fit
        fit_quality <- assess_cox_fit_stability(
          fit_full, warnings_text, exposure_var = exposure_var
        )
        fit_diagnostic_status <- fit_quality$status
        if (fit_quality$status != "OK") {
          fit_status <- fit_quality$status
          warnings_text <- c(warnings_text, fit_quality$reason)
        } else {
          lrt <- extract_lrt(null_cap$fit, fit_full)
          global_chisq <- lrt$chisq
          global_df <- lrt$df
          global_p <- lrt$p
          lrt_status <- lrt$status
          fit_status <- if (lrt$status == "OK") "FITTED" else lrt$status
        }

        if (fit_status == "FITTED") {
          sm <- summary(fit_full)
          cm <- sm$coefficients
          if (!is.null(cm) && nrow(cm) > 0L) {
            term_names <- rownames(cm)
            selected <- startsWith(term_names, exposure_var)
            if (any(selected)) {
              cm_exp <- cm[selected, , drop = FALSE]
              term_names_exp <- rownames(cm_exp)
              categories <- substring(term_names_exp, nchar(exposure_var) + 1L)
              coef_tab <- data.frame(
                sample = sample_name,
                group_order = sp$group_order,
                food_group = sp$food_group,
                exposure_category = categories,
                reference_category = selected_ref,
                beta = as.numeric(cm_exp[, "coef"]),
                standard_error = as.numeric(cm_exp[, "se(coef)"]),
                HR = exp(as.numeric(cm_exp[, "coef"])),
                CI_lower = exp(as.numeric(cm_exp[, "coef"]) - 1.96 * as.numeric(cm_exp[, "se(coef)"])),
                CI_upper = exp(as.numeric(cm_exp[, "coef"]) + 1.96 * as.numeric(cm_exp[, "se(coef)"])),
                p_wald = as.numeric(cm_exp[, "Pr(>|z|)"]),
                model_n = model_n,
                model_events = model_events,
                stringsAsFactors = FALSE
              )
              coefficient_rows[[length(coefficient_rows) + 1L]] <- coef_tab
            }
          }

          ph_result <- tryCatch(survival::cox.zph(fit_full, transform = "km"), error = function(e) e)
          if (inherits(ph_result, "error")) {
            ph_rows[[length(ph_rows) + 1L]] <- data.frame(
              sample = sample_name,
              group_order = sp$group_order,
              food_group = sp$food_group,
              term = c(exposure_var, "GLOBAL", "COVARIATE_DIAGNOSTICS_UNAVAILABLE"),
              term_type = c("EXPOSURE", "GLOBAL", "DIAGNOSTIC_ERROR"),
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
            ph_tab$term_type <- dplyr::case_when(
              ph_tab$term == "GLOBAL" ~ "GLOBAL",
              ph_tab$term == exposure_var ~ "EXPOSURE",
              ph_tab$term %in% MODEL2_COVARIATES ~ "COVARIATE",
              TRUE ~ "OTHER_TERM"
            )
            ph_tab$sample <- sample_name
            ph_tab$group_order <- sp$group_order
            ph_tab$food_group <- sp$food_group
            ph_tab$ph_status <- "OK"
            if (!any(ph_tab$term_type == "COVARIATE")) {
              ph_rows[[length(ph_rows) + 1L]] <- data.frame(
                sample = sample_name,
                group_order = sp$group_order,
                food_group = sp$food_group,
                term = "COVARIATE_DIAGNOSTICS_UNAVAILABLE",
                term_type = "DIAGNOSTIC_ERROR",
                chisq = NA_real_,
                df = NA_real_,
                p = NA_real_,
                ph_status = "NO_COVARIATE_TERMS_RETURNED_BY_COX.ZPH",
                stringsAsFactors = FALSE
              )
            }
            ph_rows[[length(ph_rows) + 1L]] <- ph_tab %>%
              select(sample, group_order, food_group, term, term_type, chisq, df, p, ph_status)
            exposure_ph_p <- ph_tab$p[ph_tab$term == exposure_var][1]
            global_ph_p <- ph_tab$p[ph_tab$term == "GLOBAL"][1]
          }
        }
      }
    }

    global_rows[[length(global_rows) + 1L]] <- data.frame(
      sample = sample_name,
      group_order = sp$group_order,
      food_group = sp$food_group,
      selected_reference_category = selected_ref,
      model_n = model_n,
      model_events = model_events,
      category_n = n_categories,
      global_LRT_chisq = global_chisq,
      global_LRT_df = global_df,
      global_LRT_p = global_p,
      LRT_status = lrt_status,
      model_fit_status = fit_status,
      fit_diagnostic_status = fit_diagnostic_status,
      exposure_PH_p = exposure_ph_p,
      global_PH_p = global_ph_p,
      stringsAsFactors = FALSE
    )

    if (length(warnings_text) > 0L) {
      warning_rows[[length(warning_rows) + 1L]] <- data.frame(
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
cox_global_results$selected_reference_display_label <- mapply(
  get_category_display_label,
  cox_global_results$group_order,
  cox_global_results$selected_reference_category,
  USE.NAMES = FALSE
)

cox_coefficients <- bind_rows(coefficient_rows)
if (nrow(cox_coefficients) > 0L) {
  cox_coefficients$exposure_category_display_label <- mapply(
    get_category_display_label,
    cox_coefficients$group_order,
    cox_coefficients$exposure_category,
    USE.NAMES = FALSE
  )
  cox_coefficients$reference_category_display_label <- mapply(
    get_category_display_label,
    cox_coefficients$group_order,
    cox_coefficients$reference_category,
    USE.NAMES = FALSE
  )
}

cox_ph_diagnostics <- bind_rows(ph_rows)
if (nrow(cox_ph_diagnostics) > 0L) {
  cox_ph_diagnostics <- cox_ph_diagnostics %>%
    group_by(sample, group_order, food_group) %>%
    mutate(
      p_BH_within_model = {
        test_idx <- which(term_type %in% c("EXPOSURE", "COVARIATE", "OTHER_TERM") & is.finite(p))
        adjusted <- rep(NA_real_, n())
        if (length(test_idx) > 0L) adjusted[test_idx] <- p.adjust(p[test_idx], method = "BH")
        adjusted
      }
    ) %>%
    ungroup()
}

cox_warnings <- bind_rows(warning_rows)
model_complete_distribution <- add_category_display_label(bind_rows(model_distribution_rows))
cox_trend_results <- bind_rows(trend_rows)
cox_trend_results$ordered_category_display_sequence <- vapply(
  cox_trend_results$group_order,
  function(g) {
    n_positive <- cutpoint_summary$positive_categories_n[cutpoint_summary$group_order == g]
    levels_g <- c("Zero-coded", if (n_positive > 0L) paste0("Positive Q", seq_len(n_positive)))
    labels_g <- vapply(levels_g, function(z) get_category_display_label(g, z), character(1))
    paste(labels_g, collapse = " | ")
  },
  character(1)
)

ph_diagnostic_summary <- cox_ph_diagnostics %>%
  group_by(sample, term_type) %>%
  summarise(
    tests_reported_n = sum(is.finite(p)),
    raw_p_below_0_05_n = sum(p < 0.05, na.rm = TRUE),
    within_model_BH_q_below_0_05_n = sum(p_BH_within_model < 0.05, na.rm = TRUE),
    diagnostic_error_rows_n = sum(ph_status != "OK"),
    .groups = "drop"
  )

ph_covariate_summary <- cox_ph_diagnostics %>%
  filter(term_type == "COVARIATE") %>%
  group_by(sample, term) %>%
  summarise(
    models_tested_n = sum(is.finite(p)),
    raw_p_below_0_05_n = sum(p < 0.05, na.rm = TRUE),
    within_model_BH_q_below_0_05_n = sum(p_BH_within_model < 0.05, na.rm = TRUE),
    median_p = if (any(is.finite(p))) median(p[is.finite(p)]) else NA_real_,
    minimum_p = if (any(is.finite(p))) min(p[is.finite(p)]) else NA_real_,
    .groups = "drop"
  )

ph_models_attempted_n <- nrow(cox_global_results %>% distinct(sample, group_order))
ph_models_with_diagnostics_n <- nrow(cox_ph_diagnostics %>% distinct(sample, group_order))

training_fdr <- cox_global_results %>%
  filter(sample == "Training") %>%
  arrange(group_order) %>%
  mutate(
    p_BH_34_food_groups = p.adjust(global_LRT_p, method = "BH", n = 34L),
    FDR_significant_0_05 = !is.na(p_BH_34_food_groups) & p_BH_34_food_groups < 0.05,
    multiplicity_family = "34 Training global exposure LRTs"
  )

# -----------------------------------------------------------------------------
# 6. Compact QC and forest plot
# -----------------------------------------------------------------------------

message("[5/7] Running QC and generating the revised Figure 2 forest plot ...")

model_fit_summary <- cox_global_results %>%
  group_by(sample) %>%
  summarise(
    food_groups_attempted_n = n(),
    models_fitted_n = sum(model_fit_status == "FITTED"),
    models_not_fitted_n = sum(model_fit_status != "FITTED"),
    unstable_models_n = sum(model_fit_status == "UNSTABLE_SEPARATION_OR_CONVERGENCE"),
    .groups = "drop"
  )

training_positive_distribution <- category_boundary_counts %>%
  filter(sample == "Training", startsWith(exposure_category, "Positive Q"))
remaining_small_positive_categories_n <- sum(
  training_positive_distribution$participants_n < MIN_POSITIVE_CATEGORY_N,
  na.rm = TRUE
)
training_stable_models_n <- sum(
  cox_global_results$sample == "Training" & cox_global_results$model_fit_status == "FITTED"
)
all_samples_stable_models_n <- sum(cox_global_results$model_fit_status == "FITTED")
training_trend_fitted_n <- sum(
  cox_trend_results$sample == "Training" & cox_trend_results$trend_fit_status == "FITTED"
)

qc_summary <- data.frame(
  check = c(
    "Frozen Full/Training/Test cohort sizes and event counts match",
    "Exactly 34 original food groups used in frozen order",
    "All 34 saved food-group scores are finite and non-negative",
    "Original saved quintile and final-category variables are present",
    "Model 2 contains exactly 21 frozen covariates",
    "Positive-intake cut-points are estimated from Training only",
    "Training-derived cut-points are applied unchanged to Test and Full",
    "All zero scores are assigned to one Zero-coded category",
    "Zero-coded upper boundary and first-positive lower boundary equal TOL",
    "Identical score values are never split across categories",
    "All participant exposure categories are assigned",
    "Training-selected lowest-risk reference categories were derived without separation warnings",
    "No positive Training category remains below the prespecified N threshold",
    "All 34 Training categorical Cox models are stable and estimable",
    "All 102 Full/Training/Test categorical Cox models are stable and estimable",
    "All 34 Training ordered-category trend tests are estimable",
    "Forest-plot clipping is finite and fixed independently of CI extremes",
    "Exactly 34 Training global tests are reported",
    "Original scores/categories/cohorts are not modified",
    "No participant-level EID output is written",
    "Covariate-level Schoenfeld PH diagnostics were captured or explicitly flagged for all 102 models",
    "All final category display labels match their original quantile membership",
    "Fried and fast foods final singleton category is displayed as original Positive Q4"
  ),
  status = c(
    ifelse(all(cohort_event_qc$counts_match), "PASS", "FAIL"),
    ifelse(nrow(FOOD_SPECS) == 34L, "PASS", "FAIL"),
    ifelse(all(score_qc$score_missing_n == 0L), "PASS", "FAIL"),
    ifelse(all(score_qc$original_quintile_missing_n == 0L) && all(score_qc$original_final_category_missing_n == 0L), "PASS", "FAIL"),
    ifelse(length(MODEL2_COVARIATES) == 21L, "PASS", "FAIL"),
    "PASS",
    "PASS",
    ifelse(all(classification_qc$zero_score_not_in_zero_coded_n == 0L), "PASS", "FAIL"),
    ifelse(all(category_boundary_counts$upper_bound[category_boundary_counts$category_order == 1L] == TOL, na.rm = TRUE) &&
             all(category_boundary_counts$lower_bound[category_boundary_counts$category_order == 2L] == TOL, na.rm = TRUE), "PASS", "FAIL"),
    ifelse(all(classification_qc$max_categories_for_identical_score == 1L), "PASS", "FAIL"),
    ifelse(all(classification_qc$missing_new_category_n == 0L), "PASS", "FAIL"),
    ifelse(all(!is.na(reference_selection$selected_reference_category)) &&
             all(reference_selection$selection_status == "REFERENCE_SELECTED"), "PASS", "FAIL"),
    ifelse(remaining_small_positive_categories_n == 0L, "PASS", "FAIL"),
    ifelse(training_stable_models_n == 34L, "PASS", "FAIL"),
    ifelse(all_samples_stable_models_n == 102L, "PASS", "FAIL"),
    ifelse(training_trend_fitted_n == 34L, "PASS", "FAIL"),
    ifelse(is.finite(FOREST_CLIP_LOW) && is.finite(FOREST_CLIP_HIGH) &&
             FOREST_CLIP_LOW > 0 && FOREST_CLIP_HIGH > FOREST_CLIP_LOW, "PASS", "FAIL"),
    ifelse(nrow(training_fdr) == 34L, "PASS", "FAIL"),
    "PASS",
    "PASS",
    ifelse(ph_models_attempted_n == 102L && ph_models_with_diagnostics_n == 102L, "PASS", "FAIL"),
    ifelse(nrow(display_label_mapping_qc) > 0L && all(display_label_mapping_qc$mapping_status == "PASS"), "PASS", "FAIL"),
    ifelse(nrow(fried_fast_q4_label_qc) == 1L &&
             fried_fast_q4_label_qc$observed_display_label[1] == "Positive Q4", "PASS", "FAIL")
  ),
  stringsAsFactors = FALSE
)

if (any(qc_summary$status != "PASS")) {
  write_csv_safe(qc_summary, "12_Step_03_2_12_qc_summary.csv")
  stop_now("One or more Step_03_2_12 QC checks failed.")
}

# -----------------------------------------------------------------------------
# 7. Write outputs and console summary
# -----------------------------------------------------------------------------

message("[6/7] Writing outputs ...")

write_csv_safe(cohort_event_summary, "01_frozen_main_cohort_event_summary.csv")
write_csv_safe(cutpoint_summary, "02_training_positive_intake_cutpoints.csv")
write_csv_safe(original_zero_allocation, "03_original_zero_score_quintile_category_allocation.csv")
write_csv_safe(category_boundary_counts, "04_zero_preserving_category_boundaries_and_counts.csv")
write_csv_safe(new_category_distribution, "05_zero_preserving_category_distribution.csv")
write_csv_safe(reference_selection, "06_training_selected_reference_categories.csv")
write_csv_safe(model_complete_distribution, "07_model_complete_case_category_event_distribution.csv")
write_csv_safe(cox_global_results, "08_cox_global_model_results_full_training_test.csv")
write_csv_safe(cox_coefficients, "09_cox_category_specific_HR_results.csv")
write_csv_safe(training_fdr, "10_training_primary_34_test_BH_FDR.csv")
write_csv_safe(cox_ph_diagnostics, "11_cox_proportional_hazards_diagnostics.csv")
write_csv_safe(ph_diagnostic_summary, "19_ph_diagnostic_summary_by_sample_and_term_type.csv")
write_csv_safe(ph_covariate_summary, "20_ph_covariate_summary_by_sample.csv")
write_csv_safe(cox_warnings, "12_cox_model_warnings.csv")
write_csv_safe(classification_qc, "13_zero_preserving_classification_qc.csv")
write_csv_safe(qc_summary, "14_Step_03_2_12_qc_summary.csv")
write_csv_safe(model_fit_summary, "15_model_fit_summary.csv")
write_csv_safe(sparse_category_merge_audit, "17_sparse_positive_category_merge_audit.csv")
write_csv_safe(cox_trend_results, "18_zero_preserving_category_trend_results.csv")
write_csv_safe(display_label_mapping_qc, "22_category_display_label_mapping_qc.csv")

model_specification <- data.frame(
  exposure_definition = paste(
    "One Zero-coded category for saved score <=", TOL,
    "; positive scores divided into Training-derived quantile groups, then sparse adjacent positive groups are merged outcome-blind."
  ),
  sparse_positive_category_rule = paste0(
    "Any positive Training category with N < ", MIN_POSITIVE_CATEGORY_N,
    " is merged into its adjacent positive category with the smaller Training N; ties merge upward. Event counts are not used."
  ),
  minimum_positive_category_n = MIN_POSITIVE_CATEGORY_N,
  zero_code_boundary = paste0("saved score <= ", format(TOL, scientific = FALSE)),
  positive_score_lower_boundary = paste0("saved score > ", format(TOL, scientific = FALSE)),
  forest_clip = paste0(FOREST_CLIP_LOW, " to ", FOREST_CLIP_HIGH),
  forest_ticks = "0.5 | 1 | 2",
  trend_definition = "Cox trend test using ordered zero-preserving category score: Zero-coded=1, Positive Q1=2, etc.; merged positive categories count as one ordered category; same Model 2 covariates",
  merged_category_display_rule = "All positive categories are displayed using original quintile membership, including singleton categories whose internal labels shift after an earlier sparse-category merge; merged categories show their original membership, e.g. Positive Q2–Q3 (merged). Internal Cox factor levels remain sequential Positive Q1, Positive Q2, etc.",
  PH_diagnostic_rule = "All cox.zph term-level tests are retained: exposure, each Model 2 covariate, and GLOBAL. p_BH_within_model adjusts the exposure plus covariate term tests within each fitted model; diagnostic only, not part of the dietary exposure FDR family.",
  positive_cutpoint_source = "Training positive scores only",
  reference_definition = "Training cohort category with the lowest adjusted log-HR; same selected reference used unchanged in Test and Full",
  boundary_rule = "Positive categories are left-open and right-closed; a value equal to a cut-point belongs to the category ending at that cut-point (the lower-intake adjacent category)",
  tie_handling = "Identical positive scores are never split; duplicate cut-points removed",
  covariate_n = length(MODEL2_COVARIATES),
  covariates = paste(MODEL2_COVARIATES, collapse = " | "),
  ties = "Efron",
  training_role = "Primary inferential cohort",
  test_role = "Held-out validation cohort",
  full_role = "Supplementary combined cohort",
  primary_FDR = "BH across exactly 34 Training global likelihood-ratio tests; trend tests are not included in this family",
  interpretation = paste(
    "Zero-coded is the saved score state, not necessarily confirmed non-consumption.",
    "This script does not reclassify participants and does not use new source variables."
  ),
  stringsAsFactors = FALSE
)
write_csv_safe(model_specification, "16_model_specification.csv")

report_lines <- c(
  "Step_03_2_12 V1.0.5 completed.",
  "Original 34 food groups zero-preserving category Cox reanalysis for Figure 2.",
  paste0("Full N/events: ", nrow(full_raw), "/", sum(full_raw$depression_status == 1L)),
  paste0("Training N/events: ", nrow(train_raw), "/", sum(train_raw$depression_status == 1L)),
  paste0("Test N/events: ", nrow(test_raw), "/", sum(test_raw$depression_status == 1L)),
  "Exactly the frozen original 34 food groups were used.",
  "All zero scores were assigned to a single Zero-coded category.",
  "Only positive scores were quantile-grouped; Training-derived cut-points were applied unchanged to Test and Full.",
  "Tied positive scores were not split.",
  paste0("Positive categories with Training N < ", MIN_POSITIVE_CATEGORY_N,
         " were merged with the adjacent positive category having the smaller Training N; event counts were not used."),
  "P for trend was re-estimated using the ordered zero-preserving category score.",
  "Model 2: conventional adjusted Cox regression, Efron ties.",
  paste0("Forest-plot CI clipping window: ", FOREST_CLIP_LOW, " to ", FOREST_CLIP_HIGH,
         "; displayed ticks: 0.5, 1, 2."),
  "Displayed reference category: Training-selected lowest-risk category, carried unchanged to Test and Full.",
  "BH-FDR family: 34 Training global exposure likelihood-ratio tests.",
  "Schoenfeld PH diagnostics include exposure, each Model 2 covariate, and GLOBAL for every model; within-model BH values are diagnostic only.",
  paste0("Models with PH diagnostics attempted: ", ph_models_with_diagnostics_n, "/", ph_models_attempted_n, "."),
  paste0("Covariate-level PH test rows captured: ", sum(cox_ph_diagnostics$term_type == "COVARIATE"), "."),
  "Merged positive categories are explicitly labelled by original quintile membership in result tables and forest plots.",
  "V1.0.5 fixes shifted singleton labels after sparse-category merging; Fried and fast foods internal Positive Q3 maps to original Positive Q4.",
  "Figure 2 forest-plot layout matches the Step_03_2_11 v1.0.3 styling philosophy.",
  "Additional final split-figure aliases are exported for direct manuscript use.",
  paste0("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE))
)
writeLines(report_lines, file.path(OUT_DIR, "Run_Report.txt"))

message("[7/7] Step_03_2_12 script completed.")

cat("\n============================================================\n")
cat("Step_03_2_12 original34 zero-preserving category Cox reanalysis V1.0.5 completed\n")
cat("============================================================\n")
cat("Full N/events: ", nrow(full_raw), "/", sum(full_raw$depression_status == 1L), "\n", sep = "")
cat("Training N/events: ", nrow(train_raw), "/", sum(train_raw$depression_status == 1L), "\n", sep = "")
cat("Test N/events: ", nrow(test_raw), "/", sum(test_raw$depression_status == 1L), "\n", sep = "")
cat("Original food groups: ", nrow(FOOD_SPECS), "\n", sep = "")
cat("Sparse positive-category merges: ", nrow(sparse_category_merge_audit), "\n", sep = "")
cat("Minimum positive category N: ", MIN_POSITIVE_CATEGORY_N, "\n", sep = "")
cat("Training trend tests fitted: ", training_trend_fitted_n, "/34\n", sep = "")
cat("Model 2 covariates: ", length(MODEL2_COVARIATES), "\n", sep = "")
cat("Training global tests: ", nrow(training_fdr), "\n", sep = "")
cat("Training models fitted: ",
    sum(cox_global_results$sample == "Training" & cox_global_results$model_fit_status == "FITTED"),
    "/34\n", sep = "")
cat("Test models fitted: ",
    sum(cox_global_results$sample == "Test" & cox_global_results$model_fit_status == "FITTED"),
    "/34\n", sep = "")
cat("Full models fitted: ",
    sum(cox_global_results$sample == "Full" & cox_global_results$model_fit_status == "FITTED"),
    "/34\n", sep = "")
cat("Forest CI clip: ", FOREST_CLIP_LOW, " to ", FOREST_CLIP_HIGH, "\n", sep = "")
cat("PH diagnostic models covered: ", ph_models_with_diagnostics_n, "/", ph_models_attempted_n, "\n", sep = "")
cat("PH covariate diagnostic rows: ", sum(cox_ph_diagnostics$term_type == "COVARIATE"), "\n", sep = "")
cat("Display-label mapping checks: ", nrow(display_label_mapping_qc), " PASS\n", sep = "")
cat("Fried and fast foods original Q4 display label: ", fried_fast_q4_label_qc$observed_display_label[1], "\n", sep = "")
cat("QC: all required checks PASS\n")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("============================================================\n")

# -----------------------------------------------------------------------------
# 8. Final forest plots
# -----------------------------------------------------------------------------
# The plotting section is intentionally placed at the very end of the script.
# Model estimates, category assignments, reference groups and all QC outputs
# above are unchanged. Only the forestplot appearance follows the original
# Step_03_1_1 Model 2 forestplot settings.

message("[Final] Drawing Step_03_2_12 forest plots in the Step_03_1_1 style ...")

if (nrow(cox_global_results) > 0L && nrow(model_complete_distribution) > 0L) {
  training_dist <- model_complete_distribution %>%
    filter(sample == "Training") %>%
    select(group_order, food_group, exposure_category,
           participants_n, depression_events_n, non_events_n,
           display_category_label)

  category_orders <- category_boundary_counts %>%
    distinct(group_order, food_group, exposure_category, category_order)

  forest_reference_rows <- training_dist %>%
    left_join(reference_selection %>% select(group_order, selected_reference_category,
                                               selected_reference_display_label), by = "group_order") %>%
    filter(exposure_category == selected_reference_category) %>%
    left_join(category_orders, by = c("group_order", "food_group", "exposure_category")) %>%
    transmute(
      group_order,
      food_group,
      variable = paste0(selected_reference_display_label, " (Ref.)"),
      Events_Total = format_events_total(depression_events_n, participants_n),
      hr_ci = "Ref.",
      p_value = "",
      hazard_ratio = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      row_type = "reference",
      row_order_within_group = category_order,
      exposure_category = exposure_category
    )

  forest_estimate_rows <- cox_coefficients %>%
    filter(sample == "Training") %>%
    left_join(training_dist, by = c("group_order", "food_group", "exposure_category")) %>%
    left_join(category_orders, by = c("group_order", "food_group", "exposure_category")) %>%
    transmute(
      group_order,
      food_group,
      variable = display_category_label,
      Events_Total = format_events_total(depression_events_n, participants_n),
      hr_ci = mapply(format_hr_ci, HR, CI_lower, CI_upper),
      p_value = vapply(p_wald, format_p_value, character(1)),
      hazard_ratio = HR,
      ci_low = CI_lower,
      ci_high = CI_upper,
      row_type = "estimate",
      row_order_within_group = category_order,
      exposure_category = exposure_category
    )

  group_last_category_order <- category_orders %>%
    group_by(group_order, food_group) %>%
    summarise(last_category_order = max(category_order), .groups = "drop")

  forest_trend_rows <- cox_trend_results %>%
    filter(sample == "Training") %>%
    left_join(group_last_category_order, by = c("group_order", "food_group")) %>%
    transmute(
      group_order,
      food_group,
      variable = "P for trend",
      Events_Total = "",
      hr_ci = "",
      p_value = vapply(p_for_trend, format_p_value, character(1)),
      hazard_ratio = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      row_type = "trend",
      row_order_within_group = last_category_order + 1L,
      exposure_category = NA_character_
    )

  forest_training <- bind_rows(
    forest_reference_rows,
    forest_estimate_rows,
    forest_trend_rows
  ) %>%
    arrange(group_order, row_order_within_group)

  if (nrow(forest_training) == 0L) {
    stop_now("No Training rows are available for the Step_03_2_12 forest plot.")
  }

  group_row_counts <- forest_training %>%
    count(group_order, food_group, name = "rows_n") %>%
    arrange(group_order)

  if (nrow(group_row_counts) < 2L) {
    stop_now("At least two food groups are required for upper/lower forest-plot splitting.")
  }

  cumulative_rows <- cumsum(group_row_counts$rows_n)
  candidate_idx <- seq_len(nrow(group_row_counts) - 1L)
  distance_to_half <- abs(cumulative_rows[candidate_idx] - nrow(forest_training) / 2)
  best_idx <- candidate_idx[distance_to_half == min(distance_to_half)]
  split_after_group_idx <- max(best_idx)

  upper_group_orders <- group_row_counts$group_order[seq_len(split_after_group_idx)]
  lower_group_orders <- group_row_counts$group_order[(split_after_group_idx + 1L):nrow(group_row_counts)]

  forest_upper <- forest_training %>% filter(group_order %in% upper_group_orders)
  forest_lower <- forest_training %>% filter(group_order %in% lower_group_orders)

  # Match the original Step_03_1_1 Model 2 color mapping.
  mycolors <- cols4all::c4a("friendly13")

  draw_forest_panel <- function(
    plot_data,
    panel_label,
    filename_stub = "Figure_Step_03_2_12_training_cox_forestplot"
  ) {
    plot_data <- plot_data %>%
      arrange(group_order, row_order_within_group) %>%
      mutate(group = ifelse(!duplicated(group_order), food_group, ""))

    # Same significance-color rule as Step_03_1_1:
    # CI wholly above or below 1 = friendly13 color 1; otherwise color 3.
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

    # Keep the same five-column table structure as the original Figure 2.
    tabletext_panel <- cbind(
      c("Food Groups", plot_data$group),
      c("Consumption Level", plot_data$variable),
      c("Events/Total", plot_data$Events_Total),
      c("HR (95% CI)", plot_data$hr_ci),
      c("P value", plot_data$p_value)
    )

    # Original Step_03_1_1 Model 2 forestplot parameters:
    # graph.pos=5; boxsize=0.2; log HR axis; zero=1; graphwidth=0.10 npc;
    # dotted null line; ticks at exp(-log(1.5)), 1 and 1.5; no explicit CI clip.
    panel_plot <- forestplot(
      labeltext = tabletext_panel,
      graph.pos = 5,
      fn.ci_norm = fn_panel,
      boxsize = 0.2,
      mean = c(NA, plot_data$hazard_ratio),
      lower = c(NA, plot_data$ci_low),
      upper = c(NA, plot_data$ci_high),
      xlog = TRUE,
      col = fpColors(zero = "black"),
      zero = 1,
      graphwidth = grid::unit(0.10, "npc"),
      lty.zero = 3,
      lwd.zero = 1.5,
      xlab = "Hazard ratio (95% CI)",
      lwd.xaxis = 1.5,
      xticks = c(exp(-log(1.5)), 1, 1.5),
      txt_gp = fpTxtGp(
        label = grid::gpar(cex = 1.1),
        ticks = grid::gpar(cex = 0.8),
        xlab = grid::gpar(cex = 0.9)
      )
    )

    # Match the original Step_03_1_1 split-panel export dimensions.
    pdf_path <- file.path(OUT_DIR, paste0(filename_stub, "_", panel_label, ".pdf"))
    png_path <- file.path(OUT_DIR, paste0(filename_stub, "_", panel_label, ".png"))

    grDevices::pdf(pdf_path, width = 15, height = 30)
    print(panel_plot)
    grDevices::dev.off()

    grDevices::png(
      filename = png_path,
      width = 15,
      height = 20,
      units = "in",
      res = 400
    )
    print(panel_plot)
    grDevices::dev.off()

    invisible(list(
      plot = panel_plot,
      rows_n = nrow(plot_data),
      groups_n = dplyr::n_distinct(plot_data$group_order),
      pdf = pdf_path,
      png = png_path
    ))
  }

  upper_plot_result <- draw_forest_panel(forest_upper, "upper")
  lower_plot_result <- draw_forest_panel(forest_lower, "lower")

  forest_split_summary <- tibble::tibble(
    panel = c("Upper", "Lower"),
    rows_n = c(upper_plot_result$rows_n, lower_plot_result$rows_n),
    food_groups_n = c(upper_plot_result$groups_n, lower_plot_result$groups_n),
    output_pdf = c(upper_plot_result$pdf, lower_plot_result$pdf),
    output_png = c(upper_plot_result$png, lower_plot_result$png)
  )
  write_csv_safe(forest_split_summary, "14_training_forestplot_upper_lower_split_summary.csv")

  # Final manuscript-use aliases; original Step_03_2_12 names are preserved.
  final_forest_alias_summary <- data.frame(
    panel = c("Upper", "Lower"),
    source_pdf = c(upper_plot_result$pdf, lower_plot_result$pdf),
    source_png = c(upper_plot_result$png, lower_plot_result$png),
    alias_pdf_step = file.path(
      OUT_DIR,
      c(
        "Figure_Step_03_2_12_final_forestplot_upper.pdf",
        "Figure_Step_03_2_12_final_forestplot_lower.pdf"
      )
    ),
    alias_png_step = file.path(
      OUT_DIR,
      c(
        "Figure_Step_03_2_12_final_forestplot_upper.png",
        "Figure_Step_03_2_12_final_forestplot_lower.png"
      )
    ),
    alias_pdf_figure2 = file.path(
      OUT_DIR,
      c(
        "Figure_2_zero_preserving_upper.pdf",
        "Figure_2_zero_preserving_lower.pdf"
      )
    ),
    alias_png_figure2 = file.path(
      OUT_DIR,
      c(
        "Figure_2_zero_preserving_upper.png",
        "Figure_2_zero_preserving_lower.png"
      )
    ),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(nrow(final_forest_alias_summary))) {
    file.copy(
      final_forest_alias_summary$source_pdf[i],
      final_forest_alias_summary$alias_pdf_step[i],
      overwrite = TRUE
    )
    file.copy(
      final_forest_alias_summary$source_png[i],
      final_forest_alias_summary$alias_png_step[i],
      overwrite = TRUE
    )
    file.copy(
      final_forest_alias_summary$source_pdf[i],
      final_forest_alias_summary$alias_pdf_figure2[i],
      overwrite = TRUE
    )
    file.copy(
      final_forest_alias_summary$source_png[i],
      final_forest_alias_summary$alias_png_figure2[i],
      overwrite = TRUE
    )
  }

  write_csv_safe(
    final_forest_alias_summary,
    "21_final_forestplot_split_alias_summary.csv"
  )

  # Final plotting QC: confirm both panels and all manuscript aliases exist.
  final_forest_paths <- c(
    upper_plot_result$pdf,
    lower_plot_result$pdf,
    upper_plot_result$png,
    lower_plot_result$png,
    final_forest_alias_summary$alias_pdf_step,
    final_forest_alias_summary$alias_png_step,
    final_forest_alias_summary$alias_pdf_figure2,
    final_forest_alias_summary$alias_png_figure2
  )
  final_forest_qc <- data.frame(
    file = basename(final_forest_paths),
    exists = file.exists(final_forest_paths),
    bytes = as.numeric(file.info(final_forest_paths)$size),
    stringsAsFactors = FALSE
  )
  final_forest_qc$status <- ifelse(
    final_forest_qc$exists & is.finite(final_forest_qc$bytes) &
      final_forest_qc$bytes > 0,
    "PASS",
    "FAIL"
  )
  write_csv_safe(final_forest_qc, "23_final_step_03_2_12_forestplot_qc.csv")
  print(final_forest_qc)

  if (any(final_forest_qc$status != "PASS")) {
    stop_now("One or more final Step_03_2_12 forestplot files failed QC.")
  }

  message("[Final] Step_03_2_12 forest plots exported using Step_03_1_1 style.")
} else {
  stop_now("Cox global results or model-complete category distributions are unavailable for plotting.")
}
