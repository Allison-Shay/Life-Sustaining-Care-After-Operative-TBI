sensitivity <- function(model) {
  cohort <- apply_analytic_filters(raw_df, require_center = FALSE)
  form <- ps_formula
  if (model == "Omit") {
    form <- update(form, . ~ . - verificationlevel - statedesignation)
  } else {
    cohort <- cohort %>%
      mutate(across(c(verificationlevel, statedesignation),
                    ~replace_na(as.character(.x), "Missing")))
  }
  timed <- timing(cohort, form, model)
  cohort <- cohort %>%
    mutate(across(c(icpparench, icpevdrain, trach, gastro), ~replace_na(.x, 0)),
           mort = ifelse(hospdischargedisposition %in% 1:99, as.integer(hospdischargedisposition == 5), NA),
           ltch = ifelse(hospdischargedisposition %in% 1:99, as.integer(hospdischargedisposition == 12), NA),
           wlsi = ifelse(withdrawallst %in% 1:2, as.integer(withdrawallst == 1), NA)) %>%
    transform_analysis_vars()
  fit <- matchit(form, data = cohort, method = "nearest", ratio = 1,
                 caliper = 0.2, exact = ~gcs_cat)
  m <- as.data.frame(match.data(fit))
  balance <- bal.tab(fit, binary = "std", un = TRUE)$Balance
  binary <- c("icpparench", "icpevdrain", "trach", "gastro", "mort", "ltch", "wlsi")
  continuous <- c("finaldischargedays", "totaliculos", "totalventdays", "tbicerebralmonitordays")
  results <- map_dfr(c(binary, continuous), function(v) {
    x <- m[!is.na(m[[v]]), ]
    f <- reformulate("minority", v)
    if (v %in% binary) {
      ct <- run_rr_cluster(f, x, x$subclass)[2, ]
      est <- c(exp(ct[1]), exp(ct[1] - 1.96 * ct[2]), exp(ct[1] + 1.96 * ct[2]), ct[4])
    } else {
      est <- summary(lm_robust(f, data = x, clusters = subclass))$coefficients[
        2, c("Estimate", "CI Lower", "CI Upper", "Pr(>|t|)")]
    }
    tibble(model = model, eligible = nrow(cohort), pairs = nrow(m) / 2,
           maxSMD = max(abs(balance$Diff.Adj)), outcome = v, n = nrow(x),
           estimate = est[1], lower = est[2], upper = est[3], p = est[4])
  })
  list(results = results, timing = timed$results)
}

models <- map(c("Omit", "Categories"), sensitivity)
write_csv(map_dfr(models, "results"), file.path(output_dir, "sensitivity.csv"))
write_csv(map_dfr(models, "timing"), file.path(output_dir, "sensitivity_timing.csv"))
