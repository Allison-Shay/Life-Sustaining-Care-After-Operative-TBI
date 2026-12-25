library(survival)

run_timing <- function(d, form = ps_formula) {

  timing <- d %>%
    filter(
      !missing_surgery_time,
      surgery_hours >= 0,
      discharge_hours > surgery_hours,
      hospdischargedisposition %in% 1:99,
      (withdrawallst == 2 & is.na(wlsi_hours)) |
      (withdrawallst == 1 &
       wlsi_hours > surgery_hours &
       wlsi_hours <= discharge_hours)
    ) %>%
    mutate(
      group = minority,
      exit = round(discharge_hours - surgery_hours, 7),
      wt = ifelse(is.na(wlsi_hours), Inf,
                  round(wlsi_hours - surgery_hours, 7))
    )

  timing <- transform_analysis_vars(timing)

  timing_match <- matchit(
    form,
    data = timing,
    method = "nearest",
    ratio = 1,
    caliper = 0.2,
    exact = ~ gcs_cat
  )

  m <- match.data(timing_match) %>%
    mutate(
      pair = as.integer(subclass),
      time = pmin(exit, wt),
      event = wt <= exit,
      state = case_when(
        event ~ "WLSI",
        hospdischargedisposition == 5 ~ "Death",
        TRUE ~ "Discharge"
      ),
      state = factor(
        state,
        levels = c("Censored", "WLSI", "Death", "Discharge")
      )
    )

  stopifnot(all(table(m$pair, m$group) == 1))

  curves <- map_dfr(0:1, function(i) {

    x <- filter(m, group == i)

    fit <- survfit(
      Surv(time, state) ~ 1,
      data = x,
      se.fit = FALSE
    )

    hours <- seq(0, 720, by = 6)

    incidence <- c(0, fit$pstate[, "WLSI"])[
      1 + findInterval(hours, fit$time)
    ]

    data.frame(
      group = if (i == 0) "White" else "Non-White",
      days = hours / 24,
      incidence = 100 * incidence
    )
  })

  results <- map_dfr(c(72, 720), function(h) {

    white <- m %>%
      filter(group == 0) %>%
      arrange(pair)

    nonwhite <- m %>%
      filter(group == 1) %>%
      arrange(pair)

    a <- as.numeric(white$event & white$time <= h)
    b <- as.numeric(nonwhite$event & nonwhite$time <= h)

    rd <- mean(b) - mean(a)
    se <- sd(b - a) / sqrt(length(a))

    data.frame(
      hours = h,
      White = 100 * mean(a),
      NonWhite = 100 * mean(b),
      difference = 100 * rd,
      lower = 100 * (rd - 1.96 * se),
      upper = 100 * (rd + 1.96 * se),
      p = 2 * pnorm(-abs(rd / se))
    )
  })

  balance <- bal.tab(
    timing_match, binary = "std", un = TRUE
  )
