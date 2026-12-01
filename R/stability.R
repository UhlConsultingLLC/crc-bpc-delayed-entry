# The stability rule for left-truncated curves (plan section 6). A corrected KM curve is unstable
# while few patients have entered: one early death among two or three at risk moves the whole curve.
#
#   t*(g): the earliest time at which group g's corrected risk set reaches 20 patients.
#   If any death in group g comes at or before t*(g), the conditional contrast becomes co-primary for
#   that group: naive and corrected survival, both conditional on surviving to t*(g).
#
# A curve conditional on surviving to t is the KM curve of the patients still followed after t, with
# nobody at risk before t: in the naive pass everyone starts at t; in the corrected pass each starts at
# the later of their entry and t. The median and 3-year RMST of that curve, measured from diagnosis like
# every other summary here, then come from the same functions as passes 1 and 2 (R/passes.R).
#
#   source("R/passes.R"); source("R/bias.R"); source("R/stability.R")
#   s <- stability(cohort)                 # t* and the deaths before it, for each group
#   conditional_estimates(cohort, s)
STABLE_RISK_SET <- 20L     # plan section 6

# The corrected risk set at time t: patients who have entered (entry < t) and are still followed
# (exit >= t). The same (entry, exit] rule as survival.
risk_set <- function(d, t) sum(d$entry_day < t & d$exit_day >= t)

# t*: the earliest time the corrected risk set reaches STABLE_RISK_SET. The risk set grows just after
# each entry, so t* is an entry day: the first one after which enough patients are at risk. NA if the
# risk set never gets there.
t_star <- function(d, size = STABLE_RISK_SET) {
  for (e in sort(unique(d$entry_day))) {
    if (sum(d$entry_day <= e & d$exit_day > e) >= size) return(e)
  }
  NA_real_
}

# For each genotype group: its t* (in days), the risk set at its first death, how many deaths come at or
# before t*, and whether the conditional contrast is co-primary. Exact counts: for checking.
stability <- function(cohort) {
  x <- analysis_frame(cohort)
  do.call(rbind, lapply(levels(x$group), function(g) {
    d <- x[x$group == g, ]
    ts <- t_star(d)
    deaths <- sort(d$exit_day[d$event == 1])
    early <- if (is.na(ts)) length(deaths) else sum(deaths <= ts)
    data.frame(group = g, patients = nrow(d), t_star_days = ts,
               risk_set_at_first_death = if (length(deaths)) risk_set(d, deaths[1]) else NA_integer_,
               deaths_by_t_star = early, co_primary = !is.na(ts) & early > 0)
  }))
}

# The groups whose corrected risk set never reaches STABLE_RISK_SET (plan section 6): their corrected
# curves are unstable throughout and have no t*, so their own bias estimates (passes 1 and 2, and 3b)
# are described, not labeled (`unstable` in bias_table, R/bias.R).
unstable_groups <- function(stab) stab$group[is.na(stab$t_star_days)]

# The cohort for curves conditional on surviving to `ts`: patients still followed after ts, entering at
# ts (naive) or at the later of their entry and ts (corrected). Both are then fitted in counting-process
# form, Surv(entry_day, exit_day, event).
condition_on <- function(d, ts, pass) {
  x <- d[d$in_analysis & d$exit_day > ts, ]
  x$entry_day <- if (pass == "naive") rep(ts, nrow(x)) else pmax(x$entry_day, ts)
  x
}

# The conditional median and 3-year RMST, in months, for each group with a t*, both passes. Rows have
# pass "conditional naive" or "conditional corrected". No CIs: the plan's intervals come from the bootstrap.
conditional_estimates <- function(cohort, stab) {
  x <- analysis_frame(cohort)
  rows <- list()
  for (i in which(!is.na(stab$t_star_days))) {
    g <- stab$group[i]
    for (p in PASSES) {
      d <- condition_on(x[x$group == g, ], stab$t_star_days[i], p)
      fit <- survival::survfit(survival::Surv(entry_day, exit_day, event) ~ 1, data = d, conf.type = "none")
      m <- within_cap(unname(stats::quantile(fit, probs = 0.5, conf.int = FALSE)))
      rows[[length(rows) + 1]] <- data.frame(pass = paste("conditional", p), quantity = c("median", "rmst_3y"),
                                             group = g, years = NA_real_,
                                             value = c(m, rmst_days(fit)) / DAYS_PER_MONTH, n_risk = NA_real_)
    }
  }
  do.call(rbind, rows)
}

# The conditional contrasts: naive minus corrected conditional median and RMST, for each group.
conditional_bias <- function(est) {
  val <- function(p, q, g) {
    v <- est$value[est$pass == paste("conditional", p) & est$quantity == q & est$group == g]
    if (length(v) == 1) v else NA_real_
  }
  groups <- unique(est$group)
  do.call(rbind, lapply(groups, function(g) data.frame(
    pass = "conditional bias", quantity = c("median_diff", "rmst_diff"), group = g, years = NA_real_,
    value = c(val("naive", "median", g) - val("corrected", "median", g),
              val("naive", "rmst_3y", g) - val("corrected", "rmst_3y", g)), n_risk = NA_real_)))
}

# t* as rows of the long estimates table, so the Python re-derivation can check it too.
stability_rows <- function(stab) {
  rbind(data.frame(pass = "stability", quantity = "t_star_days", group = stab$group, years = NA_real_,
                   value = stab$t_star_days, n_risk = NA_real_),
        data.frame(pass = "stability", quantity = "deaths_by_t_star", group = stab$group, years = NA_real_,
                   value = stab$deaths_by_t_star, n_risk = NA_real_))
}

# The bootstrap for the conditional contrasts. t* and which groups are co-primary are set once, from the
# analysis cohort, and kept in every resample, like the other design decisions.
bootstrap_conditional <- function(cohort, stab, resamples = BOOT_RESAMPLES, seed = BOOT_SEED) {
  x <- analysis_frame(cohort)
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  out <- lapply(seq_len(resamples), function(b) {
    xb <- x[sample.int(nrow(x), nrow(x), replace = TRUE), ]
    est <- conditional_bias(conditional_estimates(xb, stab))
    data.frame(resample = b, quantity = est$quantity, group = est$group, value = est$value)
  })
  do.call(rbind, out)
}

# The conditional contrasts with intervals and labels. A group whose conditional contrast isn't
# co-primary is described only; a co-primary one is labeled against the same bars as the primary contrasts.
# A group D1 described (`described`: described_groups(d1), R/bias.R) stays described whatever t* shows.
conditional_table <- function(bias, boot, stab, described = character()) {
  t <- bias_table(bias, boot, data.frame(comparison = character(), decision = character()), described = described)
  no_death <- t$group %in% stab$group[!stab$co_primary] & !(t$group %in% described)
  t$label[no_death] <- "described: no death before t*"
  t$co_primary <- t$group %in% stab$group[stab$co_primary] & !(t$group %in% described)
  t
}
