# Simulation study.  Usage: Rscript simulation.R <scenario A-F> <subjects per arm> [replicates] [cores]
#   A Markov, independent censoring            B shared frailty (non-Markov), independent censoring
#   C Markov, censoring depends on the state   D shared frailty and state-dependent censoring
#   E real colon-cancer patients resampled, staggered entry   F same patients, dropout more frequent after recurrence
library(parallel)
suppressMessages({
  source("global.R")
  source("phase_path.R")
})
arg <- commandArgs(TRUE)
sc <- arg[1]
n <- as.integer(arg[2])
R <- as.integer(c(arg[3], 2000)[1 + is.na(arg[3])])
cores <- as.integer(c(arg[4], 16)[1 + is.na(arg[4])])

m <- 260L
r <- c(2L, 1L, 0L)
unit <- 0.5 # 260 weeks; utility 1 well, 0.5 ill, 0 dead
dead <- c(FALSE, FALSE, TRUE)
H <- list(Control = matrix(c(0, .020, 0, .010, 0, 0, .0008, .0080, 0), 3), Treated = matrix(c(0, .022, 0, .007, 0, 0, .0008, .0065, 0), 3))
W <- matrix(c(0L, 0L, 0L, 1L, 0L, 0L, 1L, 1L, 0L), 3) # frailty multiplies worsening transitions
start <- c(.8, .2, 0)
frail <- sc %in% c("B", "D")
cens <- if (sc %in% c("A", "B")) c(.003, .003, 0) else c(.002, .008, 0)
cut <- c(52, 130, 208)

# E, F: patients whose five-year outcome is known, on a weekly grid; two transitions in one week are merged into one
real <- sc %in% c("E", "F")
if (real) {
  full <- as.numeric(as.character(out[Complete5y == "1", id]))
  pop <- lapply(c(Control = "Observation", Treated = "Levamisole + 5-FU"), function(x) {
    w <- out.long[Trial == "Colon cancer" & Arm == x & id %in% full, .(id, state, entry = as.integer(ceiling(entry / 7)), exit = as.integer(ceiling(exit / 7)), to)]
    w[, skip := exit == entry & to > 0][, to := fifelse(shift(skip, -1, fill = FALSE), shift(to, -1, fill = 0L), to), by = id]
    w <- w[skip == FALSE & entry <= m][exit > m | entry == m, `:=`(exit = m, to = 0L)]
    w[order(id, entry, exit), .(id = rleid(id) - 1L, state, entry, exit, to)]
  })
}
# draw n patients with replacement and censor them: C ~ U(26, 416) weeks (E) or weekly dropout .001 disease-free, .010 after recurrence (F)
draw <- function(w) {
  pick <- data.table(id = sample(uniqueN(w$id), n, TRUE) - 1L, new = seq_len(n) - 1L)
  s <- w[pick, on = "id", allow.cartesian = TRUE][, .(id = new, state, entry, exit, to)]
  if (sc == "E") {
    s[, C := as.integer(ceiling(runif(1, 26, 416))), by = id]
  } else {
    s[, C := pmax(entry, 1L) + as.integer(rgeom(.N, c(.001, .010, .5)[state]))][C >= exit | (to == 0L & exit >= m & C >= m), C := .Machine$integer.max]
    s[, C := min(C), by = id]
  }
  s <- s[entry <= C][C < exit | entry == C, `:=`(exit = pmin(exit, C), to = 0L)]
  s[, .(id, state, entry, exit, to)][order(id, entry, exit)]
}

# truth: exact path sum given the frailty z; for B and D integrated numerically over its Exp(1) density (Simpson rule)
N <- nextn(max(r) * m + 1L)
u <- 2 * pi * (0:(N - 1)) / N
z <- if (frail) seq(0, 30, length.out = 601) else 1
wz <- if (frail) {
  s <- rep(c(2, 4), length.out = 601)
  s[c(1, 601)] <- 1
  s[seq(2, 600, 2)] <- 4
  s[seq(3, 599, 2)] <- 2
  s * (z[2] - z[1]) / 3 * exp(-z)
} else {
  1
}
truth <- lapply(H, function(h) {
  ph <- mclapply(seq_along(z), function(i) {
    Hz <- h * ifelse(W == 1, z[i], 1)
    dL <- c(rep(0, 9), rep(as.vector(Hz), m))
    rowSums(path_sum(dL, r, matrix(0, 3, 3), start, u, m)) * wz[i]
  }, mc.cores = cores)
  p <- Re(fft(Reduce(`+`, ph))) / N
  p / sum(p)
})
if (real) truth <- lapply(pop, function(w) w[, sum(r[state] * (exit - entry)), by = id][, tabulate(V1 + 1, N) / .N]) # known: everyone was followed for five years
a <- (0:(N - 1)) * unit
win <- function(p1, p0) sum(p1 * (cumsum(p0) - p0 / 2))
true <- c(sapply(cut, function(x) sum(truth$Control[a > x])), sum(a * truth$Control), 0, win(truth$Treated, truth$Control))
target <- c(paste0("S", cut), "mean", "W1", "win")
true.med <- a[which(cumsum(truth$Control) >= 0.5 - 1e-9)[1]]

one <- function(k) {
  set.seed(1e5 * match(sc, LETTERS) + 1e7 * (n == 500) + k)
  s <- if (real) lapply(pop, draw) else lapply(H, function(h) as.data.table(sim_history(sample(1:3, n, TRUE, start), h, W, if (frail) rexp(n) else rep(1, n), cens, dead, m)))
  f <- suppressWarnings(lapply(c(marginal = FALSE, state = TRUE), function(b) lapply(s, phase_fit, m = m, r = r, absorbing = dead, unit = unit, by_state = b)))
  # Kaplan-Meier on the accumulated scale = path sum of a two-state process run on the wrong clock
  km <- lapply(f$marginal, function(x) phase_fit(x$obs[, .(id, state = 1L, entry = 0L, exit = as.integer(acc), to = fifelse(done, 2L, 0L))], m * max(r), c(1L, 0L), c(FALSE, TRUE), dr = FALSE))
  # Zhao-Tsiatis estimator and one-step estimator of van der Laan and Hubbard, with common and with state-specific censoring weights.
  # Variants with state-specific weights (Supplement S10): zt_fixed one set of weights for all thresholds, zt_known follow-up until the threshold is
  # passed or out of reach, zt_improved estimator (4) of Zhao and Tsiatis (1999) (zt_improved_c: the same with common weights, as published),
  # os_state1 working model restricted to patients who have not passed the threshold, os_state3 also within thirds of the outcome so far
  wt <- list(
    zt_marginal = function(x, h) zt_fit(f$marginal[[x]], h), zt_state = function(x, h) zt_fit(f$state[[x]], h),
    os_marginal = function(x, h) os_fit(f$marginal[[x]], h), os_state = function(x, h) os_fit(f$state[[x]], h),
    zt_fixed = function(x, h) zt_fit(f$state[[x]], h, refit = FALSE), zt_known = function(x, h) zt_fit(f$state[[x]], h, known = TRUE),
    zt_improved = function(x, h) zt_fit(f$state[[x]], h, improved = TRUE), zt_improved_c = function(x, h) zt_fit(f$marginal[[x]], h, improved = TRUE),
    os_state1 = function(x, h) os_fit(f$state[[x]], h, 1L), os_state3 = function(x, h) os_fit(f$state[[x]], h, 3L)
  )
  P <- c(list(naive = lapply(km, `[[`, "p")), lapply(wt, function(g) lapply(c(Control = "Control", Treated = "Treated"), function(x) g(x, a)$p)), list(
    path = lapply(f$marginal, `[[`, "p"), dr_marginal = lapply(f$marginal, `[[`, "p_dr"), dr_state = lapply(f$state, `[[`, "p_dr"), dr_monotone = lapply(f$state, function(x) monotone(x$p_dr))
  ))
  IF <- list(naive = lapply(km, `[[`, "IF"), path = lapply(f$marginal, `[[`, "IF"), dr_marginal = lapply(f$marginal, `[[`, "IF_dr"), dr_state = lapply(f$state, `[[`, "IF_dr"))
  mk <- markov_check(f$marginal$Control, 300)$p
  med <- lapply(c("path", "dr_marginal", "dr_state"), function(e) { # median and whether its 95% confidence interval contains the true value, as in analysis.R
    p <- cumsum(P[[e]]$Control)
    v <- 1.96 * sqrt(colSums(t(apply(IF[[e]]$Control, 1, cumsum))^2)) / n
    q <- sapply(list(p, p + v, p - v), function(x) a[which(sort(x) >= 0.5 - 1e-9)[1]])
    data.table(scenario = sc, n = n, rep = k, estimator = e, target = c("median", "median_in"), true = c(true.med, 1), est = c(q[1], q[2] <= true.med & (is.na(q[3]) | q[3] >= true.med)), se = NA_real_)
  }) %>% rbindlist()
  res <- rbindlist(lapply(names(P), function(e) {
    p0 <- P[[e]]$Control
    p1 <- P[[e]]$Treated
    est <- c(sapply(cut, function(x) sum(p0[a > x])), sum(a * p0), sum(abs(cumsum(p0) - cumsum(truth$Control))) * unit, win(p1, p0))
    h <- cbind(sapply(cut, function(x) as.numeric(a > x)), a)
    h1 <- cumsum(p0) - p0 / 2
    h0 <- 1 - cumsum(p1) + p1 / 2 # win probability is linear in each arm
    se <- if (e == "dr_monotone") NA_real_ else if (e %in% names(IF)) { # no standard error for the sorted curve
      c(sqrt(colSums((IF[[e]]$Control %*% h)^2)) / n, NA, sqrt(sum((IF[[e]]$Treated %*% h1)^2) + sum((IF[[e]]$Control %*% h0)^2)) / n)
    } else {
      v <- wt[[e]]("Control", cbind(h, h0))$se
      c(v[1:4], NA, sqrt(v[5]^2 + wt[[e]]("Treated", h1)$se^2))
    }
    data.table(scenario = sc, n = n, rep = k, estimator = e, target = target, true = true, est = est, se = se)
  })) %>% rbind(med, data.table(
    scenario = sc, n = n, rep = k, estimator = c("markov_check", "lost", "subst"), target = c("p", "max", "max"), true = NA,
    est = c(mk, max(sapply(f$state, `[[`, "lost")), max(sapply(f$state, `[[`, "subst"))), se = NA
  ))
  list(res = res, curve = sapply(P, function(p) 1 - cumsum(p$Control))[a < m, ]) # estimated P(A > a) at every lattice value, control arm
}
run <- mclapply(seq_len(R), one, mc.cores = cores)
saveRDS(rbindlist(lapply(run, `[[`, "res")), sprintf("results/sim_%s_%d.rds", sc, n))

# bias over the whole curve (control arm): mean over the replicates at every lattice value, with its Monte Carlo standard error
tr <- (1 - cumsum(truth$Control))[a < m]
s1 <- Reduce(`+`, lapply(run, function(x) x$curve - tr))
s2 <- Reduce(`+`, lapply(run, function(x) (x$curve - tr)^2))
curve <- data.table(scenario = sc, n = n, estimator = rep(colnames(s1), each = nrow(s1)), a = rep(a[a < m], ncol(s1)), true = rep(tr, ncol(s1)), bias = as.vector(s1) / R, mcse = as.vector(sqrt(pmax(s2 / R - (s1 / R)^2, 0) / R)))
saveRDS(curve, sprintf("results/curve_%s_%d.rds", sc, n))
