# Phase-weighted path integral for the distribution of an accumulated health outcome
library(data.table)
library(magrittr)
library(Rcpp)
sourceCpp("phase_path.cpp")

# soj: one row per sojourn, sorted by id and entry.  id = 0,1,...,n-1; state, to = 1..K (to = 0: end of observation);
#      entry, exit = integer days, already cut at the horizon m.
# r:   reward per day of each state, cost: reward per transition (K x K); nonnegative integer multiples of `unit` (days),
#      e.g. utilities 1, 0.5, 0 -> r = c(2, 1, 0), unit = 0.5
# absorbing: which states are never left (a state with reward 0 need not be absorbing)
# by_state:  FALSE = one censoring distribution for everybody, TRUE = a separate censoring hazard in every state
# parts:     TRUE = also the difference p_dr - p by type of transition (Theorem 1): matrix `part` with one column "x>y" per transition
phase_fit <- function(soj, m, r, absorbing, unit = 1, cost = matrix(0, length(r), length(r)), by_state = FALSE, dr = TRUE, infl = TRUE, threads = 1, parts = FALSE) {
  K <- length(r)
  stopifnot(length(absorbing) == K, c(r, cost) >= 0, c(r, cost) %% 1 == 0)
  s <- soj[, .(id, state, entry, exit, to)]
  end <- s[id != shift(id, -1, fill = -1L)][to > 0L][!absorbing[to]] # last row leads to a state that can be left: observation ended on that day
  if (nrow(end)) s <- rbind(s, end[, .(id, state = to, entry = exit, exit, to = 0L)])[order(id, entry, exit)]
  stopifnot(s$id == rleid(s$id) - 1L) # sorted, and no patient missing
  first <- match(s$id, s$id)
  n <- uniqueN(s$id)
  stopifnot(s[first == .I, !any(exit == 0 & !absorbing[state])]) # everybody is observed on day 1
  N <- nextn((max(r) + max(cost)) * m + 1L)
  one <- rep(1, nrow(s))
  na <- with(s, na_increments(state, entry, exit, to, one, K, m))
  ch <- with(s, censor_hazard(state, entry, exit, to, one, absorbing, K, m, by_state))
  pi0 <- tabulate(s$state[first == seq_len(nrow(s))], K) / n
  inc <- r[s$state] * (s$exit - s$entry) + ifelse(s$to > 0, cost[cbind(s$state, pmax(s$to, 1L))], 0)
  a0 <- cumsum(inc) - inc
  a0 <- a0 - a0[first]
  j <- 0:(N %/% 2)
  u <- 2 * pi * j / N
  f <- with(s, phase_estimate(id, state, entry, exit, to, a0, n, na$Y, na$dL, pi0, r, cost, absorbing, ch$lam, ch$risk, ch$pooled, u, m, dr, infl, threads, parts))
  full <- function(z) if (is.matrix(z)) cbind(z, Conj(z[, rev(seq_len(N - length(j)) + 1L), drop = FALSE])) else c(z, Conj(z[rev(seq_len(N - length(j)) + 1L)]))
  inv <- function(z) if (is.matrix(z)) Re(t(mvfft(t(full(z))))) / N else Re(fft(full(z))) / N # finite Fourier inversion, exact on the lattice
  out <- list(a = (0:(N - 1)) * unit, N = N, n = n, u = u / unit, phi = f$phi, p = inv(f$phi), dL = na$dL, Y = na$Y, pi0 = pi0, lamC = ch$lam, by_state = by_state, absorbing = absorbing, r = r, cost = cost, soj = s)
  if (infl) out$IF <- inv(f$IF)
  if (dr) {
    out$phi_dr <- f$phi_dr
    out$p_dr <- inv(f$phi_dr)
    if (infl) out$IF_dr <- inv(f$IF_dr)
    if (parts) {
      e <- CJ(y = seq_len(K), x = seq_len(K))[x != y & !absorbing[x]] # columns of f$part in the order x + K * (y - 1)
      z <- matrix(f$part, length(j))
      out$part <- matrix(as.numeric(unlist(lapply(e$x + K * (e$y - 1L), function(k) inv(z[, k])))), N, nrow(e), dimnames = list(NULL, e[, paste(x, y, sep = ">")]))
    }
  }
  # outcome accumulated by the end of observation, and whether it is complete (absorbed or followed to m)
  out$obs <- s[, .(id, inc, exit, to)][, .(acc = sum(inc), end = last(exit), done = last(to) > 0 | last(exit) >= m), by = id]
  # identification: probability mass in a state in which nobody is under observation (its later transitions are set to 0), and state-days on which
  # everybody at risk is censored (the hazard pooled over the states is used)
  out$occ <- f$occ # estimated occupation probabilities, same layout as Y (state, day 0..m)
  out$lost <- max(0, f$occ[na$Y == 0 & !rep(absorbing, m + 1)])
  out$subst <- ch$subst
  if (out$lost > 1e-10) warning(sprintf("no patient under observation in a state with estimated probability %.3g: later transitions are not identified", out$lost))
  out
}
# Zhao-Tsiatis estimator for the data and the type of weights (common or by state) of fit f, state rewards only: distribution p on the same
# lattice and standard errors of the functionals in the columns of H.  refit = TRUE: original estimator, censoring distribution estimated for
# every threshold from the follow-up until it is passed; FALSE: the weights of f for all thresholds (doubly robust estimator without the future).
# known = TRUE: the follow-up used for a threshold also ends when the threshold is out of reach.  improved = TRUE: estimator (4) of Zhao and Tsiatis
# (1999) with the outcome accumulated so far as auxiliary variable.  Standard errors: delta method with estimated weights
zt_fit <- function(f, H, refit = TRUE, known = FALSE, improved = FALSE) {
  stopifnot(f$cost == 0, f$r[f$absorbing] == 0) # rewards for time in a state only, none after absorption
  m <- as.integer(length(f$lamC) / length(f$r)) - 1L
  z <- if (refit) {
    with(f$soj, zhao_tsiatis_refit(id, state, entry, exit, to, f$r, f$absorbing, f$n, m, f$by_state, diff(as.matrix(H)), known, improved))
  } else {
    with(f$soj, zhao_tsiatis(id, state, entry, exit, to, f$r, f$absorbing, f$lamC, f$n, m, f$by_state, diff(as.matrix(H))))
  }
  list(p = -diff(c(1, z$surv, 0)), se = sqrt(colSums(z$IF^2)) / f$n)
}
# one-step estimator of van der Laan and Hubbard (1999) with the censoring hazards of fit f, same output; standard errors from their eq. (12).
# groups = 0: working model with the current state only (their S_OS1); 1, 2, ...: variants, see one_step
os_fit <- function(f, H, groups = 0L) {
  stopifnot(f$cost == 0, f$r[f$absorbing] == 0)
  z <- with(f$soj, one_step(id, state, entry, exit, to, f$r, f$absorbing, f$lamC, f$n, as.integer(length(f$lamC) / length(f$r)) - 1L, diff(as.matrix(H)), groups))
  list(p = -diff(c(1, z$surv, 0)), se = sqrt(colSums(z$IF^2)) / f$n)
}
# linear functional sum_k h_k p_k with its standard error
lin <- function(p, IF, h) {
  v <- as.vector(IF %*% h)
  c(est = sum(p * h), se = sqrt(sum(v^2)) / length(v))
}
# monotone rearrangement: the values P(A > a) sorted in decreasing order and kept in [0, 1]
monotone <- function(p) -diff(c(1, pmin(pmax(sort(1 - cumsum(p), decreasing = TRUE), 0), 1)))
# distribution of the total of n independent patients with distribution p on 0, 1, ...: the path sum of the total is the n-th power
group_total <- function(p, n) {
  N <- nextn(n * (length(p) - 1L) + 1L)
  Re(fft(fft(c(p, rep(0, N - length(p))), inverse = TRUE)^n)) / N
}
# smallest value whose cumulative probability reaches v
upper <- function(q, v) which(cumsum(q) >= v - 1e-12)[1] - 1
# Markov check: largest gap between the doubly robust and the plug-in distribution, with a Gaussian multiplier p-value.
# Needs common censoring weights, so that the gap is only the covariance between past phase and next transition.
# A gap below `tol`, which is of smaller order than the sampling error, is rounding error (the two estimators coincide in this data set): P = 1.
markov_check <- function(f, B = 500, tol = 1e-8 / f$n) {
  stopifnot(!f$by_state)
  gap <- cumsum(f$p - f$p_dr) # P(A > a), doubly robust minus plug-in
  G <- t(apply(f$IF - f$IF_dr, 1, cumsum))
  k <- which.max(abs(gap))
  star <- if (abs(gap[k]) > tol) do.call(pmax, as.data.frame(abs(crossprod(matrix(rnorm(f$n * B), f$n), G)) / f$n)) else rep(Inf, B)
  list(gap = gap, at = f$a[k], max = abs(gap[k]), p = (1 + sum(star >= abs(gap[k]))) / (B + 1), IF = G)
}
