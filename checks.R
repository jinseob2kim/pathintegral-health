# Supplement S5, S7, S10 의 수치 검증. 사용법: Rscript checks.R [cores]   (analysis.R 을 먼저 실행해 results/estimates.rds 가 있어야 함)
library(parallel)
suppressMessages({
  source("global.R")
  source("phase_path.R")
})
cores <- as.integer(c(commandArgs(TRUE), min(30, detectCores()))[1])
r <- c(2L, 1L, 0L)
dead <- c(FALSE, FALSE, TRUE)
show <- function(...) cat(..., "\n")

# 가역적 3상태 (1 well, 2 ill, 3 dead) 이산시간 자료
H <- matrix(c(0, .05, 0, .03, 0, 0, .005, .03, 0), 3)
sim <- function(n, days, cens, frail = rep(1, n)) as.data.table(sim_history(sample(1:3, n, TRUE, c(.8, .2, 0)), H, matrix(c(0L, 0L, 0L, 0L, 0L, 0L, 1L, 1L, 0L), 3), frail, cens, dead, days))
set.seed(1)
s <- sim(300, 60L, c(.01, .01, 0))
f <- phase_fit(s, 60L, r, dead, unit = .5, parts = TRUE)
fs <- phase_fit(s, 60L, r, dead, unit = .5, by_state = TRUE, parts = TRUE)
show("events:", s[, .N, by = .(state, to)][order(state, to), paste(state, to, N, sep = "/", collapse = " ")])

# 1. Exact inversion against direct propagation without complex numbers
show("1 inversion vs real recursion:", max(abs(f$p - colSums(real_recursion(f$dL, r, f$pi0, 60L, f$N)))))

# 2. One transient state: Kaplan-Meier with Greenwood standard error; all estimators coincide
k <- data.table(event = pmin(ceiling(rexp(200, .03)), 60), C = pmin(ceiling(rexp(200, .02)), 60))
k <- k[, .(id = .I - 1L, state = 1L, entry = 0L, exit = as.integer(pmin(event, C)), to = fifelse(event <= C & event < 60, 2L, 0L))]
fk <- phase_fit(k, 60L, c(1L, 0L), c(FALSE, TRUE))
km <- summary(survfit(Surv(exit, to > 0) ~ 1, data = k), times = 0:59, extend = TRUE)
show("2 vs survfit: curve", max(abs(1 - cumsum(fk$p)[1:60] - km$surv)), " SE", max(abs(sqrt(colSums(t(apply(fk$IF, 1, cumsum))[, 1:60]^2)) / 200 - km$std.err)))
show("  doubly robust, Zhao-Tsiatis minus Kaplan-Meier:", max(abs(fk$p_dr - fk$p)), max(abs(zt_fit(fk, fk$a)$p - fk$p)), " influence functions:", max(abs(fk$IF_dr - fk$IF)))

# 3. u = 0: Aalen-Johansen
nm <- c("well", "ill", "dead")
d <- s[exit > entry, .(id, entry, exit, from = factor(nm[state], nm), ev = factor(c("cens", nm)[to + 1], c("cens", nm)))]
aj <- summary(survfit(Surv(entry, exit, ev) ~ 1, id = id, istate = from, data = d), times = 60, extend = TRUE)
show("3 vs survfit Aalen-Johansen:", max(abs(Re(path_sum(f$dL, r, matrix(0, 3, 3), f$pi0, 0, 60L))[1, ] - aj$pstate[1, match(nm, aj$states)])))

# 4. Matrix product against the explicit sum over all histories of eight time points
s7 <- sim(80, 7L, c(.05, .05, 0))
f7 <- phase_fit(s7, 7L, r, dead, unit = .5)
dl <- array(f7$dL, c(3, 3, 8))
g <- as.matrix(expand.grid(rep(list(1:3), 8)))
pr <- f7$pi0[g[, 1]]
acc <- rep(0, nrow(g))
for (d in 1:7) {
  P <- dl[, , d + 1]
  diag(P) <- 1 - rowSums(P)
  pr <- pr * P[g[, d:(d + 1)]]
  acc <- acc + r[g[, d]]
}
show("4 explicit sum over", nrow(g), "histories:", max(Mod(sapply(f7$u * .5, function(u) sum(pr * exp(1i * u * acc))) - f7$phi)))

# 5. No censoring: doubly robust = empirical distribution, frailty makes the plug-in differ; also with a reward for a transition
s0 <- sim(300, 60L, c(0, 0, 0), rexp(300))
f0 <- phase_fit(s0, 60L, r, dead, unit = .5)
emp <- s0[, sum(r[state] * (exit - entry)), by = id][, tabulate(V1 + 1, f0$N) / .N]
ill <- matrix(c(0, 0, 0, 1, 0, 0, 0, 0, 0), 3) # number of transitions from well to ill
fc <- phase_fit(s0, 60L, c(0, 0, 0), dead, cost = ill)
show("5 no censoring, doubly robust vs empirical:", max(abs(f0$p_dr - emp)), " Markov path sum vs empirical:", max(abs(cumsum(f0$p) - cumsum(emp))), " number of transitions:", max(abs(fc$p_dr - s0[, sum(state == 1 & to == 2), by = id][, tabulate(V1 + 1, fc$N) / .N])))

# 6. Theorem 1 (right-hand side, by type of transition) and the weighted phase sum with future amplitude 1 (Zhao-Tsiatis with one set of weights), patient by patient
for (z in list(f, fs)) {
  dl <- array(z$dL, c(3, 3, 61))
  lam <- matrix(z$lamC, 3)
  at <- c(2, 9, 30)
  zt <- fft(zt_fit(z, z$a, refit = FALSE)$p, inverse = TRUE)[at]
  move <- c("1>2", "1>3", "2>1", "2>3")
  v <- sapply(z$u[at] * .5, function(u) {
    B <- matrix(1i * 0, 3, 61)
    B[, 61] <- 1
    for (d in 60:1) {
      P <- dl[, , d + 1]
      diag(P) <- 1 - rowSums(P)
      B[, d] <- exp(1i * u * r) * as.vector(P %*% B[, d + 1])
    }
    rowSums(sapply(split(s, s$id), function(h) {
      A <- 0
      G <- 1
      total <- setNames(c(0i, 0, 0, 0, 1), c(move, "zt"))
      for (q in seq_len(nrow(h))) for (d in seq_len(h$exit[q] - h$entry[q]) + h$entry[q]) {
        x <- h$state[q]
        if (d > 1) G <- G * (1 - lam[x, d])
        for (y in setdiff(1:3, x)) total[paste(x, y, sep = ">")] <- total[paste(x, y, sep = ">")] + exp(1i * u * (A + r[x])) / G * (B[y, d + 1] - B[x, d + 1]) * ((d == h$exit[q] && h$to[q] == y) - dl[x, y, d + 1])
        total["zt"] <- total["zt"] + (exp(1i * u * (A + r[x])) - exp(1i * u * A)) / G
        A <- A + r[x]
      }
      total
    })) / z$n
  })
  show("6", if (z$by_state) "state-specific" else "common", "weights: Theorem 1", max(Mod(z$phi_dr[at] - z$phi[at] - colSums(v[move, ]))), " size of the term:", max(Mod(colSums(v[move, ]))), " Zhao-Tsiatis as phase sum:", max(Mod(zt - v["zt", ])))
  show("  by type of transition, program versus slow calculation:", max(Mod(t(mvfft(z$part[, move] + 0i, inverse = TRUE)[at, ]) - v[move, ])), " sum of the parts at all thresholds:", max(abs(cumsum(rowSums(z$part) - z$p_dr + z$p))))
  # the same parts at all thresholds without complex numbers (Supplement S6)
  k <- -180:180 # b[x, k, d + 1]: probability that the outcome of the days d + 1, ..., 60 exceeds k, given state x after day d
  b <- array(rep(k < 0, each = 3), c(3, 361, 61))
  for (d in 60:1) for (x in 1:3) {
    P <- dl[x, , d + 1]
    P[x] <- 1 - sum(P)
    b[x, , d] <- P %*% b[, pmax(seq_along(k) - r[x], 1), d + 1]
  }
  g <- z$soj[!dead[state], .(d = seq_len(exit - entry) + entry), by = .(id, state, entry, exit, to)]
  g[, `:=`(A = cumsum(r[state]), G = cumprod(fifelse(d > 1, 1 - lam[cbind(state, d)], 1))), by = id]
  real <- sapply(move, function(e) {
    e <- as.integer(strsplit(e, ">")[[1]])
    q <- g[state == e[1], .(w = sum(((d == exit & to == e[2]) - dl[e[1], e[2], d + 1]) / G)), by = .(d, A)]
    sapply(seq_len(z$N) - 1, function(a) q[, sum(w * (b[cbind(e[2], a - A + 181, d + 1)] - b[cbind(e[1], a - A + 181, d + 1)]))]) / z$n
  })
  show("  by type of transition, program versus the formula without complex numbers, all thresholds:", max(abs(apply(z$part[, move], 2, cumsum) + real)), " size:", max(abs(real)))
}

# 7. Influence functions against the derivative with respect to the weight of single patients, and standard errors against the jackknife
weighted <- function(z, w, m) { # mean phase (plug-in, doubly robust) when patient i has weight w[i]
  q <- z$soj
  K <- length(z$r)
  na <- with(q, na_increments(state, entry, exit, to, w[id + 1], K, m))
  ch <- with(q, censor_hazard(state, entry, exit, to, w[id + 1], z$absorbing, K, m, z$by_state))
  one <- function(i) { # all patients use the weighted hazards; the mean over a single patient is that patient's own summand
    h <- q[id == i]
    a0 <- c(0, cumsum(z$r[h$state] * (h$exit - h$entry)))[seq_len(nrow(h))]
    with(h, phase_estimate(rep(0L, nrow(h)), state, entry, exit, to, a0, 1L, na$Y, na$dL, as.numeric(1:K == state[1]), z$r, z$cost, z$absorbing, ch$lam, ch$risk, ch$pooled, z$u, m, TRUE, FALSE))[c("phi", "phi_dr")]
  }
  v <- lapply(seq_len(z$n) - 1L, one)
  sapply(c("phi", "phi_dr"), function(x) colSums(do.call(rbind, lapply(v, `[[`, x)) * w) / sum(w))
}
sm <- sim(120, 8L, c(.06, .15, 0), rexp(120))
back <- function(v, N) Re(fft(c(v, Conj(v[rev(seq_len(N - length(v)) + 1L)])))) / N
for (b in c(FALSE, TRUE)) {
  z <- phase_fit(sm, 8L, r, dead, by_state = b)
  e <- mclapply(1:40, function(i) {
    h <- 1e-5 * (1:120 == i)
    v <- (weighted(z, 1 + h, 8L) - weighted(z, 1 - h, 8L)) / 2e-5 * z$n
    c(max(abs(back(v[, 1], z$N) - z$IF[i, ])), max(abs(back(v[, 2], z$N) - z$IF_dr[i, ])))
  }, mc.cores = cores) %>% simplify2array()
  show("7 influence function vs numerical derivative,", if (b) "state-specific" else "common", "weights: Markov path sum", max(e[1, ]), " doubly robust", max(e[2, ]), " size", max(abs(z$IF_dr[1:40, ])))
}
h <- as.numeric(f$a > 30)
jk <- mclapply(0:299, function(i) {
  z <- s[id != i][, id := rleid(id) - 1L]
  a <- phase_fit(z, 60L, r, dead, unit = .5, infl = FALSE)
  b <- phase_fit(z, 60L, r, dead, unit = .5, infl = FALSE, by_state = TRUE)
  c(sum(a$p * h), sum(a$p_dr * h), sum(b$p_dr * h), sum(zt_fit(a, h)$p * h), sum(zt_fit(b, h)$p * h))
}, mc.cores = cores) %>% simplify2array()
se <- c(lin(f$p, f$IF, h)["se"], lin(f$p_dr, f$IF_dr, h)["se"], lin(fs$p_dr, fs$IF_dr, h)["se"], zt_fit(f, h)$se, zt_fit(fs, h)$se)
show("  influence function / jackknife SE (Markov path sum, doubly robust common and state-specific, Zhao-Tsiatis common and state-specific):", round(se / sqrt(299 / 300 * rowSums((jk - rowMeans(jk))^2)), 4))

# 8. Error bound (Proposition S1) with complete follow-up
Hc <- matrix(c(0, .020, 0, .010, 0, 0, .0008, .0080, 0), 3)
N <- nextn(2 * 260 + 1)
phi <- rowSums(path_sum(c(rep(0, 9), rep(as.vector(Hc), 260)), r, matrix(0, 3, 3), c(.8, .2, 0), 2 * pi * (0:(N - 1)) / N, 260L))
R <- mclapply(1:2000, function(i) {
  set.seed(i)
  z <- as.data.table(sim_history(sample(1:3, 200, TRUE, c(.8, .2, 0)), Hc, matrix(0L, 3, 3), rep(1, 200), c(0, 0, 0), dead, 260L))
  c(z[, sum(to > 0)] / 200, Mod(fft(phase_fit(z, 260L, r, dead, dr = FALSE, infl = FALSE)$p, inverse = TRUE) - phi)^2)
}, mc.cores = cores) %>% simplify2array() %>% rowMeans()
show("8 largest mean squared error over u:", max(R[-1]), " sum over the lattice:", mean(R[-1]), " bound:", (1 + 4 * R[1]) / 200, " transitions per patient:", R[1])

# 9. Special cases
q <- data.table(id = 0:99, state = rep(1:2, each = 50), entry = 0L, exit = c(rep(1L, 40), rep(2:3, each = 5), rep(1L, 10), rep(2:3, each = 20)))[, to := fifelse(exit == 2L, 3L, 0L)]
z <- phase_fit(q, 3L, c(1, 0, 0), dead)
k <- markov_check(z, 299)
show("9 equal pasts, wrong common weights: difference", max(abs(z$p_dr - z$p)), " SE of the difference", max(sqrt(colSums(k$IF^2)) / 100), " P", k$p)
k <- markov_check(phase_fit(data.table(id = 0:9, state = 1L, entry = 0L, exit = c(3L, rep(4L, 9)), to = 0L), 4L, c(1, 0), c(FALSE, TRUE)), 299)
show("  estimators coincide: gap", k$max, " P", k$p)
z <- suppressWarnings(phase_fit(copy(q)[state == 1, `:=`(exit = 1L, to = 0L)], 3L, c(1, 0, 0), dead))
show("  nobody left under observation in an occupied state: reported probability", z$lost)
z <- list(phase_fit(data.table(id = 0L, state = 1L, entry = 0L, exit = 1L, to = 2L), 1L, r, dead), phase_fit(data.table(id = 0L, state = 2:1, entry = 0:1, exit = 1:2, to = 1:0), 2L, c(1, 0, 0), dead))
show("  total mass with a transition on the last day, and with a transient state of reward 0:", sapply(z, function(x) sum(x$p_dr)))
z <- list(phase_fit(data.table(id = 0:1, state = 1L, entry = 0L, exit = 2:3, to = c(2L, 0L)), 3L, c(0, 0), c(FALSE, TRUE), parts = TRUE), phase_fit(data.table(id = 0:1, state = 1L, entry = 0L, exit = 2:3, to = 0L), 3L, 1, FALSE, parts = TRUE))
show("  parts by type of transition with one possible outcome, and without transitions: values x transitions", sapply(z, function(x) paste(dim(x$part), collapse = " x ")))
# not Markov, dropout depends on the past: the Markov path sum is right here, the doubly robust estimate with (wrong) common weights is not
g <- CJ(U = 0:1, L = 0:1) # known at entry; reward U on day 1, all patients in one state on day 2, reward L on day 3
z <- lapply(1:4, function(i) {
  k <- if (g$U[i] == g$L[i]) 9 else 1 # of 10 patients still under observation after day 1
  id <- 10 * (i - 1) + 0:9
  rbind(data.table(id, state = i, entry = 0L, exit = 1L, to = 5L), data.table(id, state = 5L, entry = 1L, exit = rep(2:1, c(k, 10 - k)), to = rep(c(6L + g$L[i], 0L), c(k, 10 - k))), data.table(id = id[1:k], state = 6L + g$L[i], entry = 2L, exit = 3L, to = 0L))
}) %>% rbindlist()
z <- phase_fit(z[order(id, entry)], 3L, c(0, 0, 1, 1, 0, 0, 1), rep(FALSE, 7))
show("  true probabilities .25 .50 .25: Markov path sum", round(z$p[1:3], 6), " doubly robust, common weights", round(z$p_dr[1:3], 6))

# Zhao-Tsiatis estimator (1997), its improvement (Zhao and Tsiatis 1999, eq. 4) and one-step estimator of van der Laan and Hubbard (1999), with
# variants: programs against slow calculations of the daily versions of the definitions (van der Laan and Hubbard 1999, p. 535 and eq. 6-12; Supplement S6), one threshold at a time,
# 24 small data sets, half of them without recovery (state 2 to 1)
h1 <- matrix(c(0, .06, 0, .04, 0, 0, .01, .06, 0), 3)
thr <- c(0, 7, 21, 40, 58, 59)
z <- mclapply(1:24, function(k) {
  set.seed(k)
  by <- k %% 2 == 0 # state-specific weights
  if (k > 12) h1[2, 1] <- 0
  best <- if (k > 12) c(2, 1, 0) else c(2, 2, 0) # largest reward among the states that can still be reached
  s <- as.data.table(sim_history(sample(1:2, 80, TRUE, c(.7, .3)), h1, matrix(0L, 3, 3), rep(1, 80), c(.02, .05, 0), dead, 30L))
  f <- suppressWarnings(phase_fit(s, 30L, r, dead, by_state = by))
  # one row per patient and day: state x and accumulated outcome acc after day d; at risk of censoring at the end of the day; censored c
  E <- f$soj[, .(end = last(exit), done = last(to) > 0 | last(exit) >= 30, A = sum(r[state] * (exit - entry))), by = id]
  P <- f$soj[, .(d = seq_len(exit - entry) + entry, x = fifelse(seq_len(exit - entry) == exit - entry & to > 0, to, state), add = r[state]), by = .(id, entry, state, exit, to)][, acc := cumsum(add), by = id]
  P <- E[P[, .(id, d, x, acc)], on = "id"][!dead[x] & d < 30][, `:=`(c = !done & d == end, grp = if (by) x else 1L)]
  zt <- function(a, type) { # refit: for every threshold a censoring hazard from the patients who have not passed it; known: and still can; fixed: one hazard
    q <- if (type == "fixed") copy(P) else P[acc <= a & (type == "refit" | acc + best[x] * (30 - d) > a)][, l := mean(c), by = .(d, grp)]
    G <- q[acc <= a & c == FALSE, .(G = prod(1 - l)), by = id]
    v <- G[E, on = "id"][is.na(G), G := 1][, fifelse(A > a, 1 / G, 0)]
    q <- q[, v := v[id + 1] * (acc <= a)][, num := mean(v) / (1 - l), by = .(d, grp)][l > 0 & l < 1, .(s = sum(num * (c - l))), by = id]
    psi <- v - mean(v)
    psi[q$id + 1] <- psi[q$id + 1] + q$s
    c(mean(v), sqrt(sum(psi^2)) / 80)
  }
  imp <- function(a) { # improved estimator: auxiliary variable e = outcome so far / probability of being uncensored, coefficient g
    q <- P[acc <= a][, l := mean(c), by = .(d, grp)][l < 1]
    v <- q[, .(w = 1 / prod(1 - l)), by = id][E, on = "id"][is.na(w), w := 1][, w * (A > a)]
    q <- q[l > 0][order(id, d)][, e := acc * cumprod(1 / (1 - l)), by = id][, `:=`(e = e - mean(e), num = mean(v[id + 1]) / (1 - l)), by = .(d, grp)]
    g <- if (q[, sum(l * e^2)] > 0) q[, sum(l * v[id + 1] * e) / sum(l * e^2)] else 0
    psi <- v - mean(v)
    s <- q[, .(s = sum((num + g * e) * (c - l))), by = id]
    psi[s$id + 1] <- psi[s$id + 1] + s$s
    c(mean(v) + g * q[, sum(e * (c - l))] / 80, sqrt(sum(psi^2)) / 80)
  }
  P[, l := matrix(f$lamC, 3)[cbind(x, d + 1)]][, G := cumprod(1 - l), by = id]
  W <- P[, .(G = last(G)), by = id][E, on = "id"][is.na(G), G := 1][, .(w = fifelse(done, 1 / G, 0), A)]
  os <- function(a, groups) { # working model: mean of the weighted outcomes in the same state (groups > 0: of those who have not passed a; groups of acc formed before)
    Z <- W[, w * (A <= a)]
    q <- copy(P)[, O := Z[id + 1] * G]
    q[, g := if (groups > 1) rowSums(outer(acc, c(-Inf, sort(acc))[(.N * seq_len(groups - 1)) %/% groups + 1], ">")) else 0, by = .(d, x)] # ties stay in the lower group
    if (groups > 0) q <- q[acc <= a]
    q[, pred := if (all(c)) 0 else mean(O[!c]), by = .(d, x, g)]
    q <- q[acc <= a, .(s = sum(pred * (c - l) / G)), by = id]
    B <- Z
    B[q$id + 1] <- B[q$id + 1] + q$s
    c(1 - mean(B), sqrt(sum((B - mean(Z))^2)) / 80)
  }
  h <- sapply(thr, function(x) as.numeric(f$a > x))
  gap <- function(e, slow) max(abs(rbind(sapply(thr, function(x) sum(e$p[f$a > x])), e$se) - sapply(thr, slow)))
  c(
    zt = gap(zt_fit(f, h), function(a) zt(a, "refit")), zt_fixed = gap(zt_fit(f, h, refit = FALSE), function(a) zt(a, "fixed")), zt_known = gap(zt_fit(f, h, known = TRUE), function(a) zt(a, "known")), zt_improved = gap(zt_fit(f, h, improved = TRUE), imp),
    os = gap(os_fit(f, h), function(a) os(a, 0)), os1 = gap(os_fit(f, h, 1L), function(a) os(a, 1)), os3 = gap(os_fit(f, h, 3L), function(a) os(a, 3))
  )
}, mc.cores = min(cores, 24)) %>% simplify2array()
show("  estimates and standard errors, program versus definition:", paste(rownames(z), signif(apply(z, 1, max), 2), collapse = ", "))

# Standard error of the Zhao-Tsiatis estimator with common weights against the variance estimator of Zhao and Tsiatis (1997, eq. 3.4) on the daily grid
z <- mclapply(1:40, function(k) {
  set.seed(100 + k)
  n <- 300
  f <- phase_fit(sim(n, 60L, c(.01, .01, 0)), 60L, r, dead, dr = TRUE)
  P <- f$soj[exit > entry, .(d = seq_len(exit - entry) + entry, add = r[state]), by = .(id, entry, state, exit)][, acc := cumsum(add), by = id]
  E <- f$soj[, .(end = last(exit), done = last(to) > 0 | last(exit) >= 60), by = id]
  sapply(c(30, 60, 90, 110), function(a) {
    x <- P[acc > a, .(pass = min(d)), by = id][E, on = "id"][, `:=`(B = !is.na(pass), day = fifelse(is.na(pass), end, pass), complete = !is.na(pass) | done)] # day on which the outcome passes a or observation ends
    cen <- tabulate(x[complete == FALSE, day], 60) # censored at the end of a day, after the passages of that day
    left <- sapply(1:60, function(u) x[, sum(day > u)])
    K <- cumprod(1 - ifelse(cen > 0, cen / (left + cen), 0)) # probability of being uncensored after day u
    K0 <- c(1, K[-60])
    S.T <- cumprod(1 - tabulate(x[complete == TRUE, day], 60) / pmax(sapply(1:60, function(u) x[, sum(day >= u)]), 1))
    w <- x[, B / K0[day]]
    S <- mean(w)
    G <- sapply(1:60, function(u) if (S.T[u] > 0) x[, sum(w * (day > u))] / n / S.T[u] else 0)
    v <- S * (1 - S) + sum((cen / (K0 * K) * G * (1 - G))[cen > 0 & K > 0]) / n
    zt_fit(f, as.numeric(f$a > a))$se / sqrt(v / n)
  })
}, mc.cores = cores) %>% simplify2array()
show("  Zhao-Tsiatis standard error versus the square root of their variance estimator, 40 data sets of 300 patients, four thresholds: largest relative difference", max(abs(z - 1)))

# 10. Trial results: influence-function against bootstrap standard errors (400 resamples of patients), one-arm summaries and comparisons
est <- readRDS("results/estimates.rds")
yr <- 365.25
arm <- unique(est$one.arm$Arm)
ref <- c(Levamisole = "Observation", `Levamisole + 5-FU` = "Observation", Prednisone = "Placebo")
tr <- lapply(arm, function(x) out.long[Arm == x, .(id = rleid(id) - 1L, state, entry, exit, to)]) %>% setNames(arm)
bt <- mclapply(1:400, function(b) {
  set.seed(b)
  q <- lapply(arm, function(x) {
    colon <- !x %in% c("Placebo", "Prednisone")
    i <- data.table(id = sample(uniqueN(tr[[x]]$id), replace = TRUE) - 1L, new = seq_len(uniqueN(tr[[x]]$id)) - 1L)
    z <- tr[[x]][i, on = "id", allow.cartesian = TRUE][, .(id = new, state, entry, exit, to)][order(id, entry, exit)]
    phase_fit(z, m, if (colon) r else c(1L, 0L, 0L), dead, unit = if (colon) .5 else 1, by_state = TRUE, infl = FALSE)
  }) %>% setNames(arm)
  lapply(c(path = "p", dr = "p_dr"), function(v) {
    mean.phase <- function(x) sum(q[[x]][[v]] * exp(1i * pi / m * q[[x]]$a))
    one <- lapply(arm, function(x) {
      p <- q[[x]][[v]]
      a <- q[[x]]$a
      data.table(kind = "one", Arm = x, qty = c("mean", "S1", "S3", "full", "coherence", "phase"), value = c(sum(p * a) / yr, sum(p[a > yr]), sum(p[a > 3 * yr]), sum(p[a >= m]), Mod(mean.phase(x)), Arg(mean.phase(x)) * m / pi / yr))
    }) %>% rbindlist()
    two <- lapply(names(ref), function(x) {
      a <- q[[x]]$a
      keep <- which(a <= m)
      p1 <- q[[x]][[v]][keep]
      p0 <- q[[ref[[x]]]][[v]][keep]
      D <- convolve(p1, p0, type = "open") # distribution of A1 - A0 by direct convolution
      k <- (seq_along(D) - length(keep)) * (a[2] - a[1])
      data.table(kind = "two", Arm = x, qty = c("diff", "better", "same", "win", "gain", "loss", "phase"), value = c(sum(D * k) / yr, sum(D[k > 0]), D[k == 0], sum(D[k > 0]) + D[k == 0] / 2, sum(D[k >= yr]), sum(D[k <= -yr]), (Arg(mean.phase(x)) - Arg(mean.phase(ref[[x]]))) * m / pi / yr))
    }) %>% rbindlist()
    rbind(one, two)
  }) %>% rbindlist(idcol = "est")
}, mc.cores = min(cores, 40)) %>% rbindlist()
se <- rbind(est$one.arm[, .(kind = "one", Arm, est, qty, se)], est$two.arm[, .(kind = "two", Arm, est, qty, se)])
cmp <- se[bt[, .(boot = sd(value)), by = .(kind, Arm, est, qty)], on = c("kind", "Arm", "est", "qty")][, ratio := se / boot]
print(cmp[, .(quantities = .N, lowest = round(min(ratio), 3), highest = round(max(ratio), 3)), by = .(kind, est)])

# 11. Large-sample limits in scenario C (control arm, common weights, which are wrong here): exact propagation of the law of the observed data.
# States well (2 half weeks per week) and ill (1); the program for finite samples is simulation.R
K <- 260L
L <- 2L * K + 1L
Hc <- matrix(c(0, .020, 0, .010, 0, 0, .0008, .0080, 0), 3)
P <- Hc
diag(P) <- 1 - rowSums(Hc)
h <- c(.002, .008) # weekly dropout, well and ill
shift.k <- function(v, k) c(rep(0, k), v)[1:L]
cum.conv <- function(a, b) cumsum(Re(fft(fft(c(a, rep(0, L))) * fft(c(b, rep(0, L))), inverse = TRUE))[1:L] / (2 * L))
all <- rbind(c(.8, rep(0, L - 1)), c(.2, rep(0, L - 1)), 0) # law without censoring: state x accumulated outcome
q <- all[1:2, ] # patients who are still followed
l <- numeric(K)
p <- list()
for (d in 1:K) {
  z <- rbind(shift.k(q[1, ], 2), shift.k(q[2, ], 1))
  p[[d]] <- t(P[1:2, 1:2]) %*% z # at risk of dropout at the end of week d
  l[d] <- if (d < K) sum(h * rowSums(p[[d]])) / sum(p[[d]]) else 0 # limit of the common hazard
  q <- p[[d]] * (1 - h)
  all <- t(P) %*% rbind(shift.k(all[1, ], 2), shift.k(all[2, ], 1), all[3, ])
}
G <- cumprod(1 - l)
one0 <- c(1, rep(0, L - 1))
B <- W <- rbind(one0, one0) # law of the remaining outcome given the state: true (B), and estimated from weighted outcomes (W)
aug <- list(dr = numeric(L), os = numeric(L), os1 = numeric(L))
for (d in (K - 1):0) {
  f <- if (d + 1 < K) (1 - h) / (1 - l[d + 1]) else c(1, 1)
  step <- function(V, f) t(sapply(1:2, function(x) shift.k(P[x, 1] * f[1] * V[1, ] + P[x, 2] * f[2] * V[2, ] + P[x, 3] * one0, 3 - x)))
  W <- step(W, f)
  B <- step(B, c(1, 1))
  if (d > 0) for (x in 1:2) {
    g <- (h[x] - l[d]) / G[d]
    below <- cumsum(p[[d]][x, ]) / sum(p[[d]][x, ])
    aug$dr <- aug$dr + g * cum.conv(p[[d]][x, ], B[x, ])
    aug$os1 <- aug$os1 + g * cum.conv(p[[d]][x, ], W[x, ])
    aug$os <- aug$os + g * below * cum.conv(p[[d]][x, ], W[x, ])
  }
}
gap <- lapply(aug, function(z) (cumsum(colSums(all)) - cumsum(.8 * W[1, ] + .2 * W[2, ]) - z)[seq_len(L - 1)] * 100) # error of P(A > a) in points
show("11 limits in scenario C, common weights: error at four years and largest error, points:", paste(names(gap), sapply(gap, function(z) paste(signif(z[2 * 208 + 1], 4), signif(z[which.max(abs(z))], 4))), collapse = "; "))

# 12. COVID-19 example: published values (Hazard et al. 2020, Table 3, 53 patients): 9.77 days without and 9.85 days with ventilation, 19.62 days in all, risk of death 15.0%
cv <- out.long[Trial == "COVID-19", .(id = rleid(id) - 1L, state, entry, exit, to)]
end <- c(FALSE, FALSE, TRUE, TRUE)
f <- phase_fit(cv, m.covid, c(0L, 1L, 0L, 0L), end, by_state = TRUE)
g <- phase_fit(cv, m.covid, c(1L, 0L, 0L, 0L), end, dr = FALSE)
show("12 mean days without and with ventilation, in all, risk of death (%):", round(c(sum(g$a * g$p), sum(f$a * f$p), sum(g$a * g$p) + sum(f$a * f$p), 100 * Re(path_sum(f$dL, f$r, f$cost, f$pi0, 0, m.covid)[1, 3])), 2))
# total for 20 patients: 20th power of the path sum against repeated convolution
p <- monotone(f$p_dr)[f$a <= m.covid]
conv <- Reduce(function(x, y) convolve(x, rev(y), type = "open"), rep(list(p), 20))
show("  total for 20 patients, power versus repeated convolution:", max(abs(group_total(p, 20)[seq_along(conv)] - conv)))
# coverage in samples of 53 and 200 patients with the daily rates of these data. Five states: 1 never ventilated, 2 ventilated, 3 dead, 4 discharged,
# 5 weaned. The analysis does not distinguish 5 from 1, so the past is informative
cv[, first := state == 1 & entry == 0]
days <- c(cv[first == TRUE, sum(exit - entry)], cv[state == 2, sum(exit - entry)], cv[state == 1 & first == FALSE, sum(exit - entry)]) # never ventilated, ventilated, weaned
R <- matrix(0, 5, 5)
R[1, 2] <- cv[first == TRUE, sum(to == 2)] / days[1]
R[5, 2] <- cv[state == 1 & first == FALSE, sum(to == 2)] / days[3]
R[c(1, 5), 3:4] <- rep(cv[state == 1, c(sum(to == 3), sum(to == 4))] / (days[1] + days[3]), each = 2)
R[2, 3:5] <- cv[state == 2, c(sum(to == 3), sum(to == 4), sum(to == 1))] / days[2]
cens <- c(cv[state == 1 & exit < m.covid, sum(to == 0)] / (days[1] + days[3]), cv[state == 2 & exit < m.covid, sum(to == 0)] / days[2], 0, 0, 0)[c(1:4, 1)]
start <- c(cv[entry == 0, c(sum(state == 1), sum(state == 2))], 0, 0, 0) / f$n
u <- 2 * pi * (0:(f$N - 1)) / f$N
p <- Re(fft(rowSums(path_sum(c(rep(0, 25), rep(as.vector(R), m.covid)), c(0, 1, 0, 0, 0), matrix(0, 5, 5), start, u, m.covid)))) / f$N
H <- cbind(mean = f$a, none = f$a == 0, S7 = f$a > 7, S14 = f$a > 14, S21 = f$a > 21, all = f$a >= m.covid)
true <- colSums(p * H)
draw <- function(n, b) {
  set.seed(1000 * n + b)
  as.data.table(sim_history(sample(1:5, n, TRUE, start), R, matrix(0L, 5, 5), rep(1, n), cens, c(FALSE, FALSE, TRUE, TRUE, FALSE), m.covid))[state == 5, state := 1L][to == 5, to := 1L][]
}
for (n in c(53, 200)) {
  z <- mclapply(1:2000, function(b) {
    g <- suppressWarnings(phase_fit(draw(n, b), m.covid, c(0L, 1L, 0L, 0L), end, by_state = TRUE))
    rbind(data.table(est = "path", qty = colnames(H), v = colSums(g$p * H), se = sqrt(colSums((g$IF %*% H)^2)) / n), data.table(est = "dr", qty = colnames(H), v = colSums(g$p_dr * H), se = sqrt(colSums((g$IF_dr %*% H)^2)) / n))
  }, mc.cores = cores) %>% rbindlist()
  z[, true := true[qty]]
  show("  samples of", n, "patients: bias (days or points) and coverage of the 95% confidence interval")
  print(dcast(z[, .(bias = round(mean(v - true) * ifelse(qty[1] == "mean", 1, 100), 2), cover = round(100 * mean(abs(v - true) <= 1.96 * se), 1)), by = .(est, qty = factor(qty, colnames(H)))], qty ~ est, value.var = c("bias", "cover")))
}
# bootstrap interval for the 95th percentile of the total for 20 patients: 600 of these samples of 53 patients, 400 resamples each
total95 <- function(x) {
  g <- suppressWarnings(phase_fit(x, m.covid, c(0L, 1L, 0L, 0L), end, by_state = TRUE, infl = FALSE))
  c(path = upper(group_total(g$p[g$a <= m.covid], 20), 0.95), dr = upper(group_total(monotone(g$p_dr)[g$a <= m.covid], 20), 0.95))
}
true95 <- upper(group_total(p[seq_len(m.covid + 1)], 20), 0.95)
z <- mclapply(1:600, function(b) {
  x <- draw(53, b)
  row <- split(seq_len(nrow(x)), x$id)
  q <- apply(replicate(400, {
    i <- row[sample(53, replace = TRUE)]
    total95(x[unlist(i)][, id := rep(seq_along(i) - 1L, lengths(i))])
  }), 1, quantile, c(0.025, 0.975))
  c(total95(x) - true95, q[1, ] <= true95 & true95 <= q[2, ])
}, mc.cores = cores) %>% simplify2array()
show("  total for 20 patients, 95th percentile", true95, "days: bias of the Markov and the doubly robust path sum", paste(round(rowMeans(z)[1:2], 1), collapse = ", "), " coverage of the bootstrap interval (%)", paste(round(100 * rowMeans(z)[3:4], 1), collapse = ", "))

# 13. Cirrhosis trial: recorded histories, treatment labels, states divided by the past, visit model (Supplement S7, Table 5, Table S11)
a <- out.visit[version == "recorded", .(id, Arm, state, entry, exit, to)]
show("13 histories rebuilt from the values at the visits (JM) and distributed histories (mstate):", if (isTRUE(all.equal(a, out.long[Trial == "Cirrhosis", .(id = as.integer(id), Arm, state, entry, exit, to)], check.attributes = FALSE))) "identical," else "DIFFERENT,", nrow(a), "periods,", uniqueN(a$id), "patients,", nrow(visit), "visits")
show("  median months to the next visit after visits on days 0-45, 46-137, 138-274, 275-1826:", visit[!is.na(gap) & day <= m, .(v = median(gap) / 30.4375), keyby = cut(day, c(-1, 45, 137, 274, m))][, paste(round(v, 1), collapse = ", ")])
data(csl, package = "timereg")
arm.of <- function(d, x) unique(as.data.table(d)[, .(id = as.integer(id), x = as.character(get(x)))])[unique(visit[, .(id, Arm = as.character(Arm))]), on = "id", nomatch = NULL]
show("  patients by arm in mstate and treatment code of JM (left) and timereg (right, 1 = placebo):")
print(cbind(arm.of(prothro, "treat")[, .N, by = .(Arm, JM = x)][order(Arm)], arm.of(csl, "treat")[, .N, by = .(timereg.arm = Arm, timereg = x)][order(timereg.arm)]))
near <- visit[day > 0][, .SD[which.min(abs(day - 91))], by = id][abs(day - 91) <= 45][visit[day == 0, .(id, base = index)], on = "id", nomatch = NULL]
show("  mean change of the prothrombin index from entry to the visit closest to three months:", near[, .(v = mean(index - base), n = .N), by = Arm][, paste0(Arm, " ", round(v, 1), " (", n, " patients)", collapse = ", ")])
z <- out.visit[, .(full = sum((exit - entry)[state == 1]) == m), by = .(version, id, Arm)][, .(k = sum(full)), by = .(id, Arm)][k > 0 & k < length(place)]
show("  patients normal for all five years in some placements only:", z[, .N, by = Arm][, paste(Arm, N, collapse = ", ")], " first normal value on the day of death:", visit[low == 0, .SD[1], by = id][died & day == end, .N], " deaths within five years:", panel[state == 3, .N], " on the day of a visit:", panel[, sum(state == 3 & rowid(id, day) == 2)])
show("  states divided by the past versus Kaplan-Meier and Aalen-Johansen estimates:", max(abs(est$divided[order(Arm, qty), value] - est$free[item == "free"][order(Arm, qty), value])))
show("  Markov model for states seen only at visits, normal at every planned visit before five years and alive at five years:", est$seen[qty == "planned" & Arm != "Prednisone versus placebo", paste0(Arm, sprintf(" %.1f%% (%.1f to %.1f)", 100 * value, 100 * lo, 100 * hi), collapse = ", ")])

# 14. Computing time on one core, median of three runs, all thresholds (Supplement S10): existing estimators with the standard error for one threshold
secs <- function(e) {
  e <- substitute(e)
  p <- parent.frame()
  median(sapply(1:3, function(i) system.time(eval(e, p))[["elapsed"]]))
}
for (j in list(list("Colon cancer", "Observation", c(2L, 1L, 0L), 0.5), list("Cirrhosis", "Placebo", c(1L, 0L, 0L), 1))) {
  s <- out.long[Trial == j[[1]] & Arm == j[[2]], .(id = rleid(id) - 1L, state, entry, exit, to)]
  f <- phase_fit(s, m, j[[3]], dead, unit = j[[4]], by_state = TRUE)
  h <- cbind(as.numeric(f$a >= m))
  show("14", j[[1]], j[[2]], "-", f$n, "patients,", nrow(f$soj), "stays,", m, "days, lattice of", f$N, "points. Seconds: both path sums", secs(phase_fit(s, m, j[[3]], dead, unit = j[[4]], by_state = TRUE, infl = FALSE)), " with influence functions", secs(phase_fit(s, m, j[[3]], dead, unit = j[[4]], by_state = TRUE)), " Zhao-Tsiatis", secs(zt_fit(f, h)), " with one set of weights", secs(zt_fit(f, h, refit = FALSE)), " one-step", secs(os_fit(f, h)))
}
