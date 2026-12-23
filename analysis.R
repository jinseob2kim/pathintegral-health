library(ggplot2)
library(patchwork)
library(parallel)
library(flextable)
library(flexlsx)
library(openxlsx2)
library(officer)
library(rvg)
library(Rmpfr)
library(msm)
library(splines)
source("global.R")
source("phase_path.R")
RNGkind("L'Ecuyer-CMRG")
set.seed(20261223)
cores <- min(30, detectCores())
yr <- 365.25
half <- pi / m # half-turn frequency: 0 years = 0 degrees, 5 years = 180 degrees
est.name <- c(path = "Markov path sum", dr = "Doubly robust path sum")
# mono = 감소함수가 되도록 정렬한 (monotone rearrangement) doubly robust 추정값: 민감도 분석과 그림에 사용
pick <- function(f, e) list(a = f$a, p = switch(e, path = f$p, dr = f$p_dr, mono = monotone(f$p_dr)), IF = if (e == "path") f$IF else f$IF_dr, n = f$n)

# 1. 환자 8명의 예 (Gelber 1989, Table 1): 독성과 재발이 없는 기간 (개월) ------------------------------------
toy.fit <- phase_fit(toy.long, 18L, c(0L, 1L, 0L), c(FALSE, FALSE, TRUE))
toy.km <- summary(survfit(Surv(acc, done) ~ 1, data = toy.fit$obs), times = 0:18, extend = TRUE)$surv # 누적 결과에 Kaplan-Meier 를 적용한 값 (잘못된 방법)
toy.out <- data.table(a = 0:18, true = sapply(0:18, function(x) mean(toy$TWiST > x)), path = (1 - cumsum(toy.fit$p))[1:19], dr = (1 - cumsum(toy.fit$p_dr))[1:19], km = toy.km)
print(toy.out[a %in% c(0, 6, 12, 18)])

# 2. COVID-19 입원환자 53명: 28일 동안 인공호흡기를 사용한 일수 -----------------------------------------------
cv.soj <- out.long[Trial == "COVID-19", .(id = rleid(id) - 1L, state, entry, exit, to)]
cv.end <- c(FALSE, FALSE, TRUE, TRUE) # 사망, 퇴원
cv.fit <- phase_fit(cv.soj, m.covid, c(0L, 1L, 0L, 0L), cv.end, by_state = TRUE)
cv.pool <- phase_fit(cv.soj, m.covid, c(0L, 1L, 0L, 0L), cv.end, by_state = FALSE)
cv.mk <- markov_check(cv.pool, 2000)
cv.h <- list(mean = cv.fit$a, none = cv.fit$a == 0, S7 = cv.fit$a > 7, S14 = cv.fit$a > 14, all = cv.fit$a >= m.covid)
covid <- CJ(est = names(est.name), qty = names(cv.h), sorted = FALSE)[, c("value", "se") := as.list(unname(lin(pick(cv.fit, est)$p, pick(cv.fit, est)$IF, as.numeric(cv.h[[qty]])))), by = .(est, qty)]
# 누적 일수에 Kaplan-Meier 를 적용한 값과 한 번도 사용하지 않은 환자의 직접 비율 (이 환자들은 모두 끝까지 관찰됨)
cv.km <- survfit(Surv(acc, done) ~ 1, data = cv.fit$obs)
cv.k <- summary(cv.km, times = 0:27, extend = TRUE)
cv.mean <- summary(cv.km, rmean = m.covid)$table[c("rmean", "se(rmean)")]
covid.km <- data.table(qty = names(cv.h), value = c(cv.mean[1], 1 - cv.k$surv[1], cv.k$surv[c(8, 15, 28)]), se = c(cv.mean[2], cv.k$std.err[c(1, 8, 15, 28)]))
cv.never <- cv.soj[, .(never = !any(state == 2), done = last(to) > 0 | last(exit) >= m.covid), by = id]
# 다음 환자 n명의 합: 독립인 환자의 phase 는 곱해지므로 n제곱
cv.p <- lapply(c(path = "path", dr = "mono"), function(e) pick(cv.fit, e)$p[cv.fit$a <= m.covid])
cv.total <- lapply(cv.p, group_total, n = 20)
cv.row <- split(seq_len(nrow(cv.soj)), cv.soj$id)
cv.boot <- mclapply(1:10000, function(b) { # empty: 28일 전에 추정상 환자가 남아 있는 상태인데 관찰 중인 환자가 없는 표본 (그 뒤의 전이는 0 으로 둠)
  set.seed(b)
  i <- cv.row[sample(cv.fit$n, replace = TRUE)]
  z <- suppressWarnings(phase_fit(cv.soj[unlist(i)][, id := rep(seq_along(i) - 1L, lengths(i))], m.covid, c(0L, 1L, 0L, 0L), cv.end, by_state = TRUE, infl = FALSE))
  c(path = upper(group_total(z$p[z$a <= m.covid], 20), 0.95), dr = upper(group_total(monotone(z$p_dr)[z$a <= m.covid], 20), 0.95), empty = any((z$occ > 1e-10 & z$Y == 0 & !cv.end)[seq_len(4 * m.covid)]), flag = z$lost > 1e-10 | z$subst > 0)
}, mc.cores = cores) %>% simplify2array()
covid.total <- lapply(names(cv.total), function(e) data.table(est = e, mean = sum(cv.total[[e]] * (seq_along(cv.total[[e]]) - 1)), q95 = upper(cv.total[[e]], 0.95), lo = quantile(cv.boot[e, ], 0.025), hi = quantile(cv.boot[e, ], 0.975))) %>% rbindlist()
covid.boot <- lapply(names(cv.total), function(e) data.table(est = e, samples = ncol(cv.boot), empty = mean(cv.boot["empty", ]), flag = mean(cv.boot["flag", ]), lo = quantile(cv.boot[e, cv.boot["empty", ] == 0], 0.025), hi = quantile(cv.boot[e, cv.boot["empty", ] == 0], 0.975), lo2 = quantile(cv.boot[e, cv.boot["flag", ] == 0], 0.025), hi2 = quantile(cv.boot[e, cv.boot["flag", ] == 0], 0.975))) %>% rbindlist() # 이런 표본을 제외한 구간
# 추적 중 시작된 인공호흡: 처음부터 사용하지 않은 기간과 한 번 중단한 뒤의 기간을 나누어 계산
cv.start <- cv.soj[state == 1, .(started = sum(to == 2), days = sum(exit - entry)), by = .(weaned = entry > 0)]
print(covid)
print(covid.km)
print(covid.total)
print(covid.boot)
print(cv.start)
print(cv.never[, .N, by = .(never, done)])
print(c(gap = cv.mk$max, at = cv.mk$at, p = cv.mk$p, lost = cv.fit$lost, substituted = cv.fit$subst))

# 3. 두 임상시험의 추정 ------------------------------------------------------------------------
# Colon: 무병 1, 재발 후 0.5, 사망 0 / Cirrhosis: 마지막 방문의 prothrombin 이 정상인 채로 생존한 시간 (방문 사이의 실제 상태는 알 수 없음)
des <- rbind(data.table(Trial = "Colon cancer", Arm = c("Observation", "Levamisole", "Levamisole + 5-FU")), data.table(Trial = "Cirrhosis", Arm = c("Placebo", "Prednisone")))
dead <- c(FALSE, FALSE, TRUE)
soj <- lapply(seq_len(nrow(des)), function(i) out.long[Trial == des$Trial[i] & Arm == des$Arm[i], .(id = rleid(id) - 1L, state, entry, exit, to)])
names(soj) <- des$Arm
rew <- list(`Colon cancer` = list(r = c(2L, 1L, 0L), unit = 0.5), Cirrhosis = list(r = c(1L, 0L, 0L), unit = 1))
fit <- mclapply(names(soj), function(x) {
  w <- rew[[des[Arm == x, Trial]]]
  phase_fit(soj[[x]], m, w$r, dead, unit = w$unit, by_state = TRUE)
}, mc.cores = min(cores, 5)) %>% setNames(names(soj))
pool <- mclapply(names(soj), function(x) {
  w <- rew[[des[Arm == x, Trial]]]
  phase_fit(soj[[x]], m, w$r, dead, unit = w$unit, by_state = FALSE, parts = TRUE)
}, mc.cores = min(cores, 5)) %>% setNames(names(soj))
seeds <- Reduce(function(s, x) nextRNGStream(s), names(pool), accumulate = TRUE, init = .Random.seed)[-1] # 군마다 난수 stream 을 고정: 코어 수가 달라도 같은 P 값
mk <- mclapply(seq_along(pool), function(k) {
  assign(".Random.seed", seeds[[k]], envir = .GlobalEnv)
  markov_check(pool[[k]], B = 2000)
}, mc.cores = min(cores, 5)) %>% setNames(names(pool))
print(sapply(c(fit, pool), function(f) c(lost = f$lost, substituted = f$subst))) # 식별이 안 되는 구간과 검열 hazard 를 대체한 날 (모두 0 이어야 함)

# 한 군의 요약값과 군간 비교 ---------------------------------------------------------------------
one.arm <- mclapply(names(fit), function(x) {
  lapply(c("path", "dr", "mono"), function(e) {
    q <- pick(fit[[x]], e)
    Fa <- cumsum(q$p)
    seF <- sqrt(colSums(t(apply(q$IF, 1, cumsum))^2)) / q$n
    L <- function(h) lin(q$p, q$IF, h)
    sm <- lapply(c(1, 3), function(y) L(as.numeric(q$a > y * yr)))
    fu <- L(as.numeric(q$a >= m))
    mn <- L(q$a / yr)
    w <- exp(1i * half * q$a)
    ph <- sum(q$p * w)
    iph <- as.vector(q$IF %*% w)
    se1 <- function(v) sqrt(sum(v^2)) / q$n
    # median 과 95% CI: 분포함수와 그 신뢰한계가 각각 처음으로 0.5 에 도달하는 값 (감소 구간이 있으면 정렬한 뒤 계산)
    med <- sapply(list(Fa, Fa + 1.96 * seF, Fa - 1.96 * seF), function(v) q$a[which(sort(v) >= 0.5 - 1e-9)[1]]) / yr
    data.table(
      Arm = x, est = e, qty = c("mean", "median", "S1", "S3", "full", "coherence", "phase"),
      value = c(mn[1], med[1], sm[[1]][1], sm[[2]][1], fu[1], Mod(ph), Arg(ph) / half / yr),
      se = c(mn[2], NA, sm[[1]][2], sm[[2]][2], fu[2], se1(Re(Conj(ph) * iph) / Mod(ph)), se1(Im(Conj(ph) * iph) / Mod(ph)^2) / half / yr),
      lo = c(NA, med[2], rep(NA, 5)), hi = c(NA, med[3], rep(NA, 5))
    )
  }) %>% rbindlist()
}, mc.cores = min(cores, 5)) %>% rbindlist()
one.arm[is.na(lo), `:=`(lo = value - 1.96 * se, hi = value + 1.96 * se)]
one.arm[est == "mono", c("se", "lo", "hi") := NA_real_] # 정렬한 추정값에는 표준오차가 없음
# 같은 state-specific weight 를 쓰는 다른 두 방법 (Zhao-Tsiatis, one-step) 과 비교: 5년 내내 최대값인 비율, 곡선 전체에서 doubly robust 와의 최대 차이
other <- lapply(names(fit), function(x) {
  f <- fit[[x]]
  h <- cbind(as.numeric(f$a >= m))
  S <- function(p) (1 - cumsum(p))[f$a < m]
  lapply(list(`Zhao-Tsiatis` = zt_fit(f, h), `One-step` = os_fit(f, h)), function(z) data.table(Arm = x, full = sum(z$p * h), se = z$se, se.dr = lin(f$p_dr, f$IF_dr, h)[["se"]], gap = max(abs(S(z$p) - S(f$p_dr))))) %>% rbindlist(idcol = "est")
}) %>% rbindlist()
print(other[, .(est, Arm, full = 100 * full, se = 100 * se, se.ratio = se / se.dr, gap = 100 * gap)])

contrast <- function(f1, f0, e) {
  x <- pick(f1, e)
  y <- pick(f0, e)
  a <- x$a
  F1 <- cumsum(x$p)
  F0 <- cumsum(y$p)
  lag <- which(a >= yr)[1] - 1 # smallest lattice value of at least one year
  bil <- function(h1, h0) c(sum(x$p * h1), sqrt(sum((x$IF %*% h1)^2) / x$n^2 + sum((y$IF %*% h0)^2) / y$n^2)) # E h(A1, A0) for independent A1, A0
  N <- length(a)
  up <- c(rep(0, lag), F0[1:(N - lag)])
  dn <- c((1 - F0 + y$p)[(lag + 1):N], rep(0, lag))
  w <- exp(1i * half * a)
  th <- function(q) {
    ph <- sum(q$p * w)
    c(Arg(ph), sqrt(sum((Im(Conj(ph) * as.vector(q$IF %*% w)) / Mod(ph)^2)^2)) / q$n)
  }
  t1 <- th(x)
  t0 <- th(y)
  m1 <- lin(x$p, x$IF, a / yr)
  m0 <- lin(y$p, y$IF, a / yr)
  gap <- function(h) {
    k1 <- lin(x$p, x$IF, as.numeric(h))
    k0 <- lin(y$p, y$IF, as.numeric(h))
    c(k1[1] - k0[1], sqrt(k1[2]^2 + k0[2]^2))
  }
  rbind(
    diff = c(m1[1] - m0[1], sqrt(m1[2]^2 + m0[2]^2)), dS1 = gap(a > yr), dS3 = gap(a > 3 * yr), dfull = gap(a >= m), better = bil(F0 - y$p, 1 - F1), same = bil(y$p, x$p), worse = bil(1 - F0, F1 - x$p), win = bil(F0 - y$p / 2, 1 - F1 + x$p / 2),
    gain = bil(up, c((1 - F1 + x$p)[(lag + 1):N], rep(0, lag))), loss = bil(dn, c(rep(0, lag), F1[1:(N - lag)])),
    phase = c(t1[1] - t0[1], sqrt(t1[2]^2 + t0[2]^2)) / half / yr
  ) %>%
    as.data.table(keep.rownames = "qty") %>%
    setnames(c("qty", "value", "se"))
}
pairs <- list(c("Levamisole", "Observation"), c("Levamisole + 5-FU", "Observation"), c("Prednisone", "Placebo"))
two.arm <- mclapply(pairs, function(z) lapply(c("path", "dr", "mono"), function(e) data.table(Arm = z[1], Ref = z[2], est = e, contrast(fit[[z[1]]], fit[[z[2]]], e))) %>% rbindlist(), mc.cores = min(cores, 3)) %>% rbindlist()
two.arm[est == "mono", se := NA_real_]

# win probability as a sum of phase differences: identical to the direct double sum
phase.win <- lapply(pairs, function(z) {
  x <- fit[[z[1]]]
  y <- fit[[z[2]]]
  L <- which(x$a == max(x$a[x$a <= m])) - 1L
  Np <- nextn(2L * L + 1L)
  j <- 1:(Np - 1)
  u <- 2 * pi * j / Np
  k <- 0:(length(x$a) - 1)
  f1 <- fft(c(x$p[1:(L + 1)], rep(0, Np - L - 1)), inverse = TRUE)[-1]
  f0 <- fft(c(y$p[1:(L + 1)], rep(0, Np - L - 1)), inverse = TRUE)[-1]
  S <- (cos(u / 2) - cos((L + 0.5) * u)) / (2 * sin(u / 2))
  data.table(Arm = z[1], j, term = S * Mod(f1) * Mod(f0) * sin(Arg(f1) - Arg(f0)) / Np)
}) %>% rbindlist()
phase.win[, freq := pmin(j, max(j) + 1 - j), by = Arm]
chk <- merge(phase.win[, .(formula = 0.5 + sum(term), first5 = sum(term[freq <= 5]) / sum(term)), by = Arm], two.arm[est == "path" & qty == "win", .(Arm, direct = value)], by = "Arm")
print(chk)

# DR 추정값은 총합이 1 이지만 음의 확률이 생길 수 있음: 크기와, 정렬했을 때 요약값의 변화
mono <- lapply(c("COVID-19", names(fit)), function(x) {
  f <- if (x == "COVID-19") cv.fit else fit[[x]]
  p <- f$p_dr
  S <- 1 - cumsum(p)
  data.table(Arm = x, points = sum(f$a <= if (x == "COVID-19") m.covid else m), days = sum(p < -1e-12), mass = sum(pmax(-p, 0)), rise = max(S - cummin(S)), shift = max(abs(1 - cumsum(monotone(p)) - S)))
}) %>% rbindlist()
mono.diff <- rbindlist(list(one = one.arm[est != "path", .(Arm, qty, est, value)], two = two.arm[est != "path", .(Arm, qty, est, value)]), idcol = "kind") %>%
  dcast(kind + Arm + qty ~ est, value.var = "value") %>%
  .[, change := mono - dr]
print(mono.diff[, .(largest.change = max(abs(change))), by = .(kind, qty)], digits = 2)
print(mono, digits = 3)

# 5년 내내 상태 1 유지: 첫 이탈까지의 Kaplan-Meier (Markov 가정 불필요) 로 P(A = 5y) 를 따로 계산해 비교.
# 마지막 날 끝의 이탈은 A 를 줄이지 않으므로 m - 1 일의 생존확률을 사용. 처음부터 상태 1 이 아닌 환자는 0일에 이탈한 것으로 둠
first.exit <- function(s) {
  k <- summary(survfit(Surv(exit, to > 0) ~ 1, data = s[, .SD[1], by = id][state != 1, `:=`(exit = 0L, to = 1L)]), times = m - 1L, extend = TRUE)
  c(k$surv, k$std.err)
}
stay <- lapply(names(soj), function(x) {
  k <- first.exit(soj[[x]])
  data.table(Arm = x, KM = k[1], KM.se = k[2])
}) %>% rbindlist()
stay <- dcast(one.arm[qty == "full" & est != "mono"], Arm ~ est, value.var = "value")[stay, on = "Arm"]
print(stay)

# 4. 효용 가중치에 따른 민감도 (대장암) ----------------------------------------------------------
sens <- mclapply(split(CJ(w = 0:4, Arm = c("Observation", "Levamisole + 5-FU")), by = c("w", "Arm")), function(g) phase_fit(soj[[g$Arm]], m, c(4L, g$w, 0L), dead, unit = 0.25, by_state = TRUE), mc.cores = min(cores, 10))
sens.tab <- lapply(0:4, function(w) data.table(w = w / 4, contrast(sens[[paste0(w, ".Levamisole + 5-FU")]], sens[[paste0(w, ".Observation")]], "dr"))) %>% rbindlist()

# 과거가 다음 전이에 영향을 주는지 직접 확인 (간경변): 같은 날 정상 상태인 환자 중 '낮아졌다가 돌아온' 환자와 '처음부터 정상' 환자의 비교
hz <- out.long[Trial == "Cirrhosis"][, returned := as.integer(!(entry == 0 & seq_len(.N) == 1)), by = id][state == 1 & exit > entry]
hazard <- lapply(c("Placebo", "Prednisone"), function(x) {
  dd <- hz[Arm == x]
  cx <- coxph(Surv(entry, exit, to == 2) ~ returned, data = dd, cluster = id)
  data.table(Arm = x, HR = exp(coef(cx)), lo = exp(confint(cx))[1], hi = exp(confint(cx))[2], p = summary(cx)$coefficients[, "Pr(>|z|)"], ph = cox.zph(cx)$table["GLOBAL", "p"], dcast(dd[, .(rate = sum(to == 2) / sum(exit - entry) * yr, events = sum(to == 2)), by = returned], . ~ returned, value.var = c("rate", "events"))[, -1])
}) %>% rbindlist()
# 정상 상태를 떠나는 5년 누적 위험 (Nelson-Aalen): 정상인 환자 전체 (Markov 모형이 쓰는 값) 와 처음부터 정상인 환자
cum.leave <- function(d) last(survfit(Surv(entry, exit, to > 0) ~ 1, data = d)$cumhaz)
hazard[, `:=`(cum_all = sapply(Arm, function(x) cum.leave(hz[Arm == x])), cum_since_entry = sapply(Arm, function(x) cum.leave(hz[Arm == x & returned == 0])))]
print(hazard, digits = 3)
# 비례위험 가정이 맞지 않으므로 첫 1년과 그 이후로 나눈 위험비도 계산
hazard.period <- lapply(c("Placebo", "Prednisone"), function(x) {
  dd <- as.data.table(survSplit(Surv(entry, exit, event) ~ ., data = hz[Arm == x, .(id, entry, exit, event = as.integer(to == 2), returned)], cut = 365, episode = "period"))
  z <- summary(coxph(Surv(entry, exit, event) ~ returned:factor(period), data = dd, cluster = id))$conf.int
  data.table(Arm = x, period = c("first year", "later"), HR = z[, 1], lo = z[, 3], hi = z[, 4])
}) %>% rbindlist()
print(hazard.period, digits = 3)

# 과거가 어느 전이를 통해 들어오는지 (Theorem 1) 와 과거로 상태를 나눈 모형 (간경변) -------------------------------------
# full = 모든 방문에서 정상으로 기록된 채 5년 생존, ever = 기록된 정상 기간이 0보다 김 (사망 당일에 처음 정상인 환자 1명은 기간이 0이므로 제외)
cir <- c("Placebo", "Prednisone")
ends <- function(a) cbind(full = as.numeric(a >= m), ever = as.numeric(a > 0))
by.part <- function(s, b = TRUE) {
  f <- suppressWarnings(phase_fit(s, m, rew$Cirrhosis$r, dead, by_state = b, infl = FALSE, parts = TRUE))
  crossprod(ends(f$a), cbind(path = f$p, dr = f$p_dr, gap = f$p_dr - f$p, f$part))
}
part <- lapply(cir, function(x) {
  row <- split(seq_len(nrow(soj[[x]])), soj[[x]]$id)
  bt <- mclapply(1:1000, function(b) {
    set.seed(b)
    i <- row[sample(length(row), replace = TRUE)]
    by.part(soj[[x]][unlist(i)][, id := rep(seq_along(i) - 1L, lengths(i))])
  }, mc.cores = cores) %>% simplify2array()
  as.data.table(as.table(by.part(soj[[x]]))) %>% setnames(c("qty", "item", "value")) %>%
    .[, `:=`(Arm = x, lo = as.vector(apply(bt, 1:2, quantile, 0.025)), hi = as.vector(apply(bt, 1:2, quantile, 0.975)))]
}) %>% rbindlist()
print(dcast(part, Arm + qty ~ item, value.var = "value"), digits = 3)
# 공통 가중치로 계산한 전이별 분해: 환자 간 가중치의 차이가 없으므로 누적값과 전이의 관계만 반영
part.common <- lapply(cir, function(x) as.data.table(as.table(by.part(soj[[x]], FALSE)))[, Arm := x]) %>% rbindlist() %>% setnames(c("qty", "item", "value", "Arm"))
print(dcast(part.common, Arm + qty ~ item, value.var = "value"), digits = 3)
# 두 추정값과, Markov 가정이 없는 계산: full 은 첫 이탈까지의 Kaplan-Meier, ever 는 첫 정상 기록과 그 전의 사망을 경쟁위험으로 둔 Aalen-Johansen (0일이 있어 하루씩 뒤로 옮김)
free <- lapply(cir, function(x) {
  z <- soj[[x]][, .SD[1], by = id][, `:=`(day = fifelse(state == 1, 0L, exit), event = factor(fifelse(state == 1 | to == 1, 1, fifelse(to == 3, 2, 0)), 0:2))]
  k <- summary(survfit(Surv(day + 1, event) ~ 1, data = z), times = m, extend = TRUE)
  e <- lapply(names(est.name), function(v) t(apply(ends(fit[[x]]$a), 2, function(h) lin(pick(fit[[x]], v)$p, pick(fit[[x]], v)$IF, h)))) %>% do.call(what = rbind)
  data.table(Arm = x, item = rep(c("free", names(est.name)), each = 2), qty = c("full", "ever"), value = c(stay[Arm == x, KM], k$pstate[1, 2], e[, 1]), se = c(stay[Arm == x, KM.se], k$std.err[1, 2], e[, 2]))
}) %>% rbindlist()
# 정상과 낮음을 각각 '처음부터' 와 '한 번 이상 바뀐 뒤' 로 나눈 5상태 모형
divided <- mclapply(cir, function(x) {
  f <- phase_fit(out.visit[version == "recorded" & Arm == x, .(id = rleid(id) - 1L, state = state5, entry, exit, to = to5)], m, c(1L, 0L, 1L, 0L, 0L), c(rep(FALSE, 4), TRUE), by_state = FALSE)
  assign(".Random.seed", seeds[[match(x, names(pool))]], envir = .GlobalEnv)
  k <- markov_check(f, B = 2000)
  e <- apply(ends(f$a), 2, function(h) lin(f$p, f$IF, h))
  data.table(Arm = x, qty = colnames(e), value = e[1, ], se = e[2, ], max = k$max, at = k$at / yr, p = k$p)
}, mc.cores = 2) %>% rbindlist()
print(free, digits = 4)
print(divided, digits = 3)

# 방문 사이의 변화 날짜를 달리 정한 이력으로 간경변 분석을 반복: recorded 는 위의 결과와 같아야 함 -----------------------------
job <- CJ(version = names(place), Arm = cir, sorted = FALSE)
dated <- mclapply(seq_len(nrow(job)), function(i) {
  x <- job$Arm[i]
  z <- out.visit[version == job$version[i] & Arm == x]
  s <- z[, .(id = rleid(id) - 1L, state, entry, exit, to)]
  f <- phase_fit(s, m, rew$Cirrhosis$r, dead, by_state = TRUE)
  assign(".Random.seed", seeds[[match(x, names(pool))]], envir = .GlobalEnv)
  k <- markov_check(phase_fit(s, m, rew$Cirrhosis$r, dead, by_state = FALSE), B = 2000)
  h <- summary(coxph(Surv(entry, exit, to == 2) ~ later, data = z[state == 1 & exit > entry], cluster = id))$conf.int
  all5 <- as.numeric(f$a >= m)
  e <- rbind(mean = lin(f$p_dr, f$IF_dr, f$a / yr), path = lin(f$p, f$IF, all5), dr = lin(f$p_dr, f$IF_dr, all5), km = first.exit(s))
  rbind(data.table(job[i], qty = rownames(e), value = e[, 1], se = e[, 2]), data.table(job[i], qty = c("HR", "gap"), value = c(h[1], k$max), lo = c(h[3], NA), hi = c(h[4], NA), p = c(NA, k$p)), fill = TRUE)
}, mc.cores = min(cores, 10)) %>% rbindlist()
dated[!is.na(se), `:=`(lo = value - 1.96 * se, hi = value + 1.96 * se)]
dated.diff <- merge(dated[Arm == "Prednisone" & !is.na(se)], dated[Arm == "Placebo", .(version, qty, v0 = value, s0 = se)], by = c("version", "qty"), sort = FALSE)[, .(version, Arm = "Prednisone versus placebo", qty, value = value - v0, se = sqrt(se^2 + s0^2))][, `:=`(lo = value - 1.96 * se, hi = value + 1.96 * se)]
print(dcast(dated, Arm + version ~ qty, value.var = "value"), digits = 3)
print(dated[qty == "gap", .(Arm, version, p)])
print(dated.diff, digits = 3)

# 방문 때만 상태를 아는 Markov 모형 (Kay 1986; Andersen, Hansen, Keiding 1991): 전이율은 계획된 방문 (3, 6, 12개월) 사이에서 일정하고, 기간에 따른 변화는 두 사망률에 공통
cut <- c(0.25, 0.5, 1)
len <- diff(c(0, cut, m / yr))
panel.fit <- mclapply(cir, function(x) {
  d <- as.data.frame(panel[Arm == x])
  f <- msm(state ~ year, subject = id, data = d, qmatrix = rbind(c(0, 1, 0.2), c(1, 0, 0.5), 0), deathexact = 3, censor = 9, censor.states = 1:2, pci = cut, center = FALSE,
           constraint = setNames(rep(list(c(1, 2, 3, 2)), 3), c("timeperiod[0.25,0.5)", "timeperiod[0.5,1)", "timeperiod[1,Inf)")), control = list(fnscale = 2000, maxit = 2000))
  p0 <- panel[Arm == x, state[1] == 1, by = id][, mean(V1)]
  set.seed(match(x, cir))
  b <- rbind(f$estimates, mvtnorm::rmvnorm(2000, f$estimates, f$covmat)) # 첫 행은 추정값, 나머지는 신뢰구간을 위한 표본
  p <- c(p0, rbinom(2000, uniqueN(d$id), p0) / uniqueN(d$id))
  r <- sapply(seq_len(nrow(b)), function(i) {
    Q <- lapply(seq_along(len), function(j) { q <- exp(b[i, 1:4] + (j > 1) * b[i, 4 * max(j - 1, 1) + 1:4]); rbind(c(-q[1] - q[2], q[1], q[2]), c(q[3], -q[3] - q[4], q[4]), 0) }) # 1>2, 1>3, 2>1, 2>3
    now <- c(p[i], 1 - p[i], 0)
    time <- 0
    for (j in seq_along(len)) {
      M <- MatrixExp(rbind(cbind(Q[[j]], c(1, 0, 0)), 0), len[j]) # 마지막 열: 이 기간에 정상으로 지낸 시간의 기댓값
      time <- time + sum(now * M[1:3, 4])
      now <- as.numeric(now %*% M[1:3, 1:3])
    }
    P <- lapply(seq_along(len), function(j) MatrixExp(Q[[j]], min(len[j], 1))) # 계획된 방문 간격 (3, 3, 6개월, 그 뒤 매년) 의 전이확률
    c(mean = time, true = p[i] * exp(sum(sapply(seq_along(len), function(j) Q[[j]][1, 1] * len[j]))), planned = p[i] * P[[1]][1, 1] * P[[2]][1, 1] * P[[3]][1, 1] * P[[4]][1, 1]^3 * sum(P[[4]][1, 1:2]))
  })
  list(r = r, conv = f$opt$convergence, m2ll = f$minus2loglik)
}, mc.cores = 2) %>% setNames(cir)
ci <- function(r) data.table(qty = rownames(r), value = r[, 1], lo = apply(r[, -1], 1, quantile, 0.025), hi = apply(r[, -1], 1, quantile, 0.975))
seen <- rbind(rbindlist(lapply(panel.fit, function(z) ci(z$r)), idcol = "Arm"), data.table(Arm = "Prednisone versus placebo", ci(panel.fit$Prednisone$r - panel.fit$Placebo$r)))
print(seen, digits = 3)
print(sapply(panel.fit, function(z) c(convergence = z$conv, minus2loglik = z$m2ll)))

# 연속된 두 방문의 비교: 정상인 방문 다음의 방문에서 낮을 odds 가 과거에 따라 다른지. 방문 사이의 상태에 대한 가정이 필요 없음
pair <- visit[low == 0 & !is.na(next.low) & day + gap <= m]
memory <- lapply(cir, function(x) lapply(c(time = "ns(day, 3) + log(gap)", index = "ns(day, 3) + log(gap) + ns(index, 3)"), function(z) {
  h <- summary(geepack::geeglm(as.formula(paste("next.low ~ returned +", z)), family = binomial, data = pair[Arm == x], id = id, corstr = "independence"))$coefficients["returned", ]
  data.table(Arm = x, OR = exp(h[[1]]), lo = exp(h[[1]] - 1.96 * h[[2]]), hi = exp(h[[1]] + 1.96 * h[[2]]), p = h[[4]])
}) %>% rbindlist(idcol = "adjusted")) %>% rbindlist()
pair.n <- pair[, .(pairs = .N, patients = uniqueN(id), next.low = sum(next.low), index = as.numeric(median(index)), months = median(gap) / 30.4375), by = .(Arm, returned)][order(Arm, returned)]
print(pair.n, digits = 3)
print(memory, digits = 3)

# 5. 임상 경로별 진폭 (사망을 재발 여부로 나눈 4상태) ------------------------------------------------
path.name <- c("Disease-free for 5 years", "Alive after recurrence", "Died after recurrence", "Died, no earlier recurrence")
amp <- lapply(c("Observation", "Levamisole", "Levamisole + 5-FU"), function(x) {
  s <- copy(soj[[x]])[state == 1 & to == 3, to := 4L]
  na <- with(s, na_increments(state, entry, exit, to, rep(1, length(state)), 4L, m))
  z <- path_sum(na$dL, c(1, 0.5, 0, 0), matrix(0, 4, 4), c(1, 0, 0, 0), half, m)[1, ]
  w <- Re(path_sum(na$dL, c(1, 0.5, 0, 0), matrix(0, 4, 4), c(1, 0, 0, 0), 0, m)[1, ])
  data.table(Arm = x, pathway = path.name, prob = w, amp = z)
}) %>% rbindlist()
print(amp[, .(pathway, prob = round(prob, 3), length = round(Mod(amp), 3), years = round((Arg(amp) %% (2 * pi)) / half / yr, 2)), by = Arm])
print(amp[, .(total = round(Mod(sum(amp)), 3), sum.of.lengths = round(sum(Mod(amp)), 3)), by = Arm])

# 6. 실수 가중치와 phase 의 condition number, 배정밀도 복원 오차 -------------------------------------
cheb <- function(n) cos((2 * (1:n) - 1) * pi / (2 * n))
design <- setNames(list(cheb, function(n) (1 + cheb(n)) / 2), c("Real weights, both signs", "Real weights, positive")) # w(a) = x^a, x in (-1, 1) or (0, 1)
inv.real <- function(x) {
  n <- length(x)
  X <- mpfr(x, 400)
  s <- sqrt(rowSums(outer(x, 0:(n - 1), `^`)^2))
  sapply(1:n, function(j) {
    p <- mpfr(1, 400)
    for (i in setdiff(1:n, j)) p <- (c(mpfr(0, 400), p) - c(X[i] * p, mpfr(0, 400))) / (X[j] - X[i])
    asNumeric(p) * s[j]
  })
}
grid.n <- c(3, 5, 7, 9, 11, 13, 16, 21, 26, 31, 36, 41, 46, 51, 61)
g <- CJ(n = grid.n, d = names(design))[order(-n)]
cond <- mclapply(split(g, seq_len(nrow(g))), function(z) {
  x <- design[[z$d]](z$n)
  V <- outer(x, 0:(z$n - 1), `^`)
  V <- V / sqrt(rowSums(V^2))
  k <- 0:(z$n - 1)
  f <- fit$Observation
  p <- as.vector(rowsum(f$p[f$a <= m], pmin(round(f$a[f$a <= m] / m * (z$n - 1)), z$n - 1)))
  b <- as.vector(V %*% p)
  data.table(n = z$n, design = z$d, kappa = svd(V)$d[1] * svd(inv.real(x))$d[1], err = max(abs(qr.solve(V, b, tol = 0) - p)))
}, mc.cores = cores, mc.preschedule = FALSE) %>% rbindlist()
cond <- rbind(cond, lapply(grid.n, function(n) {
  f <- fit$Observation
  p <- as.vector(rowsum(f$p[f$a <= m], pmin(round(f$a[f$a <= m] / m * (n - 1)), n - 1)))
  data.table(n, design = "Complex phases", kappa = 1, err = max(abs(Re(fft(fft(p, inverse = TRUE))) / n - p), 1e-17))
}) %>% rbindlist())
cat.const <- 0.915965594177219
low <- data.table(n = grid.n)[, kappa := exp(4 * cat.const / pi * (n - 1) / 2) / (4 * sqrt(n))]
print(dcast(cond, n ~ design, value.var = "kappa"), digits = 3)
print(dcast(cond, n ~ design, value.var = "err"), digits = 3)
print(low, digits = 3)

# 7. 모의실험 요약 ---------------------------------------------------------------------------
sim <- lapply(list.files("results", "^sim_.*rds$", full.names = TRUE), readRDS) %>% rbindlist()
sc.name <- c(A = "A. Markov, independent censoring", B = "B. Frailty, independent censoring", C = "C. Markov, state-dependent censoring", D = "D. Frailty, state-dependent censoring", E = "E. Trial patients, staggered entry", F = "F. Trial patients, dropout after recurrence")
es.name <- c(naive = "Kaplan\u2013Meier on accumulated time", zt_marginal = "Zhao\u2013Tsiatis, common weights", zt_state = "Zhao\u2013Tsiatis, state-specific weights", os_marginal = "One-step, common weights", os_state = "One-step, state-specific weights", path = est.name[["path"]], dr_marginal = "Doubly robust path sum, common weights", dr_state = "Doubly robust path sum, state-specific weights", dr_monotone = "Doubly robust path sum, state-specific weights, rearranged")
sim.sum <- sim[estimator %in% names(es.name) & target %in% c("S52", "S130", "S208", "mean", "W1", "win"), .(reps = .N, bias = mean(est - true), sd = sd(est), rmse = sqrt(mean((est - true)^2)), cover = mean(abs(est - true) <= 1.96 * se), err = mean(est), bad = sum(!is.finite(est))), by = .(scenario, n, estimator, target)] # 정렬한 곡선 (dr_monotone) 은 표준오차가 없어 cover 도 NA
mk.sum <- sim[estimator == "markov_check", .(reject = mean(est < 0.05), reps = .N), by = .(scenario, n)]
print(mk.sum)
sim.flag <- sim[estimator %in% c("lost", "subst"), .(share = mean(est > 1e-10), largest = max(est)), by = .(scenario, n, estimator)][share > 0]
print(sim.flag)
# 곡선 전체 (520개 threshold) 에서 bias 의 절대값이 가장 큰 지점
curve <- lapply(list.files("results", "^curve_.*rds$", full.names = TRUE), readRDS) %>% rbindlist()
curve.max <- curve[, .SD[which.max(abs(bias))], by = .(scenario, n, estimator)]
print(dcast(curve.max[, .(scenario, n, estimator, cell = sprintf("%.2f at %.1f y", 100 * bias, a / 52))], scenario + n ~ estimator, value.var = "cell"))
print(curve[estimator %in% names(es.name)[1:8], .(largest.mcse = 100 * max(mcse))])
# 정렬 (monotone rearrangement) 로 바뀐 bias 의 최대값: 곡선 전체, 세 threshold
mono.shift <- dcast(curve[estimator %in% c("dr_state", "dr_monotone")], scenario + n + a ~ estimator, value.var = "bias")[, .(largest = 100 * max(abs(dr_monotone - dr_state)), at = a[which.max(abs(dr_monotone - dr_state))] / 52, thresholds = 100 * max(abs(dr_monotone - dr_state)[a %in% c(52, 130, 208)])), by = .(scenario, n)]
print(mono.shift)
# median 의 95% CI 가 참값을 포함한 비율
med.sum <- sim[target == "median_in", .(cover = mean(est), reps = .N), by = .(scenario, n, estimator)]
print(dcast(med.sum, scenario + n ~ estimator, value.var = "cover"))
# 같은 state-specific weight 를 쓰는 다른 방법 대신 doubly robust 를 쓸 때 RMSE (세 확률) 와 curve error 의 변화 (%): 두 방법의 변형은 Supplement S10
# se = 변화의 Monte Carlo 표준오차: 두 방법을 같은 표본에 적용했으므로 replicate 별로 짝지어 delta method 로 계산
loss <- sim[target %in% c("S52", "S130", "S208", "W1"), .(scenario, n, target, rep, estimator, loss = fifelse(target == "W1", est, (est - true)^2))]
relative <- function(es, ref) {
  merge(loss[estimator %in% es], loss[estimator == ref, .(scenario, n, target, rep, dr = loss)], by = c("scenario", "n", "target", "rep"))[, {
    k <- if (target == "W1") 1 else 0.5 # RMSE = square root of the mean loss
    ratio <- (mean(dr) / mean(loss))^k
    .(change = 100 * (ratio - 1), se = 100 * ratio * k * sd(dr / mean(dr) - loss / mean(loss)) / sqrt(.N))
  }, by = .(scenario, n, target, estimator)]
}
rel <- relative(c("zt_state", "zt_fixed", "zt_known", "zt_improved", "os_state", "os_state1", "os_state3"), "dr_state")
print(rel[, .(min = min(change), max = max(change), se = max(se), within.error = sum(abs(change) < 1.96 * se)), by = .(estimator, n, target)])
# 개선된 Zhao-Tsiatis 추정량 (1999) 을 원래대로 common weight 로 쓸 때: 검열이 건강상태와 무관한 A, B, E 에서 common weight 의 doubly robust 와 비교
rel.c <- relative("zt_improved_c", "dr_marginal")[scenario %in% c("A", "B", "E")]
print(rel.c[, .(min = min(change), max = max(change), se = max(se)), by = target])
cat("non-finite estimates:", sum(sim.sum$bad), "\n")
print(sim[target == "mean" & estimator %in% c("path", "dr_marginal")] %>% dcast(scenario + n + rep ~ estimator, value.var = "est") %>% .[, max(abs(path - dr_marginal))])

saveRDS(list(toy = toy.out, covid = covid, covid.km = covid.km, covid.total = covid.total, covid.boot = covid.boot, covid.markov = cv.mk[c("at", "max", "p")], rel.common = rel.c, one.arm = one.arm, two.arm = two.arm, mono = mono, mono.diff = mono.diff, hazard = hazard, hazard.period = hazard.period, part = part, part.common = part.common, free = free, divided = divided, dated = rbind(dated, dated.diff, fill = TRUE), seen = seen, pair.n = pair.n, memory = memory, other = other, rel = rel, sim.flag = sim.flag, curve.max = curve.max, mono.shift = mono.shift, median = med.sum, amp = amp, sens = sens.tab, cond = cond, low = low, sim = sim.sum, markov.sim = mk.sum, stay = stay, markov = lapply(mk, `[`, c("at", "max", "p")), win.phase = chk), "results/estimates.rds")
source("report.R")
