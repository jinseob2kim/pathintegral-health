# analysis.R 의 결과를 표 (Excel) 와 그림 (PPT, PNG) 으로 저장. analysis.R 끝에서 source 됨
col <- c(Observation = "#f47230", Levamisole = "#00b894", `Levamisole + 5-FU` = "#257de0", Placebo = "#f47230", Prednisone = "#257de0")
ink <- "#191919"
ink2 <- "#666666"
hair <- "#dddddd"
theme_set(theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(), panel.grid.major = element_line(color = hair, linewidth = 0.3), axis.text = element_text(color = ink2), axis.title = element_text(color = ink),
    plot.title = element_text(size = 12.5, face = "bold", color = ink), plot.subtitle = element_text(size = 10.5, color = ink2), plot.tag = element_text(face = "bold", size = 14), legend.position = "top", legend.title = element_blank(), legend.text = element_text(color = ink), plot.title.position = "plot", strip.text = element_text(face = "bold", color = ink, hjust = 0)
  ))
pct <- function(x) paste0(100 * x, "%")
minus <- scales::label_number(style_negative = "minus")
curve.dt <- function(x, e) {
  q <- pick(fit[[x]], e)
  I <- t(apply(q$IF, 1, cumsum))
  d <- data.table(Arm = x, est = est.name[[e]], a = q$a / yr, S = 1 - cumsum(q$p), se = sqrt(colSums(I^2)) / q$n)[a < m / yr]
  d <- d[unique(round(seq(1, .N, length.out = 500)))][, `:=`(lo = S - 1.96 * se, hi = S + 1.96 * se)]
  d[, c("S", "lo", "hi") := lapply(.SD, function(v) pmin(pmax(v, 0), 1)), .SDcols = c("S", "lo", "hi")][]
} # 1 + 1e-15 would be dropped by the axis limits and crash rvg::dml

# Figure 1: 환자 8명의 예 --------------------------------------------------------------------
mcol <- setNames(c("#7a8794", "#6a4ce2", "#f47230"), c(est.name, "Kaplan\u2013Meier"))
arc <- data.table(t = seq(0, pi, length.out = 200))
deg <- function(a, len = 1) data.table(x = len * cos(pi * a / 18), y = len * sin(pi * a / 18)) # months -> direction
arrow.plot <- function(title, d, col, lty = rep("solid", length(col))) { # d: x, y, what
  ggplot(d[, what := factor(what, names(col))]) +
    geom_path(data = arc, aes(cos(t), sin(t)), color = "#aab4be", linewidth = 0.4) +
    geom_text(data = cbind(lab = c("0 months", "6", "12", "18 months"), h = c(0, 0.5, 0.5, 1), deg(c(0, 6, 12, 18), 1.1)), aes(x, y, label = lab, hjust = h), size = 3.5, color = ink2) +
    geom_segment(aes(0, 0, xend = x, yend = y, color = what, linetype = what, linewidth = what), arrow = arrow(length = unit(0.2, "cm"), type = "closed"), key_glyph = "path") +
    scale_color_manual(values = col) +
    scale_linetype_manual(values = setNames(lty, names(col))) +
    scale_linewidth_manual(values = setNames(c(0.6, rep(1.4, length(col) - 1)), names(col))) +
    coord_equal(xlim = c(-1.75, 1.75), ylim = c(-0.08, 1.2)) +
    labs(title = title, x = NULL, y = NULL) +
    guides(color = guide_legend(nrow = length(col) - 1)) +
    theme(axis.text = element_blank(), panel.grid.major = element_blank(), legend.text = element_text(size = 9), legend.box.spacing = unit(2, "pt"), legend.key.width = unit(0.8, "cm"), legend.key.height = unit(0.42, "cm"))
}
rows <- copy(toy)[order(TWiST, -U)][, row := 8:1]
sw <- toy.long[rows, on = "id"][, State := factor(state, 1:2, c("With toxicity", "Without toxicity or relapse (counts for A)"))]
f1a <- ggplot(sw) +
  geom_segment(aes(x = entry, xend = exit, y = row, yend = row, color = State), linewidth = 4.2) +
  geom_point(data = sw[to != 2], aes(exit, row, shape = fifelse(to == 3, "Relapse", "End of follow-up")), size = 2.5, stroke = 1.1, color = ink) +
  geom_text(data = rows, aes(x = 19.2, y = row, label = fifelse(U < TR, sprintf("%d so far", as.integer(U * (TOX == 0))), sprintf("%d", TWiST))), hjust = 0, size = 3.5, color = ink) +
  annotate("text", x = 19.2, y = 9, label = "A, months", hjust = 0, fontface = "bold", size = 3.5, color = ink) +
  scale_color_manual(values = c("#c3cad1", "#257de0")) +
  scale_shape_manual(values = c(Relapse = 4, `End of follow-up` = 1)) +
  scale_x_continuous(breaks = seq(0, 18, 6), limits = c(0, 27)) +
  scale_y_continuous(breaks = 1:8, labels = 8:1, limits = c(0.5, 9.3)) +
  labs(title = "Eight patient histories", x = "Months from start of treatment", y = "Patient") +
  guides(color = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  theme(aspect.ratio = 0.62, panel.grid.major.y = element_blank(), legend.text = element_text(size = 9), legend.key.width = unit(0.4, "cm"), legend.box = "vertical", legend.box.spacing = unit(2, "pt"), legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0))
f1b <- arrow.plot("The four possible histories as arrows", rbind(cbind(deg(c(0, 6, 12, 18)), what = "One history"), cbind(deg(9, Mod(sum(toy.fit$p * exp(1i * pi * toy.fit$a / 18)))), what = "Average: the path sum, pointing to 9 months")),
                  c("One history" = "#7a8794", "Average: the path sum, pointing to 9 months" = "#6a4ce2")) + guides(color = guide_legend(nrow = 2))
f1c <- arrow.plot("A patient censored after 9 good months", rbind(cbind(deg(c(12, 18)), what = "Possible complete histories: relapse at 12 or 18 months"), cbind(deg(9), what = "Observed past: 9 months"), cbind(deg(15, cos(pi / 6)), what = "Observed past \u00d7 expected future")),
                  c("Possible complete histories: relapse at 12 or 18 months" = "#7a8794", "Observed past: 9 months" = "#257de0", "Observed past \u00d7 expected future" = "#6a4ce2"), c("42", "solid", "solid")) + guides(color = guide_legend(nrow = 3))
d1 <- melt(toy.out[, .(a, path, km)], id.vars = "a", variable.name = "est", value.name = "S")[, `:=`(S = pmax(S, 0), est = factor(est, c("path", "km"), c("Path sum (equal to the true distribution)", "Kaplan\u2013Meier on accumulated time")))]
f1d <- ggplot(d1, aes(a, S, color = est, linetype = est)) +
  geom_step(linewidth = 0.9) +
  scale_color_manual(values = c("#6a4ce2", "#f47230")) +
  scale_linetype_manual(values = c("solid", "42")) +
  scale_y_continuous(labels = pct, limits = c(0, 1)) +
  scale_x_continuous(breaks = seq(0, 18, 6)) +
  labs(title = "Estimated distribution of A", x = "a, months without toxicity or relapse", y = "Patients with A > a") +
  guides(color = guide_legend(nrow = 2)) +
  theme(aspect.ratio = 0.62, legend.box.spacing = unit(2, "pt"), legend.key.width = unit(0.9, "cm"))

# Figure 4: COVID-19 입원환자 -------------------------------------------------------------------
hs <- cv.soj[, .(start = first(state), end = last(exit), last = last(to), vent = sum((state == 2) * (exit - entry))), by = id][order(-start, vent, end)][, row := .N:1]
sw3 <- cv.soj[hs, on = "id"][, State := factor(state, 2:1, c("Ventilated", "Not ventilated"))]
f4a <- ggplot(sw3) +
  geom_segment(aes(x = entry, xend = exit, y = row, yend = row, color = State), linewidth = 1.9) +
  geom_point(data = hs, aes(end + 0.55, row, shape = factor(fcase(last == 3, "Died", last == 4, "Discharged", default = "Follow-up ended"), c("Discharged", "Died", "Follow-up ended"))), size = 1.6, stroke = 0.8, color = ink) +
  scale_color_manual(values = c("#257de0", "#c3cad1")) +
  scale_shape_manual(values = c(Discharged = 1, Died = 4, `Follow-up ended` = 62)) +
  scale_x_continuous(breaks = seq(0, 28, 7), limits = c(0, 29)) +
  scale_y_continuous(breaks = NULL, expand = expansion(0.015)) +
  labs(title = "53 patient histories", x = "Days since start of treatment", y = "One line per patient") +
  guides(color = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  theme(aspect.ratio = 1.55, legend.box = "vertical", legend.text = element_text(size = 9), legend.box.spacing = unit(2, "pt"), legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0))
c3 <- rbind(lapply(c("path", "dr"), function(e) {
  q <- pick(cv.fit, e)
  data.table(est = est.name[[e]], a = q$a, S = 1 - cumsum(q$p), se = sqrt(colSums(t(apply(q$IF, 1, cumsum))^2)) / q$n)[a < m.covid]
}) %>% rbindlist(), data.table(est = "Kaplan\u2013Meier", a = 0:27, S = cv.k$surv, se = NA))[, `:=`(lo = pmax(S - 1.96 * se, 0), hi = pmin(S + 1.96 * se, 1))]
c3 <- rbind(c3, c3[a == 27][, a := 28])[, est := factor(est, names(mcol))] # 마지막 구간 (27일 초과) = 28일 모두 사용한 비율
f4b <- ggplot(c3, aes(a, S, color = est)) +
  geom_ribbon(data = c3[est == est.name[["dr"]] & a < 28, .(x = c(a, a + 1), lo, hi), by = a], aes(x, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = mcol[[est.name[["dr"]]]], alpha = 0.12) +
  geom_step(aes(linetype = est), linewidth = 0.8) +
  scale_color_manual(values = mcol) +
  scale_linetype_manual(values = c("solid", "solid", "42")) +
  scale_y_continuous(labels = pct, limits = c(0, 1)) +
  scale_x_continuous(breaks = seq(0, 28, 7)) +
  labs(title = "Days on a ventilator, A", x = "a, days", y = "Patients with A > a") +
  guides(color = guide_legend(nrow = 2)) +
  theme(aspect.ratio = 0.62, legend.box.spacing = unit(2, "pt"), legend.key.width = unit(0.8, "cm"))
t3 <- data.table(days = seq_along(cv.total$dr) - 1, p = cv.total$dr)[, bin := 10 * (days %/% 10)][, .(p = sum(p)), by = bin][bin <= 400]
f4c <- ggplot(t3, aes(bin + 5, p)) +
  geom_col(width = 9, fill = "#b6a8f0") +
  geom_vline(xintercept = covid.total[est == "dr", c(mean, q95)], color = ink, linewidth = 0.5, linetype = c("solid", "42")) +
  annotate("text", x = covid.total[est == "dr", c(mean, q95)] + c(-5, 5), y = max(t3$p) * c(1.13, 1.13), label = covid.total[est == "dr", c(sprintf("mean %.0f", mean), sprintf("95th percentile %.0f", q95))], hjust = c(1, 0), size = 3.5, color = ink) +
  scale_x_continuous(breaks = seq(0, 400, 100), limits = c(0, 425)) +
  scale_y_continuous(labels = pct, expand = expansion(c(0, 0.08))) +
  labs(title = "Total for the next 20 patients", x = "Ventilator days", y = "Probability per 10 days") +
  theme(aspect.ratio = 0.62)

# Figure 5: 대장암 시험, 환자의 경로에서 분포까지 ---------------------------------------------------
ob <- fit$Observation$obs[done == TRUE][order(acc)]
pt <- ob[round(quantile(seq_len(.N), c(.04, .14, .24, .34, .44, .54, .72, .92)))][, `:=`(row = 8:1, years = acc * 0.5 / yr)]
sw4 <- merge(soj$Observation[exit > entry], pt[, .(id, row, years)], by = "id")[, State := factor(state, 1:2, c("Disease-free (weight 1)", "After recurrence (weight 0.5)"))]
f5a <- ggplot(sw4) +
  geom_segment(aes(x = entry / yr, xend = exit / yr, y = row, yend = row, color = State), linewidth = 4.2) +
  geom_point(data = sw4[to == 3], aes(exit / yr, row, shape = "Death"), size = 2.6, stroke = 1.1, color = ink) +
  geom_text(data = pt, aes(x = 5.25, y = row, label = sprintf("%.1f y", years)), hjust = 0, size = 3.5, color = ink) +
  annotate("text", x = 5.25, y = 9, label = "A", hjust = 0, fontface = "bold", size = 3.8, color = ink) +
  scale_color_manual(values = c("#3d4a57", "#aab4be")) +
  scale_shape_manual(values = 4) +
  scale_x_continuous(breaks = 0:5, limits = c(0, 6.1)) +
  scale_y_continuous(breaks = 1:8, labels = 8:1, limits = c(0.5, 9.2)) +
  labs(title = "Eight patient histories", x = "Years since randomization", y = "Patient") +
  guides(color = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  theme(aspect.ratio = 0.72, panel.grid.major.y = element_blank(), legend.text = element_text(size = 9), legend.key.width = unit(0.4, "cm"), legend.box = "vertical", legend.box.spacing = unit(2, "pt"), legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0))
tick <- data.table(y = 0:5)[, t := pi * y / 5]
mean8 <- pt[, mean(exp(1i * pi * years / (m / yr)))]
f5b <- ggplot() +
  geom_path(data = arc, aes(cos(t), sin(t)), color = "#aab4be", linewidth = 0.4) +
  geom_text(data = tick, aes(1.16 * cos(t), 1.12 * sin(t), label = paste(y, "y")), size = 3.5, color = ink2) +
  geom_segment(data = pt, aes(0, 0, xend = cos(pi * years / (m / yr)), yend = sin(pi * years / (m / yr))), color = "#7a8794", linewidth = 0.5, arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  annotate("segment", x = 0, y = 0, xend = Re(mean8), yend = Im(mean8), color = "#6a4ce2", linewidth = 1.5, arrow = arrow(length = unit(0.28, "cm"), type = "closed")) +
  coord_equal(xlim = c(-1.3, 1.3), ylim = c(-0.08, 1.2)) +
  labs(title = "Each history becomes an arrow", subtitle = "angle = accumulated outcome A; thick arrow = average of the eight", x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid.major = element_blank())
tr <- lapply(c("Observation", "Levamisole + 5-FU"), function(x) {
  q <- fit[[x]]
  u <- sort(c(half, seq(0, 4 * half, length.out = 500)))
  z <- sapply(u, function(v) sum(q$p_dr * exp(1i * v * q$a)))
  data.table(Arm = x, turn = u / half, re = Re(z), im = Im(z))
}) %>%
  rbindlist() %>%
  .[, Arm := factor(Arm, names(col)[c(1, 3)])]
f5c <- ggplot(tr, aes(re, im, color = Arm)) +
  annotate("path", x = cos(2 * arc$t), y = sin(2 * arc$t), color = "#aab4be", linewidth = 0.4) +
  geom_hline(yintercept = 0, color = hair, linewidth = 0.4) +
  geom_vline(xintercept = 0, color = hair, linewidth = 0.4) +
  geom_path(linewidth = 0.8) +
  geom_point(data = tr[, .SD[which.min(abs(turn - 1))], by = Arm], size = 3) +
  annotate("text", x = 1.05, y = 0.13, label = "u = 0", hjust = 0, size = 3.5, color = ink) +
  annotate("text", x = -1.02, y = 0.62, label = "half turn", hjust = 1, size = 3.5, color = ink) +
  annotate("segment", x = -0.99, y = 0.6, xend = c(-0.5, -0.32), yend = c(0.29, 0.42), color = "#aab4be", linewidth = 0.4) +
  scale_color_manual(values = col) +
  coord_equal(xlim = c(-1.55, 1.45), ylim = c(-1.02, 1.02)) +
  scale_x_continuous(labels = minus) +
  scale_y_continuous(labels = minus) +
  labs(title = "Path sum for two trial arms", x = "Real part", y = "Imaginary part") +
  theme(legend.box.spacing = unit(2, "pt"))
c4 <- lapply(c("Observation", "Levamisole + 5-FU"), curve.dt, e = "dr") %>%
  rbindlist() %>%
  .[, Arm := factor(Arm, names(col)[c(1, 3)])]
f5d <- ggplot(c4, aes(a, S, color = Arm, fill = Arm)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.12, color = NA) +
  geom_step(linewidth = 0.8) +
  scale_color_manual(values = col) +
  scale_fill_manual(values = col) +
  scale_y_continuous(labels = pct, limits = c(0, 1)) +
  scale_x_continuous(breaks = 0:5) +
  labs(title = "Distribution recovered from the path sum", x = "a, quality-adjusted years within 5 years", y = "Patients with A > a") +
  theme(aspect.ratio = 0.72, legend.box.spacing = unit(2, "pt"))

# Figure 2 ----------------------------------------------------------------------------------
dn <- c("Complex phases", "Real weights, both signs", "Real weights, positive")
dcol <- setNames(c("#257de0", "#00b894", "#f47230"), dn)
cond[, design := factor(design, dn)]
f2a <- ggplot(cond, aes(n, log10(kappa), color = design)) +
  geom_line(data = low, aes(n, log10(kappa)), inherit.aes = FALSE, linetype = "42", color = ink2, linewidth = 0.6) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  annotate("text", x = 61, y = 3, label = "lower bound for\nreal scalar weights", hjust = 1, vjust = 0, size = 3.4, lineheight = 0.9, color = ink2) +
  scale_color_manual(values = dcol) +
  scale_y_continuous(breaks = seq(0, 40, 10), labels = parse(text = paste0("10^", seq(0, 40, 10)))) +
  labs(title = "Condition number", x = "Number of possible values of A", y = NULL) +
  theme(aspect.ratio = 0.95)
f2b <- ggplot(cond, aes(n, log10(err), color = design)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  geom_hline(yintercept = 0, linetype = "42", color = ink2, linewidth = 0.6) +
  annotate("text", x = 3, y = 0.5, label = "result useless", hjust = 0, vjust = 0, size = 3.4, color = ink2) +
  scale_color_manual(values = dcol) +
  scale_y_continuous(breaks = seq(-15, 0, 5), labels = parse(text = paste0("10^", seq(-15, 0, 5))), limits = c(-17.2, 2)) +
  labs(title = "Largest error in a recovered probability", x = "Number of possible values of A", y = NULL) +
  theme(aspect.ratio = 0.95)

# Figure 3: 모의실험 ------------------------------------------------------------------------
w.name <- c("Common censoring weights", "State-specific censoring weights", "No weights")
sd3 <- sim.sum[n == 500 & estimator %in% names(es.name)[1:8] & target %in% c("S208", "W1")][, `:=`(
  value = fifelse(target == "W1", err, 100 * bias), metric = factor(fifelse(target == "W1", "Error of the whole curve, weeks", "Bias of P(A > 4 years), percentage points"), c("Bias of P(A > 4 years), percentage points", "Error of the whole curve, weeks")),
  Method = factor(sub(", .*", "", es.name[estimator]), rev(unique(sub(", .*", "", es.name[1:8])))), Scenario = factor(sc.name[scenario], sc.name),
  Weights = factor(fifelse(grepl("_marginal", estimator), w.name[1], fifelse(grepl("_state", estimator), w.name[2], w.name[3])), w.name), group = fifelse(estimator %in% c("path", "dr_marginal", "dr_state"), "This paper", "Existing")
)]
f3 <- ggplot(sd3, aes(value, Method, color = group)) +
  geom_vline(xintercept = 0, color = "#aab4be", linewidth = 0.4) +
  geom_line(aes(group = Method), linewidth = 0.5) +
  geom_point(aes(shape = Weights, size = Weights), stroke = 0.9) +
  scale_shape_manual(values = setNames(c(1, 16, 18), w.name)) +
  scale_size_manual(values = setNames(c(3, 1.7, 2.8), w.name)) +
  facet_grid(Scenario ~ metric, scales = "free_x", labeller = label_wrap_gen(24)) +
  scale_color_manual(values = c(Existing = "#8b97a3", `This paper` = "#6a4ce2")) +
  labs(x = NULL, y = NULL) +
  theme(strip.text.y = element_text(angle = 0, size = 9), strip.text.x = element_text(size = 10.5), axis.text.y = element_text(size = 8.5, color = ink), panel.spacing.y = unit(6, "pt"), panel.grid.major.y = element_blank())

# Figure 6 ----------------------------------------------------------------------------------
ch <- amp[Arm != "Levamisole"][, ord := match(pathway, rev(path.name)), by = Arm][order(Arm, ord)][, `:=`(x1 = cumsum(Re(amp)), y1 = cumsum(Im(amp))), by = Arm][, `:=`(x0 = shift(x1, fill = 0), y0 = shift(y1, fill = 0)), by = Arm][, Arm := factor(Arm, c("Observation", "Levamisole + 5-FU"))]
tot <- ch[, .(x = sum(Re(amp)), y = sum(Im(amp))), by = Arm][, lab := sprintf("sum: length %.2f, points to %.1f y", sqrt(x^2 + y^2), atan2(y, x) / half / yr)]
pcol <- setNames(c("#257de0", "#00b894", "#f47230", "#8b97a3"), path.name)
ch[, pathway := factor(pathway, path.name)]
f6a <- ggplot(ch) +
  geom_path(data = arc[, .(x = 0.62 * cos(t), y = 0.62 * sin(t))], aes(x, y), color = "#cfd6dc", linewidth = 0.4) +
  geom_text(data = tick, aes(0.69 * cos(t), 0.67 * sin(t), label = paste(y, "y")), size = 3.2, color = ink2) +
  geom_segment(aes(x0, y0, xend = x1, yend = y1, color = pathway), linewidth = 1.1, arrow = arrow(length = unit(0.13, "cm"), type = "closed"), key_glyph = "path") +
  geom_segment(data = tot, aes(0, 0, xend = x, yend = y), color = ink, linewidth = 0.9, linetype = "42", arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_text(data = tot, aes(-0.72, -0.1, label = lab), hjust = 0, size = 3.6, color = ink) +
  facet_wrap(~Arm) +
  scale_color_manual(values = pcol) +
  coord_equal(xlim = c(-0.75, 0.75), ylim = c(-0.12, 0.72)) +
  labs(title = "Arrows of the four clinical pathways, added head to tail", x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid.major = element_blank(), legend.text = element_text(size = 9.5), legend.box.spacing = unit(2, "pt"))
bins <- c(-Inf, -4:-1, 1:4, Inf)
blab <- c("4+ less", "3\u20134 less", "2\u20133 less", "1\u20132 less", "within 1 year", "1\u20132 more", "2\u20133 more", "3\u20134 more", "4+ more")
df4 <- lapply(pairs[1:2], function(z) {
  x <- fit[[z[1]]]
  y <- fit[[z[2]]]
  N <- length(x$a)
  Np <- nextn(2L * N)
  d <- Re(fft(fft(c(x$p_dr, rep(0, Np - N)), inverse = TRUE) * Conj(fft(c(y$p_dr, rep(0, Np - N)), inverse = TRUE)))) / Np
  k <- c(0:(N - 1), -(Np - N):-1)
  v <- k * 0.5 / yr
  g <- fcase(v <= -4, 1L, v <= -3, 2L, v <= -2, 3L, v <= -1, 4L, v < 1, 5L, v < 2, 6L, v < 3, 7L, v < 4, 8L, default = 9L)
  data.table(pair = paste(z[1], "vs", tolower(z[2])), bin = factor(blab, blab), p = as.vector(rowsum(d, g)), side = c(rep("Control patient has more", 4), "Similar", rep("Treated patient has more", 4)))
}) %>% rbindlist()
f6b <- ggplot(df4, aes(bin, p, fill = side)) +
  geom_col(width = 0.72) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * p)), vjust = -0.45, size = 3.1, color = ink) +
  facet_wrap(~ factor(pair, unique(pair))) +
  scale_fill_manual(values = c("Control patient has more" = "#ec4647", Similar = "#b9c1c9", "Treated patient has more" = "#257de0")) +
  scale_y_continuous(labels = pct, expand = expansion(c(0, 0.12))) +
  labs(title = "One random patient from each arm: difference in quality-adjusted years", x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 9), panel.grid.major.x = element_blank(), aspect.ratio = 0.5, legend.box.spacing = unit(2, "pt"))

# Figure 7 ----------------------------------------------------------------------------------
c5 <- lapply(c("Placebo", "Prednisone"), function(x) lapply(names(est.name), curve.dt, x = x) %>% rbindlist()) %>% rbindlist()
c5[, est := factor(est, est.name)]
end5 <- c5[, .SD[.N], by = .(Arm, est)][, y := S + fifelse(S == max(S), 0.025, -0.025), by = Arm]
ecol <- mcol[est.name]
f7a <- ggplot(c5, aes(a, S, color = est, fill = est)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.1, color = NA) +
  geom_step(linewidth = 0.8) +
  geom_text(data = end5, aes(x = 5.08, y = y, label = sprintf("%.1f%%", 100 * S)), hjust = 0, size = 3.3, color = ink, show.legend = FALSE) +
  facet_wrap(~Arm) +
  scale_color_manual(values = ecol) +
  scale_fill_manual(values = ecol) +
  scale_y_continuous(labels = pct, limits = c(0, 1)) +
  scale_x_continuous(breaks = 0:5, limits = c(0, 5.7)) +
  labs(title = "Time alive and recorded as normal within 5 years", x = "a, years", y = "Patients with A > a") +
  theme(aspect.ratio = 0.62, legend.box.spacing = unit(2, "pt"))
g5 <- lapply(c("Placebo", "Prednisone"), function(x) {
  f <- pool[[x]]
  k <- mk[[x]]
  data.table(Arm = x, a = f$a / yr, gap = k$gap, se = sqrt(colSums(k$IF^2)) / f$n, -apply(f$part, 2, cumsum))[a < m / yr][unique(round(seq(1, .N, length.out = 500)))]
}) %>% rbindlist()
# parts of the difference by type of transition (Theorem 1): color = state that is left, dashed = to death
move.name <- c(gap = "All transitions", `1>2` = "Normal to low", `1>3` = "Normal to dead", `2>1` = "Low to normal", `2>3` = "Low to dead")
g5.part <- melt(g5, id.vars = c("Arm", "a"), measure.vars = names(move.name), variable.name = "move")[, move := factor(move.name[as.character(move)], move.name)]
p5 <- data.table(Arm = c("Placebo", "Prednisone"))[, lab := sapply(Arm, function(x) sprintf("largest gap %.1f points, P %s", 100 * mk[[x]]$max, if (mk[[x]]$p < 0.001) "< 0.001" else sprintf("= %.2f", mk[[x]]$p)))]
f7b <- ggplot(g5, aes(a, 100 * gap)) +
  geom_hline(yintercept = 0, color = "#aab4be", linewidth = 0.4) +
  geom_ribbon(aes(ymin = 100 * (gap - 1.96 * se), ymax = 100 * (gap + 1.96 * se)), alpha = 0.14, fill = "#3d4a57") +
  geom_step(data = g5.part, aes(y = 100 * value, color = move, linetype = move, linewidth = move)) +
  geom_text(data = p5, aes(x = 0, y = 13.5, label = lab), hjust = 0, size = 3.5, color = ink) +
  scale_color_manual(values = setNames(c("#3d4a57", "#257de0", "#257de0", "#f47230", "#f47230"), move.name)) +
  scale_linetype_manual(values = setNames(c("solid", "solid", "42", "solid", "42"), move.name)) +
  scale_linewidth_manual(values = setNames(c(0.9, 0.6, 0.6, 0.6, 0.6), move.name)) +
  facet_wrap(~Arm) +
  scale_x_continuous(breaks = 0:5, limits = c(0, 5.7)) +
  coord_cartesian(ylim = c(-7, 14.5)) +
  scale_y_continuous(labels = minus) +
  labs(title = "Doubly robust minus Markov path sum by type of transition, common censoring weights", x = "a, years", y = "Percentage points") +
  theme(aspect.ratio = 0.62, legend.box.spacing = unit(2, "pt"), legend.key.width = unit(24, "pt"))

plot_list <- list(
  Figure1 = (f1a + labs(tag = "A") | f1b + labs(tag = "B")) / (f1c + labs(tag = "C") | f1d + labs(tag = "D")),
  Figure2 = (f2a + labs(tag = "A") | f2b + labs(tag = "B")) + plot_layout(guides = "collect") & theme(legend.position = "top"),
  Figure3 = f3,
  Figure4 = (f4a + labs(tag = "A")) + ((f4b + labs(tag = "B")) / (f4c + labs(tag = "C"))) + plot_layout(widths = c(1, 1.25)),
  Figure5 = (f5a + labs(tag = "A") | f5b + labs(tag = "B")) / (f5c + labs(tag = "C") | f5d + labs(tag = "D")),
  Figure6 = (f6a + labs(tag = "A")) / (f6b + labs(tag = "B")) + plot_layout(heights = c(1.05, 1)),
  Figure7 = (f7a + labs(tag = "A")) / (f7b + labs(tag = "B"))
)
high <- c(Figure2 = 4.6) # 한 줄짜리 그림은 논문용 PNG 의 위아래 여백을 줄임 (PPT 는 전체 크기)
# submission/: TIFF files for the journal (not in the repository)
dir.create("submission", showWarnings = FALSE)
ppt <- read_pptx()
for (nm in names(plot_list)) {
  ppt <- add_slide(ppt, layout = "Blank", master = "Office Theme") %>% ph_with(dml(ggobj = plot_list[[nm]]), location = ph_location_fullsize())
  h <- c(high[nm], 7.5)[1 + is.na(high[nm])]
  ggsave(sprintf("results/%s.png", nm), plot_list[[nm]], width = 10, height = h, dpi = 600, bg = "white")
  ggsave(sprintf("submission/%s.tif", nm), plot_list[[nm]], width = 10, height = h, dpi = 600, bg = "white", device = ragg::agg_tiff, compression = "lzw")
}
print(ppt, target = "results/Figures.pptx")

# Tables -----------------------------------------------------------------------------------
fmt <- function(v, d = 1, plus = FALSE) {
  v <- round(v, d)
  z <- sprintf(paste0("%", if (plus) "+", ".", d, "f"), v)
  z[v == 0] <- sprintf(paste0("%.", d, "f"), 0)
  gsub("-", "\u2212", z)
}
# a limit below 0 that would be printed as 0 gets one more digit
lim <- function(v, d) ifelse(v < 0 & round(v, d) == 0, fmt(v, d + 1), fmt(v, d))
rng <- function(v, lo, hi, d) paste0(fmt(v, d), " (", lim(lo, d), ifelse(grepl("\u2212", lim(lo, d)), " to ", "\u2013"), lim(hi, d), ")")
base.ft <- function(d, caption, foot, w1 = 1.9, w = 1.15) {
  ft <- flextable(d) %>%
    theme_booktabs() %>%
    fontsize(size = 9, part = "all") %>%
    font(fontname = "Times New Roman", part = "all") %>%
    bold(part = "header") %>%
    align(align = "center", part = "all") %>%
    align(j = 1, align = "left", part = "all") %>%
    width(width = w) %>%
    width(j = 1, width = w1) %>%
    set_caption(caption) %>%
    add_footer_lines(foot) %>%
    fontsize(size = 8.5, part = "footer") %>%
    align(align = "left", part = "footer")
  ft
}
qty.lab <- c(mean = "Mean, years", median = "Median, years", S1 = "More than 1 year, %", S3 = "More than 3 years, %", full = "All 5 years, %", coherence = "Coherence |\u03c6|", phase = "Phase, years")
con.lab <- c(diff = "Difference in mean, years", better = "Better outcome, %", same = "Same outcome, %", win = "Win probability, %", gain = "Gain of \u22651 year, %", loss = "Loss of \u22651 year, %", phase = "Phase shift, years")
isp <- function(q) q %in% c("S1", "S3", "full", "better", "same", "win", "gain", "loss")
arm.cell <- one.arm[est != "mono"][, cell := fifelse(isp(qty), rng(100 * value, 100 * pmax(lo, 0), 100 * pmin(hi, 1), 1), rng(value, lo, hi, 2))][qty == "median" & value > 4.99, cell := "5.00 (maximum)"]
con.cell <- two.arm[est != "mono" & qty %in% names(con.lab)][, `:=`(lo = value - 1.96 * se, hi = value + 1.96 * se)][, cell := fifelse(isp(qty), rng(100 * value, 100 * lo, 100 * hi, 1), rng(value, lo, hi, 2))]
trial.tab <- function(arms, ref) {
  up <- dcast(arm.cell[Arm %in% arms][, `:=`(Arm = factor(Arm, arms), Quantity = factor(qty.lab[qty], qty.lab), Estimator = factor(est.name[est], rev(est.name)))], Quantity + Estimator ~ Arm, value.var = "cell")
  dn <- dcast(con.cell[Ref == ref][, `:=`(Arm = factor(Arm, arms), Quantity = factor(con.lab[qty], con.lab), Estimator = factor(est.name[est], rev(est.name)))], Quantity + Estimator ~ Arm, value.var = "cell")
  dn[, (ref) := "Reference"]
  rbind(up[, Block := "One arm"], dn[, Block := paste("Versus", tolower(ref))], use.names = TRUE)[, c("Block", "Quantity", "Estimator", arms), with = FALSE][, `:=`(Quantity = as.character(Quantity), Estimator = as.character(Estimator))][]
}
tabS7 <- trial.tab(c("Observation", "Levamisole", "Levamisole + 5-FU"), "Observation")
tabS9 <- trial.tab(c("Placebo", "Prednisone"), "Placebo")
# 요약 표: COVID-19 (Table S5), 대장암 시험 (Table 3), 간경변 시험 (Table 4)
cv.lab <- c(mean = "Mean, days", none = "Never ventilated, %", S7 = "More than 7 days, %", S14 = "More than 14 days, %", all = "All 28 days, %")
cv.cell <- rbind(covid.km[, .(est = "km", qty, value, se)], covid)[, `:=`(lo = value - 1.96 * se, hi = value + 1.96 * se)][, cell := fifelse(qty == "mean", rng(value, lo, hi, 1), rng(100 * value, 100 * pmax(lo, 0), 100 * pmin(hi, 1), 1))]
tabS5 <- dcast(cv.cell[, .(Quantity = factor(cv.lab[qty], cv.lab), est = factor(est, c("km", "path", "dr")), cell)], Quantity ~ est, value.var = "cell") %>%
  rbind(data.table(Quantity = "Total for 20 patients, 95th percentile, days", km = "", path = covid.total[est == "path", rng(q95, lo, hi, 0)], dr = covid.total[est == "dr", rng(q95, lo, hi, 0)]))
main.qty <- c(mean = "Mean, years", S1 = "More than 1 year, %", S3 = "More than 3 years, %", full = "All 5 years, %", better = "Treated patient has more, %", same = "Same outcome, %", worse = "Treated patient has less, %", win = "Win probability, %")
main.tab <- rbind(one.arm[est != "mono", .(est, qty, col = as.character(Arm), value, se, top = 1)], two.arm[est != "mono" & qty != "phase", .(est, qty = fcase(qty == "diff", "mean", qty == "dS1", "S1", qty == "dS3", "S3", qty == "dfull", "full", rep(TRUE, .N), qty), col = paste(Arm, "versus", tolower(Ref)), value, se, top = Inf)])[qty %in% names(main.qty)]
main.tab[, `:=`(lo = value - 1.96 * se, hi = value + 1.96 * se)][, cell := fifelse(qty == "mean", rng(value, lo, hi, 2), rng(100 * value, 100 * lo, 100 * pmin(hi, top), 1))][, Quantity := factor(main.qty[qty], main.qty)]
tab3 <- dcast(main.tab[est == "dr" & col %in% c("Observation", "Levamisole + 5-FU", "Levamisole + 5-FU versus observation")], Quantity ~ col, value.var = "cell", fill = "")[, .(Quantity, Observation, `Levamisole + 5-FU`, `Levamisole + 5-FU versus observation`)]
tab4 <- dcast(main.tab[col %in% c("Placebo", "Prednisone", "Prednisone versus placebo") & !qty %in% c("better", "same", "worse")], Quantity ~ col + est, value.var = "cell", fill = "", sep = ": ")[, c("Quantity", paste(rep(c("Placebo", "Prednisone", "Prednisone versus placebo"), each = 2), c("path", "dr"), sep = ": ")), with = FALSE]
# 전이별 분해 (Theorem 1): 두 추정값의 신뢰구간은 Wald, 차이와 전이별 기여는 bootstrap percentile
row6 <- c(path = "Markov path sum, %", dr = "Doubly robust path sum, %", free = "Without the Markov assumption, %", gap = "Doubly robust minus Markov, points", `1>2` = "Part from normal to low", `1>3` = "Part from normal to dead", `2>1` = "Part from low to normal", `2>3` = "Part from low to dead")
tab5 <- rbind(free[, .(Arm, item, qty, value, lo = value - 1.96 * se, hi = value + 1.96 * se)], part[!item %in% c("path", "dr"), .(Arm, item, qty, value, lo, hi)])[, cell := fifelse(lo == hi | abs(hi - lo) < 1e-9, "0", rng(100 * value, 100 * lo, 100 * hi, 1))] %>%
  dcast(factor(item, names(row6)) ~ factor(Arm, cir) + factor(qty, c("full", "ever")), value.var = "cell") %>%
  .[, item := row6[as.character(item)]] %>%
  setnames(c("Quantity", paste0(rep(cir, each = 2), c(": normal at every visit for 5 years", ": normal at one visit or more"))))
# 방문 사이의 변화 날짜에 따른 민감도
row10 <- c(recorded = "At the visit that found it (recorded histories)", middle = "Midway between the two visits", early = "On the day after the earlier visit", most = "Wherever the normal time becomes longest", least = "Wherever the normal time becomes shortest", model = "Not placed (Markov model for states seen only at visits)")
tabS11 <- rbind(dated[qty != "gap", .(version, Arm, qty, cell = fifelse(qty %in% c("mean", "HR"), rng(value, lo, hi, 2), rng(100 * value, 100 * lo, 100 * hi, 1)))], dated.diff[, .(version, Arm, qty, cell = fifelse(qty == "mean", rng(value, lo, hi, 2), rng(100 * value, 100 * lo, 100 * hi, 1)))],
                dated[qty == "gap", .(version, Arm, qty, cell = sprintf("%.1f (%s)", 100 * value, fifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))))], seen[qty != "planned", .(version = "model", Arm, qty = fifelse(qty == "mean", "mean", "path"), cell = fifelse(qty == "mean", rng(value, lo, hi, 2), rng(100 * value, 100 * lo, 100 * hi, 1)))]) %>%
  dcast(factor(Arm, c(cir, "Prednisone versus placebo")) + factor(version, names(row10)) ~ factor(qty, c("mean", "path", "dr", "km", "gap", "HR")), value.var = "cell", fill = "") %>%
  .[, version := row10[as.character(version)]] %>%
  setnames(c("Arm", "Change between two visits placed", "Mean, years", "All 5 years, %: Markov", "All 5 years, %: doubly robust", "All 5 years, %: Kaplan\u2013Meier", "Largest absolute difference, points (P)", "Hazard ratio")) %>%
  .[, Arm := as.character(Arm)]
# 연속된 두 방문
odds <- dcast(memory[, .(Arm, returned = 1L, adjusted = paste0("or.", adjusted), cell = rng(OR, lo, hi, 2))], Arm + returned ~ adjusted, value.var = "cell")
tabS12 <- odds[pair.n[, .(Arm = as.character(Arm), returned, pairs, patients, next.low, index, months)], on = c("Arm", "returned")][, .(Arm, `Values at earlier visits` = c("All normal", "One low value or more")[returned + 1], `Pairs of visits (patients)` = sprintf("%d (%d)", pairs, patients), `Low value at the next visit, n (%)` = sprintf("%d (%.1f)", next.low, 100 * next.low / pairs), `Index at the first visit, median` = fmt(index, 0), `Months to the next visit, median` = fmt(months), `Odds ratio, adjusted for time` = fcoalesce(or.time, "Reference"), `Odds ratio, also adjusted for the index` = fcoalesce(or.index, "Reference"))]
cens.n <- sapply(fit, function(f) sprintf("%d of %d", f$obs[done == FALSE, .N], f$n))
mk.txt <- function(x) sapply(x, function(z) sprintf("%s, largest gap %.1f points, P %s", z, 100 * mk[[z]]$max, if (mk[[z]]$p < 0.001) "< 0.001" else sprintf("= %.3f", mk[[z]]$p))) %>% paste(collapse = "; ")

# estimator and censoring weights in two columns
es.method <- sub(", .*| on accumulated time", "", es.name) %>% setNames(names(es.name))
es.weight <- fcase(grepl("common", es.name), "Common", grepl("state-specific", es.name), "By state", default = "None") %>% setNames(names(es.name))
up2 <- function(x) sprintf("%.2f", ceiling(1e4 * x) / 100) # Monte Carlo standard error in points, rounded up
simtab <- function(k) {
  w <- dcast(sim.sum[n == k & estimator %in% names(es.name)[1:8]], scenario + estimator ~ target, value.var = c("bias", "rmse", "cover", "err"))[, estimator := factor(estimator, names(es.name))][order(scenario, estimator)]
  w[, .(Scenario = sc.name[scenario], Estimator = es.method[as.character(estimator)], Weights = es.weight[as.character(estimator)], `Bias_1` = fmt(100 * bias_S52, 1, TRUE), `Cov_1` = fmt(100 * cover_S52), `Bias_4` = fmt(100 * bias_S208, 1, TRUE), `RMSE_4` = fmt(100 * rmse_S208), `Cov_4` = fmt(100 * cover_S208), `Curve` = fmt(err_W1), `Bias_w` = fmt(100 * bias_win, 1, TRUE), `RMSE_w` = fmt(100 * rmse_win), `Cov_w` = fmt(100 * cover_win))]
}
tabS1 <- simtab(500)
tabS2 <- simtab(200)
# 본문용 요약: 곡선 전체에서 가장 큰 bias, 4년 확률의 RMSE 와 95% CI 포함률
main.es <- c(naive = "Kaplan\u2013Meier", zt_marginal = "Zhao\u2013Tsiatis, common weights", zt_state = "Zhao\u2013Tsiatis, weights by state", path = est.name[["path"]], dr_state = paste0(est.name[["dr"]], ", weights by state"))
main.cell <- function(d, measure) dcast(d[estimator %in% names(main.es) & n == 500], scenario ~ estimator, value.var = "cell")[, c(list(Measure = measure, Scenario = unname(sc.name[scenario])), .SD), .SDcols = names(main.es)]
tab2 <- rbind(main.cell(copy(curve.max)[, cell := fmt(100 * bias, 1, TRUE)], "Largest bias, points"), main.cell(copy(sim.sum)[target == "S208"][, cell := fmt(100 * rmse)], "RMSE at 4 years, points"), main.cell(copy(sim.sum)[target == "S208"][, cell := fmt(100 * cover)], "Coverage at 4 years, %"))
sim.foot <- function(k, curve = TRUE) {
  c(
    paste0("Bias and RMSE in percentage points; coverage of the 95% confidence interval in percent", if (curve) "; curve error = mean area between the estimated and the true distribution function, in weeks", ". A = accumulated quality-adjusted time over 260 weeks (well 1, ill 0.5, dead 0)."),
    sprintf("%s replicates per scenario, %s patients per arm. One-arm quantities%s refer to the control arm. Monte Carlo standard error: bias \u2264%s points, coverage 0.5 points at 95%% and \u22641.12 points otherwise.", format(2000, big.mark = ","), paste(k, collapse = " or "), if (curve) " and the Markov check" else "", up2(max(sim.sum[n %in% k & estimator %in% names(es.name)[1:8] & target %in% c("S52", "S130", "S208", "win"), sd / sqrt(reps)]))),
    "Confidence intervals: Wald intervals with influence-function standard errors that include the estimation of the transition and censoring hazards (one-step: of neither). Zhao\u2013Tsiatis: inverse probability of censoring weighting at the time the accumulated outcome passes each value, with the censoring distribution estimated separately for each value. One-step: estimator of van der Laan and Hubbard (1999) with the current state as predictor in the working model and their standard errors. Kaplan\u2013Meier: applied to accumulated time. Weights: one censoring distribution for all patients (common) or one censoring hazard per health state (by state). E and F: resampling of colon-trial patients whose five-year outcome is known.",
    if (curve) paste0("Markov check (5% level), rejection rate: ", paste(mk.sum[n == k, sprintf("%s %.1f%%", scenario, 100 * reject + 1e-9)], collapse = ", "), ".")
  )
}
sim.ft <- function(d, cap, k) {
  base.ft(d, cap, sim.foot(k), 1.5, 0.68) %>%
    width(j = 2:3, width = c(1.15, 1)) %>%
    set_header_labels(Bias_1 = "Bias", Cov_1 = "Coverage", Bias_4 = "Bias", RMSE_4 = "RMSE", Cov_4 = "Coverage", Curve = "Curve error", Bias_w = "Bias", RMSE_w = "RMSE", Cov_w = "Coverage") %>%
    add_header_row(values = c("", "", "", "P(A > 1 year)", "P(A > 4 years)", "", "Win probability"), colwidths = c(1, 1, 1, 2, 3, 1, 3)) %>%
    align(align = "center", part = "header") %>%
    bold(part = "header") %>%
    merge_v(j = c("Scenario", "Estimator")) %>%
    valign(j = 1:2, valign = "top") %>%
    align(j = 1:3, align = "left", part = "all") %>%
    align(align = "left", part = "footer")
}
trial.ft <- function(d, cap, foot) {
  base.ft(d, cap, foot, 1.1, 1.75) %>%
    width(j = 2, width = 1.75) %>%
    width(j = 3, width = 1.05) %>%
    set_header_labels(Block = "", Quantity = "Quantity") %>%
    merge_v(j = c("Block", "Quantity")) %>%
    valign(j = 1:2, valign = "top") %>%
    align(j = 1:3, align = "left", part = "all") %>%
    align(align = "left", part = "footer") %>%
    hline(i = which(d$Block == "One arm") %>% max())
}
def.foot <- "Values are estimates (95% confidence interval); Wald intervals with influence-function standard errors, which include the estimation of the transition and censoring hazards. Median: first value at which the distribution function and its pointwise confidence limits, each sorted in increasing order, reach one half (maximum: more than half of the patients reach all 5 years). Doubly robust estimates use state-specific censoring weights."
con.foot <- "Better and same outcome: chance that a random patient of the arm accumulates more than, or exactly as much as, a random patient of the reference arm. Win probability: better outcome plus one half of same outcome. Coherence and phase: length and direction of the path sum at the half-turn frequency (0 years = 0\u00b0, 5 years = 180\u00b0), the direction converted to years."

# 기저특성
vars <- c("Age", "Male", "Obstruction", "Perforation", "Adherence", "Nodes", "Node4", "Differentiation", "Extent", "Surgery_long", "Complete5y")
t1 <- CreateTableOneJS(vars = vars, strata = "Arm", data = as.data.frame(out[, .SD, .SDcols = c("Arm", vars)]), labeldata = out.label, Labels = TRUE, showAllLevels = FALSE, nonnormal = "Nodes")$table
tabS6 <- data.table(Characteristic = trimws(gsub("\\s+", " ", rownames(t1))), t1[, levels(out$Arm)])
tabS6[, Characteristic := sub("^n$", "Patients, n", Characteristic) %>%
  sub(" = Yes \\(%\\)$", ", n (%)", .) %>%
  sub("^Time from surgery to registration = Long \\(%\\)$", "Long time from surgery to registration, n (%)", .) %>%
  sub("^(Positive lymph nodes), n \\(median \\[IQR\\]\\)$", "\\1, median [IQR]", .) %>%
  sub("(?<!, n) \\(%\\)$", ", n (%)", ., perl = TRUE) %>%
  sub("^Age, years$", "Age, years, mean \u00b1 SD", .)]
tabS6[Characteristic %in% unlist(out.label[variable %in% c("Differentiation", "Extent"), val_label]), Characteristic := paste0("\u2003", Characteristic)]
tabS6[, (levels(out$Arm)) := lapply(.SD, function(v) gsub("\\( +", "(", gsub("\\s+", " ", trimws(v)))), .SDcols = levels(out$Arm)]
s3 <- copy(sens.tab)[, cell := {
  lo <- value - 1.96 * se
  hi <- value + 1.96 * se
  fifelse(isp(qty), rng(100 * value, 100 * lo, 100 * hi, 1), rng(value, lo, hi, 2))
}]
tabS8 <- dcast(s3[qty %in% c("diff", "win", "gain", "loss", "phase")][, Quantity := factor(con.lab[qty], con.lab)], w ~ Quantity, value.var = "cell")
tabS8[, w := c("0 (disease-free time)", "0.25", "0.50 (main analysis)", "0.75", "1 (survival time)")]
setnames(tabS8, "w", "Weight of a year after recurrence")
tabS3 <- dcast(sim.sum[target == "S130" & estimator %in% names(es.name)[1:8]], scenario + estimator ~ n, value.var = c("bias", "rmse", "cover"))[, estimator := factor(estimator, names(es.name))][order(scenario, estimator)]
tabS3 <- tabS3[, .(Scenario = sc.name[scenario], Estimator = es.method[as.character(estimator)], Weights = es.weight[as.character(estimator)], Bias_200 = fmt(100 * bias_200, 1, TRUE), RMSE_200 = fmt(100 * rmse_200), Cov_200 = fmt(100 * cover_200), Bias_500 = fmt(100 * bias_500, 1, TRUE), RMSE_500 = fmt(100 * rmse_500), Cov_500 = fmt(100 * cover_500))]
tabS3 <- cbind(tabS3, dcast(curve.max[estimator %in% names(es.name)[1:8]][, cell := sprintf("%s (%.1f y)", fmt(100 * bias, 1, TRUE), a / 52)], scenario + estimator ~ n, value.var = "cell")[, estimator := factor(estimator, names(es.name))][order(scenario, estimator), .(Max_200 = `200`, Max_500 = `500`)])
setcolorder(tabS3, c("Scenario", "Estimator", "Weights", "Bias_200", "RMSE_200", "Cov_200", "Max_200"))
boot.txt <- covid.boot[, sprintf("In %.1f%% of the bootstrap samples a state that was still occupied according to the estimate had nobody under observation before day 28; its later transitions were set to 0. Without these samples the interval is %s (Markov path sum) and %s (doubly robust path sum).", 100 * empty[1], sprintf("%.0f\u2013%.0f", lo, hi)[est == "path"], sprintf("%.0f\u2013%.0f", lo, hi)[est == "dr"])]
tabS10 <- mono[, .(`Data set or arm` = Arm, `Lattice values` = format(points, big.mark = ","), `Values with negative mass, n (%)` = sprintf("%s (%.0f)", format(days, big.mark = ",", trim = TRUE), 100 * days / points), `Sum of negative mass, %` = fmt(100 * mass, 2), `Largest rise above the running minimum, points` = fmt(100 * rise, 2), `Largest change by rearrangement, points` = fmt(100 * shift, 2))]
# doubly robust estimator against the two existing weighted estimators and their variants (Supplement S10), all with state-specific weights
var.name <- c(zt_state = "Weights estimated for each threshold (Table 2)", zt_fixed = "One set of weights for all thresholds", zt_known = "For each threshold, follow-up ends when it is out of reach", zt_improved = "Improved estimator of 1999, outcome so far as auxiliary variable", os_state = "Prediction from all followed patients in the state (Table S1)", os_state1 = "Prediction from those who have not passed the threshold", os_state3 = "The same, within thirds of the outcome so far")
s6 <- dcast(rel[, .(cell = paste(fmt(min(change), 1, TRUE), "to", fmt(max(change), 1, TRUE))), by = .(estimator, n, target = factor(target, c("S52", "S130", "S208", "W1")))], estimator ~ n + target, value.var = "cell")[match(names(var.name), estimator)]
mx <- curve.max[estimator %in% names(var.name)][, .SD[which.max(abs(bias))], by = estimator][match(names(var.name), estimator)]
tabS4 <- cbind(data.table(Estimator = rep(c("Zhao\u2013Tsiatis", "One-step"), c(4, 3)), Version = var.name, Largest = mx[, sprintf("%s (%s, %d)", fmt(100 * bias, 1, TRUE), scenario, n)]), s6[, -"estimator"])

ft_list <- list(
  `Table 2` = base.ft(tab2, "Table 2. Simulation results: largest bias over the whole curve, and root mean squared error and coverage at four years, 500 patients per arm", c("Largest bias: bias of the estimated P(A > a) with the largest absolute value among the 520 thresholds between 0 and 5 years, in percentage points. RMSE: root mean squared error of the estimated P(A > 4 years) in percentage points. Coverage: percent of the 95% confidence intervals for P(A > 4 years) that contain the true value. A = accumulated quality-adjusted time over 260 weeks (well 1, ill 0.5, dead 0), control arm.", sprintf("2,000 replicates per scenario. Monte Carlo standard error: bias \u2264%s points, coverage 0.5 points at 95%% and \u22641.12 points otherwise.", up2(curve[estimator %in% names(main.es) & n == 500, max(mcse)])), "Kaplan\u2013Meier: applied to accumulated time. Zhao\u2013Tsiatis: inverse probability of censoring weighting at the time the accumulated outcome passes each value, with one censoring distribution for all patients (common weights, as published) or one censoring hazard per health state (weights by state). Wald intervals with influence-function standard errors. E and F: resampling of colon-trial patients whose five-year outcome is known."), 1.3, 1.05) %>%
    width(j = 2, width = 2.2) %>%
    set_header_labels(values = c(list(Measure = "", Scenario = "Scenario"), as.list(main.es))) %>%
    merge_v(j = "Measure") %>%
    valign(j = 1, valign = "top") %>%
    align(j = 1:2, align = "left", part = "all") %>%
    align(align = "left", part = "footer") %>%
    hline(i = c(6, 12)),
  `Table 3` = base.ft(tab3, "Table 3. Quality-adjusted years within five years, colon cancer trial", c("Doubly robust estimates with state-specific censoring weights (95% confidence interval); Wald intervals with influence-function standard errors, which include the estimation of the transition and censoring hazards. Weights: disease-free 1, after recurrence 0.5, dead 0.", "Last column, first four rows: difference between the arms in years or percentage points. Last four rows: one random patient from each arm; win probability: the treated patient has more, plus one half of the chance of the same outcome.", sprintf("Censored before five years: observation %s, levamisole + 5-FU %s.", cens.n[1], cens.n[3])), 2, 1.7),
  `Table 4` = base.ft(tab4, "Table 4. Years alive and recorded as normal within five years, cirrhosis trial", c("Recorded as normal: the last prothrombin index measured at a visit was at least 70%. The state between two visits is not known.", "Estimate (95% confidence interval). Markov path sum: assumes that the next transition depends only on the current state and the day. Doubly robust path sum: state-specific censoring weights. Wald intervals with influence-function standard errors, which include the estimation of the transition and censoring hazards.", "Prednisone versus placebo: difference between the arms in years or percentage points; win probability: chance that a random patient on prednisone has more time than a random patient on placebo, plus one half of the chance of a tie.", sprintf("Censored before five years: placebo %s, prednisone %s.", cens.n[4], cens.n[5]), paste0("Markov check with common weights and 2,000 Gaussian multipliers: ", mk.txt(names(fit)[4:5]), ".")), 1.6, 1.45) %>%
    set_header_labels(values = setNames(as.list(rep(unname(est.name), 3)), names(tab4)[-1])) %>%
    add_header_row(values = c("", "Placebo", "Prednisone", "Prednisone versus placebo"), colwidths = c(1, 2, 2, 2)) %>%
    align(align = "center", part = "header") %>%
    bold(part = "header"),
  `Table 5` = base.ft(tab5, "Table 5. Where the past enters: difference between the two path sums by type of transition, cirrhosis trial", c("Percent of patients or percentage points (95% confidence interval). Normal: prothrombin index of at least 70% at a visit. Markov path sum and doubly robust path sum (state-specific censoring weights): Wald intervals with influence-function standard errors. Difference and its parts (Theorem 1): percentile intervals from 1,000 bootstrap samples of patients; 0: this transition cannot contribute.", "Without the Markov assumption: Kaplan\u2013Meier estimate of the time to the first low value or death (Greenwood standard error), and Aalen\u2013Johansen estimate of the probability of a first normal value with death as competing event; both assume censoring that is independent of health and use the same recorded histories. Normal at one visit or more: recorded normal time above 0; a first normal value on the day of death adds no time and is not counted (one patient on prednisone)."), 2.3, 1.35) %>%
    set_header_labels(values = setNames(as.list(c("", rep(c("Normal at every visit for 5 years", "Normal at one visit or more"), 2))), names(tab5))) %>%
    add_header_row(values = c("", cir), colwidths = c(1, 2, 2)) %>%
    align(align = "center", part = "header") %>%
    bold(part = "header") %>%
    padding(i = 5:8, j = 1, padding.left = 14),
  `Table S1` = sim.ft(tabS1, "Table S1. Performance of eight estimators of the distribution of accumulated health, 500 patients per arm", 500),
  `Table S2` = sim.ft(tabS2, "Table S2. Performance of eight estimators of the distribution of accumulated health, 200 patients per arm", 200),
  `Table S3` = base.ft(tabS3, "Table S3. Estimated probability of more than 2.5 quality-adjusted years, and largest bias over the whole curve, eight estimators", c(sim.foot(c(200, 500), FALSE), sprintf("Largest bias: the bias with the largest absolute value among the 520 thresholds between 0 and 5 years, with its position; Monte Carlo standard error at any threshold \u2264%s points.", up2(curve[estimator %in% names(es.name)[1:8], max(mcse)]))), 1.5, 0.8) %>%
    width(j = 2:3, width = c(1.15, 1)) %>%
    width(j = c("Max_200", "Max_500"), width = 1.05) %>%
    set_header_labels(Bias_200 = "Bias", RMSE_200 = "RMSE", Cov_200 = "Coverage", Max_200 = "Largest bias", Bias_500 = "Bias", RMSE_500 = "RMSE", Cov_500 = "Coverage", Max_500 = "Largest bias") %>%
    add_header_row(values = c("", "", "", "200 patients per arm", "500 patients per arm"), colwidths = c(1, 1, 1, 4, 4)) %>%
    align(align = "center", part = "header") %>%
    bold(part = "header") %>%
    merge_v(j = c("Scenario", "Estimator")) %>%
    valign(j = 1:2, valign = "top") %>%
    align(j = 1:3, align = "left", part = "all") %>%
    align(align = "left", part = "footer"),
  `Table S4` = base.ft(tabS4, "Table S4. Doubly robust estimator compared with the two existing weighted estimators and their variants", c("Difference in error in percent when the doubly robust estimator is used instead of the estimator in the row (range over the six scenarios; negative values favor the doubly robust estimator): root mean squared error of the estimated P(A > 1, 2.5 and 4 years), and mean area between the estimated and the true distribution function (whole curve). 2,000 replicates per scenario and sample size, control arm.", sprintf("Monte Carlo standard error of a difference, from the paired replicates: at most %.1f percentage points for the three probabilities and %.1f for the whole curve. %d of the %d differences behind the ranges lie within 1.96 standard errors of 0.", rel[target != "W1", ceiling(10 * max(se)) / 10], rel[target == "W1", ceiling(10 * max(se)) / 10], rel[, sum(abs(change) < 1.96 * se)], nrow(rel)), "All estimators use state-specific censoring weights. Largest bias: bias with the largest absolute value over the scenarios, both sample sizes and 520 thresholds, in percentage points (scenario, patients per arm).", "One set of weights: censoring hazards estimated once from the whole follow-up; this is the formula of the doubly robust estimator without the prediction of the future. Out of reach: the outcome so far plus the remaining time at the largest reward among the states that can still be reached does not exceed the threshold; the follow-up used for that threshold then ends. Improved estimator: equation (4) of Zhao and Tsiatis (1999), extended to state-specific weights.", "Thirds: formed every week from all patients at risk of censoring in the state, by the outcome so far. The prediction uses the patients of the same third who are followed further and have not passed the threshold (0 if there are none)."), 1.1, 0.95) %>%
    width(j = 2, width = 2.1) %>%
    set_header_labels(Largest = "Largest bias", `200_S52` = "> 1 year", `200_S130` = "> 2.5 years", `200_S208` = "> 4 years", `200_W1` = "Whole curve", `500_S52` = "> 1 year", `500_S130` = "> 2.5 years", `500_S208` = "> 4 years", `500_W1` = "Whole curve") %>%
    add_header_row(values = c("", "", "", "Difference in error, %: 200 patients per arm", "Difference in error, %: 500 patients per arm"), colwidths = c(1, 1, 1, 4, 4)) %>%
    align(align = "center", part = "header") %>%
    bold(part = "header") %>%
    merge_v(j = "Estimator") %>%
    valign(j = 1, valign = "top") %>%
    align(j = 1:2, align = "left", part = "all") %>%
    align(align = "left", part = "footer"),
  `Table S5` = base.ft(tabS5, "Table S5. Days on a ventilator within 28 days, 53 patients with severe COVID-19", c("Estimate (95% confidence interval). Markov and doubly robust path sum: Wald intervals with influence-function standard errors, which include the estimation of the transition and censoring hazards; doubly robust path sum with state-specific censoring weights. Kaplan\u2013Meier: applied to the accumulated ventilator days, Greenwood standard errors; this method can be biased and is shown for comparison only.", sprintf("Total for 20 patients: distribution of the sum for 20 independent patients, from the 20th power of the path sum (doubly robust: estimated distribution sorted to be proper); percentile interval from %s bootstrap samples of patients. %d of 53 patients were censored before day 28.", format(covid.boot$samples[1], big.mark = ","), cv.fit$obs[, sum(!done)]), boot.txt, sprintf("Markov check: largest gap %.1f points, P = %.2f.", 100 * cv.mk$max, cv.mk$p)), 2.6, 1.7) %>%
    set_header_labels(km = "Kaplan\u2013Meier on ventilator days", path = est.name[["path"]], dr = est.name[["dr"]]),
  `Table S6` = base.ft(tabS6, "Table S6. Baseline characteristics, colon cancer trial", "Values are mean \u00b1 SD, median [IQR] for number of positive nodes, or n (%). Percentages exclude missing values. Number of nodes and the indicator of more than 4 nodes are shown as distributed; they disagree in 12 patients.", 3.2, 1.6),
  `Table S7` = trial.ft(tabS7, "Table S7. Quality-adjusted years within five years, colon cancer trial", c(def.foot, con.foot, sprintf("Weights: disease-free 1, after recurrence 0.5, dead 0. Censored before five years: observation %s, levamisole %s, levamisole + 5-FU %s.", cens.n[1], cens.n[2], cens.n[3]), paste0("Markov check: ", mk.txt(names(fit)[1:3]), "."))),
  `Table S8` = base.ft(tabS8, "Table S8. Levamisole + 5-FU versus observation under different weights for time after recurrence", c("Doubly robust estimates (95% confidence interval) with state-specific censoring weights; Wald intervals with influence-function standard errors, which include the estimation of the transition and censoring hazards.", "Win probability: chance that a random patient treated with levamisole + 5-FU accumulates more than a random patient under observation, plus one half of the chance of a tie. Gain and loss: difference of at least one year between the two patients. Phase shift: difference between the directions of the two path sums at the half-turn frequency (0 years = 0\u00b0, 5 years = 180\u00b0), converted to years."), 2.1, 1.5),
  `Table S9` = trial.ft(tabS9, "Table S9. Years alive and recorded as normal within five years, cirrhosis trial", c("Recorded as normal: the last prothrombin index measured at a visit was at least 70%. The state between two visits is not known.", def.foot, con.foot, sprintf("Censored before five years: placebo %s, prednisone %s.", cens.n[4], cens.n[5]), paste0("Markov check: ", mk.txt(names(fit)[4:5]), "."))),
  `Table S10` = base.ft(tabS10, "Table S10. Departures of the doubly robust estimate from a proper distribution", "Doubly robust estimate with state-specific censoring weights. The total mass is 1 in every arm. Possible values: lattice of accumulated time between 0 and the horizon (days in the COVID-19 data and the cirrhosis trial, half days in the colon cancer trial). Rise and change refer to the proportion of patients above a threshold, in percentage points. Rearrangement: the estimated proportions are sorted in decreasing order and kept between 0 and 1.", 1.6, 1.35),
  `Table S11` = base.ft(tabS11, "Table S11. Results for the cirrhosis trial when the changes between two visits are placed differently", c("Estimate (95% confidence interval); prednisone versus placebo: difference in years or percentage points. First five rows of each block: the values describe the histories constructed with the given placement. Mean: years alive and normal within five years, doubly robust path sum with state-specific weights. All 5 years: patients alive and normal without interruption for five years, by the Markov path sum, the doubly robust path sum and the Kaplan\u2013Meier estimate of the time to the first low value or death. Wald intervals with influence-function (Kaplan\u2013Meier: Greenwood) standard errors.", "Largest absolute difference: between the doubly robust and the Markov path sum with common weights, over all thresholds, with the P value of the Markov check (2,000 Gaussian multipliers). Hazard ratio, an average over follow-up: change from normal to low, patients who returned from a low value versus patients normal since entry; Cox model with time since randomization as time scale, delayed entry and robust standard errors.", "Longest and shortest normal time: if at most one change happened between two visits. Last row of each block: Markov model for states seen only at visits, with exact times of death (half a day after a visit on the same day) and transition intensities that are constant between the planned visits at 0, 3, 6 and 12 months and thereafter; it estimates the time and the proportion with a normal index at all times, also between visits. Interval from 2,000 draws of the parameters (asymptotic normal distribution) and of the proportion normal at entry (binomial distribution)."), 1.1, 1.05) %>%
    width(j = 2, width = 2) %>%
    merge_v(j = "Arm") %>%
    valign(j = 1, valign = "top") %>%
    align(j = 1:2, align = "left", part = "all") %>%
    align(align = "left", part = "footer") %>%
    hline(i = c(6, 12)),
  `Table S12` = base.ft(tabS12, "Table S12. Low value at the next visit after a normal value, by the values at earlier visits, cirrhosis trial", "Pairs of consecutive visits within five years, the first with a normal value (index of at least 70%). Odds ratio (95% confidence interval) of a low value at the second visit: logistic regression with generalized estimating equations, independence working correlation and robust standard errors clustered by patient. Adjusted for time since randomization (natural spline with 3 degrees of freedom) and the logarithm of the time between the visits; last column also for the index at the first visit (natural spline with 3 degrees of freedom).", 0.9, 1.05) %>%
    width(j = 2, width = 1.5) %>%
    merge_v(j = "Arm") %>%
    valign(j = 1, valign = "top") %>%
    align(j = 1:2, align = "left", part = "all") %>%
    align(align = "left", part = "footer")
)
wb <- wb_workbook()
for (sn in names(ft_list)) {
  ft <- ft_list[[sn]]
  wb$add_worksheet(sn)
  wb <- wb_add_flextable(wb, sn, ft)
  ftxt <- ft$footer$dataset[[1]]
  wb$set_row_heights(sn, rows = 1 + nrow_part(ft, "header") + nrow_part(ft, "body") + seq_along(ftxt), heights = 12.5 * (ceiling(nchar(ftxt) / (flextable_dim(ft)$widths * 72 / 5.3)) + 1))
}
wb$save("results/Tables.xlsx")

# 본문과 supplement 의 표를 최신 결과로 교체하고 Word 파일 생성: <!-- KEY --> 와 <!-- /KEY --> 사이만 바꿈 -----------------
md <- function(d, w) {
  d <- d[, lapply(.SD, as.character)]
  nm <- names(d)
  blk <- if (nm[1] %in% c("Comparison", "Measure")) d[[1]] else rep("", nrow(d))
  for (j in intersect(c("Measure", "Scenario", "Estimator", "Quantity", "Comparison", "Arm"), nm)) {
    v <- d[[j]]
    set(d, j = j, value = fifelse(v == shift(v, fill = "") & blk == shift(blk, fill = blk[1]), "", v))
  }
  c(paste0("| ", paste(gsub("|", "\\|", nm, fixed = TRUE), collapse = " | "), " |"), paste0("|:", paste(strrep("-", w), collapse = "|:"), "|"), paste0("| ", gsub("\u0001", " | ", gsub("|", "\\|", d[, do.call(paste, c(.SD, sep = "\u0001"))], fixed = TRUE)), " |")) %>% paste(collapse = "\n")
}
sim.nm <- c("Scenario", "Estimator", "Weights", "Bias, 1 y", "Cover, 1 y", "Bias, 4 y", "RMSE, 4 y", "Cover, 4 y", "Curve error", "Bias, WP", "RMSE, WP", "Cover, WP")
sim.w <- c(24, 19, 15, rep(9, 9))
blocks <- list(
  TABLE2 = md(setnames(copy(tab2), c("Measure", "Scenario", main.es)), c(16, 32, rep(15, 5))), TABLES5 = md(setnames(copy(tabS5), c("Quantity", "Kaplan\u2013Meier on ventilator days", unname(est.name))), c(30, 22, 22, 22)),
  TABLE3 = md(tab3, c(28, 22, 22, 26)), TABLE4 = md(setnames(copy(tab4), gsub(": dr", ": doubly robust path sum", gsub(": path", ": Markov path sum", names(tab4)))), c(24, rep(20, 6))), TABLE5 = md(tab5, c(34, rep(22, 4))),
  TABLES1 = md(setnames(copy(tabS1), sim.nm), sim.w), TABLES2 = md(setnames(copy(tabS2), sim.nm), sim.w), TABLES3 = md(setnames(copy(tabS3), c("Scenario", "Estimator", "Weights", "Bias, n = 200", "RMSE, n = 200", "Cover, n = 200", "Largest bias, n = 200", "Bias, n = 500", "RMSE, n = 500", "Cover, n = 500", "Largest bias, n = 500")), c(22, 20, 15, 9, 9, 9, 18, 9, 9, 9, 18)),
  TABLES4 = md(setnames(copy(tabS4), c("Estimator", "Version", "Largest bias", paste0(c("1 y", "2.5 y", "4 y", "Curve"), rep(c(", n = 200", ", n = 500"), each = 4)))), c(17, 24, 15, rep(12.5, 8))),
  TABLES6 = md(tabS6, c(44, 20, 20, 22)), TABLES7 = md(setnames(copy(tabS7), "Block", "Comparison"), c(14, 24, 16, 22, 22, 24)), TABLES8 = md(tabS8, c(26, rep(20, 5))), TABLES9 = md(setnames(copy(tabS9), "Block", "Comparison"), c(14, 24, 16, 24, 24)), TABLES10 = md(tabS10, c(20, 14, 20, 18, 22, 22)),
  TABLES11 = md(tabS11, c(12, 26, 16, 16, 16, 16, 15, 16)), TABLES12 = md(tabS12, c(12, 22, 14, 16, 13, 13, 17, 17)),
  MKC = sprintf("largest gap %.1f points, P = %.2f", 100 * cv.mk$max, cv.mk$p), MK7 = mk.txt(names(fit)[1:3]), MK9 = mk.txt(names(fit)[4:5])
)
# Word layout: word_layout.lua (numbered equations, table titles; manuscript in the layout of the journal with tables and figures after the references)
for (doc in c("manuscript_v3", "supplement_v3")) {
  txt <- paste(readLines(paste0(doc, ".md"), encoding = "UTF-8"), collapse = "\n")
  for (k in names(blocks)) {
    a <- regexpr(sprintf("<!-- %s -->", k), txt, fixed = TRUE)
    b <- regexpr(sprintf("<!-- /%s -->", k), txt, fixed = TRUE)
    if (a < 0) next
    gap <- if (grepl("^TABLE", k)) "\n\n" else ""
    txt <- paste0(substr(txt, 1, a + nchar(k) + 8), gap, blocks[[k]], gap, substr(txt, b, nchar(txt)))
  }
  writeLines(txt, paste0(doc, ".md"), useBytes = TRUE)
  if (system2("quarto", c("pandoc", paste0(doc, ".md"), "-f", "markdown+tex_math_single_backslash", paste0("--reference-doc=", if (doc == "manuscript_v3") "reference_journal.docx" else "reference.docx"), "--lua-filter=word_layout.lua", if (doc == "manuscript_v3") "-Mlayout=journal", "-o", paste0(doc, ".docx"))) != 0) stop("quarto could not convert ", doc, ".md")
}
