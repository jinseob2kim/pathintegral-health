library(data.table);library(magrittr);library(jstable);library(survival);library(mstate)
if (!file.exists("phase_path.cpp")) setwd("~/pathintegral-health")     # 다른 곳에 clone 했으면 그 폴더에서 실행

# 공개 데이터: survival::colon (대장암 보조항암 RCT), mstate::prothr 와 JM::prothro (간경변 prednisone RCT), data/Hazard2020_Example2_Data.csv (COVID-19 입원환자 53명)
m <- 1826L                                                             # 두 임상시험의 관찰 기간 5년 (일)
m.covid <- 28L                                                         # COVID-19 관찰 기간 (일)

## Colon: 환자당 1행 -----------------------------------------------------------------
a <- as.data.table(survival::colon) %>% dcast(id + rx + sex + age + obstruct + perfor + adhere + nodes + differ + extent + surg + node4 ~ etype, value.var = c("time", "status"))
setnames(a, c("time_1", "status_1", "time_2", "status_2"), c("Time_recurrence", "Recurrence", "Time_death", "Death"))

a[, Arm := factor(rx, levels = c("Obs", "Lev", "Lev+5FU"), labels = c("Observation", "Levamisole", "Levamisole + 5-FU"))]
a[, `:=`(Male = sex, Age = age, Obstruction = obstruct, Perforation = perfor, Adherence = adhere, Nodes = nodes, Node4 = node4, Differentiation = differ, Extent = extent, Surgery_long = surg)]
a[, Complete5y := as.integer(Death == 1 | Time_death >= m)]            # 5년 시점의 결과를 완전히 아는 환자

## Prothr (방문 때의 상태를 다음 방문까지 연장한 기록): 하루 안에 두 번 전이한 행은 하나로 합침 --------------------------------------------
data(prothr, package = "mstate"); b <- as.data.table(as.data.frame(prothr))
b <- b[, .(to = if (any(status == 1)) to[status == 1][1] else 0), by = .(id, Arm = treat, state = from, entry = Tstart, exit = Tstop)][order(id, entry, exit)]
b[, skip := exit == entry & to > 0]                                    # x -> y -> z on one day is x -> z
b[, to := fifelse(shift(skip, -1, fill = FALSE), shift(to, -1, fill = 0), to), by = id]
b <- b[skip == FALSE][, skip := NULL]

## COVID-19: 입원환자의 인공호흡기 사용 (Hazard et al. 2020, Additional file 7, CC BY 4.0) ------------------
# 원본 코드 from/to: 1 = 인공호흡기 없음, 2 = 인공호흡기 사용, 3 = 생존 퇴원, 4 = 사망, 0 = 관찰 종료. 사망을 다른 데이터처럼 3 으로 두려고 3 과 4 를 바꿈
cv <- fread("data/Hazard2020_Example2_Data.csv")[, .(id, Arm = "COVID-19", state = from, entry, exit, to = fcase(to == 3, 4L, to == 4, 3L, rep(TRUE, .N), to))]

## 환자 8명의 예 (Gelber et al. 1989, Table 1): 재발까지의 시간 TR, 독성 기간 TOX, 관찰 기간 U (개월). 독성과 재발이 없는 기간 (TWiST) 을 누적 결과로 봄 ----
toy <- CJ(TR = c(12L, 18L), TOX = c(0L, 12L), U = c(9L, 18L))[, `:=`(id = .I - 1L, TWiST = TR - TOX)]
toy.long <- rbind(toy[TOX > 0, .(id, state = 1L, entry = 0L, exit = pmin(TOX, U), to = fcase(TOX > U, 0L, TOX == TR, 3L, default = 2L))], # 1 = 독성, 2 = 독성과 재발이 없는 기간, 3 = 재발
                  toy[TOX < pmin(TR, U), .(id, state = 2L, entry = TOX, exit = pmin(TR, U), to = fifelse(TR <= U, 3L, 0L))])[order(id, entry)]


varlist <- list(
  Base = c("id", "Arm", "Age", "Male", "Obstruction", "Perforation", "Adherence", "Nodes", "Node4", "Differentiation", "Extent", "Surgery_long", "Complete5y"),
  Event = c("Recurrence", "Death"),
  Time = c("Time_recurrence", "Time_death")
)

out <- a[, .SD, .SDcols = c(unlist(varlist))]

factor_vars <- c("Arm", "Male", "Obstruction", "Perforation", "Adherence", "Node4", "Differentiation", "Extent", "Surgery_long", "Complete5y", varlist$Event)
out[, (factor_vars) := lapply(.SD, factor), .SDcols = factor_vars]
conti_vars <- setdiff(names(out), c(factor_vars, "id"))
out[, (conti_vars) := lapply(.SD, as.numeric), .SDcols = conti_vars]
for (v in c("Male", "Obstruction", "Perforation", "Adherence", "Node4", "Surgery_long", "Complete5y", varlist$Event)) out[, (v) := factor(as.character(get(v)), levels = c("0", "1"))]

out.label <- jstable::mk.lev(out)
for (v in c("Male", "Obstruction", "Perforation", "Adherence", "Node4", "Complete5y", varlist$Event)) out.label[variable == v, val_label := c("No", "Yes")]
out.label[variable == "Surgery_long", val_label := c("Short", "Long")]
out.label[variable == "Differentiation", val_label := c("Well", "Moderate", "Poor")]
out.label[variable == "Extent", val_label := c("Submucosa", "Muscle", "Serosa", "Contiguous structures")]
lab <- c(Arm = "Treatment arm", Age = "Age, years", Male = "Male sex", Obstruction = "Obstruction of colon by tumor", Perforation = "Perforation of colon", Adherence = "Adherence to nearby organs",
         Nodes = "Positive lymph nodes, n", Node4 = "More than 4 positive lymph nodes", Differentiation = "Tumor differentiation", Extent = "Extent of local spread",
         Surgery_long = "Time from surgery to registration", Complete5y = "Outcome known through 5 years", Recurrence = "Recurrence", Death = "Death", Time_recurrence = "Time to recurrence, days", Time_death = "Time to death, days")
for (v in names(lab)) out.label[variable == v, var_label := lab[[v]]]


## Long form: 상태별 체류구간 (sojourn), 5년에서 절단 ----------------------------------------
# state/to: 1 = 무병, 정상 prothrombin 또는 인공호흡기 없음, 2 = 재발 후, 낮은 prothrombin 또는 인공호흡기 사용, 3 = 사망, 4 = 생존 퇴원 (COVID-19), 0 = 관찰 종료
d <- a[, .(id, Arm, rt = Time_recurrence, rs = Recurrence, dt = Time_death, ds = Death)]
long.colon <- rbind(d[, .(id, Arm, state = 1L, entry = 0, exit = rt, to = fcase(rs == 1 & ds == 1 & rt == dt, 3, rs == 1, 2, rs == 0 & ds == 1, 3, default = 0))],
                    d[rs == 1 & !(ds == 1 & rt == dt), .(id, Arm, state = 2L, entry = rt, exit = dt, to = fifelse(ds == 1, 3, 0))])
out.long <- rbind(data.table(Trial = "Colon cancer", long.colon), data.table(Trial = "Cirrhosis", b), data.table(Trial = "COVID-19", cv), fill = TRUE)
out.long <- out.long[entry <= m][exit > m | entry == m, `:=`(exit = m, to = 0)][order(Trial, id, entry, exit)]
for (v in c("state", "entry", "exit", "to")) out.long[, (v) := as.integer(get(v))]
out.long[, Arm := factor(as.character(Arm), levels = c("Observation", "Levamisole", "Levamisole + 5-FU", "Placebo", "Prednisone", "COVID-19"))]

out.long.label <- jstable::mk.lev(out.long[, .(Trial = factor(Trial), Arm, state = factor(state), to = factor(to))])
out.long.label[variable == "state", `:=`(var_label = "Health state", val_label = c("Disease-free / normal prothrombin / not ventilated", "After recurrence / low prothrombin / ventilated"))]
out.long.label[variable == "to", `:=`(var_label = "Next state", val_label = c("End of observation", "Disease-free / normal prothrombin / not ventilated", "After recurrence / low prothrombin / ventilated", "Dead", "Discharged alive"))]

## 간경변 방문별 측정값: 상태가 바뀐 날짜를 달리 정한 이력 (민감도 분석) ----------------------------------------
# prothrombin 은 방문 때만 측정되었고, prothr 의 구간은 마지막 측정값을 다음 방문까지 연장한 기록임. 방문 사이의 실제 상태는 알 수 없음
# JM::prothro 의 방문별 측정값에 같은 기준 (70% 미만 = 낮음) 을 적용하면 prothr 와 같은 이력이 됨. JM 의 치료군 표기는 mstate, timereg 와 반대여서 mstate 의 군을 사용
data(prothro, package = "JM")
visit <- as.data.table(prothro)[, .(id, day = as.integer(round(time * 365.25)), index = pro, low = as.integer(pro < 70))] %>%
  merge(as.data.table(as.data.frame(prothr))[, .(Arm = factor(as.character(treat[1]), levels(out.long$Arm)), end = as.integer(max(Tstop)), died = any(status == 1 & to == 3)), by = .(id = as.integer(id))], by = "id") %>%
  .[order(id, day)]
visit[, `:=`(prev = shift(day), old = shift(low), gap = shift(day, -1L) - day, next.low = shift(low, -1L), returned = as.integer(low == 0 & cumsum(low) > 0)), by = id]

# 변화가 일어난 위치: 이전 방문 다음 날 (0) 부터 변화를 발견한 방문 (1) 까지. c(정상 -> 낮음, 낮음 -> 정상)
place <- list(recorded = c(1, 1), middle = c(0.5, 0.5), early = c(0, 0), most = c(1, 0), least = c(0, 1))
out.visit <- lapply(names(place), function(k) {
  x <- visit[is.na(old) | low != old]
  x[, entry := fifelse(is.na(old), 0L, as.integer(pmax(prev + 1, ceiling(prev + place[[k]][1 + old] * (day - prev)))))]
  x[, `:=`(exit = shift(entry, -1L, fill = end[1]), to = shift(low + 1L, -1L, fill = fifelse(died[1], 3L, 0L))), by = id]
  x[, .(version = k, id, Arm, state = low + 1L, entry, exit, to)]
}) %>% rbindlist()
out.visit[, skip := exit == entry & to > 0][, to := fifelse(shift(skip, -1L, fill = FALSE), shift(to, -1L, fill = 0L), to), by = .(version, id)]
out.visit <- out.visit[skip == FALSE & entry <= m][exit > m | entry == m, `:=`(exit = m, to = 0L)][, skip := NULL][order(version, id, entry, exit)]
out.visit[, later := as.integer(seq_len(.N) > 1), by = .(version, id)]   # 상태가 한 번 이상 바뀐 뒤의 기간
# 과거로 나눈 상태: 1 = 처음부터 정상, 2 = 처음부터 낮음, 3 = 한 번 이상 바뀐 뒤 정상, 4 = 한 번 이상 바뀐 뒤 낮음, 5 = 사망
out.visit[, `:=`(state5 = state + 2L * later, to5 = fifelse(to == 0L, 0L, fifelse(to == 3L, 5L, to + 2L)))]

# 방문 때만 상태를 아는 Markov 모형 (msm) 의 입력, 5년에서 절단. 1 = 정상, 2 = 낮음, 3 = 사망, 9 = 생존하지만 상태를 모름. 방문 당일의 사망은 반나절 뒤로 둠
panel <- rbind(visit[day <= m, .(id, Arm, day, state = low + 1)], unique(visit[, .(id, Arm, day = pmin(end, m), state = fifelse(died & end <= m, 3, 9))]))[order(id, day, state)]
panel <- panel[!(state == 9 & duplicated(panel, by = c("id", "day")))][, year := (day + 0.5 * (state == 3 & rowid(id, day) == 2)) / 365.25]
