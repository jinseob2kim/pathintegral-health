# Path integrals with complex weights over patient histories: estimating the distribution of accumulated health under censoring

**Jinseob Kim**

Zarathu Co., Ltd., Seoul, Republic of Korea

**Corresponding author:** Jinseob Kim, Zarathu Co., Ltd., Seoul 05854, Republic of Korea. E-mail: jinseob2kim@gmail.com

**Running head:** Path integrals over patient histories

## Abstract

Health studies often summarize a disease course by one accumulated outcome \(A\), such as quality-adjusted survival or days on a ventilator. We estimate the whole distribution of \(A\) from censored patient histories. Each history is a path in Feynman's sense with the complex weight \(e^{iuA}\), and the sum over all histories, a path integral, is the characteristic function of \(A\). Because the weights multiply, the outcome accumulated so far is one rotation. Under a Markov working model, one backward recursion per frequency therefore gives the conditional expectations that augmented weighting needs, for all patients, days and thresholds. The resulting doubly robust estimator differs from the Markov estimator exactly by covariances between the weighted phase of the past and the next transition, which shows through which transitions the past matters. In simulations of eight estimators in six scenarios, its estimated bias with state-specific censoring weights was at most 0.3 percentage points at any threshold, and its precision was close to that of existing estimators with the same weights. In one arm of a cirrhosis trial the Markov and the doubly robust estimator agreed on the mean but gave 7.6% and 14.9% of patients with the best outcome.

**Keywords:** Censoring; characteristic function; doubly robust estimation; multi-state model; path integral; quality-adjusted survival

## 1. Introduction

Many studies record a course and not a single event. Patients relapse, recover, are ventilated and weaned, and die. The course is often reduced to one accumulated quantity \(A\): quality-adjusted survival (Gelber, Gelman, and Goldhirsch 1989; Glasziou, Simes, and Gelber 1990), days alive without life support (Granholm et al. 2023), or time with a normal laboratory value. Reports usually give the mean of \(A\), which can hide what matters to a patient. In the observation arm of the colon cancer trial analyzed below, the mean was 3.30 quality-adjusted years within five years, but 42% of patients stayed disease-free for the whole period, 31% had less than two quality-adjusted years, and only 7% had an outcome within six months of the mean.

The distribution of \(A\) is difficult to estimate because follow-up is censored. The Kaplan–Meier method applied to the accumulated scale can be biased, because patients in poor health accumulate slowly and tend to be censored at smaller values of \(A\) (Gelber, Gelman, and Goldhirsch 1989; Glasziou, Simes, and Gelber 1990). Weighted estimators remove this bias if the model for censoring is correct (van der Laan and Hubbard 1999; Zhao and Tsiatis 1997, 1999). Multi-state models give the mean of \(A\) (Huang and Louis 1999), but the state occupation probabilities of the Aalen–Johansen estimator (Aalen and Johansen 1978) do not determine its distribution. For illness–death models the distribution has been derived from that of the sojourn times, with parametric (Pradhan, Dewanji, and Sengupta 2010) and nonparametric estimators (Pradhan, Dewanji, and Goswami 2013). When the transition law is known, the distribution of an accumulated quantity or its moments can be computed or approximated, as in demography (Caswell and Zarulli 2018; Cosulich, di Lego, and Zarulli 2026; Tuljapurkar et al. 2020), life insurance (Bladt, Asmussen, and Steffensen 2020; Hesselager and Norberg 1996) and applied probability (Bladt et al. 2002; Silvestrov, Manca, and Silvestrova 2014).

This paper starts from a different picture. Feynman (1948) computed the amplitude for a particle to move between two points by giving every possible path a complex number of length one, with an angle equal to the action accumulated along the path, and adding these numbers over all paths. Kac (1949) showed that the same construction with real weights describes accumulated functionals of random motion. We apply the idea to patients. A path is a health history, the accumulated quantity is \(A\), and the weight is \(e^{iuA}\). The probability of a history remains an ordinary probability, and we make no claim that patients or diseases follow quantum mechanics.

Because the weights multiply, the outcome accumulated so far enters as one rotation, however it came about. We use this property for estimation from censored histories. The contributions are as follows.

1. *An algorithm.* The most precise weighted estimator needs the distribution of the outcome given the observed history, which is very difficult to estimate nonparametrically (Zhao and Tsiatis 1999). Under a Markov working model, one backward recursion per frequency supplies it for all patients, days and thresholds, and gives a doubly robust estimator of the whole distribution with its influence functions.
2. *An exact decomposition.* In every data set the doubly robust estimate differs from the estimate of the Markov model by covariances between the weighted phase of the past and the next transition, separately for each type of transition. This shows how much the past changes the answer, and through which transitions.
3. *Products of path sums.* They give the distribution of the total for a group of independent patients and the win probability of a treatment.
4. *A comparison by simulation.* Eight estimators in six scenarios separate the improvement due to the censoring weights from that due to the predicted future.

Augmented weighting for accumulated outcomes is not new. Van der Laan and Hubbard (1999) predicted the outcome of a censored patient by regression. In a recent preprint, Mao (2026b) estimates the probability of a region of accumulated outcomes by a doubly robust estimator, in which the prediction for a censored patient can be computed from a Markov model, starting from the current state and the time accumulated so far. The main new result of this paper is the exact relation in the second point.

Path sums have been used for other accumulated quantities: for the present value of life insurance contracts, by listing all policy histories (Nieto Ranero 2026a, 2026b) or by giving a history weight 1 if its value does not exceed a threshold and 0 otherwise (Nieto Ranero 2026c), and for transmitted charge in physics, with the same phase factor as here (Levitov, Lee, and Lesovik 1996). In these studies the transition law is known or specified. To our knowledge, a path sum with complex phases has not been used to estimate the distribution of an accumulated health outcome from censored patient data.

Section 2 explains the concept and why the weights are complex. Section 3 gives the estimators and the algorithm, Section 4 the simulation study and Section 5 three examples with public data. Proofs, numerical checks and further results are in the online supplement.

## 2. The concept: patient histories as paths

### 2.1. Eight patients

Gelber, Gelman, and Goldhirsch (1989) used eight patients to show why quality-adjusted time is difficult to analyze (Figure 1A). Treatment causes toxicity for 0 or 12 months, and the disease relapses after 12 or 18 months. The outcome \(A\), the time without toxicity or relapse, is 0, 6, 12 or 18 months, each for one quarter of the patients. Half of the patients are followed for 18 months and half for only 9.

Give each history an arrow of length one and turn it by 10 degrees for every month of \(A\). The four possible histories then point to 0, 60, 120 and 180 degrees (Figure 1B). Their average is the path sum. It points to 90 degrees, which is 9 months and here also the mean of \(A\). Its length, 0.43, shows how far the patients agree; it would be 1 if all patients had the same outcome.

Now take a patient who is censored after 9 months without toxicity (patients 6 and 8; Figure 1C). The past is a rotation by 90 degrees. The future is not known, but the patients with complete follow-up show that relapse comes after 3 or 9 further months with equal probability. These futures are rotations by 30 and by 90 degrees, and their average is an arrow of length 0.87 at 60 degrees. The predicted arrow of the censored patient is the product of past and expected future. Angles add and lengths multiply, so it has length 0.87 and points to 150 degrees. Patients 2 and 4 are treated in the same way. The average of the four complete and the four predicted arrows is again the arrow of Figure 1B.

Repeating this for other angles per month and applying a finite Fourier transform returns the distribution exactly (Figure 1D). The Kaplan–Meier method applied to the accumulated months gives 88%, 70% and 35% for the proportions of patients with more than 0, 6 and 12 months, where the true values are 75%, 50% and 25%.

![](results/Figure1.png)

**Figure 1. The concept in eight patients.** A: patient histories from the example of Gelber, Gelman, and Goldhirsch (1989); \(A\) is the time without toxicity or relapse. B: each possible history is an arrow of length one, turned by 10 degrees per month of \(A\); the average arrow is the path sum. C: for a patient who is censored after 9 months without toxicity, the observed past multiplied by the expected future predicts the complete arrow. D: the distribution recovered from the path sum equals the true distribution; the Kaplan–Meier estimate on accumulated time does not.

### 2.2. The path sum

Time runs in days \(d=0,1,\dots,m\), where \(m\) is the horizon. The health state after the transitions of day \(d\) is \(X(d)\in\{1,\dots,K\}\). A day in state \(x\) adds \(r_x\) to the outcome, and a transition from \(x\) to \(y\) adds \(c_{xy}\). With \(c_{xx}=0\), the outcome accumulated over days \(s+1,\dots,t\) is

\[
A(s,t)=\sum_{d=s+1}^{t}\{r_{X(d-1)}+c_{X(d-1)X(d)}\},\qquad A=A(0,m). \tag{1}
\]

Quality-adjusted survival has \(r_x\) equal to the utility of state \(x\). For days on a ventilator, \(r_x\) is 1 in the ventilated state and 0 otherwise. Hospital admissions are counted by \(c_{xy}=1\).

Let \(d\Lambda_{xy}(d)\) be the probability of moving from \(x\) to \(y\) at the end of day \(d\). For a real number \(u\), the frequency, define the phase-weighted transition matrix

\[
P^u_{xy}(d)=e^{iu(r_x+c_{xy})}\,d\Lambda_{xy}(d)\quad(y\ne x),\qquad
P^u_{xx}(d)=e^{iur_x}\Bigl\{1-\sum_{y\ne x}d\Lambda_{xy}(d)\Bigr\}. \tag{2}
\]

**Proposition 1 (path sum).** For a Markov process, the matrix \(Z(u;s,t)=P^u(s+1)P^u(s+2)\cdots P^u(t)\) satisfies

\[
Z_{xy}(u;s,t)=\sum_{\text{histories }x\to y}\Pr(\text{history}\mid X(s)=x)\,e^{iuA(\text{history})},
\qquad Z(u;s,t)=Z(u;s,v)\,Z(u;v,t). \tag{3}
\]

With initial distribution \(\pi_0\), the total \(\varphi(u)=\pi_0Z(u;0,m)\mathbf 1\) is the characteristic function \(E(e^{iuA})\).

At \(u=0\) all phases are 1 and \(Z\) is the ordinary matrix of transition probabilities. If the time step shrinks, the reward \(r_x\) of a step is proportional to its length and the transitions have intensities that are continuous in time (conditions in Supplement S2), \(Z\) converges to a product integral (Gill and Johansen 1990), the Feynman–Kac formula with an imaginary potential. The matrix product adds all histories in \(O(mK^2)\) operations without listing them. In the cirrhosis trial below there are more than \(10^{550}\) possible daily histories over five years. Table 1 gives the correspondence with physics, including what is not used.

**Table 1. Path integral terms, their meaning for patient histories and what they give**

| Path integral | Patient histories | What it gives |
|:-------------------------|:--------------------------------------|:--------------------------------------|
| Path | Health history from entry to the horizon | |
| Action divided by \(\hbar\) | \(uA\): accumulated outcome times a chosen frequency | |
| Phase weight | \(e^{iuA}\), an arrow of length one | The outcome accumulated so far is one rotation |
| Sum over paths | \(\varphi(u)\), the average arrow of all patients | Distribution of \(A\) by a finite Fourier transform |
| Composition of propagators | Observed past times the path sum over possible futures | Prediction for a censored patient; doubly robust estimator |
| Interference | Similar outcomes reinforce each other, different outcomes partly cancel | Length of the sum: agreement between patients |
| Independent systems | \(\varphi(u)^n\) for patients with the same distribution | Distribution of the total for \(n\) patients |
| Relative phase | \(\varphi_1(u)\overline{\varphi_0(u)}\) | Distribution of the difference between two patients, win probability |
| Not used | Squared amplitude as a probability; any quantum state of a patient | |

### 2.3. Recovering the distribution and reading an arrow

When all \(r_x\) and \(c_{xy}\) are nonnegative multiples of a common unit, \(A\) takes values \(0,1,\dots,N-1\) in that unit for a known \(N\). Evaluating \(\varphi\) at \(u_j=2\pi j/N\) gives the distribution without approximation:

\[
\Pr(A=k)=\frac1N\sum_{j=0}^{N-1}\varphi(u_j)\,e^{-iu_jk}. \tag{4}
\]

For outcomes that are not on a lattice, such as costs, \(\varphi(u)\) is still exact at every \(u\), and the distribution function follows by numerical inversion (Gil-Pelaez 1951).

A single arrow can also be read directly. Write \(\varphi(u)=|\varphi(u)|e^{i\theta(u)}\). For \(u\neq0\) and \(|\varphi(u)|>0\) the direction \(\theta(u)/u\) is a circular mean of the outcomes, defined up to multiples of \(2\pi/u\). The length measures agreement, since \(|\varphi(u)|^2=E\cos\{u(A-A')\}\) for two independent patients with outcomes \(A\) and \(A'\). We use the half-turn frequency \(u=\pi/\tau\), where \(\tau\) is the largest possible outcome, so that an outcome of 0 points to the right and the maximum to the left. If \(g\) indexes clinical pathways, for example "died after recurrence", then \(\varphi(u)\) is the sum of the arrows \(\Pr(g)E(e^{iuA}\mid g)\), and pathways with different outcomes partly cancel (Section 5.2).

### 2.4. Why complex weights

The path sum works because the weight of a whole history is the product of the weights of its parts. An indicator does not have this property. If a history has weight 1 when \(A\le a\) and 0 otherwise, as in the path integral of Nieto Ranero (2026c), joining two time intervals requires a convolution over the value reached at the intermediate time. With a phase, the same step is one multiplication. Two consequences of known results show what multiplication requires of the weight (proofs in Supplements S3 and S4).

**Proposition 2 (bounded multiplicative weights are phases).** Let \(w\) be a bounded measurable function on the real line, not identically zero, with \(w(a+b)=w(a)w(b)\). Then \(w(a)=e^{iua}\) for some real \(u\). The only real-valued solution is \(w\equiv1\). If the weights may be real \(p\times p\) matrices with \(w(0)=I\), every bounded measurable solution is, after a change of coordinates, block-diagonal with blocks equal to 1 or to plane rotations through angles \(u_ka\).

A plane rotation is multiplication by a complex phase written in two real coordinates, so real notation describes the same object. A real weight such as \(e^{-sa}\) with \(s>0\) is bounded for nonnegative outcomes, but not on the whole real line. The next result shows its cost.

**Proposition 3 (conditioning).** Let \(A\) take the values \(0,\dots,N-1\).

(a) With the weights \(e^{iu_jA}\), \(u_j=2\pi j/N\), the map from the probabilities to the weighted sums is \(\sqrt N\) times a unitary matrix. Its condition number is 1 for every \(N\).

(b) With real scalar weights \(x_j^A\) at any \(M\ge N\) real nodes, and after any rescaling of the \(M\) equations, the condition number is at least \(\gamma^{(N-1)/2}/(4\sqrt N)\), where \(\gamma=e^{4G/\pi}\approx3.21\) and \(G\) is Catalan's constant.

Part (b) follows from the bound of Beckermann (2000) for positive definite Hankel matrices. For 61 possible values it is \(5\times10^{13}\). In double-precision arithmetic the largest error of a recovered probability then exceeded 1 with real weights, whereas it was at most \(3\times10^{-16}\) with phases (Figure 2). The outcome in the colon cancer trial lies on a lattice of 3,653 values. Bladt, Asmussen, and Steffensen (2020, 52) called the inversion of the moment generating function of insurance payments "numerically challenging and somewhat tedious", because it takes very large and very small values. On the imaginary axis the same transform is the path sum, which never exceeds 1 in size and can be inverted exactly on a known finite lattice.

Two limits should be clear. First, the result concerns the amplification of rounding error. Complex weights do not reduce sampling error. Second, complex numbers are not needed to compute the estimates. The probabilities of all pairs (state, accumulated value) can be propagated with real numbers and give the same estimates, and Theorem 1 below also has a real form (Supplement S6). What the phase adds is algebraic: the accumulated past enters as one factor. This makes the derivations of the next section short and gives them a direct reading.

![](results/Figure2.png)

**Figure 2. Complex and real weights.** A: condition number of the map from probabilities to weighted sums, by the number of possible values of \(A\), for complex phases and for real weights at Chebyshev nodes; the dashed line is the lower bound of Proposition 3 for real scalar weights. B: largest error of a probability recovered in double-precision arithmetic, using the observation arm of the colon cancer trial on grids of increasing size.

## 3. Estimation from censored data

### 3.1. The Markov path sum

We observe \(n\) independent patients with the same distribution of histories. Patient \(i\) is followed until censoring, an absorbing state such as death, or day \(m\). Let \(Y_{ix}(d)=1\) if patient \(i\) is under observation in state \(x\) during day \(d\), and let \(dN_{ixy}(d)=1\) if a transition \(x\to y\) is then observed. The Nelson–Aalen increments are \(d\hat\Lambda_{xy}(d)=\sum_idN_{ixy}(d)/\sum_iY_{ix}(d)\). Inserting them and the observed initial proportions \(\hat\pi_0\) in the formulas of Section 2 gives \(\hat\varphi(u)\) and, by the finite Fourier inversion, the estimated distribution. We call this estimator the *Markov path sum*. At \(u=0\) the matrix product is the Aalen–Johansen estimator. With one transient state, a reward of 1 per day in this state and no other reward, the estimated distribution is the Kaplan–Meier estimate (Kaplan and Meier 1958).

We call censoring *sequentially independent* if, given the complete history of a patient, the probability of being censored at the end of a day depends only on the health states up to that day. This is coarsening at random (van der Laan and Hubbard 1999) with the health states as the only recorded information. If the process is Markov, censoring is sequentially independent and, with probability one, some patient is under observation in every non-absorbing state whose estimated probability is positive, the mean squared error of \(\hat\varphi(u)\) has a bound that depends on the numbers at risk and on the transition probabilities, but not on \(u\), on the size of the rewards or on the number of possible values (Proposition S1 in Supplement S5). The reason is that every arrow has length one, so no history can dominate the sum.

### 3.2. Observed past times expected future

The Markov path sum assumes that the next transition depends on the past only through the current state. This matters more here than for state occupation. The Aalen–Johansen estimator of occupation probabilities remains consistent without this assumption under independent censoring (Datta and Satten 2001; Glidden 2002), and so does the mean of \(A\), which depends only on the daily probabilities of states and transitions. The distribution of \(A\), however, depends on how successive periods are associated within a patient.

The arrows show how to use the observed past as well. Let \(\hat B_x(u;d)\) be the path sum over days \(d+1,\dots,m\) starting from state \(x\), that is, the expected future. For patient \(i\) on day \(d\) form the product

\[
M_i(d)=\underbrace{e^{iuA_i(0,d)}}_{\text{observed past}}\;\underbrace{\hat B_{X_i(d)}(u;d)}_{\text{expected future}} . \tag{5}
\]

\(M_i(0)\) is the prediction at entry, and \(M_i(m)=e^{iuA_i}\) is the arrow of the complete history. Let \(\hat G_i(d)\) be an estimate of the probability that patient \(i\) is still uncensored on day \(d\) given the observed past. The estimator starts from the prediction and corrects it by the weighted daily changes that were observed:

\[
\hat\varphi_{\mathrm{DR}}(u)=\frac1n\sum_{i=1}^n\Bigl[M_i(0)+\sum_{d=1}^m\frac{\mathbf 1\{i\text{ under observation on day }d\}}{\hat G_i(d)}\{M_i(d)-M_i(d-1)\}\Bigr]. \tag{6}
\]

We call it the *doubly robust path sum*. It is an augmented inverse-probability-weighted estimator (Robins and Rotnitzky 1992). It is consistent if the model for censoring is correct, whether or not the process is Markov, and also if the process is Markov, whether or not the model for censoring is correct (consequence (iv) below).

Without the future, \(\hat B\equiv1\), and with nonnegative rewards that are 0 in absorbing states, (6) has the form of the Zhao–Tsiatis estimator (Zhao and Tsiatis 1997), in which each patient enters with the weight of the day on which the accumulated outcome passes the threshold (the original estimator uses separate weights for each threshold; Supplement S6). Zhao and Tsiatis (1999, 1104) showed that the most precise estimator of this type needs the conditional probability that the outcome exceeds the threshold given the observed health history, which "is not known and, in fact, is very difficult to estimate nonparametrically". Van der Laan and Hubbard (1999) estimated it by regression, separately for each threshold and each censoring time, from outcomes that are themselves weighted for censoring. For a given region of outcomes, Mao (2026b) propagates its indicator backwards in a Markov model and evaluates the result at the current state and the time accumulated so far. The path sum gives the prediction under the same working model for all thresholds at once. It does not solve the nonparametric problem: with memory the prediction is an approximation, and consistency rests on the weights. If the process is Markov and the weights are correct, the influence function of \(\hat\varphi_{\mathrm{DR}}\) is the efficient one for the model that leaves the law of the histories unrestricted (Supplement S7).

The weights can use one censoring distribution for all patients (*common weights*) or a separate censoring hazard in each health state (*state-specific weights*), which is needed when dropout depends on health and is our default. If dropout depends on other recorded variables that also predict the course, these variables have to enter the model.

### 3.3. Memory as a covariance

**Theorem 1 (role of the past).** For every data set, every \(u\) and any positive weights \(\hat G_i(d)\),

\[
\hat\varphi_{\mathrm{DR}}(u)-\hat\varphi(u)=\frac1n\sum_{d=1}^m\sum_x\sum_{y\ne x}\hat\kappa_{xy}(u;d)\sum_{i=1}^nY_{ix}(d)\,\frac{e^{iuA_i(0,d-1)}}{\hat G_i(d)}\,\{dN_{ixy}(d)-d\hat\Lambda_{xy}(d)\}, \tag{7}
\]

with \(\hat\kappa_{xy}(u;d)=e^{iur_x}\{e^{iuc_{xy}}\hat B_y(u;d)-\hat B_x(u;d)\}\).

The inner sum compares patients who are in the same state on the same day. Divided by their number, it is the covariance between the weighted phase of the past and the next transition. An association between the accumulated past and the next transition, for example fewer relapses after a long healthy past, can make it differ from zero, and the Markov path sum is then corrected. The difference estimates the error of the Markov path sum if the weights are correct; with wrong weights the doubly robust estimate can be biased as well.

In the terms of semiparametric theory, the doubly robust path sum is a one-step correction of the Markov model: it adds the average of an estimated influence function, which for histories with several types of events has a separate term for each type except censoring (Rytgaard, Gerds, and van der Laan 2022). Theorem 1 gives this correction the form of a covariance, because the past enters as one factor and the estimated transition probabilities are the observed proportions in each risk set (Supplement S6).

The sums over \(x\) and \(y\) separate the difference into one part for each type of transition, at every threshold of the distribution. A part is close to zero if, among patients in the same state on the same day, this transition is not associated with the weighted phase of the past. With common weights this phase depends only on the accumulated outcome; with state-specific weights it also depends, through the weight, on the states visited before. The parts therefore point to the transitions for which a Markov model fails. The model can be refined there, for example by dividing a state according to the past, and the theorem applied to the refined model shows what remains of the difference (Section 5.3).

Four consequences follow.

(i) With one transient state and common weights all patients at risk have the same past, and the difference is zero.

(ii) With common weights both estimators give the same mean of \(A\) in every data set. The mean does not use the association between past and future. The distribution does.

(iii) The theorem also holds if the amplitude at the horizon is changed from 1 to the indicator of a state. At \(u=0\) the past then disappears, and with common weights the theorem reduces to the recent result of Mao (2026a) that the Aalen–Johansen estimator of a state occupation probability equals its augmented weighted version in every sample. For accumulated outcomes the two versions differ, and Theorem 1 gives the difference.

(iv) Let \(n\) increase on a fixed grid. Suppose that censoring is sequentially independent, that for every possible history the probability of still being under observation stays above a positive constant, and that the weights come from one fitted rule with a positive limit (Supplement S6). Then \(\hat\varphi_{\mathrm{DR}}\) is doubly robust in the sense of Section 3.2.

If all patients in a state are censored before its later transitions are seen, no estimator recovers these transitions; the program reports this situation.

*A check of the Markov assumption.* Under the conditions of consequence (iv), the difference between the two estimated distributions with common weights tends to zero if the process is Markov, even if the common weights are wrong. The test statistic is the largest absolute difference over all thresholds, in percentage points of patients above a threshold. Its P value is obtained with Gaussian multipliers (Lin, Wei, and Ying 1993) applied to the difference of the two influence functions. If censoring depends on health and the process is not Markov, both estimates can be biased; a large difference then speaks against the Markov assumption but does not show which estimate is closer to the truth (example in Supplement S7). General tests of the Markov property exist (Titman and Putter 2022); this one looks only at the distribution of \(A\).

### 3.4. Groups of patients and two treatments

Independent patients multiply. The total outcome of \(n\) independent patients with the same distribution has the path sum \(\varphi(u)^n\), and its distribution follows by the same inversion on a longer lattice. This answers planning questions, for example how many ventilator days the next 20 patients will need (Section 5.1).

For two treatments, let \(A_1\) and \(A_0\) be the outcomes of two independent patients, one from each arm. The difference \(A_1-A_0\) has characteristic function \(\varphi_1(u)\overline{\varphi_0(u)}\): lengths multiply and angles subtract. Its whole distribution follows by inversion. The win probability (Buyse 2010; Pocock et al. 2012) is \(\mathrm{WP}=\Pr(A_1>A_0)+\tfrac12\Pr(A_1=A_0)\).

**Proposition 4 (treatment effect as phase difference).** Let \(A_0,A_1\in\{0,\dots,L\}\), \(N'\ge2L+1\) and \(u_j=2\pi j/N'\). Then

\[
\mathrm{WP}-\tfrac12=\frac1{N'}\sum_{j=1}^{N'-1}S_j\,|\varphi_1(u_j)|\,|\varphi_0(u_j)|\,\sin\{\theta_1(u_j)-\theta_0(u_j)\},
\qquad S_j=\frac{\cos(u_j/2)-\cos\{(L+\tfrac12)u_j\}}{2\sin(u_j/2)}. \tag{8}
\]

Terms with \(\varphi_1(u_j)\varphi_0(u_j)=0\) are 0. A treatment that does not turn any arrow has a win probability of one half.

### 3.5. Standard errors

Probabilities, means and other linear summaries of the estimated distribution have influence functions obtained by the same Fourier inversion, and confidence intervals are Wald intervals. For the doubly robust estimator the influence function includes the estimation of the transition probabilities and of the censoring weights, so its standard errors are valid in large samples if either of the two working models holds (Supplement S7). Intervals for the total of a group are percentile intervals from bootstrap samples of patients.

The doubly robust estimate corrects each threshold separately. Its total mass is 1, but \(\Pr(A>a)\) is not forced to decrease in \(a\), so small negative probabilities can occur, as with other weighted estimators (Almanassra, Wang, and Jeyaratnam 2005). Sorting the estimated proportions in decreasing order and limiting them to the range from 0 to 1 gives a proper distribution whose average distance from the true curve is never larger (Chernozhukov, Fernández-Val, and Galichon 2009). We report the unsorted estimates for single thresholds, for which Theorem 1 and the standard errors were derived, and use the sorted distribution for medians and group totals.

### 3.6. Algorithm and computing time

The expected future follows from the backward recursion

\[
\hat B_x(u;d-1)=e^{iur_x}\Bigl[\hat B_x(u;d)+\sum_{y\ne x}d\hat\Lambda_{xy}(d)\{e^{iuc_{xy}}\hat B_y(u;d)-\hat B_x(u;d)\}\Bigr],\qquad \hat B_x(u;m)=1. \tag{9}
\]

**Algorithm 1 (both path sums, all thresholds).** Input: the stays of all patients (patient, state, first and last day, next state), the absorbing states, the rewards \(r_x\) and \(c_{xy}\) as nonnegative integers, the horizon \(m\) and the type of weights.

1. Estimate the initial proportions, the daily transition probabilities \(d\hat\Lambda_{xy}(d)\) and the daily censoring hazards, and form the weights \(\hat G_i(d)\).
2. Choose \(N\) larger than the largest possible outcome and set \(u_j=2\pi j/N\) for \(j=0,\dots,\lfloor N/2\rfloor\).
3. For each \(u=u_j\), run the recursion (9) from day \(m\) to day 0. The Markov path sum is \(\hat\varphi(u)=\sum_x\hat\pi_{0x}\hat B_x(u;0)\).
4. For each \(u=u_j\) and each state \(x\), form running sums over the days of the change of \(M_i\) on a day without a transition, divided by the weight, for a patient who has been in \(x\) since entry. The contribution of a whole stay to the sum over \(d\) in (6) is the difference of two of these running sums, multiplied by one factor for the past of the patient (phase and weight at the start of the stay), plus one term for the transition at its end, if there is one. Adding \(M_i(0)\) and averaging over the patients gives \(\hat\varphi_{\mathrm{DR}}(u)\).
5. For standard errors, run one forward recursion per frequency for each of the two estimators, which gives the derivatives with respect to the estimated transition probabilities; the derivatives with respect to the censoring hazards are obtained from sums over the stays (Supplement S7).
6. For the remaining frequencies, \(\lfloor N/2\rfloor<j<N\), set \(\hat\varphi(u_j)=\overline{\hat\varphi(u_{N-j})}\), and in the same way for \(\hat\varphi_{\mathrm{DR}}\) and the influence functions, and apply the fast Fourier transform.

For \(S\) stays, steps 3 to 5 take \(O(mK^2+S)\) operations per frequency, whatever the number of patient-days. The frequencies do not depend on each other and can be processed in parallel. Our program is written in C++ and called from R. For the observation arm of the colon cancer trial (315 patients, 1,826 days, lattice of 3,750 points) it took about 0.4 seconds on one core, and about 1.1 seconds with the influence functions of all patients at all values. The existing weighted estimators, with the standard error for one threshold, took less than 0.05 seconds. Speed is therefore not an advantage of the path sum, but it is no obstacle to its use.

## 4. Simulation study

### 4.1. Design

We describe the study by its aims, data-generating mechanisms, estimands, methods and performance measures (Morris, White, and Crowther 2019). Details are in Supplement S10.

*Aims.* We asked how much the Markov assumption distorts the estimated distribution, how much of an improvement over the existing estimators comes from the censoring weights and how much from the predicted future, and whether the confidence intervals and the Markov check keep their nominal level.

*Data-generating mechanisms.* Two arms were followed for 260 weeks with states well, ill and dead and utilities 1, 0.5 and 0. Scenarios A and C were Markov. In B and D a frailty of each patient multiplied all worsening transitions, so the past was informative. Censoring was independent of health in A and B and depended on the state in C and D. Scenarios E and F resampled patients of the colon cancer trial with a known five-year outcome, which keeps the dependence between past and future that is present in the trial; follow-up was limited by staggered entry in E and in F by dropout, which was ten times as likely in a week after recurrence as before. Between 29% and 46% of the patients of an arm had an incomplete outcome. Each scenario had 2,000 replicates with 500 and with 200 patients per arm.

*Estimands.* The targets were the proportion of patients with more than \(a\) quality-adjusted years for all 520 thresholds \(a\) between 0 and 5 years, the mean, and the win probability. Their true values are known in every scenario.

*Methods.* We compared eight estimators: the Kaplan–Meier method on the accumulated scale; the Zhao–Tsiatis estimator (Zhao and Tsiatis 1997), the one-step estimator of van der Laan and Hubbard (1999) with the current state as predictor, and the doubly robust path sum, each with common and with state-specific weights; and the Markov path sum. The original Zhao–Tsiatis estimator has common weights; its version with state-specific weights is our extension. Five further variants of the two existing estimators are in Table S4.

*Performance measures.* Bias, root mean squared error, coverage of the 95% confidence intervals and the mean area between the estimated and the true distribution function, with Monte Carlo standard errors.

### 4.2. Results

Table 2 and Figure 3 summarize the results for 500 patients per arm. Tables S1–S3 give the results of all eight estimators for both sample sizes. With state-specific weights the estimated bias of the doubly robust estimator was at most 0.3 percentage points at any threshold of the curve, over all scenarios and both sample sizes. Its Wald intervals for the mean, the win probability and the probabilities above 1, 2.5 and 4 years covered the true value in 93.6–95.8% of replicates.

*Memory.* When the process was Markov (A, C) the Markov path sum had almost no bias and the lowest root mean squared error. When the past was informative it was biased, even when censoring was independent and the bias of its mean was small (B, E; Supplement S10). With 500 patients per arm, it underestimated the proportion of patients who stayed well for all five years by 6.8 and 6.0 points under frailty (B, D). With resampled trial patients (E) it overestimated the proportion above one year by 1.8 points, with a coverage of 74%. The Markov check rejected at the 5% level in 4.9–6.3% of replicates when the process was Markov. Otherwise it rejected in 92.7–98.4% of replicates with 500 patients per arm and in 32.5–70.5% with 200.

*Censoring weights.* When dropout depended on health (C, D, F), common weights were wrong. The largest bias over the curve was then up to 16.8 points for the Zhao–Tsiatis estimator and 5.9 for the one-step estimator, but 2.2 for the doubly robust estimator with the same weights. In scenario C, where the process is Markov, it was at most 0.2 points, as consequence (iv) predicts. State-specific weights removed most of the bias of the existing estimators as well. The largest bias was then 0.7 points for the Zhao–Tsiatis, 0.5 for the one-step and 0.3 for the doubly robust estimator.

*Predicted future.* With state-specific weights the gain in precision was small. At four years the root mean squared error of the doubly robust estimator was 0.6–4.7% lower than that of the Zhao–Tsiatis estimator and 1.5–14.0% lower than that of the one-step estimator (Monte Carlo standard error of these differences at most 0.63 and 1.12 percentage points). The improved Zhao–Tsiatis estimator (Zhao and Tsiatis 1999) uses the outcome accumulated so far as an auxiliary variable. Its version with state-specific weights reduced the difference to 0.3–4.2%, and in 4 of 12 comparisons it was within Monte Carlo error (Table S4). The practical gain therefore comes from two sources: weights that depend on the state, and protection against a wrong censoring model through the expected future.

**Table 2. Simulation results: largest bias over the whole curve, and root mean squared error and coverage at four years, 500 patients per arm**

<!-- TABLE2 -->

| Measure | Scenario | Kaplan–Meier | Zhao–Tsiatis, common weights | Zhao–Tsiatis, weights by state | Markov path sum | Doubly robust path sum, weights by state |
|:----------------|:--------------------------------|:---------------|:---------------|:---------------|:---------------|:---------------|
| Largest bias, points | A. Markov, independent censoring | +2.2 | +0.1 | +0.1 | +0.1 | +0.1 |
|  | B. Frailty, independent censoring | +2.4 | +0.1 | +0.2 | −6.8 | +0.1 |
|  | C. Markov, state-dependent censoring | +9.2 | +7.3 | −0.1 | 0.0 | −0.1 |
|  | D. Frailty, state-dependent censoring | +10.3 | +8.6 | +0.2 | −6.0 | +0.2 |
|  | E. Trial patients, staggered entry | +4.8 | +0.1 | −0.1 | +2.3 | +0.1 |
|  | F. Trial patients, dropout after recurrence | +18.0 | +16.8 | −0.3 | +3.2 | +0.1 |
| RMSE at 4 years, points | A. Markov, independent censoring | 3.5 | 2.9 | 2.8 | 2.4 | 2.7 |
|  | B. Frailty, independent censoring | 3.4 | 2.8 | 2.7 | 2.7 | 2.7 |
|  | C. Markov, state-dependent censoring | 8.5 | 7.1 | 2.9 | 2.4 | 2.8 |
|  | D. Frailty, state-dependent censoring | 8.3 | 7.2 | 2.8 | 3.2 | 2.7 |
|  | E. Trial patients, staggered entry | 5.2 | 2.7 | 2.4 | 2.4 | 2.4 |
|  | F. Trial patients, dropout after recurrence | 17.4 | 15.2 | 2.3 | 2.3 | 2.3 |
| Coverage at 4 years, % | A. Markov, independent censoring | 89.0 | 94.4 | 94.8 | 94.4 | 95.0 |
|  | B. Frailty, independent censoring | 88.8 | 94.3 | 94.6 | 91.8 | 94.7 |
|  | C. Markov, state-dependent censoring | 23.0 | 42.3 | 95.6 | 95.3 | 95.3 |
|  | D. Frailty, state-dependent censoring | 15.2 | 30.6 | 94.2 | 87.4 | 94.2 |
|  | E. Trial patients, staggered entry | 59.1 | 95.1 | 95.2 | 95.0 | 95.4 |
|  | F. Trial patients, dropout after recurrence | 0.0 | 0.1 | 95.8 | 95.6 | 95.5 |

<!-- /TABLE2 -->

*Largest bias: bias of the estimated \(\Pr(A>a)\) with the largest absolute value among the 520 thresholds between 0 and 5 years, in percentage points (Monte Carlo standard error at most 0.07). RMSE and coverage: root mean squared error of the estimated \(\Pr(A>4\text{ years})\) in percentage points, and percent of its 95% confidence intervals that contain the true value. Kaplan–Meier: applied to accumulated time. Zhao–Tsiatis: censoring distribution estimated separately for each threshold. Weights: one censoring distribution for all patients (common) or one censoring hazard per health state (by state). Wald intervals with influence-function standard errors; 2,000 replicates per scenario.*

![](results/Figure3.png)

**Figure 3. Simulation results, 500 patients per arm.** Left: bias of the estimated probability of more than four quality-adjusted years. Right: mean area between the estimated and the true distribution function. Open circles: common censoring weights; filled circles: state-specific weights; diamonds: methods without weights.

## 5. Examples

All data sets are public and de-identified, and no patient was contacted for this study.

### 5.1. Days on a ventilator in COVID-19

Hazard et al. (2020) published the courses of 53 patients who were hospitalized with severe COVID-19 and received remdesivir, reconstructed from a figure in the original report (Grein et al. 2020). For each patient the days with and without invasive ventilation are known until discharge, death or the end of follow-up (Figure 4A). The outcome \(A\) is the number of days on a ventilator within 28 days. Seventeen patients, all of whom had been ventilated before, were censored; the 18 patients who were never ventilated were all followed until discharge or death.

The mean was 9.9 ventilator days (95% CI 7.3–12.5). The Markov path sum gives 9.85 days, the value that Hazard et al. obtained from state occupation probabilities. The distribution shows what the mean hides (Figure 4B, Table S5). One third of the patients (34%) needed no ventilator, another third (33%) needed it for more than 14 days, and 11% (1–21) for all 28 days. The Kaplan–Meier method applied to the accumulated days gives higher values for the last two proportions, 44% and 19%.

Even these few patients suggest memory. Four of the five periods of ventilation that began during follow-up occurred in 178 patient-days of patients who had been weaned before, and one in 261 patient-days of patients who had never been ventilated. The Markov path sum uses the same probabilities for both groups and puts the proportion never ventilated at 30.0%. The doubly robust estimate, 34.1%, agrees with the count of 18 of 53 patients (34.0%), which is exact because all censored patients had already been ventilated. With 53 patients the difference between the two curves is compatible with chance (Markov check: <!-- MKC -->largest gap 4.3 points, P = 0.25<!-- /MKC -->).

Independent patients multiply, so the path sum of the total for the next 20 similar patients is \(\varphi(u)^{20}\) (Figure 4C). The expected total is 197 ventilator days, and 268 days (95% CI 209–323) are enough in 95% of such groups. This calculation assumes that the patients are independent of each other and resemble those studied, who were treated early in 2020. The outcome describes the use of ventilators and not benefit, because death also ends ventilation. In simulated samples of 53 patients the confidence intervals covered the true value in 94–95% of samples for most quantities, but in only 90% for the proportion ventilated on all 28 days (Supplement S10).

![](results/Figure4.png)

**Figure 4. Days on a ventilator within 28 days, 53 patients with severe COVID-19.** A: the 53 histories. B: proportion of patients with more than \(a\) ventilator days, with pointwise 95% confidence intervals for the doubly robust estimator (limits cut off at 0 and 1). The doubly robust curve is not sorted, so small rises can occur. The last step is the proportion ventilated on all 28 days; the fall to 0 at day 28 is not drawn. C: distribution of the total for the next 20 patients (doubly robust, sorted), from the 20th power of the path sum; solid line, mean; dashed line, 95th percentile.

### 5.2. Adjuvant treatment of colon cancer

This trial compared observation, levamisole, and levamisole plus fluorouracil (5-FU) after resection of colon cancer (Moertel et al. 1990). The public data contain the 929 eligible patients with stage C disease (Table S6). Disease-free time has the weight 1 and time after recurrence the weight 0.5, up to five years. The weight 0.5 is an assumption, because quality of life was not measured; the same value was used in early examples of quality-adjusted survival (Glasziou, Simes, and Gelber 1990; Zhao and Tsiatis 1999). Only 14 patients were censored, so this trial shows the method where the answer is nearly known.

Figure 5 repeats the construction of Figure 1 with real patients. Each history becomes an arrow, the arrows of an arm are averaged, and the average traces a curve as the frequency \(u\) increases (Figure 5C, lowest frequencies). The path sums at all frequencies of the lattice determine the two distributions, which the Fourier inversion returns (Figure 5D).

Levamisole plus 5-FU increased the mean from 3.30 to 3.77 quality-adjusted years, a difference of 0.47 (95% CI 0.20–0.74; Table 3). The distribution shows where this gain arises. The proportion of patients who stayed disease-free for all five years was 59.2% with the combination and 42.4% under observation, a difference of 16.7 points (9.0–24.5). Among patients who did not reach this maximum the mean was similar (1.98 and 2.05 years), so the gain came from the larger proportion with the best outcome.

If one patient is drawn from each arm (Figure 6B), the patient treated with the combination had the better outcome in 45.5% of pairs, the same outcome in 25.1%, nearly always because both stayed disease-free for five years, and the worse outcome in 29.4%. Counting ties as one half gives a win probability of 58.1% (53.9–62.2). With weights from 0 to 1 for time after recurrence it stayed between 55.3% and 59.0% (Table S8). Levamisole alone had no detectable effect (Table S7).

Figure 6A shows the same comparison as a sum of arrows, one for each clinical pathway. Under observation, the pathways "disease-free for five years" and "died after recurrence" have similar probabilities (42% and 44%) but point to 5.0 and 1.6 years, 123 degrees apart, and partly cancel: the lengths of the four arrows add up to 0.91, and the length of their sum is 0.50. Treatment lengthens the first arrow and shortens the second, which turns the sum from 3.5 to 4.2 years. The direction is a circular mean, so its shift (0.69 years in the figure) need not equal the difference in means (0.47 years).

![](results/Figure5.png)

**Figure 5. From histories to a distribution in the colon cancer trial.** A: eight patients of the observation arm and their accumulated outcome \(A\) (quality-adjusted years within five years). B: each history becomes an arrow of length one whose angle is proportional to \(A\); five years correspond to half a turn. The thick arrow is the average of the eight. C: the path sum \(\varphi(u)\) for two arms as the frequency \(u\) increases from 0 to four times the half-turn frequency; points mark the half-turn frequency. D: the distribution recovered from the path sum, with pointwise 95% confidence intervals (doubly robust estimator; limits cut off at 0 and 1). The curves end at the proportion who were disease-free for all five years.

![](results/Figure6.png)

**Figure 6. Treatment comparison in the colon cancer trial.** A: contributions of four clinical pathways to the path sum at the half-turn frequency (Markov path sum). The length of an arrow is the probability of the pathway times the agreement within it, and the direction is its typical outcome. The dashed arrow is the sum. Patients whose recurrence and death were recorded on the same day are counted in the fourth pathway. B: distribution of the difference in quality-adjusted years between one random patient of each arm (doubly robust estimates).

**Table 3. Quality-adjusted years within five years, colon cancer trial**

<!-- TABLE3 -->

| Quantity | Observation | Levamisole + 5-FU | Levamisole + 5-FU versus observation |
|:----------------------------|:----------------------|:----------------------|:--------------------------|
| Mean, years | 3.30 (3.11–3.49) | 3.77 (3.58–3.96) | 0.47 (0.20–0.74) |
| More than 1 year, % | 85.1 (81.1–89.0) | 89.8 (86.4–93.2) | 4.7 (−0.5 to 9.9) |
| More than 3 years, % | 56.1 (50.6–61.6) | 69.4 (64.2–74.6) | 13.3 (5.7–20.8) |
| All 5 years, % | 42.4 (37.0–47.9) | 59.2 (53.6–64.7) | 16.7 (9.0–24.5) |
| Treated patient has more, % |  |  | 45.5 (40.6–50.4) |
| Same outcome, % |  |  | 25.1 (21.1–29.1) |
| Treated patient has less, % |  |  | 29.4 (25.0–33.8) |
| Win probability, % |  |  | 58.1 (53.9–62.2) |

<!-- /TABLE3 -->

*Doubly robust estimates with state-specific censoring weights (95% confidence interval); Wald intervals with influence-function standard errors. Last column, first four rows: difference between the arms in years or percentage points. Last four rows: one random patient from each arm; ties count as one half in the win probability. Table S7 gives all three arms and the estimates by the Markov path sum.*

### 5.3. Prednisone in cirrhosis

*Data and outcome.* This trial randomized 488 patients with cirrhosis to placebo or prednisone (Andersen et al. 1993; Schlichting et al. 1983). The prothrombin index, a measure of liver function, was determined at visits planned 3, 6 and 12 months after randomization and then yearly, and classified as normal or low (Andersen, Hansen, and Keiding 1991). The state between two visits is not known. The data distributed with the R package mstate (de Wreede, Fiocco, and Putter 2011) carry the last value forward until the next visit, a common approximation that Andersen, Hansen, and Keiding (1991) called theoretically incorrect. We use these recorded histories: a patient is normal while the last value was normal and low while it was low, until death. The outcome \(A\) is the recorded normal time within five years, which need not equal the time during which prothrombin was truly normal. Follow-up ended early for 38 of 237 patients on placebo and 59 of 251 on prednisone.

*Two estimates.* In this example memory matters. The two path sums gave almost the same mean, as consequence (ii) of Theorem 1 implies for common weights, but different distributions (Table 4, Figure 7A). Under placebo the Markov path sum put the proportion of patients who were alive at five years with a normal value at every visit at 7.6% (95% CI 4.8–10.5), and the doubly robust path sum at 14.9% (10.2–19.7). If censoring is independent of health, two proportions can also be estimated without the Markov assumption, because each concerns the first change of the recorded state: normal at every visit (Kaplan–Meier method) and normal at one visit or more (Aalen–Johansen method with death as competing event). Under placebo they were 14.8% and 77.2%. The doubly robust path sum gave 14.9% and 77.0%, the Markov path sum 7.6% and 81.3% (Table 5). All these estimates use the same recorded histories. The agreement therefore supports the doubly robust estimates of these two proportions, but it validates neither the rest of the distribution nor the course of prothrombin between the visits.

*Where the past enters.* Theorem 1 separates the difference by type of transition (Table 5, Figure 7B). Of the 7.3 points for a normal value at every visit, 6.2 (3.8–8.8) came from the change from normal to low. Of the −4.3 points for one normal value or more, −3.4 (−5.8 to −0.9) came from the change from low to normal. The parts of the deaths were small, with intervals that included 0. The transitions confirm this. Among placebo patients in the normal state on the same day of follow-up, those who had returned from a low value had, on average over follow-up, 2.38 times the hazard of a new low value (95% CI 1.62–3.48) compared with those whose values had been normal since entry. A Markov model gives both groups the same hazard. Under prednisone the hazard ratio was 1.45 (0.96–2.18), and the evidence for memory was weaker: the interval for the 3.9 points in Table 5 excluded 0, but the Markov check over all thresholds gave P = 0.29 (placebo: P < 0.001).

*Dividing the states.* The parts in Table 5 suggest how a Markov model can be improved by more states. We divided the normal and the low state into the time before and after the first change. With these five states the Markov path sum gave 14.8% and 77.2% under placebo, exactly the values without the Markov assumption, because both proportions concern the first change only. Over all thresholds, the largest difference between the two path sums (common weights) fell from 7.4 to 3.6 points, and the check no longer detected a departure (P = 0.09), which does not establish that the model with five states is Markov. The doubly robust path sum corrected the two proportions without such a division, and its difference from the Markov path sum is a check of any given division.

*Between the visits.* Low values between two visits were not recorded. Apart from errors of measurement, the proportion of patients whose prothrombin was truly normal for five years is therefore at most the proportion with a normal value at every visit. A Markov model for states that are seen only at visits (Andersen, Hansen, and Keiding 1991) gave the same mean under placebo (2.08 years), but only 3.0% (1.7–4.4) with a truly normal value throughout; this model has no memory and may underestimate that proportion (Supplement S7). We also placed the recorded changes at other points between two visits (Table S11). In the four sets of histories constructed in this way, the doubly robust estimate of the proportion normal for all five years was 13.6–14.7% under placebo, close to the 14.9% in the recorded histories, and the Markov check gave P < 0.001 each time, but the mean ranged from 1.72 to 2.40 years. Consecutive visits need no assumption about the state between them and show the same memory: a low value after a normal one was more frequent if there had been an earlier low value (odds ratio under placebo 3.95, 2.40–6.51; Table S12). This memory is a property of the recorded values. Lasting differences between patients, short-term fluctuation of the index, measurement error and visits whose timing depends on health can all produce it.

*Treatment.* The mean recorded normal time was 0.37 years longer with prednisone (0.02–0.73) and the win probability 55.1% (49.8–60.4). By the Markov path sum prednisone would raise the proportion with a normal value at every visit by 4.2 points (−0.2 to 8.7), by the doubly robust path sum by 0.9 points (−6.1 to 7.8). The other placements of the changes gave differences in means of 0.32–0.42 years, one of them with a confidence interval that included 0 (Table S11).

![](results/Figure7.png)

**Figure 7. Cirrhosis trial.** A: proportion of patients whose recorded normal time exceeds \(a\) years, by estimator, with pointwise 95% confidence intervals (state-specific weights; values cut off at 0 and 1). Labels give the proportion with a normal value at every visit for five years. B: difference between the doubly robust and the Markov path sum with common weights (thick line, with pointwise 95% confidence intervals and the P value of the Markov check) and its parts by type of transition (Theorem 1).

**Table 4. Years alive and recorded as normal within five years, cirrhosis trial**

<!-- TABLE4 -->

| Quantity | Placebo: Markov path sum | Placebo: doubly robust path sum | Prednisone: Markov path sum | Prednisone: doubly robust path sum | Prednisone versus placebo: Markov path sum | Prednisone versus placebo: doubly robust path sum |
|:------------------------|:--------------------|:--------------------|:--------------------|:--------------------|:--------------------|:--------------------|
| Mean, years | 2.09 (1.84–2.34) | 2.08 (1.84–2.33) | 2.44 (2.19–2.70) | 2.45 (2.20–2.71) | 0.35 (−0.003 to 0.71) | 0.37 (0.02–0.73) |
| More than 1 year, % | 61.6 (55.9–67.4) | 62.6 (56.2–69.1) | 65.6 (59.9–71.2) | 65.0 (58.8–71.2) | 3.9 (−4.2 to 12.0) | 2.3 (−6.6 to 11.3) |
| More than 3 years, % | 34.3 (28.3–40.4) | 33.3 (26.9–39.7) | 44.6 (38.4–50.9) | 46.1 (39.3–52.9) | 10.3 (1.6–19.0) | 12.8 (3.5–22.2) |
| All 5 years, % | 7.6 (4.8–10.5) | 14.9 (10.2–19.7) | 11.9 (8.5–15.3) | 15.8 (10.8–20.8) | 4.2 (−0.2 to 8.7) | 0.9 (−6.1 to 7.8) |
| Win probability, % |  |  |  |  | 55.2 (49.7–60.6) | 55.1 (49.8–60.4) |

<!-- /TABLE4 -->

*Recorded as normal: the last prothrombin value measured at a visit was normal. Estimate (95% confidence interval); state-specific censoring weights for the doubly robust path sum; Wald intervals with influence-function standard errors. Prednisone versus placebo: difference between the arms in years or percentage points; ties count as one half in the win probability. Further quantities are in Table S9.*

**Table 5. Where the past enters: difference between the two path sums by type of transition, cirrhosis trial**

<!-- TABLE5 -->

| Quantity | Placebo: normal at every visit for 5 years | Placebo: normal at one visit or more | Prednisone: normal at every visit for 5 years | Prednisone: normal at one visit or more |
|:----------------------------------|:----------------------|:----------------------|:----------------------|:----------------------|
| Markov path sum, % | 7.6 (4.8–10.5) | 81.3 (76.8–85.7) | 11.9 (8.5–15.3) | 82.1 (77.8–86.3) |
| Doubly robust path sum, % | 14.9 (10.2–19.7) | 77.0 (71.5–82.5) | 15.8 (10.8–20.8) | 81.5 (76.6–86.5) |
| Without the Markov assumption, % | 14.8 (10.0–19.5) | 77.2 (71.8–82.7) | 15.9 (10.9–20.9) | 81.7 (76.8–86.6) |
| Doubly robust minus Markov, points | 7.3 (4.2–10.2) | −4.3 (−6.8 to −1.6) | 3.9 (0.5–7.4) | −0.5 (−3.0 to 1.7) |
| Part from normal to low | 6.2 (3.8–8.8) | 0 | 3.7 (0.5–6.7) | 0 |
| Part from normal to dead | 1.1 (−0.5 to 2.6) | 0 | 0.2 (−1.3 to 1.8) | 0 |
| Part from low to normal | 0 | −3.4 (−5.8 to −0.9) | 0 | −1.5 (−3.4 to 0.4) |
| Part from low to dead | 0 | −0.9 (−2.5 to 0.8) | 0 | 0.9 (−0.7 to 2.6) |

<!-- /TABLE5 -->

*Percent of patients or percentage points (95% confidence interval). The two path sums: as in Table 4. Without the Markov assumption: Kaplan–Meier estimate for a normal value at every visit for five years, Aalen–Johansen estimate for a normal value at one visit or more. Normal at one visit or more: recorded normal time above 0; a first normal value on the day of death adds no time and is not counted (one patient on prednisone). Difference and its parts (Theorem 1): percentile intervals from 1,000 bootstrap samples of patients; 0: this transition cannot contribute.*

## 6. Discussion

A path integral with complex weights gives the distribution of an accumulated health outcome from censored patient histories. Its parts are known: the phase-weighted product is the Feynman–Kac formula on a daily grid, augmented weighting is standard for censored data, and correcting a working model by the average of an estimated influence function is general theory. The main new result, Theorem 1, shows what this correction is for an accumulated outcome and a Markov working model. In every data set it consists of covariances between the weighted phase of the past and the next transition, and it separates by type of transition. The complex weight leads there directly, because the outcome accumulated so far is one rotation and the prediction for a censored patient is one multiplication. The same property gives the distribution of the total for a group of independent patients and an expression of the win probability by the lengths and angles of arrows.

The simulations and the cirrhosis trial show that a multi-state method can be reliable for the mean of an accumulated outcome and unreliable for its distribution. In the recorded histories of the placebo arm the two path sums agreed on the mean, but the Markov path sum gave half the doubly robust estimate of the proportion with the best outcome. Compared with the published weighted estimators, most of the improvement came from weights that depend on the health state, a change that the existing estimators can adopt as well. The predicted future added a small gain in precision, protection against wrong weights, and the comparison with the Markov model. We suggest reporting the distribution together with the mean, using the doubly robust path sum with state-specific weights, and showing its difference from the Markov path sum by type of transition as a diagnostic.

The weighted estimators differ in how they treat the future: they leave it out (Zhao and Tsiatis 1997), replace it by a summary of the data (Zhao and Tsiatis 1999), or estimate it by regression (van der Laan and Hubbard 1999). Computing it from the transition probabilities keeps the estimator consistent when the process is Markov and the censoring model is wrong, and gives its difference from the multi-state estimator an explicit form. Closest to our estimator is that of Mao (2026b), proposed in a recent preprint for prediction regions of new patients. For a fixed region it is doubly robust and, under conditions on both working models, efficient. With a half-line as the region it estimates one point of the distribution of \(A\). The preprint does not relate it to the estimate of the Markov model itself, which is the subject of Theorem 1. Estimators for illness–death models derive the distribution of \(A\) from sojourn times (Pradhan, Dewanji, and Goswami 2013; Pradhan, Dewanji, and Sengupta 2010); the path sum needs no separate derivation for each model and also covers states that are entered repeatedly. Landmark estimators (Putter and Spitoni 2018; Soutinho, Meira-Machado, and Oliveira 2022) relax the Markov assumption for transition probabilities by selecting patients on their past state, but they do not address accumulated outcomes.

Several limitations apply. The expected future comes from a Markov model, and precision is lost when this model is far from the truth. The weights assume that dropout depends only on the current state and on time since entry; dropout that depends on the accumulated outcome or on unmeasured factors would need richer weights or a sensitivity analysis. State-specific weights are unstable if few patients remain in a state, and every method fails for transitions that are never observed. The method does not adjust for baseline covariates. The win probability compares two different patients and does not give the probability that a given patient benefits. Whether the length and the direction of an arrow help readers of trial reports has not been studied; the probabilities in the tables do not depend on them. The COVID-19 data were read from a published figure, and both trials are old, so the examples are illustrations. We worked on a daily or weekly grid and took the recorded histories as the course of the patients. In the cirrhosis trial the results therefore describe the recorded values and not the course of prothrombin between the visits.

The construction extends in several directions. Rewards that vary at random within a state can enter through their characteristic function in place of \(e^{iur_x}\) if, given the sequence of states, the rewards of different days are independent and each depends only on the state of its day. Two outcomes, such as quality-adjusted time and cost, can be handled together with the weight \(e^{i(u_1A_1+u_2A_2)}\). In each case the outcome accumulated so far remains one rotation, and this keeps the prediction for a censored patient, the role of the past and the total for a group of patients simple to write down and to compute.

## Acknowledgments

Generative AI tools were used in this work. The author used Claude Code (Claude Opus 5.6, Anthropic) for literature search, development of the mathematical statements and proofs, programming, data analysis, preparation of figures and tables, and drafting and editing of the text, and Codex (Codex CLI 0.177.3, GPT-6.3-Astra, OpenAI) for critical review of the manuscript and the code. **[Reason for use: to be completed by the author.]** The author has reviewed and edited the output and takes full responsibility for the content of this publication.

## Disclosure statement

The author reports there are no competing interests to declare. The author is affiliated with Zarathu Co., Ltd., which provides statistical consulting services. The methodology presented in this manuscript is not associated with any commercial product or service offered by the company.

## Funding

The author reports there is no funding associated with the work featured in this article.

## Data availability statement

The code, the results of the simulation study and the COVID-19 data file are openly available at https://github.com/jinseob2kim/pathintegral-health. The COVID-19 data are Additional file 7 of Hazard et al. (2020) (Creative Commons Attribution 4.0 International License). The trial data are distributed with the R packages survival (`colon`), mstate (`prothr`) and JM (`prothro`, the values at the visits of the cirrhosis trial) (Rizopoulos 2010).

## Supplementary material

The online supplement contains the proofs (S1–S6, S8 and S9), the standard errors and details of the examples (S7), numerical checks and simulation details (S10), and Tables S1–S12.

## References

Aalen, O. O., and S. Johansen. 1978. An empirical transition matrix for non-homogeneous Markov chains based on censored observations. *Scandinavian Journal of Statistics* 5 (3):141–50.

Almanassra, M., J. Wang, and S. Jeyaratnam. 2005. Monotonic estimators for the survival function of quality adjusted lifetime. *Communications in Statistics - Theory and Methods* 34 (5):1217–31. doi:10.1081/STA-200056797.

Andersen, P. K., Ø. Borgan, R. D. Gill, and N. Keiding. 1993. *Statistical models based on counting processes*. New York: Springer. doi:10.1007/978-1-4612-4348-9.

Andersen, P. K., L. S. Hansen, and N. Keiding. 1991. Assessing the influence of reversible disease indicators on survival. *Statistics in Medicine* 10 (7):1061–67. doi:10.1002/sim.4780100706.

Beckermann, B. 2000. The condition number of real Vandermonde, Krylov and positive definite Hankel matrices. *Numerische Mathematik* 85 (4):553–77. doi:10.1007/PL00005392.

Bladt, M., S. Asmussen, and M. Steffensen. 2020. Matrix representations of life insurance payments. *European Actuarial Journal* 10 (1):29–67. doi:10.1007/s13385-019-00222-0.

Bladt, M., B. Meini, M. F. Neuts, and B. Sericola. 2002. Distributions of reward functions on continuous-time Markov chains. In *Matrix-analytic methods: Theory and applications*, ed. G. Latouche and P. Taylor, 39–62. Singapore: World Scientific. doi:10.1142/9789812777164_0003.

Buyse, M. 2010. Generalized pairwise comparisons of prioritized outcomes in the two-sample problem. *Statistics in Medicine* 29 (30):3245–57. doi:10.1002/sim.3923.

Caswell, H., and V. Zarulli. 2018. Matrix methods in health demography: A new approach to the stochastic analysis of healthy longevity and DALYs. *Population Health Metrics* 16 (1):8. doi:10.1186/s12963-018-0165-5.

Chernozhukov, V., I. Fernández-Val, and A. Galichon. 2009. Improving point and interval estimators of monotone functions by rearrangement. *Biometrika* 96 (3):559–75. doi:10.1093/biomet/asp030.

Cosulich, R., V. di Lego, and V. Zarulli. 2026. Deriving and comparing healthy longevity distributions by gender and health prevalence measures: A statistical moments and maximum entropy approach. *Population Health Metrics* 24 (1):18. doi:10.1186/s12963-026-00470-9.

Datta, S., and G. A. Satten. 2001. Validity of the Aalen–Johansen estimators of stage occupation probabilities and Nelson–Aalen estimators of integrated transition hazards for non-Markov models. *Statistics & Probability Letters* 55 (4):403–11. doi:10.1016/S0167-7152(01)00155-9.

de Wreede, L. C., M. Fiocco, and H. Putter. 2011. mstate: An R package for the analysis of competing risks and multi-state models. *Journal of Statistical Software* 38 (7):1–30. doi:10.18637/jss.v038.i07.

Feynman, R. P. 1948. Space-time approach to non-relativistic quantum mechanics. *Reviews of Modern Physics* 20 (2):367–87. doi:10.1103/RevModPhys.20.367.

Gelber, R. D., R. S. Gelman, and A. Goldhirsch. 1989. A quality-of-life-oriented endpoint for comparing therapies. *Biometrics* 45 (3):781–95. doi:10.2307/2531683.

Gil-Pelaez, J. 1951. Note on the inversion theorem. *Biometrika* 38 (3–4):481–82. doi:10.1093/biomet/38.3-4.481.

Gill, R. D., and S. Johansen. 1990. A survey of product-integration with a view toward application in survival analysis. *The Annals of Statistics* 18 (4):1501–55. doi:10.1214/aos/1176347865.

Glasziou, P. P., R. J. Simes, and R. D. Gelber. 1990. Quality adjusted survival analysis. *Statistics in Medicine* 9 (11):1259–76. doi:10.1002/sim.4780091106.

Glidden, D. V. 2002. Robust inference for event probabilities with non-Markov event data. *Biometrics* 58 (2):361–68. doi:10.1111/j.0006-341X.2002.00361.x.

Granholm, A., B. S. Kaas-Hansen, T. Lange, M. W. Munch, M. O. Harhay, F. G. Zampieri, A. Perner, M. H. Møller, and A. K. G. Jensen. 2023. Use of days alive without life support and similar count outcomes in randomised clinical trials – an overview and comparison of methodological choices and analysis methods. *BMC Medical Research Methodology* 23 (1):139. doi:10.1186/s12874-023-01963-z.

Grein, J., N. Ohmagari, D. Shin, G. Diaz, E. Asperges, A. Castagna, T. Feldt, et al. 2020. Compassionate use of remdesivir for patients with severe Covid-19. *New England Journal of Medicine* 382 (24):2327–36. doi:10.1056/NEJMoa2007016.

Hazard, D., K. Kaier, M. von Cube, M. Grodd, L. Bugiera, J. Lambert, and M. Wolkewitz. 2020. Joint analysis of duration of ventilation, length of intensive care, and mortality of COVID-19 patients: A multistate approach. *BMC Medical Research Methodology* 20 (1):206. doi:10.1186/s12874-020-01082-z.

Hesselager, O., and R. Norberg. 1996. On probability distributions of present values in life insurance. *Insurance: Mathematics and Economics* 18 (1):35–42. doi:10.1016/0167-6687(95)00026-7.

Huang, Y., and T. A. Louis. 1999. Expressing estimators of expected quality adjusted survival as functions of Nelson–Aalen estimators. *Lifetime Data Analysis* 5 (3):199–212. doi:10.1023/A:1009657629713.

Kac, M. 1949. On distributions of certain Wiener functionals. *Transactions of the American Mathematical Society* 65 (1):1–13. doi:10.1090/S0002-9947-1949-0027960-X.

Kaplan, E. L., and P. Meier. 1958. Nonparametric estimation from incomplete observations. *Journal of the American Statistical Association* 53 (282):457–81. doi:10.1080/01621459.1958.10501452.

Levitov, L. S., H. Lee, and G. B. Lesovik. 1996. Electron counting statistics and coherent states of electric current. *Journal of Mathematical Physics* 37 (10):4845–66. doi:10.1063/1.531672.

Lin, D. Y., L. J. Wei, and Z. Ying. 1993. Checking the Cox model with cumulative sums of martingale-based residuals. *Biometrika* 80 (3):557–72. doi:10.1093/biomet/80.3.557.

Mao, L. 2026a. Aalen–Johansen as an augmented IPCW estimator. arXiv preprint arXiv:2611.32026.

Mao, L. 2026b. Conformal prediction for censored life history data. arXiv preprint arXiv:2611.15724.

Moertel, C. G., T. R. Fleming, J. S. Macdonald, D. G. Haller, J. A. Laurie, P. J. Goodman, J. S. Ungerleider, et al. 1990. Levamisole and fluorouracil for adjuvant therapy of resected colon carcinoma. *New England Journal of Medicine* 322 (6):352–58. doi:10.1056/NEJM199002083220602.

Morris, T. P., I. R. White, and M. J. Crowther. 2019. Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38 (11):2074–102. doi:10.1002/sim.8086.

Nieto Ranero, A. M. 2026a. Life insurance as a random variable: Path enumeration and the probability distribution of the NPV. SSRN preprint. doi:10.2139/ssrn.7149378.

Nieto Ranero, A. M. 2026b. A path-enumeration analysis of two-life orphanhood insurance for dependants with Down syndrome. *European Actuarial Journal*. Advance online publication. doi:10.1007/s13385-026-00475-6.

Nieto Ranero, A. M. 2026c. The solution of the Hesselager–Norberg equation as a path integral. SSRN preprint. doi:10.2139/ssrn.7226178.

Pocock, S. J., C. A. Ariti, T. J. Collier, and D. Wang. 2012. The win ratio: A new approach to the analysis of composite endpoints in clinical trials based on clinical priorities. *European Heart Journal* 33 (2):176–82. doi:10.1093/eurheartj/ehr352.

Pradhan, B., A. Dewanji, and A. Goswami. 2013. Nonparametric estimation of quality adjusted lifetime distribution in a simple illness-death model. *Statistics* 47 (5):1030–46. doi:10.1080/02331888.2012.672421.

Pradhan, B., A. Dewanji, and D. Sengupta. 2010. Parametric estimation of quality adjusted lifetime (QAL) distribution in simple illness-death model. *Communications in Statistics - Theory and Methods* 39 (1):77–93. doi:10.1080/03610920802687777.

Putter, H., and C. Spitoni. 2018. Non-parametric estimation of transition probabilities in non-Markov multi-state models: The landmark Aalen–Johansen estimator. *Statistical Methods in Medical Research* 27 (7):2081–92. doi:10.1177/0962280216674497.

Rizopoulos, D. 2010. JM: An R package for the joint modelling of longitudinal and time-to-event data. *Journal of Statistical Software* 35 (9):1–33. doi:10.18637/jss.v035.i09.

Robins, J. M., and A. Rotnitzky. 1992. Recovery of information and adjustment for dependent censoring using surrogate markers. In *AIDS epidemiology: Methodological issues*, ed. N. P. Jewell, K. Dietz, and V. T. Farewell, 297–331. Boston, MA: Birkhäuser. doi:10.1007/978-1-4757-1229-2_14.

Rytgaard, H. C., T. A. Gerds, and M. J. van der Laan. 2022. Continuous-time targeted minimum loss-based estimation of intervention-specific mean outcomes. *The Annals of Statistics* 50 (5):2469–91. doi:10.1214/21-AOS2114.

Schlichting, P., E. Christensen, P. K. Andersen, L. Fauerholdt, E. Juhl, H. Poulsen, and N. Tygstrup. 1983. Prognostic factors in cirrhosis identified by Cox’s regression model. *Hepatology* 3 (6):889–95. doi:10.1002/hep.1840030601.

Silvestrov, D. S., R. Manca, and E. D. Silvestrova. 2014. Computational algorithms for moments of accumulated Markov and semi-Markov rewards. *Communications in Statistics - Theory and Methods* 43 (7):1453–69. doi:10.1080/03610926.2013.800882.

Soutinho, G., L. Meira-Machado, and P. Oliveira. 2022. A comparison of presmoothing methods in the estimation of transition probabilities. *Communications in Statistics - Simulation and Computation* 51 (9):5202–21. doi:10.1080/03610918.2020.1762895.

Titman, A. C., and H. Putter. 2022. General tests of the Markov property in multi-state models. *Biostatistics* 23 (2):380–96. doi:10.1093/biostatistics/kxaa030.

Tuljapurkar, S., W. Zuo, T. Coulson, C. Horvitz, and J.-M. Gaillard. 2020. Skewed distributions of lifetime reproductive success: Beyond mean and variance. *Ecology Letters* 23 (4):748–56. doi:10.1111/ele.13467.

van der Laan, M. J., and A. Hubbard. 1999. Locally efficient estimation of the quality-adjusted lifetime distribution with right-censored data and covariates. *Biometrics* 55 (2):530–36. doi:10.1111/j.0006-341X.1999.00530.x.

Zhao, H., and A. A. Tsiatis. 1997. A consistent estimator for the distribution of quality adjusted survival time. *Biometrika* 84 (2):339–48. doi:10.1093/biomet/84.2.339.

Zhao, H., and A. A. Tsiatis. 1999. Efficient estimation of the distribution of quality-adjusted survival time. *Biometrics* 55 (4):1101–7. doi:10.1111/j.0006-341X.1999.01101.x.
