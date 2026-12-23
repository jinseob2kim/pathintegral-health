# Path integrals with complex weights over patient histories: estimating the distribution of accumulated health under censoring

**Jinseob Kim**

Zarathu Co., Ltd., Seoul 05854, Republic of Korea

Correspondence: jinseob2kim@gmail.com

*Working manuscript, version 3, 23 December 2026. Not submitted or peer reviewed.*

## Abstract

Studies often summarize a disease course by one accumulated outcome \(A\), such as quality-adjusted survival or days on a ventilator. Usually its mean is reported; its distribution is hard to estimate under censoring. We treat each patient history as a path in Feynman's sense with the complex weight \(e^{iuA}\), an arrow of length one whose angle is proportional to \(A\). The sum over all histories, a path integral, is the characteristic function of \(A\); on a known finite lattice a Fourier transform returns the distribution. The outcome accumulated so far is one rotation. For a censored patient, this rotation times a Markov path sum over the possible futures predicts the complete arrow. The resulting doubly robust estimator differs from the Markov estimate exactly by covariances between the weighted phase of the past and the next transition, showing through which transitions the past matters. Independent patients multiply, giving the distribution of a group total. In simulations the doubly robust estimator with state-specific weights had an estimated bias of at most 0.3 percentage points at any threshold and a precision close to that of existing estimators with the same weights. Examples are eight patients, a COVID-19 cohort and two randomized trials.

**Keywords:** path integral; complex weights; characteristic function; multi-state model; quality-adjusted survival; censoring; doubly robust estimation; win probability

## 1. Introduction

Many studies record a course and not a single event. Patients relapse, recover, are ventilated and weaned, and die. The course is often reduced to one accumulated quantity \(A\): quality-adjusted survival [1,2], days alive without life support [3], or time with a normal laboratory value. Reports usually give the mean of \(A\). The mean can hide what matters to a patient. In the observation arm of the colon cancer trial analyzed below, mean quality-adjusted survival within five years was 3.30 years, but only 7% of patients had an outcome within six months of that value. Most patients either stayed disease-free for the whole period (42%) or had less than two quality-adjusted years (31%).

The distribution of \(A\) is difficult to estimate because follow-up is censored. The Kaplan–Meier method applied to the accumulated scale can be biased, because patients in poor health accumulate slowly and tend to be censored at smaller values of \(A\) [1,2]. Weighted estimators remove this bias if the model for censoring is correct [4–6]. Multi-state models describe the whole course. The Aalen–Johansen estimator [7] gives the probability of each state at each time and hence the mean of an outcome that accumulates with the time spent in the states, but these probabilities do not determine its distribution. When the transition probabilities are known, the distribution of an accumulated quantity can be computed or approximated, as has been done in demography [8–10], life insurance [11–13] and applied probability [14].

This paper starts from a different picture. Feynman computed the amplitude for a particle to move between two points by giving every possible path a complex number of length one, with an angle equal to the action accumulated along the path, and adding these numbers over all paths [15]. Kac showed that the same construction with real weights describes accumulated functionals of random motion [16]. We apply the idea to patients. A path is a health history, the accumulated quantity is \(A\), and the weight is \(e^{iuA}\). The probability of a history remains an ordinary probability, and we make no claim that patients or diseases follow quantum mechanics.

The complex weight changes how the problem looks. Because the weights multiply, four statements take a simple form:

1. *The accumulated past is one rotation.* However the outcome so far came about, it enters as multiplication by a single complex number.
2. *The prediction for a censored patient is the observed past times the expected future.* The most precise weighted estimator needs the distribution of the outcome given the observed history, which is very difficult to estimate nonparametrically [5]. Under a Markov working model, the path sum from the current state supplies the expected future for all thresholds at once.
3. *Memory is a covariance.* The doubly robust estimate built from these predictions differs from the estimate of the Markov model by covariances between the weighted phase of the past and the next transition. This holds exactly in every data set, and separately for each type of transition, so it shows where the past matters. If the censoring weights are correct, the difference estimates the error of the Markov model.
4. *Independent patients multiply.* The total for \(n\) independent patients with the same distribution has the path sum \(\varphi(u)^n\). The win probability of a treatment follows from the lengths of the two path sums and the angles between them.

Augmented weighting for accumulated outcomes is not new. Van der Laan and Hubbard [6] predicted the outcome of a censored patient by regression. In a recent preprint, Mao [17] calibrates prediction regions for accumulated outcomes of multi-state histories; the probability of a region is estimated by a doubly robust estimator, and the prediction for a censored patient can be computed from a Markov model, starting from the current state and the time accumulated so far. The main new result of this paper is the exact relation of statement 3. It writes the correction that augmentation adds to the estimate of a Markov model in a form that shows how much the past changes the answer, for which proportion of patients, and through which transitions.

Path sums have been used for other accumulated quantities. In life insurance, the distribution of the present value of a contract has been computed by listing all policy histories [18,19], and the solution of the corresponding integral equation has been written as a path integral in which a history has weight 1 if its value does not exceed a threshold and 0 otherwise [20]. Path integrals have also been applied to asset–liability management [21] and to cumulative regret in sequential decisions [22], and physicists obtain the distribution of transmitted charge from the same phase factor [23]. In these studies the transition law is known or specified. To our knowledge, a path sum with complex phases has not been used to estimate the distribution of an accumulated health outcome from censored patient data.

Section 2 explains the concept with eight patients and shows why the weights are complex. Section 3 gives the estimators, Section 4 a simulation study and Section 5 three examples with public data. Proofs, numerical checks and detailed results are in the Supplementary Materials.

## 2. The Concept: Patient Histories as Paths

### 2.1. Eight Patients

Gelber et al. [2] used eight patients to show why quality-adjusted time is difficult to analyze (Figure 1A). Treatment causes toxicity for 0 or 12 months, and the disease relapses after 12 or 18 months. The outcome \(A\) is the time without toxicity or relapse. It is 0, 6, 12 or 18 months, each for one quarter of the patients. Half of the patients are followed for 18 months and half for only 9.

Give each history an arrow of length one and turn it by 10 degrees for every month of \(A\). The four possible histories point to 0, 60, 120 and 180 degrees (Figure 1B). Their average is the path sum. It points to 90 degrees, which is 9 months and here also the mean of \(A\). Its length, 0.43, shows how far the patients agree. If all patients had the same outcome, the length would be 1.

Now take a patient who is censored after 9 months without toxicity (patients 6 and 8; Figure 1C). The past is known: 9 months, a rotation by 90 degrees. The future is not known, but the patients with complete follow-up show that relapse comes after 3 or after 9 further months, with equal probability. These futures are rotations by 30 and by 90 degrees, and their average is an arrow of length 0.87 at 60 degrees. The predicted arrow of the censored patient is the product of past and expected future. Angles add and lengths multiply, so it has length 0.87 and points to 150 degrees. Patients 2 and 4, who are censored while toxicity continues, are treated in the same way. The average of the four complete and the four predicted arrows is again the arrow of Figure 1B.

Repeating this for other angles per month and applying a finite Fourier transform returns the distribution, exactly one quarter at each of 0, 6, 12 and 18 months (Figure 1D). The Kaplan–Meier method applied to the accumulated months gives 88%, 70% and 35% for the proportions of patients with more than 0, 6 and 12 months, where the true values are 75%, 50% and 25% [2].

![](results/Figure1.png)

**Figure 1. The concept in eight patients.** A: eight patient histories from the example of Gelber et al. [2]; \(A\) is the time without toxicity or relapse. B: each of the four possible histories is an arrow of length one, turned by 10 degrees per month of \(A\); the average arrow is the path sum. C: for a patient who is censored after 9 months without toxicity, the observed past multiplied by the expected future predicts the complete arrow. D: the distribution recovered from the path sum equals the true distribution; the Kaplan–Meier method applied to accumulated time does not.

### 2.2. The Path Sum

Time runs in days \(d=0,1,\dots,m\), where \(m\) is the horizon. The health state after the transitions of day \(d\) is \(X(d)\in\{1,\dots,K\}\). A day in state \(x\) adds \(r_x\) to the outcome, and a transition from \(x\) to \(y\) adds \(c_{xy}\). With \(c_{xx}=0\), the outcome accumulated over days \(s+1,\dots,t\) is

\[
A(s,t)=\sum_{d=s+1}^{t}\{r_{X(d-1)}+c_{X(d-1)X(d)}\},\qquad A=A(0,m).
\]

Quality-adjusted survival has \(r_x\) equal to the utility of state \(x\). For days on a ventilator, \(r_x\) is 1 in the ventilated state and 0 otherwise. Hospital admissions are counted by \(c_{xy}=1\).

Let \(d\Lambda_{xy}(d)\) be the probability of moving from \(x\) to \(y\) at the end of day \(d\). For a real number \(u\), the frequency, define the phase-weighted transition matrix

\[
P^u_{xy}(d)=e^{iu(r_x+c_{xy})}\,d\Lambda_{xy}(d)\quad(y\ne x),\qquad
P^u_{xx}(d)=e^{iur_x}\Bigl\{1-\sum_{y\ne x}d\Lambda_{xy}(d)\Bigr\}.
\]

**Proposition 1 (path sum).** For a Markov process, the matrix \(Z(u;s,t)=P^u(s+1)P^u(s+2)\cdots P^u(t)\) satisfies

\[
Z_{xy}(u;s,t)=\sum_{\text{histories }x\to y}\Pr(\text{history}\mid X(s)=x)\,e^{iuA(\text{history})},
\qquad Z(u;s,t)=Z(u;s,v)\,Z(u;v,t).
\]

With initial distribution \(\pi_0\), the total \(\varphi(u)=\pi_0Z(u;0,m)\mathbf 1\) is the characteristic function \(E(e^{iuA})\).

At \(u=0\) all phases are 1 and \(Z\) is the ordinary matrix of transition probabilities. If the time step shrinks and the reward of a step is proportional to its length, \(Z\) converges to a product integral [24], which is the Feynman–Kac formula with an imaginary potential (Supplement S2). The matrix product adds all histories in \(O(mK^2)\) operations without listing them. In the cirrhosis trial below there are more than \(10^{550}\) possible daily histories over five years. Table 1 gives the correspondence with physics, including what is not used.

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

### 2.3. Recovering the Distribution and Reading an Arrow

When all \(r_x\) and \(c_{xy}\) are nonnegative multiples of a common unit, \(A\) takes values \(0,1,\dots,N-1\) in that unit for a known \(N\). Evaluating \(\varphi\) at \(u_j=2\pi j/N\) gives the distribution without approximation:

\[
\Pr(A=k)=\frac1N\sum_{j=0}^{N-1}\varphi(u_j)\,e^{-iu_jk}.
\]

For outcomes that are not on a lattice, such as costs, \(\varphi(u)\) is still exact at every \(u\), and the distribution function follows by numerical inversion [25].

A single arrow can also be read directly. Write \(\varphi(u)=|\varphi(u)|e^{i\theta(u)}\). For \(u\neq0\) the direction \(\theta(u)/u\) is a circular mean of the outcomes, defined up to multiples of \(2\pi/u\) when the length is not 0. The length measures agreement: for two independent patients with outcomes \(A\) and \(A'\), \(|\varphi(u)|^2=E\cos\{u(A-A')\}\). We call it the coherence. We use the half-turn frequency \(u=\pi/\tau\), where \(\tau\) is the largest possible outcome, so that an outcome of 0 points to the right and the maximum to the left. A population split evenly between these extremes has coherence 0, and a population in which all patients have the same outcome has coherence 1. If \(g\) indexes clinical pathways, for example "died after recurrence", then \(\varphi(u)\) is the sum of the arrows \(\Pr(g)E(e^{iuA}\mid g)\). Pathways with similar outcomes reinforce each other, and pathways with different outcomes partly cancel (Section 5.2).

### 2.4. Why Complex Weights

The path sum works because the weight of a whole history is the product of the weights of its parts. An indicator does not have this property. If a history has weight 1 when \(A\le a\) and 0 otherwise, the sum over histories is the distribution function itself, which is the path integral of [20], and joining two time intervals requires a convolution over the value reached at the intermediate time. With a phase, the same step is one multiplication. Two consequences of known results show what multiplication requires of the weight. Proofs are in the Supplement.

**Proposition 2 (bounded multiplicative weights are phases).** Let \(w\) be a bounded measurable function on the real line, not identically zero, with \(w(a+b)=w(a)w(b)\). Then \(w(a)=e^{iua}\) for some real \(u\). The only real-valued solution is \(w\equiv1\). If the weights may be real \(p\times p\) matrices with \(w(0)=I\), every bounded measurable solution is, after a change of coordinates, block-diagonal with blocks equal to 1 or to plane rotations through angles \(u_ka\).

A plane rotation is multiplication by a complex phase written in two real coordinates. Real notation is therefore possible, but it describes the same object. On the integers there is one more real solution, \((-1)^a\), which is the phase at \(u=\pi\). A real weight such as \(e^{-sa}\) with \(s>0\) avoids the proposition only by being bounded on one side, for nonnegative outcomes. The next result shows the cost.

**Proposition 3 (conditioning).** Let \(A\) take the values \(0,\dots,N-1\).

(a) With the weights \(e^{iu_jA}\), \(u_j=2\pi j/N\), the map from the probabilities to the weighted sums is \(\sqrt N\) times a unitary matrix. Its condition number is 1 for every \(N\).

(b) With real scalar weights \(x_j^A\) at any \(M\ge N\) real nodes, and after any rescaling of the \(M\) equations, the condition number is at least \(\gamma^{(N-1)/2}/(4\sqrt N)\), where \(\gamma=e^{4G/\pi}\approx3.21\) and \(G\) is Catalan's constant.

Part (b) follows from Beckermann's bound for positive definite Hankel matrices [26]. For 61 possible values the bound is \(5\times10^{13}\). In double-precision arithmetic the largest error of a recovered probability exceeded 1 from \(N=26\) with positive real weights and at \(N=61\) with real weights of both signs, whereas it was at most \(3\times10^{-16}\) with phases (Figure 2). The outcome in the colon cancer trial lies on a lattice of 3,653 values. The difficulty is known in practice. Bladt et al. [13] derived the moment generating function of accumulated insurance payments, described the inversion of the transform as "numerically challenging and somewhat tedious" because it takes very large and very small values, and used an expansion in moments instead. On the imaginary axis the same transform is the path sum used here. It never exceeds 1 in size, and for outcomes on a known finite lattice its inversion is exact.

Two limits of this result should be clear. First, it concerns the amplification of rounding error when weighted sums are inverted. In exact arithmetic every invertible set of weights would return the same estimated distribution, so complex weights do not reduce sampling error. Second, complex numbers are not needed to compute the estimates. The probabilities of all pairs (state, accumulated value) can be propagated with real numbers in similar time and give the same estimates, and the identity of Theorem 1 below also has a real form (Supplement S6). What the phase adds is algebraic: the accumulated past enters as one factor. This makes the derivations of the next section short and gives them a direct reading.

![](results/Figure2.png)

**Figure 2. Complex and real weights.** A: condition number of the map from probabilities to weighted sums, by the number of possible values of \(A\), for complex phases and for real weights at Chebyshev nodes; the dashed line is the lower bound of Proposition 3 for real scalar weights. B: largest error of a probability recovered in double-precision arithmetic, using the observation arm of the colon cancer trial on grids of increasing size.

## 3. Estimation from Censored Data

### 3.1. The Markov Path Sum

We observe \(n\) independent patients. Patient \(i\) is followed until censoring, an absorbing state such as death, or day \(m\). Let \(Y_{ix}(d)=1\) if patient \(i\) is under observation in state \(x\) during day \(d\), and let \(dN_{ixy}(d)=1\) if a transition \(x\to y\) is then observed. The Nelson–Aalen increments are \(d\hat\Lambda_{xy}(d)=\sum_idN_{ixy}(d)/\sum_iY_{ix}(d)\). Inserting them and the observed initial proportions \(\hat\pi_0\) in the formulas of Section 2 gives \(\hat\varphi(u)\) and, by the finite Fourier inversion, the estimated distribution. We call this estimator the *Markov path sum*. At \(u=0\) the matrix product is the Aalen–Johansen estimator. With one transient state, a reward of 1 per day in this state and no other reward, the estimated distribution is the Kaplan–Meier estimate [27].

We call censoring *sequentially independent* if, given the complete history of a patient, the probability of being censored at the end of a day depends only on the health states up to that day. This is coarsening at random [6] with the health states as the only recorded information.

**Proposition 4 (error bound).** Suppose the process is Markov, censoring is sequentially independent, and with probability one some patient is under observation in every non-absorbing state that is still occupied according to the estimate. Then for every real \(u\)

\[
E|\hat\varphi(u)-\varphi(u)|^2\le\frac1n+4\,E\sum_{d=1}^m\sum_x\frac{\hat p_x(d-)^2}{Y_x(d)}\,d\Lambda_{x\cdot}(d),
\]

where \(\hat p_x(d-)\) is the estimated probability of being in state \(x\) during day \(d\), \(Y_x(d)=\sum_iY_{ix}(d)\) and \(d\Lambda_{x\cdot}=\sum_{y\neq x}d\Lambda_{xy}\); terms with \(Y_x(d)=0\) are 0. With complete follow-up the bound is \((1+4\nu)/n\), where \(\nu\) is the expected number of transitions per patient. The same bound holds for \(E\sum_k(\hat p_k-p_k)^2\).

The bound does not depend on \(u\), on the size of the rewards or on the number of possible values. The reason is that every arrow has length one, so no history can dominate the sum.

### 3.2. Observed Past Times Expected Future

The Markov path sum assumes that the next transition depends on the past only through the current state. This matters more here than for state occupation. The Aalen–Johansen estimator of occupation probabilities remains consistent without this assumption under independent censoring [28,29], and so does the mean of \(A\), which depends only on the probabilities of the states and transitions on each day. The distribution of \(A\) depends on how successive periods are associated within a patient, and this can be distorted.

The arrows show how to use the observed past as well. Let \(\hat B_x(u;d)\) be the path sum over days \(d+1,\dots,m\) starting from state \(x\), that is, the expected future. For patient \(i\) on day \(d\) form the product

\[
M_i(d)=\underbrace{e^{iuA_i(0,d)}}_{\text{observed past}}\;\underbrace{\hat B_{X_i(d)}(u;d)}_{\text{expected future}} .
\]

\(M_i(0)\) is the prediction at entry, and \(M_i(m)=e^{iuA_i}\) is the arrow of the complete history. Let \(\hat G_i(d)\) be an estimate of the probability that patient \(i\) is still uncensored on day \(d\) given the observed past. The estimator starts from the prediction and corrects it by the weighted daily changes that were observed:

\[
\hat\varphi_{\mathrm{DR}}(u)=\frac1n\sum_{i=1}^n\Bigl[M_i(0)+\sum_{d=1}^m\frac{\mathbf 1\{i\text{ under observation on day }d\}}{\hat G_i(d)}\{M_i(d)-M_i(d-1)\}\Bigr].
\]

We call it the *doubly robust path sum*. It is an augmented inverse-probability-weighted estimator [30] and is doubly robust: it is consistent if the model for censoring is correct, whether or not the process is Markov, and it is also consistent if the process is Markov, whether or not the model for censoring is correct (consequence (iv) below).

The formula contains the existing estimators. Without the future, \(\hat B\equiv1\), and with nonnegative rewards it has the form of the Zhao–Tsiatis estimator [4], in which each patient enters with the weight of the day on which the accumulated outcome passes the threshold. (The original estimator uses separate weights for each threshold; Supplement S6.) Zhao and Tsiatis also showed that the most precise estimator of this type needs the conditional probability that the outcome exceeds the threshold, given the observed health history, and noted that this quantity "is not known and, in fact, is very difficult to estimate nonparametrically" [5]. Van der Laan and Hubbard estimated it by regression, separately for each threshold and each censoring time, from outcomes that are themselves weighted for censoring [6]. For a given region of outcomes, Mao propagates its indicator backwards in a Markov model and evaluates the result at the current state and the time accumulated so far [17]. The path sum gives the prediction under the same working model for all thresholds at once. It does not solve the nonparametric problem: if the process has memory, the prediction is an approximation, and consistency rests on the weights. If the process is Markov and the weights are correct, the influence function of \(\hat\varphi_{\mathrm{DR}}\) is the efficient influence function of the model that leaves the law of the histories unrestricted [5,6,17,30]. In large samples no regular estimator for that model is then more precise. If only one of the two conditions holds, the estimator is consistent but in general not efficient (Supplement S7).

The weights can use one censoring distribution for all patients (common weights) or a separate censoring hazard in each health state (state-specific weights). State-specific weights are needed when dropout depends on health, and we use them as the default. If dropout depends on other recorded variables that also predict the course, these variables have to enter the model.

### 3.3. Memory as a Covariance

**Theorem 1 (role of the past).** For every data set, every \(u\) and any positive weights \(\hat G_i(d)\),

\[
\hat\varphi_{\mathrm{DR}}(u)-\hat\varphi(u)=\frac1n\sum_{d=1}^m\sum_x\sum_{y\ne x}\hat\kappa_{xy}(u;d)\sum_{i=1}^nY_{ix}(d)\,\frac{e^{iuA_i(0,d-1)}}{\hat G_i(d)}\,\{dN_{ixy}(d)-d\hat\Lambda_{xy}(d)\},
\]

with \(\hat\kappa_{xy}(u;d)=e^{iur_x}\{e^{iuc_{xy}}\hat B_y(u;d)-\hat B_x(u;d)\}\).

The inner sum compares patients who are in the same state on the same day. Divided by the number of these patients, it is the covariance between the weighted phase of the past and the next transition. An association between the accumulated past and the next transition, for example fewer relapses after a long healthy past, can make this covariance differ from zero. The Markov path sum is then corrected. The theorem compares two estimates. Their difference estimates the error of the Markov path sum if the weights are correct. With wrong weights the doubly robust estimate can be biased as well.

In semiparametric theory, adding the average of an estimated influence function to the estimate of a working model is called a one-step correction. The doubly robust path sum is of this kind, with the Markov model as working model. For histories with several types of events the influence function contains a separate term for each type except censoring [31]. Theorem 1 gives the correction the form of a covariance. This is possible because the past enters as one factor and because the estimated transition probabilities are the observed proportions in each risk set (Supplement S6).

*Which transitions carry the memory.* The sums over \(x\) and \(y\) separate the difference into one part for each type of transition, at every threshold of the distribution. A part is close to zero if, among patients in the same state on the same day, this transition is not associated with the weighted phase of the past. With common weights this phase depends only on the accumulated outcome; with state-specific weights it also depends, through the weight, on the states visited before. The parts therefore point to the transitions for which a Markov model fails. The model can then be refined, for example by dividing a state according to the past, and the theorem applied to the refined model shows what remains of the difference (Section 5.3). The other weighted estimators of Section 4 offer no such separation, because they do not describe the future by transitions.

Four consequences follow.

(i) With one transient state and common weights all patients at risk have the same past, and the difference is zero.

(ii) With common weights both estimators give the same mean of \(A\) in every data set. The mean does not use the association between past and future. The distribution does.

(iii) The theorem also holds if the amplitude at the horizon is changed from 1 to the indicator of a state. At \(u=0\) the past then disappears, and with common weights the theorem reduces to the recent result of Mao [32] that the Aalen–Johansen estimator of a state occupation probability equals its augmented weighted version in every sample. For accumulated outcomes the two versions differ, and Theorem 1 gives the difference.

(iv) Suppose that censoring is sequentially independent, that for every possible history the probability of still being under observation stays above a positive constant, and that the weights come from one fitted rule with a positive limit (Supplement S6). Then \(\hat\varphi_{\mathrm{DR}}\) is doubly robust in the sense of Section 3.2.

The condition of positive probability cannot be dropped. If all patients in a state are censored before its later transitions are seen, no estimator recovers these transitions. The program reports this situation. It did not occur in the examples of Section 5.

*A check of the Markov assumption.* Under the conditions of consequence (iv), the difference between the two estimated distributions with common weights tends to zero if the process is Markov, even if the common weights are wrong. We use the largest absolute difference over all thresholds as a test statistic and obtain its P value with Gaussian multipliers [33] applied to the difference of the two influence functions. The statistic is read on a clinical scale, in percentage points of patients above a threshold. If censoring depends on health and the process is not Markov, both estimates can be biased; a large difference then speaks against the Markov assumption but does not show which estimate is closer to the truth (example in Supplement S7). General tests of the Markov property exist [34]; this one looks only at the distribution of \(A\).

### 3.4. Groups of Patients and Two Treatments

Independent patients multiply. The total outcome of \(n\) independent patients with the same distribution has the path sum \(\varphi(u)^n\), and its distribution follows by the same inversion on a longer lattice. This answers planning questions, for example how many ventilator days the next 20 patients will need (Section 5.1).

For two treatments, let \(A_1\) and \(A_0\) be the outcomes of two independent patients, one from each arm. The difference \(A_1-A_0\) has characteristic function \(\varphi_1(u)\overline{\varphi_0(u)}\): lengths multiply and angles subtract. Its whole distribution follows by inversion. The win probability [35,36] is \(\mathrm{WP}=\Pr(A_1>A_0)+\tfrac12\Pr(A_1=A_0)\).

**Proposition 5 (treatment effect as phase difference).** Let \(A_0,A_1\in\{0,\dots,L\}\), \(N'\ge2L+1\) and \(u_j=2\pi j/N'\). Then

\[
\mathrm{WP}-\tfrac12=\frac1{N'}\sum_{j=1}^{N'-1}S_j\,|\varphi_1(u_j)|\,|\varphi_0(u_j)|\,\sin\{\theta_1(u_j)-\theta_0(u_j)\},
\qquad S_j=\frac{\cos(u_j/2)-\cos\{(L+\tfrac12)u_j\}}{2\sin(u_j/2)}.
\]

Terms with \(\varphi_1(u_j)\varphi_0(u_j)=0\) are 0. A treatment that does not turn any arrow has a win probability of one half.

### 3.5. Standard Errors and Use

Probabilities, means and other linear summaries of the estimated distribution have influence functions obtained by the same Fourier inversion, and confidence intervals are Wald intervals. For the doubly robust estimator the influence function includes the estimation of the transition probabilities and of the censoring weights, so its standard errors are valid in large samples if either of the two working models holds (Supplement S7). Intervals for the total of a group are percentile intervals from bootstrap samples of patients.

The doubly robust estimate corrects each threshold separately. Its total mass is 1, but \(\Pr(A>a)\) is not forced to decrease in \(a\), so small negative probabilities can occur. Sorting the estimated proportions in decreasing order and limiting them to the range from 0 to 1 gives a proper distribution whose average distance from the true curve is never larger [37]. We report the unsorted estimates for single thresholds, for which Theorem 1 and the standard errors were derived, and use the sorted distribution for medians and group totals.

An analysis has four steps: define the states, the rewards and the horizon; estimate the daily transition and censoring probabilities in each state; compute the doubly robust distribution and report the proportions of patients above clinically meaningful thresholds together with the mean; and report the difference from the Markov path sum, in total and by type of transition, as a diagnostic of memory. The code was written with the help of a generative AI tool (see Acknowledgments) and was checked against independent calculations (Supplement S10).

## 4. Simulation Study

### 4.1. Design

We simulated two arms followed for 260 weeks with states well, ill and dead and utilities 1, 0.5 and 0. The six scenarios differ in two respects, memory and censoring. Scenarios A and C were Markov. In B and D a frailty of each patient multiplied all worsening transitions, so the past was informative. Censoring was independent of health in A and B and depended on the state in C and D. Scenarios E and F resampled patients of the colon cancer trial with a known five-year outcome, which keeps the dependence between past and future that is present in the trial; follow-up was limited by staggered entry in E and by dropout after recurrence in F. Between 29% and 46% of the patients of an arm had an incomplete outcome. Each scenario had 2,000 replicates with 500 and with 200 patients per arm. The true distribution is known in every scenario. Details are in Supplement S10.

We compared the Kaplan–Meier method on the accumulated scale, the Zhao–Tsiatis estimator [4], the one-step estimator of van der Laan and Hubbard with the current state as predictor [6], the Markov path sum and the doubly robust path sum. The three weighted estimators were used with common and with state-specific weights. The original Zhao–Tsiatis estimator has common weights; its version with state-specific weights is our extension.

### 4.2. Results

Table 2 summarizes the results for 500 patients per arm. Figure S1 and Tables S1–S3 give the results of all eight estimators, the tables for both sample sizes. With state-specific weights the estimated bias of the doubly robust estimator was at most 0.3 percentage points at any threshold of the curve, over all scenarios and both sample sizes. Its Wald intervals for the mean, the win probability and the probabilities above 1, 2.5 and 4 years covered the true value in 93.6–95.8% of replicates.

*Memory.* When the process was Markov (A, C) the Markov path sum had almost no bias and the lowest root mean squared error. When the past was informative it was biased, even when censoring was independent and the bias of its mean was small (B, E; Supplement S10). With 500 patients per arm, it underestimated the proportion of patients who stayed well for all five years by 6.8 and 6.0 points under frailty (B, D). With resampled trial patients (E) it overestimated the proportion above one year by 1.8 points, with a coverage of 74%. The Markov check rejected at the 5% level in 4.9–6.3% of replicates when the process was Markov. Otherwise it rejected in 92.7–98.4% of replicates with 500 patients per arm and in 32.5–70.5% with 200.

*Dropout.* When dropout depended on health (C, D, F), common weights were wrong. The largest bias over the curve was then up to 16.8 points for the Zhao–Tsiatis estimator and 5.9 for the one-step estimator, but 2.2 for the doubly robust estimator with the same weights. In scenario C, where the process is Markov, it was at most 0.2 points, as consequence (iv) predicts.

*Comparison with state-specific weights.* State-specific weights remove most of the bias of the existing estimators as well. The largest bias was then 0.7 points for the Zhao–Tsiatis, 0.5 for the one-step and 0.3 for the doubly robust estimator. The remaining gain in precision was small. At four years the root mean squared error of the doubly robust estimator was 0.6–4.7% lower than that of the Zhao–Tsiatis estimator and 1.5–14.0% lower than that of the one-step estimator (Monte Carlo standard error of these differences at most 0.63 and 1.12 percentage points). The improved Zhao–Tsiatis estimator [5] uses the outcome accumulated so far as an auxiliary variable. Its version with state-specific weights reduced the difference to 0.3–4.2%, and in 4 of 12 comparisons it was within Monte Carlo error (Table S4). The practical gain therefore comes from two sources: weights that depend on the state, and protection against a wrong censoring model through the expected future.

**Table 2. Simulation results: largest bias over the whole curve and coverage at four years, 500 patients per arm**

<!-- TABLE2 -->

| Measure | Scenario | Kaplan–Meier | Zhao–Tsiatis, common weights | Zhao–Tsiatis, weights by state | Markov path sum | Doubly robust path sum, weights by state |
|:----------------|:--------------------------------|:---------------|:---------------|:---------------|:---------------|:---------------|
| Largest bias, points | A. Markov, independent censoring | +2.2 | +0.1 | +0.1 | +0.1 | +0.1 |
|  | B. Frailty, independent censoring | +2.4 | +0.1 | +0.2 | −6.8 | +0.1 |
|  | C. Markov, state-dependent censoring | +9.2 | +7.3 | −0.1 | 0.0 | −0.1 |
|  | D. Frailty, state-dependent censoring | +10.3 | +8.6 | +0.2 | −6.0 | +0.2 |
|  | E. Trial patients, staggered entry | +4.8 | +0.1 | −0.1 | +2.3 | +0.1 |
|  | F. Trial patients, dropout after recurrence | +18.0 | +16.8 | −0.3 | +3.2 | +0.1 |
| Coverage at 4 years, % | A. Markov, independent censoring | 89.0 | 94.4 | 94.8 | 94.4 | 95.0 |
|  | B. Frailty, independent censoring | 88.8 | 94.3 | 94.6 | 91.8 | 94.7 |
|  | C. Markov, state-dependent censoring | 23.0 | 42.3 | 95.6 | 95.3 | 95.3 |
|  | D. Frailty, state-dependent censoring | 15.2 | 30.6 | 94.2 | 87.4 | 94.2 |
|  | E. Trial patients, staggered entry | 59.1 | 95.1 | 95.2 | 95.0 | 95.4 |
|  | F. Trial patients, dropout after recurrence | 0.0 | 0.1 | 95.8 | 95.6 | 95.5 |

<!-- /TABLE2 -->

*Largest bias: bias of the estimated \(\Pr(A>a)\) with the largest absolute value among the 520 thresholds between 0 and 5 years, in percentage points (Monte Carlo standard error at most 0.07). Coverage: percent of the 95% confidence intervals for \(\Pr(A>4\text{ years})\) that contain the true value. Kaplan–Meier: applied to accumulated time. Zhao–Tsiatis: censoring distribution estimated separately for each threshold. Weights: one censoring distribution for all patients (common) or one censoring hazard per health state (by state). Wald intervals with influence-function standard errors; 2,000 replicates per scenario.*

## 5. Examples

### 5.1. Days on a Ventilator in COVID-19

Hazard et al. [38] published the courses of 53 patients who were hospitalized with severe COVID-19 and received remdesivir. They had reconstructed them from a figure in the original report [39]. For each patient the days with and without invasive ventilation are known until discharge, death or the end of follow-up (Figure 3A). The outcome \(A\) is the number of days on a ventilator within 28 days. Thirty-four patients were ventilated at the start and 35 at some time. For 17 patients the record ends before day 28 without discharge or death, and these patients are censored. All 17 had already been ventilated, whereas the 18 patients who were never ventilated were all followed until discharge or death.

The mean was 9.9 ventilator days (95% CI 7.3–12.5). The Markov path sum gives 9.85 days, the value that Hazard et al. obtained from state occupation probabilities [38]. The distribution shows what the mean hides (Table 3, Figure 3B). One third of the patients (34%) needed no ventilator, another third (33%) needed it for more than 14 days, and 11% (1–21) for all 28 days. The Kaplan–Meier method applied to the accumulated days gives higher values for the last two proportions, 44% and 19%.

The data suggest memory even in these few patients. Five periods of ventilation began during follow-up. Four of them occurred in 178 patient-days of patients who had been weaned before, and one in 261 patient-days of patients who had never been ventilated. The Markov path sum uses the same probabilities for both groups and estimates that 30.0% were never ventilated. The doubly robust estimate is 34.1%. This proportion can be checked by counting, because all censored patients had already been ventilated: 18 of 53 patients, or 34.0%, were never ventilated. With 53 patients the difference between the two curves is compatible with chance (Markov check: <!-- MKC -->largest gap 4.3 points, P = 0.25<!-- /MKC -->). In simulated samples of this size the intervals of the doubly robust estimator covered the true value in 94–95% of samples for the mean and for the proportions never ventilated and above 7 and 14 days, but in only 90% for all 28 days (Supplement S10).

Independent patients multiply, so the path sum of the total for the next 20 similar patients is \(\varphi(u)^{20}\) (Figure 3C). The expected total is 197 ventilator days. The total exceeds this number in about half of such groups, and 268 days (95% CI 209–323) are enough in 95% of them. In simulated samples of 53 patients such an interval contained the true value in 94.5% of samples (Supplement S10). This calculation assumes that the patients are independent of each other and resemble those studied, who were treated early in 2020. The outcome describes the use of ventilators and not benefit, because death also ends ventilation. Days alive without ventilation could be analyzed in the same way.

![](results/Figure3.png)

**Figure 3. Days on a ventilator within 28 days, 53 patients with severe COVID-19.** A: the 53 histories. B: proportion of patients with more than \(a\) ventilator days, with pointwise 95% confidence intervals for the doubly robust estimator (limits cut off at 0 and 1). The doubly robust curve is not sorted, so small rises can occur. The last step is the proportion ventilated on all 28 days; the fall to 0 at day 28 is not drawn. C: distribution of the total for the next 20 patients (doubly robust, sorted), from the 20th power of the path sum; solid line, mean; dashed line, 95th percentile.

**Table 3. Days on a ventilator within 28 days, 53 patients with severe COVID-19**

<!-- TABLE3 -->

| Quantity | Kaplan–Meier on ventilator days | Markov path sum | Doubly robust path sum |
|:------------------------------|:----------------------|:----------------------|:----------------------|
| Mean, days | 11.8 (8.8–14.8) | 9.9 (7.3–12.4) | 9.9 (7.3–12.5) |
| Never ventilated, % | 34.0 (21.2–46.7) | 30.0 (17.1–42.9) | 34.1 (21.4–46.9) |
| More than 7 days, % | 56.2 (42.8–69.7) | 53.8 (40.5–67.1) | 52.6 (39.1–66.1) |
| More than 14 days, % | 44.2 (30.0–58.4) | 33.3 (20.3–46.2) | 32.7 (19.7–45.8) |
| All 28 days, % | 19.0 (3.9–34.1) | 7.6 (0.0–16.9) | 11.0 (1.1–20.9) |
| Total for 20 patients, 95th percentile, days |  | 264 (207–320) | 268 (209–323) |

<!-- /TABLE3 -->

*Estimate (95% confidence interval). Markov and doubly robust path sum: Wald intervals with influence-function standard errors; state-specific censoring weights for the doubly robust path sum. Kaplan–Meier: applied to accumulated ventilator days, Greenwood standard errors; this method can be biased and is shown for comparison. Total for 20 patients: from the 20th power of the path sum (doubly robust: sorted distribution), percentile interval from 10,000 bootstrap samples of patients. In 4.8% of these samples a state that was still occupied according to the estimate had nobody under observation before day 28, and its later transitions were set to 0; without these samples the interval for the doubly robust estimate is 210–324 (Supplement S7).*

### 5.2. Adjuvant Treatment of Colon Cancer

This trial compared observation, levamisole, and levamisole plus fluorouracil (5-FU) after resection of colon cancer [40]. The public data contain the 929 eligible patients with stage C disease (Table S5). We gave disease-free time the weight 1 and time after recurrence the weight 0.5, up to five years. The weight 0.5 is an assumption, because quality of life was not measured. The same value was used in early examples of quality-adjusted survival [1,5], and published utilities for relapsed or metastatic disease range from 0.24 to 0.67 [41,42]. Only 14 patients were censored, so this trial shows the method where the answer is nearly known.

Figure 4 repeats the construction of Figure 1 with real patients. Each history becomes an arrow, the arrows of an arm are averaged, and the average traces a curve as the frequency \(u\) increases (Figure 4C). The figure shows the lowest frequencies. The path sums at all frequencies of the lattice determine the two distributions, which the Fourier inversion returns (Figure 4D).

Levamisole plus 5-FU increased the mean from 3.30 to 3.77 quality-adjusted years, a difference of 0.47 (95% CI 0.20–0.74; Table 4). The distribution shows where this gain arises. The proportion of patients who stayed disease-free for all five years was 59.2%, compared with 42.4% under observation, a difference of 16.7 points (9.0–24.5). Among patients who did not reach this maximum the mean was similar (1.98 years with the combination and 2.05 years under observation), so the gain came from the larger proportion with the best outcome.

If one patient is drawn from each arm (Figure 5B), the patient treated with the combination had the better outcome in 45.5% of pairs, the same outcome in 25.1%, nearly always because both stayed disease-free for five years, and the worse outcome in 29.4%. Counting ties as one half gives a win probability of 58.1% (53.9–62.2). The treated patient was ahead by at least one year in 37.1% of pairs (32.5–41.8) and behind by at least one year in 22.7% (18.9–26.6). Levamisole alone had no detectable effect (Table S6). With weights from 0 to 1 for time after recurrence the win probability of the combination stayed between 55.3% and 59.0% (Table S7).

Figure 5A shows the same comparison as a sum of arrows, one for each clinical pathway. Under observation, the pathways "disease-free for five years" and "died after recurrence" have similar probabilities (42% and 44%) but point to 5.0 and 1.6 years, 123 degrees apart, and partly cancel. The lengths of the four arrows add up to 0.91, and the length of their sum is 0.50. Treatment lengthens the first arrow and shortens the second, which turns the sum from 3.5 to 4.2 years. The direction is a circular mean, so its shift (0.69 years in the figure) need not equal the difference in means (0.47 years).

![](results/Figure4.png)

**Figure 4. From histories to a distribution in the colon cancer trial.** A: eight patients of the observation arm and their accumulated outcome \(A\) (quality-adjusted years within five years). B: each history becomes an arrow of length one whose angle is proportional to \(A\); five years correspond to half a turn. The thick arrow is the average of the eight. C: the path sum \(\varphi(u)\) for two arms as the frequency \(u\) increases from 0 to four times the half-turn frequency; points mark the half-turn frequency. D: the distribution recovered from the path sum, with pointwise 95% confidence intervals (doubly robust estimator; limits cut off at 0 and 1). The curves end at the proportion who were disease-free for all five years.

![](results/Figure5.png)

**Figure 5. Treatment comparison in the colon cancer trial.** A: contributions of four clinical pathways to the path sum at the half-turn frequency (Markov path sum). The length of an arrow is the probability of the pathway times the agreement within it, and the direction is its typical outcome. The dashed arrow is the sum. Patients whose recurrence and death were recorded on the same day are counted in the fourth pathway. B: distribution of the difference in quality-adjusted years between one random patient of each arm (doubly robust estimates).

**Table 4. Quality-adjusted years within five years, colon cancer trial**

<!-- TABLE4 -->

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

<!-- /TABLE4 -->

*Doubly robust estimates with state-specific censoring weights (95% confidence interval); Wald intervals with influence-function standard errors. Last column, first four rows: difference between the arms in years or percentage points. Last four rows: one random patient from each arm; ties count as one half in the win probability. Table S6 gives all three arms and the estimates by the Markov path sum.*

### 5.3. Prednisone in Cirrhosis

*Data and outcome.* This trial randomized 488 patients with cirrhosis to placebo or prednisone [43,44]. The prothrombin index, a measure of liver function, was determined at visits planned 3, 6 and 12 months after randomization and then once a year, and each value was classified as normal or low [45]. The state between two visits is not known. The data distributed with the R package mstate [46] carry the last value forward until the next visit, a common approximation that Andersen et al. called theoretically incorrect [45]. We use these recorded histories: a patient is in the normal state while the last value was normal and in the low state while it was low, and can move between the two in both directions until death. The outcome \(A\) is the recorded normal time within five years. It need not equal the time during which prothrombin was truly normal. Follow-up ended early for 38 of 237 patients on placebo and 59 of 251 on prednisone.

*Two estimates.* This is the example in which memory matters. The two path sums gave almost the same mean, as consequence (ii) of Theorem 1 implies for common weights, but different distributions (Table 5, Figure 6A). Under placebo the Markov path sum put the proportion of patients who were alive at five years with a normal value at every visit at 7.6% (95% CI 4.8–10.5), and the doubly robust path sum at 14.9% (10.2–19.7). If censoring is independent of health, two proportions can also be estimated without the Markov assumption, because each concerns the first change of the recorded state: normal at every visit (Kaplan–Meier method) and normal at one visit or more (Aalen–Johansen method with death as competing event). They were 14.8% and 77.2% under placebo. The doubly robust path sum gave 14.9% and 77.0%, the Markov path sum 7.6% and 81.3% (Table 6). All these estimates use the same recorded histories. The agreement supports the doubly robust estimates of these two proportions. It does not validate the rest of the distribution, and it is no independent evidence on the course of prothrombin between the visits.

*Where the past enters.* Theorem 1 separates the difference by type of transition (Table 6, Figure 6B). Of the 7.3 points for a normal value at every visit, 6.2 (3.8–8.8) came from the change from normal to low. Of the −4.3 points for one normal value or more, −3.4 (−5.8 to −0.9) came from the change from low to normal. The parts of the deaths were small, with intervals that included 0. The transitions confirm this. Among placebo patients in the normal state on the same day of follow-up, those who had returned from a low value had, on average over follow-up, 2.38 times the hazard of a new low value (95% CI 1.62–3.48) compared with those whose values had been normal since entry. A Markov model gives both groups the same hazard. Under prednisone the hazard ratio was 1.45 (0.96–2.18) and the evidence for memory was weaker: the interval for the 3.9 points in Table 6 excluded 0, but the Markov check over all thresholds gave P = 0.29 (placebo: P < 0.001).

*Dividing the states.* A Markov model can be improved by more states, and the parts in Table 6 suggest which ones. We divided the normal and the low state into the time before and after the first change. With these five states the Markov path sum gave 14.8% and 77.2% under placebo. These are exactly the values without the Markov assumption, because both proportions concern the first change only. Over all thresholds, the largest difference between the two path sums (common weights) fell from 7.4 to 3.6 points, and the check no longer detected a departure (P = 0.09). This does not establish that the model with five states is Markov. A suitable division has to be found for each data set and leaves fewer patients in each state. The doubly robust path sum corrected the two proportions without it, and its difference from the Markov path sum is a check of any given division.

*Between the visits.* Low values between two visits were not recorded. Apart from errors of measurement, the proportion of patients whose prothrombin was truly normal for five years is therefore at most the proportion with a normal value at every visit. A Markov model for states that are seen only at visits [45,47] gave the same mean under placebo (2.08 years), but only 3.0% (1.7–4.4) with a truly normal value throughout. This model has no memory and may underestimate that proportion (Supplement S7). With the values of every visit [48] we also placed the recorded changes at other points between two visits. Under placebo the doubly robust estimate of the proportion normal for all five years stayed between 13.6% and 14.9% in the histories constructed in this way, and the Markov check gave P < 0.001 each time, but the mean ranged from 1.72 to 2.40 years. Under prednisone the P value ranged from less than 0.001 to 0.29 (Table S10). A comparison of consecutive visits needs no assumption about the state between them. Here, too, a low value after a normal one was more frequent if there had been an earlier low value (odds ratio under placebo 3.95, 2.40–6.51; Table S11). This memory is a property of the recorded values. Lasting differences between patients, short-term fluctuation of the index, measurement error and visits whose timing depends on health can all produce it.

*Treatment.* The investigators reported that the prothrombin index rose more under prednisone during the first months [49]. The mean recorded normal time was 0.37 years longer with prednisone (0.02–0.73) and the win probability 55.1% (49.8–60.4). By the Markov path sum prednisone would raise the proportion with a normal value at every visit by 4.2 points (−0.2 to 8.7), by the doubly robust path sum by 0.9 points (−6.1 to 7.8). The other placements of the changes gave differences in means of 0.32–0.42 years, one of them with a confidence interval that included 0 (Table S10).

![](results/Figure6.png)

**Figure 6. Cirrhosis trial.** A: proportion of patients whose recorded normal time exceeds \(a\) years, by estimator, with pointwise 95% confidence intervals (state-specific weights; values cut off at 0 and 1). Labels give the proportion with a normal value at every visit for five years. B: difference between the doubly robust and the Markov path sum with common weights (thick line, with pointwise 95% confidence intervals and the P value of the Markov check) and its parts by type of transition (Theorem 1).

**Table 5. Years alive and recorded as normal within five years, cirrhosis trial**

<!-- TABLE5 -->

| Quantity | Placebo: Markov path sum | Placebo: doubly robust path sum | Prednisone: Markov path sum | Prednisone: doubly robust path sum | Prednisone versus placebo: Markov path sum | Prednisone versus placebo: doubly robust path sum |
|:------------------------|:--------------------|:--------------------|:--------------------|:--------------------|:--------------------|:--------------------|
| Mean, years | 2.09 (1.84–2.34) | 2.08 (1.84–2.33) | 2.44 (2.19–2.70) | 2.45 (2.20–2.71) | 0.35 (−0.003 to 0.71) | 0.37 (0.02–0.73) |
| More than 1 year, % | 61.6 (55.9–67.4) | 62.6 (56.2–69.1) | 65.6 (59.9–71.2) | 65.0 (58.8–71.2) | 3.9 (−4.2 to 12.0) | 2.3 (−6.6 to 11.3) |
| More than 3 years, % | 34.3 (28.3–40.4) | 33.3 (26.9–39.7) | 44.6 (38.4–50.9) | 46.1 (39.3–52.9) | 10.3 (1.6–19.0) | 12.8 (3.5–22.2) |
| All 5 years, % | 7.6 (4.8–10.5) | 14.9 (10.2–19.7) | 11.9 (8.5–15.3) | 15.8 (10.8–20.8) | 4.2 (−0.2 to 8.7) | 0.9 (−6.1 to 7.8) |
| Win probability, % |  |  |  |  | 55.2 (49.7–60.6) | 55.1 (49.8–60.4) |

<!-- /TABLE5 -->

*Recorded as normal: the last prothrombin value measured at a visit was normal. Estimate (95% confidence interval); state-specific censoring weights for the doubly robust path sum; Wald intervals with influence-function standard errors. Prednisone versus placebo: difference between the arms in years or percentage points; ties count as one half in the win probability. Further quantities are in Table S8.*

**Table 6. Where the past enters: difference between the two path sums by type of transition, cirrhosis trial**

<!-- TABLE6 -->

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

<!-- /TABLE6 -->

*Percent of patients or percentage points (95% confidence interval). The two path sums: as in Table 5. Without the Markov assumption: Kaplan–Meier estimate for a normal value at every visit for five years, Aalen–Johansen estimate for a normal value at one visit or more. Normal at one visit or more: recorded normal time above 0; a first normal value on the day of death adds no time and is not counted (one patient on prednisone). Difference and its parts (Theorem 1): percentile intervals from 1,000 bootstrap samples of patients; 0: this transition cannot contribute.*

## 6. Discussion

A path integral with complex weights gives the distribution of an accumulated health outcome from censored patient histories. Its parts are known. The phase-weighted product is the Feynman–Kac formula on a daily grid, augmented weighting is standard for censored data, and predictions from the current state and the accumulated time have been combined with it in a recent preprint [17]. Correcting the estimate of a working model by the average of an estimated influence function is general theory as well. The main new result, Theorem 1, shows what this correction is for an accumulated outcome and a Markov working model. In every data set it consists of covariances between the weighted phase of the past and the next transition, and it separates by type of transition. The complex weight leads there directly, because the outcome accumulated so far is one rotation and the prediction for a censored patient is one multiplication. The same property gives the distribution of the total for a group of independent patients and an expression of the win probability by the lengths and angles of arrows.

The practical message for multi-state analysis is that a method can be reliable for the mean of an accumulated outcome and unreliable for its distribution. In the recorded histories of the placebo arm of the cirrhosis trial the two path sums agreed on the mean, but the Markov path sum gave half the doubly robust estimate of the proportion with the best outcome. For this proportion the doubly robust estimate agreed with a Kaplan–Meier estimate from the same histories that does not use the Markov assumption, and with a Markov model whose states were divided according to the past. We suggest reporting the distribution together with the mean, using the doubly robust path sum with state-specific weights, and showing its difference from the Markov path sum by type of transition as a diagnostic.

The existing estimators for censored data also weight the observed past, with weights estimated separately for each threshold [4,5] or from the whole follow-up [6]. They differ in how they treat the future: they leave it out, replace it by a summary of the data, or estimate it by regression. Our estimator computes it from the transition probabilities. It therefore stays consistent when the process is Markov and the censoring model is wrong, and its difference from the multi-state estimator has an explicit form. The gain in precision over the existing estimators was small once all of them used state-specific weights. Closest to our estimator is that of Mao [17], proposed in a recent preprint for prediction regions of new patients. For a fixed region it is doubly robust and, under conditions on both working models, efficient, and the future can be predicted by a Markov model or by simulation. With a half-line as the region it estimates one point of the distribution of \(A\). The preprint does not relate it to the estimate of the Markov model itself, which is the subject of Theorem 1. For known transition laws, distributions of accumulated quantities have been derived from differential equations [11], transforms and moments [10,12–14] and lists of all histories [18,19]. These results involve no sampling error. Here the transition law is estimated from incomplete follow-up. The landmark Aalen–Johansen estimator [50] relaxes the Markov assumption for transition probabilities by selecting patients on their past state; it does not address accumulated outcomes. For progressive diseases, Fang et al. [51] estimate the restricted mean time in favor of a treatment without a Markov assumption. Their doubly robust method uses regression models for the time to each stage. Its target is an expected time, whereas ours is the distribution of the accumulated outcome.

Several limitations apply. The expected future comes from a Markov model, and precision is lost when this model is far from the truth. The weights assume that dropout depends only on the current state and on time since entry; dropout that depends on the accumulated outcome or on unmeasured factors would need richer weights or a sensitivity analysis. State-specific weights are unstable if few patients remain in a state, and every method fails for transitions that are never observed. The method does not adjust for baseline covariates. The win probability compares two different patients and does not give the probability that a given patient benefits. The coherence and the direction of an arrow are proposed here as clinical summaries. Their usefulness to readers of trial reports has not been studied, and the probabilities in Tables 3–6 do not depend on them. The COVID-19 data were read from a published figure and come from few selected patients, and both trials are old. All three serve as illustrations. We worked on a daily or weekly grid and took the recorded histories as the course of the patients. In the cirrhosis trial the state was seen only at visits, and the results describe the recorded values and not the course of prothrombin between the visits. Table S10 covers the placement of recorded changes, but unrecorded changes would need a model for states seen only at visits that allows for memory. The dates of recurrence in the colon cancer trial are likewise dates of detection.

The construction extends in several directions. Rewards that vary at random within a state enter through their characteristic function in place of \(e^{iur_x}\) if, given the sequence of states, the rewards of different days are independent and each depends only on the state of its day. Two outcomes, such as quality-adjusted time and cost, can be handled together with the weight \(e^{i(u_1A_1+u_2A_2)}\). Patients who are not independent, for example within one hospital, can be described by a path sum that depends on a shared factor and is averaged over it after the multiplication.

## 7. Conclusions

If every patient history is given the complex weight \(e^{iuA}\), the sum over the histories contains the whole distribution of the accumulated outcome \(A\). This path sum can be estimated from censored data and, on a known finite lattice, inverted exactly. The outcome accumulated so far is one rotation. This gives a short route to the prediction for a censored patient, to the transitions through which the past enters a multi-state analysis, and to results for groups of independent patients and for treatment comparisons.

**Supplementary Materials:** The following supporting information accompanies this paper: Supplement with proofs (S1–S6, S8, S9), standard errors (S7), numerical checks and simulation details (S10) and additional figures and tables (S11): Figure S1, simulation results; Table S1, simulation results for 500 patients per arm; Table S2, simulation results for 200 patients per arm; Table S3, bias at 2.5 years and largest bias; Table S4, variants of the existing estimators; Table S5, baseline characteristics; Table S6, colon cancer trial; Table S7, weights for time after recurrence; Table S8, cirrhosis trial; Table S9, departures from a proper distribution; Table S10, placement of changes between two visits; Table S11, consecutive visits.

**Author Contributions:** J.K. is the sole author and is responsible for conceptualization, methodology, software, validation, formal analysis, data curation, visualization, and writing.

**Funding:** This research received no external funding.

**Institutional Review Board Statement:** Not applicable. The study used only public, de-identified data and involved no contact with participants.

**Informed Consent Statement:** Not applicable.

**Data Availability Statement:** The code, the results of the simulation study and the COVID-19 data file are available at https://github.com/jinseob2kim/pathintegral-health. The COVID-19 data are Additional file 7 of Hazard et al. [38] (Creative Commons Attribution 4.0 International License). The trial data are distributed with the R packages survival (`colon`), mstate (`prothr`) and JM (`prothro`, the values at the visits of the cirrhosis trial).

**Acknowledgments:** During the preparation of this manuscript, the author used Claude Code (Claude Opus 5.6, Anthropic) for the purposes of literature search, development of the mathematical statements and proofs, programming, data analysis, preparation of figures and tables, and drafting and editing of the text, and Codex (Codex CLI 0.177.3, GPT-6.3-Astra, OpenAI) for the purposes of critical review of the manuscript and the code. The author has reviewed and edited the output and takes full responsibility for the content of this publication.

**Conflicts of Interest:** The author declares no conflicts of interest. The author is affiliated with Zarathu Co., Ltd., which provides statistical consulting services. The methodology presented in this manuscript is not associated with any commercial product or service offered by the company.

## References

1. Glasziou, P.P.; Simes, R.J.; Gelber, R.D. Quality adjusted survival analysis. *Stat. Med.* **1990**, *9*, 1259–1276. https://doi.org/10.1002/sim.4780091106
2. Gelber, R.D.; Gelman, R.S.; Goldhirsch, A. A quality-of-life-oriented endpoint for comparing therapies. *Biometrics* **1989**, *45*, 781–795. https://doi.org/10.2307/2531683
3. Granholm, A.; Kaas-Hansen, B.S.; Lange, T.; Munch, M.W.; Harhay, M.O.; Zampieri, F.G.; Perner, A.; Møller, M.H.; Jensen, A.K.G. Use of days alive without life support and similar count outcomes in randomised clinical trials—an overview and comparison of methodological choices and analysis methods. *BMC Med. Res. Methodol.* **2023**, *23*, 139. https://doi.org/10.1186/s12874-023-01963-z
4. Zhao, H.; Tsiatis, A.A. A consistent estimator for the distribution of quality adjusted survival time. *Biometrika* **1997**, *84*, 339–348. https://doi.org/10.1093/biomet/84.2.339
5. Zhao, H.; Tsiatis, A.A. Efficient estimation of the distribution of quality-adjusted survival time. *Biometrics* **1999**, *55*, 1101–1107. https://doi.org/10.1111/j.0006-341X.1999.01101.x
6. van der Laan, M.J.; Hubbard, A. Locally efficient estimation of the quality-adjusted lifetime distribution with right-censored data and covariates. *Biometrics* **1999**, *55*, 530–536. https://doi.org/10.1111/j.0006-341X.1999.00530.x
7. Aalen, O.O.; Johansen, S. An empirical transition matrix for non-homogeneous Markov chains based on censored observations. *Scand. J. Stat.* **1978**, *5*, 141–150.
8. Caswell, H.; Zarulli, V. Matrix methods in health demography: A new approach to the stochastic analysis of healthy longevity and DALYs. *Popul. Health Metr.* **2018**, *16*, 8. https://doi.org/10.1186/s12963-018-0165-5
9. Tuljapurkar, S.; Zuo, W.; Coulson, T.; Horvitz, C.; Gaillard, J.-M. Skewed distributions of lifetime reproductive success: Beyond mean and variance. *Ecol. Lett.* **2020**, *23*, 748–756. https://doi.org/10.1111/ele.13467
10. Cosulich, R.; di Lego, V.; Zarulli, V. Deriving and comparing healthy longevity distributions by gender and health prevalence measures: A statistical moments and maximum entropy approach. *Popul. Health Metr.* **2026**, *24*, 18. https://doi.org/10.1186/s12963-026-00470-9
11. Hesselager, O.; Norberg, R. On probability distributions of present values in life insurance. *Insur. Math. Econ.* **1996**, *18*, 35–42. https://doi.org/10.1016/0167-6687(95)00026-7
12. Ahmad, J. Multivariate higher order moments in multi-state life insurance. *Scand. Actuar. J.* **2022**, *2022*, 399–420. https://doi.org/10.1080/03461238.2021.1989025
13. Bladt, M.; Asmussen, S.; Steffensen, M. Matrix representations of life insurance payments. *Eur. Actuar. J.* **2020**, *10*, 29–67. https://doi.org/10.1007/s13385-019-00222-0
14. Bladt, M.; Meini, B.; Neuts, M.F.; Sericola, B. Distributions of reward functions on continuous-time Markov chains. In *Matrix-Analytic Methods: Theory and Applications*; World Scientific: Singapore, 2002; pp. 39–62. https://doi.org/10.1142/9789812777164_0003
15. Feynman, R.P. Space-time approach to non-relativistic quantum mechanics. *Rev. Mod. Phys.* **1948**, *20*, 367–387. https://doi.org/10.1103/RevModPhys.20.367
16. Kac, M. On distributions of certain Wiener functionals. *Trans. Am. Math. Soc.* **1949**, *65*, 1–13. https://doi.org/10.1090/S0002-9947-1949-0027960-X
17. Mao, L. Conformal prediction for censored life history data. *arXiv* **2026**, arXiv:2611.15724. https://arxiv.org/abs/2611.15724
18. Nieto Ranero, A.M. Life insurance as a random variable: Path enumeration and the probability distribution of the NPV. *SSRN* **2026**, preprint. https://doi.org/10.2139/ssrn.7149378
19. Nieto Ranero, A.M. A path-enumeration analysis of two-life orphanhood insurance for dependants with Down syndrome. *Eur. Actuar. J.* **2026**, online ahead of print. https://doi.org/10.1007/s13385-026-00475-6
20. Nieto Ranero, A.M. The solution of the Hesselager–Norberg equation as a path integral. *SSRN* **2026**, preprint. https://doi.org/10.2139/ssrn.7226178
21. Decamps, M.; De Schepper, A.; Goovaerts, M. A path integral approach to asset-liability management. *Phys. A Stat. Mech. Its Appl.* **2006**, *363*, 404–416. https://doi.org/10.1016/j.physa.2005.08.059
22. Li, B.; Yeung, C.H. Understanding the stochastic dynamics of sequential decision-making processes: A path-integral analysis of multi-armed bandits. *Chaos* **2023**, *33*, 063107. https://doi.org/10.1063/5.0120076
23. Levitov, L.S.; Lee, H.; Lesovik, G.B. Electron counting statistics and coherent states of electric current. *J. Math. Phys.* **1996**, *37*, 4845–4866. https://doi.org/10.1063/1.531672
24. Gill, R.D.; Johansen, S. A survey of product-integration with a view toward application in survival analysis. *Ann. Stat.* **1990**, *18*, 1501–1555. https://doi.org/10.1214/aos/1176347865
25. Gil-Pelaez, J. Note on the inversion theorem. *Biometrika* **1951**, *38*, 481–482. https://doi.org/10.1093/biomet/38.3-4.481
26. Beckermann, B. The condition number of real Vandermonde, Krylov and positive definite Hankel matrices. *Numer. Math.* **2000**, *85*, 553–577. https://doi.org/10.1007/PL00005392
27. Kaplan, E.L.; Meier, P. Nonparametric estimation from incomplete observations. *J. Am. Stat. Assoc.* **1958**, *53*, 457–481. https://doi.org/10.1080/01621459.1958.10501452
28. Datta, S.; Satten, G.A. Validity of the Aalen–Johansen estimators of stage occupation probabilities and Nelson–Aalen estimators of integrated transition hazards for non-Markov models. *Stat. Probab. Lett.* **2001**, *55*, 403–411. https://doi.org/10.1016/S0167-7152(01)00155-9
29. Glidden, D.V. Robust inference for event probabilities with non-Markov event data. *Biometrics* **2002**, *58*, 361–368. https://doi.org/10.1111/j.0006-341X.2002.00361.x
30. Robins, J.M.; Rotnitzky, A. Recovery of information and adjustment for dependent censoring using surrogate markers. In *AIDS Epidemiology*; Jewell, N.P., Dietz, K., Farewell, V.T., Eds.; Birkhäuser: Boston, MA, USA, 1992; pp. 297–331. https://doi.org/10.1007/978-1-4757-1229-2_14
31. Rytgaard, H.C.; Gerds, T.A.; van der Laan, M.J. Continuous-time targeted minimum loss-based estimation of intervention-specific mean outcomes. *Ann. Stat.* **2022**, *50*, 2469–2491. https://doi.org/10.1214/21-AOS2114
32. Mao, L. Aalen–Johansen as an augmented IPCW estimator. *arXiv* **2026**, arXiv:2611.32026. https://arxiv.org/abs/2611.32026
33. Lin, D.Y.; Wei, L.J.; Ying, Z. Checking the Cox model with cumulative sums of martingale-based residuals. *Biometrika* **1993**, *80*, 557–572. https://doi.org/10.1093/biomet/80.3.557
34. Titman, A.C.; Putter, H. General tests of the Markov property in multi-state models. *Biostatistics* **2022**, *23*, 380–396. https://doi.org/10.1093/biostatistics/kxaa030
35. Buyse, M. Generalized pairwise comparisons of prioritized outcomes in the two-sample problem. *Stat. Med.* **2010**, *29*, 3245–3257. https://doi.org/10.1002/sim.3923
36. Pocock, S.J.; Ariti, C.A.; Collier, T.J.; Wang, D. The win ratio: A new approach to the analysis of composite endpoints in clinical trials based on clinical priorities. *Eur. Heart J.* **2012**, *33*, 176–182. https://doi.org/10.1093/eurheartj/ehr352
37. Chernozhukov, V.; Fernández-Val, I.; Galichon, A. Improving point and interval estimators of monotone functions by rearrangement. *Biometrika* **2009**, *96*, 559–575. https://doi.org/10.1093/biomet/asp030
38. Hazard, D.; Kaier, K.; von Cube, M.; Grodd, M.; Bugiera, L.; Lambert, J.; Wolkewitz, M. Joint analysis of duration of ventilation, length of intensive care, and mortality of COVID-19 patients: A multistate approach. *BMC Med. Res. Methodol.* **2020**, *20*, 206. https://doi.org/10.1186/s12874-020-01082-z
39. Grein, J.; Ohmagari, N.; Shin, D.; Diaz, G.; Asperges, E.; Castagna, A.; Feldt, T.; Green, G.; Green, M.L.; Lescure, F.-X.; et al. Compassionate use of remdesivir for patients with severe Covid-19. *N. Engl. J. Med.* **2020**, *382*, 2327–2336. https://doi.org/10.1056/NEJMoa2007016
40. Moertel, C.G.; Fleming, T.R.; Macdonald, J.S.; Haller, D.G.; Laurie, J.A.; Goodman, P.J.; Ungerleider, J.S.; Emerson, W.A.; Tormey, D.C.; Glick, J.H.; et al. Levamisole and fluorouracil for adjuvant therapy of resected colon carcinoma. *N. Engl. J. Med.* **1990**, *322*, 352–358. https://doi.org/10.1056/NEJM199002083220602
41. Attard, C.L.; Maroun, J.A.; Alloul, K.; Grima, D.T.; Bernard, L.M. Cost-effectiveness of oxaliplatin in the adjuvant treatment of colon cancer in Canada. *Curr. Oncol.* **2010**, *17*, 17–24. https://doi.org/10.3747/co.v17i1.436
42. Lee, J.Y.; Ock, M.; Jo, M.-W.; Son, W.-S.; Lee, H.J.; Kim, S.-H.; Kim, H.J.; Lee, J.L. Estimating utility weights and quality-adjusted life year loss for colorectal cancer-related health states in Korea. *Sci. Rep.* **2017**, *7*, 5571. https://doi.org/10.1038/s41598-017-06004-6
43. Schlichting, P.; Christensen, E.; Andersen, P.K.; Fauerholdt, L.; Juhl, E.; Poulsen, H.; Tygstrup, N. Prognostic factors in cirrhosis identified by Cox's regression model. *Hepatology* **1983**, *3*, 889–895. https://doi.org/10.1002/hep.1840030601
44. Andersen, P.K.; Borgan, Ø.; Gill, R.D.; Keiding, N. *Statistical Models Based on Counting Processes*; Springer: New York, NY, USA, 1993. https://doi.org/10.1007/978-1-4612-4348-9
45. Andersen, P.K.; Hansen, L.S.; Keiding, N. Assessing the influence of reversible disease indicators on survival. *Stat. Med.* **1991**, *10*, 1061–1067. https://doi.org/10.1002/sim.4780100706
46. de Wreede, L.C.; Fiocco, M.; Putter, H. mstate: An R package for the analysis of competing risks and multi-state models. *J. Stat. Softw.* **2011**, *38*, 1–30. https://doi.org/10.18637/jss.v038.i07
47. Jackson, C.H. Multi-state models for panel data: The msm package for R. *J. Stat. Softw.* **2011**, *38*, 1–29. https://doi.org/10.18637/jss.v038.i08
48. Rizopoulos, D. JM: An R package for the joint modelling of longitudinal and time-to-event data. *J. Stat. Softw.* **2010**, *35*, 1–33. https://doi.org/10.18637/jss.v035.i09
49. Christensen, E.; Schlichting, P.; Fauerholdt, L.; Juhl, E.; Poulsen, H.; Tygstrup, N. Changes of laboratory variables with time in cirrhosis: Prognostic and therapeutic significance. *Hepatology* **1985**, *5*, 843–853. https://doi.org/10.1002/hep.1840050523
50. Putter, H.; Spitoni, C. Non-parametric estimation of transition probabilities in non-Markov multi-state models: The landmark Aalen–Johansen estimator. *Stat. Methods Med. Res.* **2018**, *27*, 2081–2092. https://doi.org/10.1177/0962280216674497
51. Fang, X.; Wang, B.; Tong, G.; Hu, L.; Ma, S.; Li, F. Doubly robust estimators of the restricted mean time in favor estimands in individual- and cluster-randomized trials. *arXiv* **2026**, arXiv:2601.14431. https://arxiv.org/abs/2601.14431
