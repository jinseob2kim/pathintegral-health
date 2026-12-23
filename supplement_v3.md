# Supplement: proofs, numerical checks and additional tables

**Path integrals with complex weights over patient histories: estimating the distribution of accumulated health under censoring**

Jinseob Kim, Zarathu Co., Ltd., Seoul, Republic of Korea

## S1. Setting and notation

Time is a grid \(d=0,1,\dots,m\). \(X(d)\in\{1,\dots,K\}\) is the state after the transitions of day \(d\). During day \(d\) a patient is in state \(X(d-1)\) and earns the reward \(r_{X(d-1)}\). At the end of the day a transition may occur, which earns \(c_{X(d-1)X(d)}\), with \(c_{xx}=0\). Censoring, if any, follows the transitions of the day. The accumulated outcome is

\[
A(s,t)=\sum_{d=s+1}^t\{r_{X(d-1)}+c_{X(d-1)X(d)}\},\qquad A(s,t)=A(s,v)+A(v,t),\qquad A=A(0,m).
\]

For a Markov process, \(d\Lambda_{xy}(d)=\Pr\{X(d)=y\mid X(d-1)=x\}\) for \(y\ne x\), and \(d\Lambda_{x\cdot}(d)=\sum_{y\ne x}d\Lambda_{xy}(d)\). The phase-weighted matrices \(P^u(d)\) are defined in Section 2.2 of the paper. Define the forward and backward amplitudes

\[
\alpha_x(u;d)=\bigl[\pi_0P^u(1)\cdots P^u(d-1)\bigr]_x\,e^{iur_x},\qquad
B_x(u;d)=\bigl[P^u(d+1)\cdots P^u(m)\mathbf 1\bigr]_x .
\]

\(\alpha_x(u;d)\) sums the weights of all histories that are in state \(x\) during day \(d\), just before the transitions of that day. \(B_x(u;d)\) sums the weights of all continuations after day \(d\) from state \(x\). The backward recursion is

\[
B_x(u;d-1)=e^{iur_x}\Bigl[B_x(u;d)+\sum_{y\ne x}d\Lambda_{xy}(d)\{e^{iuc_{xy}}B_y(u;d)-B_x(u;d)\}\Bigr],\qquad B_x(u;m)=1. \qquad(\mathrm{S1})
\]

There are \(n\) independent patients. \(Y_{ix}(d)=1\) if patient \(i\) is under observation in state \(x\) during day \(d\); \(dN_{ixy}(d)=1\) if a transition \(x\to y\) of patient \(i\) is observed on day \(d\). A dot or a missing index \(i\) denotes a sum. The Nelson–Aalen increments are \(d\hat\Lambda_{xy}(d)=dN_{xy}(d)/Y_x(d)\), set to 0 if \(Y_x(d)=0\). Hats on \(\alpha\), \(B\) and \(\varphi\) mean that \(d\Lambda\) and \(\pi_0\) are replaced by their estimates.

## S2. Proof of Proposition 1

The \((x,y)\) entry of \(P^u(s+1)\cdots P^u(t)\) is the sum over all sequences \(x=x_s,x_{s+1},\dots,x_t=y\) of \(\prod_dP^u_{x_{d-1}x_d}(d)\). By definition of \(P^u\) and additivity of \(A\), each product equals \(e^{iuA(x_s,\dots,x_t)}\) times the probability of the sequence given \(X(s)=x\). The composition rule is associativity of the matrix product. Summing over final states and averaging over \(\pi_0\) gives \(\varphi(u)=E(e^{iuA})\). \(\square\)

*Continuous time.* Divide \([s,t]\) into steps of length \(h\). Let a step in state \(x\) earn \(r_xh\), and let the one-step transition probabilities be \(q_{xy}(v)h+o(h)\) uniformly in \(v\), with intensities \(q_{xy}\) that are continuous on \([s,t]\) and \(q_{xx}=-\sum_{y\ne x}q_{xy}\). Then the phase-weighted matrix of a step is \(I+h\{Q^u(v)+iu\,\mathrm{diag}(r)\}+o(h)\), and for \(h\to0\) the product converges to the product integral that solves

\[
\frac{\partial}{\partial t}Z(u;s,t)=Z(u;s,t)\{Q^u(t)+iu\,\mathrm{diag}(r)\},\qquad Q^u_{xy}=e^{iuc_{xy}}q_{xy}\ (y\ne x),\quad Q^u_{xx}=q_{xx}.
\]

This is the Feynman–Kac equation with the imaginary potential \(-iu\,r\). If the reward per step were kept fixed, the product would in general not converge.

*Kaplan–Meier case.* With one transient state, one absorbing state, \(r=(1,0)\) and no reward for the transition, \(A\) is the day of the event, or \(m\) if no event occurs. An event at the end of day \(m\) also gives \(A=m\). Hence \(\varphi(u)=\sum_k\Pr(A=k)e^{iuk}\), and the inversion of \(\hat\varphi\) returns \(\hat\Pr(A\ge k)=\prod_{d<k}\{1-d\hat\Lambda(d)\}\).

## S3. Proof of Proposition 2

*Scalar weights.* Choose \(a\) with \(w(a)\ne0\). Then \(w(a)=w(a)w(0)\) gives \(w(0)=1\), and \(w(a)w(-a)=1\) shows that \(w\) has no zeros. Since \(|w(ka)|=|w(a)|^k\) is bounded for all integers \(k\), positive and negative, \(|w(a)|=1\) for every \(a\). A measurable homomorphism from the real line to the unit circle is continuous and therefore of the form \(e^{iua}\). If \(w\) is real, then \(w(a)=w(a/2)^2>0\) and \(|w(a)|=1\), so \(w\equiv1\). On the integers there is one more real-valued solution, \((-1)^a\), which is the phase at \(u=\pi\).

*Matrix weights.* A measurable solution with \(w(0)=I\) is continuous, so \(w(a)=e^{aG}\) for a real matrix \(G\). An eigenvalue of \(G\) with nonzero real part makes \(e^{aG}\) unbounded as \(a\to\infty\) or \(a\to-\infty\). A nontrivial Jordan block of an imaginary eigenvalue gives polynomial growth. Boundedness therefore implies that \(G\) is diagonalizable over the complex numbers with purely imaginary eigenvalues. For a real matrix the nonzero ones occur in pairs \(\pm iu_k\). On the corresponding real two-dimensional invariant subspace, \(G\) is similar to \(u_k\begin{pmatrix}0&-1\\1&0\end{pmatrix}\), whose exponential is the rotation through the angle \(u_ka\). On the kernel of \(G\) the weight is 1. The rotation through \(u_ka\) is multiplication by \(e^{iu_ka}\) under the identification of the plane with the complex numbers. \(\square\)

## S4. Proof of Proposition 3

On the integers, a multiplicative weight is determined by \(x=w(1)\), and \(w(a)=x^a\). Weights with nodes \(x_1,\dots,x_M\) turn the probabilities \(p=(p_0,\dots,p_{N-1})\) into \(b=Vp\) with \(V_{ja}=x_j^a\).

(a) For \(x_j=e^{2\pi ij/N}\), \(V^*V=N\,I\). All singular values equal \(\sqrt N\).

(b) Let the nodes be real, \(M\ge N\), and let \(D=\mathrm{diag}(\delta_1,\dots,\delta_M)\) be any row scaling for which \(DV\) has full column rank. The matrix \(H=(DV)^\top(DV)\) has entries \(H_{ab}=\sum_j\delta_j^2x_j^{a+b}\). It is a real positive definite Hankel matrix. For \(N\ge3\), Beckermann (2000) proved \(\kappa_2(H)\ge\gamma^{N-1}/(16N)\) with \(\gamma=\exp(4G/\pi)\) and \(G\) Catalan's constant. Since \(\kappa_2(DV)=\kappa_2(H)^{1/2}\), the claim follows. For \(N\le2\) the bound is below 1 and holds trivially. \(\square\)

*Scope.* If \(b\) is computed exactly from an estimated law of histories, then \(V^{-1}b\) is the same estimated distribution for every invertible \(V\). The proposition therefore says nothing about sampling error. It bounds how much rounding errors in \(b\) can be amplified. For Figure 2, the rows of \(V\) were scaled to unit length. The condition number is the product of the largest singular values of \(V\) and of its inverse, whose entries were calculated in 400-bit arithmetic.

## S5. An error bound for the Markov path sum

**Proposition S1 (error bound).** Suppose the process is Markov, censoring is sequentially independent, and with probability one some patient is under observation in every non-absorbing state that is still occupied according to the estimate. Then for every real \(u\)

\[
E|\hat\varphi(u)-\varphi(u)|^2\le\frac1n+4\,E\sum_{d=1}^m\sum_x\frac{\hat p_x(d-)^2}{Y_x(d)}\,d\Lambda_{x\cdot}(d),
\]

where \(\hat p_x(d-)\) is the estimated probability of being in state \(x\) during day \(d\), \(Y_x(d)=\sum_iY_{ix}(d)\) and \(d\Lambda_{x\cdot}=\sum_{y\neq x}d\Lambda_{xy}\); terms with \(Y_x(d)=0\) are 0. With complete follow-up the bound is \((1+4\nu)/n\), where \(\nu\) is the expected number of transitions per patient. The same bound holds for \(E\sum_k(\hat p_k-p_k)^2\).

**Proof.** Let \(\mathcal F_{d-}\) be the history of all patients up to day \(d\), including the rewards \(r_x\) of that day but not its transitions and the rewards \(c_{xy}\) attached to them. Under the Markov assumption, and if censoring is sequentially independent (condition (a) in Section S6), the patients at risk in state \(x\) on day \(d\) make independent transitions with probabilities \(d\Lambda_{xy}(d)\) given \(\mathcal F_{d-}\). Write \(J_x(d)=\mathbf 1\{Y_x(d)>0\}\), read \(J_x(d)/Y_x(d)\) as 0 if \(Y_x(d)=0\), and \(\xi_{xy}(u;d)=e^{iuc_{xy}}B_y(u;d)-B_x(u;d)\) for the true amplitudes. Then \(|\xi_{xy}|\le2\).

Replacing the estimated matrices by the true ones one day at a time (Duhamel's formula) gives

\[
\hat\varphi(u)-\varphi(u)=\sum_x(\hat\pi_{0x}-\pi_{0x})B_x(u;0)+\sum_{d=1}^m\sum_x\hat\alpha_x(u;d)\sum_{y\ne x}\xi_{xy}(u;d)\{d\hat\Lambda_{xy}(d)-d\Lambda_{xy}(d)\}. \qquad(\mathrm{S2})
\]

The proposition assumes that, with probability one, \(J_x(d)=1\) whenever \(\hat p_x(d-)>0\) and \(d\Lambda_{x\cdot}(d)>0\). Then \(d\Lambda_{xy}(d)\) can be replaced by \(J_x(d)d\Lambda_{xy}(d)\) in (S2) because \(|\hat\alpha_x(u;d)|\le\hat p_x(d-)\). This last inequality holds because a sum of weights of length one times probabilities is at most the sum of the probabilities.

The amplitude \(\hat\alpha_x(u;d)\) depends only on data before the transitions of day \(d\), and \(\xi_{xy}\) is not random. The terms of the second sum are therefore martingale differences. Terms with \(Y_x(d)=0\) are now 0. Given \(\mathcal F_{d-}\), transitions out of different states are independent and those out of a state \(x\) with \(Y_x(d)>0\) are multinomial, so

\[
E\Bigl[\Bigl|\sum_{y\ne x}\xi_{xy}(d\hat\Lambda_{xy}-d\Lambda_{xy})\Bigr|^2\Big|\mathcal F_{d-}\Bigr]
\le\frac1{Y_x(d)}\sum_{y\ne x}|\xi_{xy}|^2d\Lambda_{xy}(d)\le\frac4{Y_x(d)}d\Lambda_{x\cdot}(d).
\]

The first sum in (S2) is the average of \(n\) independent centered variables \(B_{X_i(0)}(u;0)-\varphi(u)\) with \(|B|\le1\), so its second moment is at most \(1/n\). It is uncorrelated with the martingale. Adding the terms gives the bound.

With complete follow-up, \(\hat p_x(d-)=Y_x(d)/n\) for every non-absorbing state, and the sum becomes \((4/n)E\sum_d\sum_x\{Y_x(d)/n\}d\Lambda_{x\cdot}(d)=4\nu/n\). Finally, the discrete Fourier transform preserves the sum of squares up to the factor \(N\), so \(\sum_k|\hat p_k-p_k|^2=N^{-1}\sum_j|\hat\varphi(u_j)-\varphi(u_j)|^2\), and the bound carries over. \(\square\)

*Empty risk sets.* If a state is still occupied according to \(\hat p\) but nobody is under observation in it, (S2) contains the additional term \(B(u)=-\sum_{d}\sum_x\{1-J_x(d)\}\hat\alpha_x(u;d)\sum_{y\ne x}\xi_{xy}(u;d)d\Lambda_{xy}(d)\), with \(|B(u)|\le2\sum_d\sum_x\{1-J_x(d)\}\hat p_x(d-)\,d\Lambda_{x\cdot}(d)\). If \(V\) is the bound of the proposition, then \(E|\hat\varphi(u)-\varphi(u)|^2\le\{V^{1/2}+(E|B(u)|^2)^{1/2}\}^2\).

*Check.* In 2,000 replicates of 200 patients from the control arm of scenario A without censoring (\(\nu=2.89\)), the largest mean squared error over all frequencies was 0.0042, and the sum over the lattice was 0.0004. The bound is \((1+4\nu)/n=0.063\). The bound is conservative. Its purpose is to show that the error can be bounded whatever \(N\) and the scale of the rewards. With complete follow-up the bound depends on \(m\) only through the expected number of transitions.

## S6. Proof of Theorem 1 and its consequences

**Proof.** Let patient \(i\) be under observation in state \(x\) during day \(d\). Then

\[
M_i(d)=e^{iu\{A_i(0,d-1)+r_x\}}\Bigl[\hat B_x(u;d)+\sum_{y\ne x}dN_{ixy}(d)\{e^{iuc_{xy}}\hat B_y(u;d)-\hat B_x(u;d)\}\Bigr].
\]

By the recursion (S1) for the estimated amplitudes,

\[
M_i(d-1)=e^{iuA_i(0,d-1)}\hat B_x(u;d-1)=e^{iu\{A_i(0,d-1)+r_x\}}\Bigl[\hat B_x(u;d)+\sum_{y\ne x}d\hat\Lambda_{xy}(d)\{e^{iuc_{xy}}\hat B_y(u;d)-\hat B_x(u;d)\}\Bigr].
\]

Subtraction gives

\[
M_i(d)-M_i(d-1)=e^{iuA_i(0,d-1)}\sum_{y\ne x}\hat\kappa_{xy}(u;d)\{dN_{ixy}(d)-d\hat\Lambda_{xy}(d)\}. \qquad(\mathrm{S3})
\]

Multiply by \(1/\hat G_i(d)\) and sum over days and patients. The remaining term is \(n^{-1}\sum_iM_i(0)=\sum_x\hat\pi_{0x}\hat B_x(u;0)=\hat\varphi(u)\). \(\square\)

**Relation to one-step estimation.** Let \(D_i(u)\) be the summand of \(\hat\varphi_{\mathrm{DR}}(u)\). The model of Section S7 does not restrict the law of the histories. If the process is Markov, \(D_i(u)-\varphi(u)\), evaluated at the true transition probabilities and the true weights, is the efficient influence function for \(E(e^{iuA})\) in this model. Evaluated at the fitted Markov model and the fitted censoring distribution, this function has the average \(\hat\varphi_{\mathrm{DR}}(u)-\hat\varphi(u)\) over the patients. The doubly robust path sum is therefore the one-step estimator that starts from the Markov path sum, and Theorem 1 describes its correction term. The identity of the theorem itself holds for any positive weights. For histories in continuous time with several types of events, Rytgaard, Gerds, and van der Laan (2022) derive the efficient influence function of the mean outcome under an intervention. Besides a baseline term and a term for the measurement of covariates, it contains a term for each type of event except censoring: the change of the predicted outcome at such an event, multiplied by a weight and integrated with respect to the martingale of these events. Equation (S3), divided by \(\hat G_i(d)\), is the analogue of the terms for the events on the daily grid, for the outcome \(e^{iuA}\). The baseline term \(M_i(0)-\hat\varphi(u)\) has average 0. Two properties of the present problem turn the correction into a covariance. The change of the prediction is the phase \(e^{iuA_i(0,d-1)}\) times a factor that all patients in the risk set share, and the residuals \(dN_{ixy}(d)-d\hat\Lambda_{xy}(d)\) add up to zero in each risk set.

**Parts by type of transition, and the theorem without complex numbers.** The right side is a sum over \(x\) and \(y\), and the Fourier inversion is linear. Each type of transition therefore has its own part of the difference between the two estimates of \(\Pr(A>a)\), at every \(a\). To see what a part measures, let \(\hat b_x(k;d)\) be the probability in the fitted Markov model that the outcome of the days \(d+1,\dots,m\) exceeds \(k\), given state \(x\) after the transitions of day \(d\). The characteristic function of this outcome is \(\hat B_x(u;d)\). Multiplication by \(e^{iuA_i(0,d)}\) shifts the distribution by \(A_i(0,d)\). Inverting the theorem term by term shows that \(\hat\Pr_{\mathrm{DR}}(A>a)-\hat\Pr(A>a)\) is equal to

\[
\frac1n\sum_{d=1}^m\sum_x\sum_{y\ne x}\sum_{i=1}^n\frac{Y_{ix}(d)}{\hat G_i(d)}\bigl[\hat b_y\{a-A'_i(d)-c_{xy};d\}-\hat b_x\{a-A'_i(d);d\}\bigr]\{dN_{ixy}(d)-d\hat\Lambda_{xy}(d)\},
\]

where \(A'_i(d)=A_i(0,d-1)+r_x\). No complex number appears, and the terms can be calculated by propagating all pairs of state and accumulated outcome. The bracket is the change of the predicted probability at a transition from \(x\) to \(y\). It depends on the past through \(A'_i(d)\), so a part consists of covariances, within risk sets, between a weighted function of the accumulated past and this transition. With common weights the past enters only through \(A'_i(d)\); with state-specific weights it also enters through \(\hat G_i(d)\). With phases the function is \(e^{iuA_i(0,d-1)}\) at every frequency and for every threshold, and it separates from the future.

In the cirrhosis trial, take \(a\) just below five years. For \(d<m\) the bracket for transitions out of the normal state is \(-\hat b_1\) if all days so far were normal and 0 otherwise, and for transitions out of the low state it is 0. On the last day the outcome is complete, and the bracket is 0 for all transitions. For \(a=0\) the bracket is 0 as soon as one normal day has been collected, so only patients in the low state without an earlier normal value contribute. This is why half of the parts in Table 5 are 0.

**Zhao–Tsiatis estimator.** Let all rewards be nonnegative, and 0 in absorbing states, and let \(a\ge0\). Let \(R_i(d)=\mathbf 1\{i\text{ under observation on day }d\}/\hat G_i(d)\) and put \(\hat B\equiv1\) in the definition of \(\hat\varphi_{\mathrm{DR}}\). Then \(M_i(d)=e^{iuA_i(0,d)}\) is the Fourier transform of a unit mass at \(A_i(0,d)\). The inverse transform therefore gives the estimate

\[
\frac1n\sum_i\sum_{d=1}^mR_i(d)\bigl[\mathbf 1\{A_i(0,d)>a\}-\mathbf 1\{A_i(0,d-1)>a\}\bigr]
\]

of \(\Pr(A>a)\). \(A_i(0,d)\) starts at 0 and does not decrease in \(d\), so the bracket is 1 on the day \(T_i(a)\) on which the accumulated outcome first exceeds \(a\) and 0 on all other days. The result is \(n^{-1}\sum_i\mathbf 1\{T_i(a)\text{ observed}\}/\hat G_i(T_i(a))\), the form of the estimator of Zhao and Tsiatis (1997). \(\square\)

In the original estimator the censoring distribution is estimated separately for each \(a\), by the Kaplan–Meier method for the censoring time, with the follow-up of a patient ending when the outcome passes \(a\) or, if it never does, at death or the horizon (van der Laan and Hubbard 1999). On the grid the outcome passes \(a\) on the first day on which it is larger than \(a\), and a passage on the day of censoring counts as observed, because the reward of a day is earned before a censoring at its end. The formula above uses one set of weights for all thresholds, because the weight of a day cannot depend on \(a\) when the inversion is applied to the sum over days. If the model for the censoring hazards is correct, both versions are consistent. The simulations use the version with separate estimation, for state-specific weights with one censoring hazard per state, and Table S4 compares the two.

**Relation to the usual form.** Let \(\hat G_i(d)=\prod_{v<d}\{1-d\hat\Lambda^C_i(v)\}\), where \(d\hat\Lambda^C_i(v)\) is the estimated censoring hazard at the end of day \(v\), so that \(\hat G_i(1)=1\). Summation by parts turns the estimator into

\[
\hat\varphi_{\mathrm{DR}}(u)=\frac1n\sum_i\Bigl[\frac{\Delta_ie^{iuA_i}}{\hat G_i}+\sum_{v}\frac{M_i(v)}{\hat G_i(v+1)}\,dM^C_i(v)\Bigr],
\]

where \(\Delta_i=1\) if the outcome is complete, \(\hat G_i\) is the weight at the end of observation, and \(dM^C_i(v)\) is the estimated censoring residual: 1 if the patient is censored at the end of day \(v\) and 0 otherwise, minus \(d\hat\Lambda^C_i(v)\) if the patient was at risk of censoring then. This is the standard augmented inverse-probability-weighted estimator (Robins and Rotnitzky 1992; van der Laan and Hubbard 1999).

**One-step estimator of van der Laan and Hubbard.** On the daily grid the estimator of van der Laan and Hubbard (1999) is

\[
\hat\Pr(A\le a)=\frac1n\sum_i\Bigl[\frac{\Delta_i\mathbf 1\{A_i\le a\}}{\hat G_i}+\sum_v\frac{\mathbf 1\{A_i(0,v)\le a\}\,\hat f_i(a,v)}{\hat G_i(v+1)}\,dM^C_i(v)\Bigr],
\]

where \(\hat f_i(a,v)\) estimates \(\Pr(A\le a)\) given the past of patient \(i\) up to the end of day \(v\). Their generic method regresses the weighted outcomes \(\Delta_j\mathbf 1\{A_j\le a\}\hat G_j(v+1)/\hat G_j\) of the patients \(j\) who are followed beyond day \(v\) on summaries of their past. Their simulation study has three versions, one with the current state as summary and two that also use a baseline covariate. We used the first: \(\hat f_i(a,v)\) is the mean of the weighted outcomes over all patients who are in the same state as patient \(i\) at the end of day \(v\) and are followed beyond it, including those whose outcome has already passed \(a\). Table S4 also gives a version restricted to patients who have not passed \(a\). The estimator has the usual form above with \(\hat f_i\) in place of the prediction by the path sum. The path sum is computed from the transition hazards only, whereas \(\hat f_i\) contains the weights. If the weights are wrong, \(\hat f_i\) is in general inconsistent also for a Markov process, so the second half of consequence (iv) does not hold for it. Scenario C of the simulations is an example. There the limit of the estimators for a growing number of patients can be calculated by propagating the distribution of the observed data week by week. With common weights, which are wrong in this scenario, the error of the one-step estimator is 1.8 percentage points at four years and 2.4 points at its largest; the doubly robust estimator with the same weights has no error in the limit.

**Consequence (i).** With one transient state, all patients at risk on day \(d\) have \(A_i(0,d-1)=(d-1)r\). With common weights the inner sum in Theorem 1 is a constant times \(\sum_iY_{ix}(d)\{dN_{ixy}(d)-d\hat\Lambda_{xy}(d)\}=0\). The same holds with several transient states whenever all patients in a risk set have the same accumulated outcome. The common value is the Kaplan–Meier estimate if \(A\) is the time spent in the transient state (Section S2). With weights that differ between patients the difference need not be zero, even if all pasts are equal.

**Consequence (ii), equal means.** The mean is \(-i\) times the derivative of the characteristic function at \(u=0\). At \(u=0\) all \(\hat B\) equal 1, so \(\hat\kappa_{xy}(0;d)=0\). The derivative of the right side of Theorem 1 at 0 is therefore the sum of \(\hat\kappa'_{xy}(0;d)\,\hat G(d)^{-1}\sum_iY_{ix}(d)\{dN_{ixy}(d)-d\hat\Lambda_{xy}(d)\}\), which is 0 for common weights. The argument fails for the second derivative, so variances and all other features of the distribution can differ.

**Consequence (iii), state occupation.** Replace the terminal condition \(B_x(u;m)=1\) by \(B_x(u;m)=h(x)\). The theorem holds without change and describes the estimation of \(E\{e^{iuA}h(X(m))\}\). At \(u=0\) and with common weights the inner sums vanish. For \(h(x)=\mathbf 1\{x=y\}\) this is the identity between the Aalen–Johansen estimator and its augmented weighted version given by Mao (2026a).

**Consequence (iv), double robustness.** Fix the grid, let the patients be independent and identically distributed, and assume the following.

(a) Censoring is sequentially independent: given the complete history \(X_i\), the probability of being censored at the end of day \(d\), if still under observation, depends only on \(X_i(0),\dots,X_i(d)\).

(b) There is a constant \(g>0\) such that, for every possible history, the probability of being under observation on day \(d\) given \(X_i\) is at least \(g\) for every day up to absorption or \(m\).

(c) The weights come from one fitted rule, \(\hat G_i(d)=\hat G\{d;X_i(0),\dots,X_i(d-1)\}\). For each of the finitely many possible pasts, \(\hat G\) converges in probability to a positive limit \(G^\circ\).

Condition (a) refers to the states that enter the model. If dropout also depends on other recorded variables that predict the course, a process that is Markov in \(X\) can lose this property among the patients under observation. For the first half of consequence (iv) it is then enough that the weights are correct given the states and these variables. For the second half, and for the Markov check, the variables have to enter the states. The common and the state-specific weights satisfy (c). Convergence for each single patient would not be enough, because one extreme weight can dominate the average.

Under (b) every state that is reached with positive probability has a risk set of size proportional to \(n\), so \(\hat\Lambda\) converges to a limit \(\Lambda^\circ\). Let \(B^\circ\) be the amplitude computed from \(\Lambda^\circ\). After absorption \(M_i\) is constant, so all later increments are 0.

*Correct weights.* Suppose \(G^\circ_i(d)\) equals the true probability of being under observation on day \(d\) given \(X_i\). The limit of \(\hat\varphi_{\mathrm{DR}}(u)\) is the expectation of \(M^\circ_i(0)+\sum_dR^\circ_i(d)\{M^\circ_i(d)-M^\circ_i(d-1)\}\), where the sum runs over the days up to absorption or \(m\). On these days \(E\{R^\circ_i(d)\mid X_i\}=1\). The sum telescopes and the expectation is \(E\{M^\circ_i(m)\}=E(e^{iuA})\). No property of \(\Lambda^\circ\) was used, so the process need not be Markov.

*Markov process.* Suppose the process is Markov. By (a) and (b), \(\hat\Lambda\to\Lambda\) and \(\hat\varphi(u)\to\varphi(u)\). In Theorem 1, \(n^{-1}\sum_iY_{ix}(d)\{e^{iuA_i(0,d-1)}/\hat G_i(d)\}\{dN_{ixy}(d)-d\hat\Lambda_{xy}(d)\}\) converges to \(E[Y_{ix}(d)\{e^{iuA_i(0,d-1)}/G^\circ_i(d)\}\{dN_{ixy}(d)-d\Lambda_{xy}(d)\}]\). This is 0, because the weight depends on the past only. The number of terms is finite and \(|\hat\kappa_{xy}|\le2\). Hence \(\hat\varphi_{\mathrm{DR}}(u)-\hat\varphi(u)\to0\) for any positive limit \(G^\circ\). This part needs less than (b): it is enough that every state that can be occupied on a day is observed on that day with positive probability.

*Failure without (b).* Let half of the patients start in state 1 (reward 1) and half in state 2 (reward 0), let \(m=3\), and let half of the patients in state 1 die at the end of day 2. Then \(\Pr(A>2)=0.25\). If all patients in state 1 are censored at the end of day 1, the deaths are never seen and both estimators return 0.50. The program gives a warning when a state has positive estimated probability but no patient under observation. It also counts the days on which all patients at risk in a state are censored. On such a day it uses the hazard pooled over states, or 0 if that hazard is 1 as well. Neither occurred in the examples of the paper. In the simulations both occurred in 10% of the data sets of scenario F with 200 patients per arm, in 2% with 500, and in about 1% or less in the other scenarios. The estimated probability of the unobserved state was at most 0.104.

**Relation to the log-rank test.** For given \(x,y,d\), the inner sum of Theorem 1 equals \(\sum_iY_{ix}(d)\{W_i(d)-\bar W_x(d)\}dN_{ixy}(d)\) with \(W_i(d)=e^{iuA_i(0,d-1)}/\hat G_i(d)\) and \(\bar W_x(d)\) its average over the patients at risk. Its real and imaginary parts are the contributions of day \(d\) to the score statistics, at zero effect, for the covariates \(\mathrm{Re}\,W_i\) and \(\mathrm{Im}\,W_i\) in a Cox model for the transition intensity, with Breslow's treatment of ties.

## S7. Standard errors and the Markov check

*Markov path sum.* The influence function at frequency \(u\) is

\[
\psi_i(u)=B_{X_i(0)}(u;0)-\varphi(u)+\sum_{d,x}\frac{\alpha_x(u;d)}{\Pr\{Y_{ix}(d)=1\}}\sum_{y\ne x}\xi_{xy}(u;d)\{dN_{ixy}(d)-Y_{ix}(d)d\Lambda_{xy}(d)\}.
\]

It is evaluated at the estimates. The finite Fourier inversion maps \(\psi_i(u_j)\) to the influence function of each probability \(p_k\), and linear summaries follow by weighting.

*Doubly robust estimator.* The estimator depends on the data also through the estimated transition probabilities and censoring hazards. Let \(Y^C_{ix}(d)=1\) if patient \(i\) is under observation in the non-absorbing state \(x\) after the transitions of day \(d\), let \(dN^C_{ix}(d)=1\) if the patient is censored then, and let \(d\Lambda^C_x(d)\) be the censoring hazard in state \(x\). If the process is not Markov or the censoring model is wrong, \(d\Lambda_{xy}(d)\) and \(d\Lambda^C_x(d)\) denote the limits of the estimated hazards, \(E\{dN_{ixy}(d)\}/E\{Y_{ix}(d)\}\) and \(E\{dN^C_{ix}(d)\}/E\{Y^C_{ix}(d)\}\). In this section the amplitudes, the weights \(R_i(d)\), the products \(M_i(d)\) and the summand \(D_i(u)\) of \(\hat\varphi_{\mathrm{DR}}(u)\) are computed from these limits. The limit of the estimator is \(\varphi_{\mathrm{DR}}(u)=E\{D_i(u)\}\), which equals \(\varphi(u)\) if the process is Markov or the weights are correct. The sums run over non-absorbing states and days with positive probability in the denominator. On the fixed grid all of these are finitely many proportions, so the delta method gives the influence function

\[
\begin{aligned}
\psi^{\mathrm{DR}}_i(u)={}&D_i(u)-\varphi_{\mathrm{DR}}(u)
+\sum_{d,x}\frac{\Gamma_x(u;d)}{\Pr\{Y_{ix}(d)=1\}}\sum_{y\ne x}\xi_{xy}(u;d)\{dN_{ixy}(d)-Y_{ix}(d)d\Lambda_{xy}(d)\}\\
&+\sum_{d<m,\,x}\frac{T_x(u;d)}{\Pr\{Y^C_{ix}(d)=1\}}\{dN^C_{ix}(d)-Y^C_{ix}(d)d\Lambda^C_x(d)\}.
\end{aligned}
\]

The coefficients are the derivatives of \(E\{D_i(u)\}\) with respect to the two sets of hazards. The censoring hazard of day \(d\) enters all later weights, and

\[
T_x(u;d)=\frac{1}{1-d\Lambda^C_x(d)}\,E\Bigl[Y^C_{ix}(d)\sum_{v>d}R_i(v)\{M_i(v)-M_i(v-1)\}\Bigr].
\]

The transition probabilities enter through the amplitudes. With \(R_i(0)=1\) and \(R_i(m+1)=0\), \(D_i(u)=\sum_{v=0}^m\{R_i(v)-R_i(v+1)\}M_i(v)\). Therefore \(E\{D_i(u)\}\) is linear in \(B_x(u;v)\) with coefficient \(C_x(u;v)=E[\mathbf 1\{X_i(v)=x\}e^{iuA_i(0,v)}\{R_i(v)-R_i(v+1)\}]\), and \(\partial B_z(u;v)/\partial d\Lambda_{xy}(d)=[P^u(v+1)\cdots P^u(d-1)]_{zx}e^{iur_x}\xi_{xy}(u;d)\) for \(d>v\). Hence

\[
\Gamma_x(u;d)=e^{iur_x}\sum_{v<d}\bigl[C(u;v)P^u(v+1)\cdots P^u(d-1)\bigr]_x .
\]

With common weights the sum over \(x\) in the last term of \(\psi^{\mathrm{DR}}_i\) is replaced by one term with the pooled censoring hazard and the sum of the \(T_x\). All quantities are evaluated at the estimates by one more forward pass per frequency.

If the censoring model is correct, \(E\{R_i(v)-R_i(v+1)\mid\text{past}\}=0\) for patients who are in a non-absorbing state after day \(v<m\), and \(\Gamma\) vanishes. If the process is Markov, the increments of \(M_i\) have mean 0 given the past and \(T\) vanishes. If both hold, \(\psi^{\mathrm{DR}}_i\) is the summand minus its mean, and the estimator is efficient in the following sense. \(M_i(d)\) is then the conditional expectation of \(e^{iuA_i}\) given the course up to day \(d\), and by the usual form in Section S6 the influence function is

\[
\frac{\Delta_ie^{iuA_i}}{G_i}+\sum_v\frac{E(e^{iuA_i}\mid\text{course up to day }v)}{G_i(v+1)}\,dM^C_i(v)-\varphi(u).
\]

This is the efficient influence function for \(E(e^{iuA})\) in the model in which censoring is sequentially independent and the law of the histories is not restricted (Robins and Rotnitzky 1992; van der Laan and Hubbard 1999; Zhao and Tsiatis 1999); see also Mao (2026b) for the probability of a given region of outcomes. By linearity the same holds for every probability \(\Pr(A>a)\). The doubly robust estimator therefore attains the semiparametric bound of this model under the following conditions: the histories are independent and identically distributed on a fixed grid, conditions (a) to (c) of consequence (iv) hold, the process is Markov given the recorded states, and the weights are correct. If the process is Markov but the weights are wrong, the estimator is consistent but in general does not attain the bound. The same is true if the weights are correct but the process is not Markov. If the Markov assumption is made part of the model, the bound can be smaller. The Markov path sum uses this assumption, and it was more precise when the assumption held (scenarios A and C in Table S1).

In general no part of \(\psi^{\mathrm{DR}}_i\) can be left out, and the standard error is valid for the limit of \(\hat\varphi_{\mathrm{DR}}\), which is \(\varphi\) if either model holds. In the simulations the average standard error of the doubly robust estimates was between 0.96 and 1.03 times their standard deviation, with correct and with incorrect weights.

*Zhao–Tsiatis estimator.* The confidence intervals use the influence function of the weighted mean, with a correction for the censoring hazards estimated for each threshold that has the form of the last term of \(\psi^{\mathrm{DR}}_i\). This covers common and state-specific weights. For common weights Zhao and Tsiatis (1997) gave a variance estimator, their equation (3.4). Its version for the daily grid is as follows. For a fixed \(a\) let \(T_i\) be the day on which the outcome of patient \(i\) passes \(a\), or the last day of observation if it does not. Let \(B_i=1\) if it passes \(a\) under observation and 0 otherwise. Let \(dN^C(v)\) be the number of patients who are censored at the end of day \(v\) without having passed \(a\), let \(\hat K(v)\) be the Kaplan–Meier estimate of the probability of being uncensored after day \(v\) from these data, and \(\hat K(v-)=\hat K(v-1)\). Let \(\hat S_T(v)\) be the Kaplan–Meier estimate of the probability that the day on which \(a\) is passed, or on which it is settled by death or the horizon that \(a\) is not passed, is later than \(v\). With

\[
\hat S(a)=\frac1n\sum_i\frac{B_i}{\hat K(T_i-)},\qquad
\hat g(v)=\frac1{n\hat S_T(v)}\sum_i\frac{B_i\mathbf 1(T_i>v)}{\hat K(T_i-)},
\]

the estimated variance of \(\hat S(a)\) is

\[
\frac1n\Bigl[\hat S(a)\{1-\hat S(a)\}+\frac1n\sum_{v:\,\hat K(v)>0}\frac{dN^C(v)}{\hat K(v-)\hat K(v)}\,\hat g(v)\{1-\hat g(v)\}\Bigr].
\]

We set \(\hat g(v)=0\) if \(\hat S_T(v)=0\). The published formula is written for continuous time and has \(\hat K(v)^2\) in the denominator. The product \(\hat K(v-)\hat K(v)\) allows for several censorings on one day. In this form the variance estimator is identical to our calculation (Section S10).

*One-step estimator.* The confidence intervals of the one-step estimator use equation (12) of van der Laan and Hubbard (1999): the variance is the mean square of the estimated influence function divided by \(n\). The influence function is the summand of the estimator with the estimated weights and predictions inserted, minus the first-stage estimate (the mean of the first terms alone). With correct weights it is asymptotically correct if the working model is correct and conservative otherwise.

*Two arms.* The win probability is linear in the distribution of each arm: \(\mathrm{WP}=\sum_kp_{1k}h_0(k)\) with \(h_0(k)=\Pr(A_0<k)+\frac12\Pr(A_0=k)\), and similarly for the other arm. In large samples its variance is the sum of the variances of the two linear summaries. The same holds for \(\Pr(A_1>A_0)\), \(\Pr(A_1=A_0)\) and \(\Pr(A_1-A_0\ge\delta)\).

*Coherence and phase.* If \(|\varphi(u)|>0\) and \(\hat\varphi=|\hat\varphi|e^{i\hat\theta}\), the influence functions are \(\mathrm{Re}(\overline{\hat\varphi}\psi_i)/|\hat\varphi|\) for the coherence and \(\mathrm{Im}(\overline{\hat\varphi}\psi_i)/|\hat\varphi|^2\) for \(\hat\theta\).

*Median.* Let \(\hat F\) be the estimated distribution function and \(\hat L,\hat U\) its pointwise 95% confidence limits. The estimate and its confidence limits are the smallest values at which \(\hat F\), \(\hat U\) and \(\hat L\), sorted in increasing order, reach one half. For a discrete outcome the interval contains the estimate. We have no general proof of its coverage. In the simulations it contained the true median of the control arm in 94.4–96.4% of replicates for the doubly robust estimator with state-specific weights.

*Markov check.* Let \(\hat D(a)\) be the difference between the doubly robust and the Markov path sum estimate of \(\Pr(A>a)\) with common weights, and \(\delta_i(a)\) the difference of the two influence functions. If the process is Markov and the conditions of consequence (iv) hold, \(\hat D(a)\) tends to zero whatever the limit of the common weights is, and \(\delta_i\) accounts for the estimation of both sets of hazards. The statistic is \(\max_a|\hat D(a)|\). Its null distribution is approximated by \(\max_a|n^{-1}\sum_i\varepsilon_i\delta_i(a)|\) with independent standard normal \(\varepsilon_i\) (Lin, Wei, and Ying 1993) (2,000 draws for the examples, 300 in the simulations). If the two estimates agree up to rounding error (a difference below \(10^{-8}/n\), which is of smaller order than the sampling error), as in consequence (i), the program sets the P value to 1. This is a numerical convention for estimators that coincide in the data at hand and not part of the large-sample theory.

The size of the difference need not be the error of the Markov path sum. Example: let \(U\) and \(L\) be independent fair coin tosses that are known at entry as part of the initial state. Day 1 earns \(U\), all patients then share one state without reward on day 2, and day 3 earns \(L\). The process is not Markov. Suppose 90% of the patients with \(U=L\) and 10% of the others are still under observation after day 1. The Markov path sum gives the true probabilities 0.25, 0.50 and 0.25 for \(A=0,1,2\). The doubly robust estimator with common weights, which are wrong here, gives 0.45, 0.10 and 0.45.

*Past and next transition in the cirrhosis trial.* The hazard ratios of Section 5.3 describe the recorded histories. They are from Cox models for the recorded change from normal to low, with days since randomization as the time scale, delayed entry at the start of each normal period, an indicator for having returned from a low value, and robust standard errors clustered by patient. Among placebo patients there were 49 changes in those with a normal value since entry (0.21 per patient-year) and 75 in those who had returned (0.38 per patient-year); under prednisone the numbers were 43 (0.19) and 64 (0.25). The test of proportional hazards gave P = 0.003 for placebo and P = 0.03 for prednisone, so the ratios are averages over follow-up. In the first year the ratio was 1.32 (95% CI 0.75–2.34) under placebo and 0.85 (0.45–1.60) under prednisone, thereafter 3.88 (2.15–7.01) and 2.06 (1.20–3.54). The cumulative hazard of leaving the normal state within five years, to a low value or death (Nelson–Aalen estimate), was 1.79 for all placebo patients in the normal state and 1.13 for those with a normal value since entry. Under prednisone it was 1.28 and 0.99.

*Parts of the difference (Table 5).* The confidence intervals for the difference between the two path sums and for its parts are percentile intervals from 1,000 bootstrap samples of patients. The Aalen–Johansen estimate in Table 5 treats the first normal value as the event of interest and death without a normal value as the competing event; patients who start with a normal value have the event at time 0. Its target is the probability that the recorded normal time is above 0, as for the two path sums. One patient on prednisone had the first normal value on the day of death. It adds no time and is not counted. The parts in Table 5 use state-specific weights, so differences between the weights of patients could contribute to them. With common weights, where the past enters only through the accumulated outcome, they were almost the same: under placebo 6.3 and 1.1 points for a normal value at every visit and −3.4 and −0.8 points for one normal value or more, under prednisone 3.6, 0.2, −1.5 and 0.9 points.

*Visits of the cirrhosis trial.* The values of the 2,968 visits are in the data set prothro of the R package JM (Rizopoulos 2010). A value below 70 was classified as low. With the last value carried forward, this rule returns the histories of the package mstate for all 488 patients. The visits followed the plan: the median time to the next visit was 3 months after entry and after the visit at about 3 months, 6 months after the visit at about 6 months and 12 months thereafter. The two packages give opposite treatment labels. We used those of mstate. The package timereg, which contains data of 446 of these patients, has the same labels, and only with these labels does the index rise more under prednisone than under placebo during the first three months, as the investigators reported (Christensen et al. 1985) (mean change from entry to the visit closest to three months, if within 45 days of it: 15.2 points under prednisone and 0.4 under placebo).

For Table S11 a change found at a visit was placed at this visit (recorded histories), midway between this visit and the one before, or on the day after the earlier visit. Deaths and ends of follow-up have exact dates and were not moved. If at most one change happens between two visits, the time in the normal state is longest when changes to low are placed at the visit that found them and changes to normal on the day after the earlier visit, and shortest in the opposite case. The placement does not change the values at the visits. It can change who counts as normal for all five years, because a low value found after five years can be placed within them. This concerned three patients on placebo and one on prednisone. The first five rows of each block in Table S11 therefore describe the histories constructed with the given placement.

The last row of each block in Table S11 is from a Markov model in continuous time in which the state is known only at the visits (Andersen, Hansen, and Keiding 1991), fitted by maximum likelihood with the R package msm (Jackson 2011). The transition intensities are constant between the planned visits at 0, 3, 6 and 12 months and thereafter, and the two death intensities change by the same factor from period to period. The model allows any number of changes between two visits. Its time in the normal state and its proportion without interruption refer to the index at all times and not to the recorded values. Deaths enter with their dates; a death on the day of a visit was placed half a day later (22 of the 225 deaths within five years). The model does not allow for memory. If all visits took place exactly as planned, it would give a normal value at every visit before five years, followed by survival to five years, for 6.5% of placebo patients. This is less than half of the 14.9% estimated from the recorded histories. The proportion with a truly normal value throughout may therefore be higher than the model says.

*Consecutive visits (Table S12).* If the state, normal or low, followed a Markov process and were observed without error at visits whose timing does not depend on health, the probability of a low value at the second of two consecutive visits would depend on the state at the first visit, the time of this visit and the time between the two, but not on earlier values. The logistic models of Table S12 examine this for observed pairs whose first value was normal. They need no assumption about the state between the two visits, but they describe patients whose next visit took place, and they adjust for time in a given functional form. An association with earlier values is therefore a property of the observed values and need not be one of the underlying state. Adjustment for the value of the index at the first visit reduced the odds ratios, as one would expect if part of the association is information lost by the division at 70%.

*Monotone estimate.* Table S10 describes how far the doubly robust estimates are from proper distributions. The sorted estimate is also limited to values between 0 and 1. Sorting leaves the sum of \(\Pr(A>a)\) over the lattice, and hence the mean, unchanged unless values outside \([0,1]\) have to be cut off.

*Total for a group of patients.* The distribution of the total of \(n\) independent patients with the same distribution is the inverse Fourier transform of \(\varphi(u)^n\) on a lattice of at least \(n(N-1)+1\) points. For the doubly robust estimator the sorted distribution is used. The confidence interval for a percentile is the nominal 95% percentile interval from 10,000 bootstrap samples of patients. It describes the uncertainty of the estimated distribution; the variation between groups is in the distribution of the total itself. In a small sample a state can lose all patients under observation while it is still occupied according to the estimate. The transitions of such days are set to 0, as in Section S1. In the COVID-19 example this happened before day 28 in 4.8% of the bootstrap samples. On day 28 itself it has no effect, because the outcome is then complete. Without these samples the interval for the 95th percentile of the total was 210–324 days instead of 209–323 (doubly robust) and remained 207–320 (Markov path sum). When all patients at risk in a state were censored on the same day, the pooled censoring hazard was used (Section S6). One of the two situations, on any day, occurred in 27.4% of the samples. Without all of these samples the intervals were 210–326 and 207–322 days.

*Bootstrap comparison.* For the 102 quantities in Tables S7 and S9 other than medians (60 for single arms and 42 for comparisons of two arms), the influence-function standard error was between 0.94 and 1.09 times the standard deviation over 400 bootstrap samples of patients.

## S8. Proof of Proposition 4

Let \(D=A_1-A_0\in\{-L,\dots,L\}\). Its characteristic function is \(\varphi_1(u)\overline{\varphi_0(u)}\). For \(N'\ge2L+1\), \(\Pr(D=k)=N'^{-1}\sum_{j=0}^{N'-1}\varphi_1(u_j)\overline{\varphi_0(u_j)}e^{-iu_jk}\). Then

\[
\Pr(D>0)-\Pr(D<0)=\frac1{N'}\sum_j\varphi_1(u_j)\overline{\varphi_0(u_j)}\sum_{k=1}^L(e^{-iu_jk}-e^{iu_jk})
=\frac2{N'}\sum_j\mathrm{Im}\{\varphi_1(u_j)\overline{\varphi_0(u_j)}\}\sum_{k=1}^L\sin(ku_j),
\]

where the last step uses that the left side is real. The sum of sines is \(S_j=[\cos(u_j/2)-\cos\{(L+\frac12)u_j\}]/\{2\sin(u_j/2)\}\) for \(j\ne0\), and the term \(j=0\) is 0. If \(\varphi_1(u_j)\overline{\varphi_0(u_j)}=0\), the phase difference is not defined and the term is 0. Since \(\mathrm{WP}-\frac12=\frac12\{\Pr(D>0)-\Pr(D<0)\}\) and \(\mathrm{Im}(\varphi_1\overline{\varphi_0})=|\varphi_1||\varphi_0|\sin(\theta_1-\theta_0)\), the proposition follows. \(\square\)

For the Markov path sums, the five lowest frequencies accounted for 103% (levamisole + 5-FU versus observation) and 93% (prednisone versus placebo) of \(\mathrm{WP}-\frac12\).

## S9. Coherence

For independent copies \(A,A'\), \(|\varphi(u)|^2=E(e^{iuA})E(e^{-iuA'})=E\cos\{u(A-A')\}\). For any value \(a\), \(E\cos\{u(A-a)\}=\mathrm{Re}\{\varphi(u)e^{-iua}\}=|\varphi(u)|\cos\{\theta(u)-ua\}\), which for \(u\ne0\) and \(|\varphi(u)|>0\) is largest at \(a=\theta(u)/u\), up to multiples of \(2\pi/u\), and the maximum is \(|\varphi(u)|\). Let \(\tau\) be the largest possible outcome. At \(u=\pi/\tau\) all outcomes point into the upper half-plane, so a direction in \([0,\tau]\) can be chosen uniquely. At this frequency an outcome uniform on \((0,\tau)\) gives \(|\int_0^1e^{i\pi s}ds|=2/\pi\), and an outcome equal to 0 or \(\tau\) with probability one half each gives 0 and has no direction.

## S10. Numerical checks and simulation details

The script `checks.R` reproduces these comparisons, the large-sample limits of Section S6, the simulation for the COVID-19 example and the computing times below. The comparisons for equal means, Proposition 4, the eight patients and the maximum outcome are part of `analysis.R`.

| Check | Comparison | Largest difference |
|:------------------------|:----------------------------------------------------------|:----------------|
| Eight patients | Markov and doubly robust path sum versus the true distribution; Kaplan–Meier on accumulated time versus Table 2 of Gelber, Gelman, and Goldhirsch (1989) | \(2\times10^{-16}\); equal to the published digits |
| Exact inversion | Path sum and Fourier inversion versus direct propagation of all (state, accumulated value) pairs in real arithmetic | \(4\times10^{-16}\) |
| Kaplan–Meier case | One transient state versus `survfit`, curve and Greenwood standard error | \(3\times10^{-16}\) |
| Aalen–Johansen case | \(u=0\) versus multi-state `survfit` | below \(10^{-15}\) |
| Sum over histories | Matrix product versus explicit sum over all 6,561 histories of eight time points | \(1\times10^{-15}\) |
| Theorem 1 | Both sides computed separately, common and state-specific weights | \(2\times10^{-16}\) |
| Parts by type of transition | Each part versus a slow calculation patient by patient and versus the formula without complex numbers; sum of the parts versus the difference between the two estimates, all thresholds, common and state-specific weights | \(4\times10^{-15}\) |
| Divided states | Markov path sum with states divided at the first change versus Kaplan–Meier and Aalen–Johansen estimates of Table 5 | \(9\times10^{-15}\) |
| Recorded histories | Histories rebuilt from the values at the visits (JM) versus the distributed histories (mstate), 488 patients | identical |
| Zhao–Tsiatis form | Formula of Section 3.2 with future amplitude 1 versus direct weighting on the day the threshold is passed, one set of weights for all thresholds, common and state-specific | \(1\times10^{-14}\) |
| Zhao–Tsiatis and one-step estimators and their variants | Programs versus slow calculations of the daily versions of the published definitions (van der Laan and Hubbard 1999; Zhao and Tsiatis 1997, 1999) (Section S6), one threshold at a time, common and state-specific weights | \(2\times10^{-15}\) |
| Equal means | Markov versus doubly robust path sum with common weights, all 24,000 simulated data sets | \(3\times10^{-13}\) weeks |
| No censoring | Doubly robust versus empirical distribution, also for the number of transitions into a state (reward \(c_{xy}\)) | \(6\times10^{-16}\) |
| Zhao–Tsiatis standard error | Program versus the variance estimator (3.4) of Zhao and Tsiatis (1997) on the daily grid (Section S7), common weights, 40 data sets of 300 patients, four thresholds | \(1\times10^{-15}\), relative |
| Published values | Markov path sum versus the values published for the COVID-19 data (Hazard et al. 2020): days without and with ventilation, days in all, risk of death | equal to the published digits |
| Total for a group | Power of the path sum versus repeated convolution, 20 patients | \(1\times10^{-16}\) |
| Proposition 4 | Phase formula versus direct double sum, three trial comparisons | \(2\times10^{-14}\) |
| Influence functions | Markov and doubly robust path sum versus numerical derivative with respect to the weight of a patient, common and state-specific weights | \(9\times10^{-10}\) |
| Standard errors | Influence function versus jackknife for one probability (Markov path sum, doubly robust path sum and Zhao–Tsiatis, common and state-specific weights) | below 0.5% |
| Equal pasts, wrong common weights | Difference of the two estimators, and its standard error, when both must be 0 | \(2\times10^{-16}\) |
| Proportion with the maximum outcome | Doubly robust versus Kaplan–Meier for first exit before the last day, five trial arms | 0.2 points |

*Computing time.* Times are for one core of an Intel Xeon Silver 4316 processor (2.3 GHz), median of three runs, all thresholds. For the observation arm of the colon cancer trial (315 patients with 484 stays, 1,826 days, lattice of 3,750 points) the two path sums took 0.4 seconds, and 1.1 seconds with the influence functions of all patients at all values. For the placebo arm of the cirrhosis trial (237 patients with 499 stays, lattice of 1,875 points) the times were 0.2 and 0.5 seconds. The Zhao–Tsiatis estimator with weights estimated for each threshold and the one-step estimator, with the standard error for one threshold, took less than 0.05 seconds in both arms.

*Simulation design.* Two arms were followed for 260 weeks with states well, ill and dead and utilities 1, 0.5 and 0. In scenarios A–D 80% of patients were well and 20% ill at entry. In the control arm the weekly probabilities were 0.010 (well to ill), 0.020 (ill to well), 0.0008 (well to dead) and 0.008 (ill to dead); in the treated arm they were 0.007, 0.022, 0.0008 and 0.0065. In B and D each patient had an exponential frailty with mean 1 that multiplied all worsening transitions. Censoring was independent of health in A and B (0.3% per week) and depended on the state in C and D (0.2% when well, 0.8% when ill). Scenarios E and F resampled patients of the colon cancer trial with a known five-year outcome, on a weekly grid; all of them were disease-free at entry. Follow-up was limited by staggered entry in E (uniform between 26 and 416 weeks) and by dropout in F (0.1% per week while disease-free, 1% after recurrence). Probabilities above a threshold, the error of the curve and the Markov check refer to the control arm. The one-step estimator is the first of three versions in the simulation study of van der Laan and Hubbard (1999), with the current state as the only predictor in the working model. The original Zhao–Tsiatis estimator has common weights. Its version with state-specific weights is our extension; van der Laan and Hubbard (1999) proposed for this problem that the weights may depend on the observed course.

*True values.* The true distribution comes from the path sum in A and C, from the path sum averaged over the frailty in B and D, and from the complete outcomes of the resampled patients in E and F. In B and D the frailty \(z\) has an exponential distribution with mean 1. A weekly probability above 1, which the program would cut off at 1, needs \(z>92\) and has a probability below \(10^{-39}\). The true distribution is the path sum given \(z\), integrated over \(z\) from 0 to 30 with Simpson's rule (601 points); larger values of \(z\) have a probability of \(10^{-13}\). In E the last week of follow-up is a uniform number between 26 and 416, rounded up. In E and F two transitions within one week were merged into one, and a dropout probability applied to every week under observation in F. The replicate-level results and the average error of every estimator at each of the 520 thresholds are stored with the code.

*Further results.* When the process was Markov, the root mean squared error of the Markov path sum for \(\Pr(A>4\text{ years})\) with 500 patients per arm was 2.4 points, compared with 2.8–3.1 for the Zhao–Tsiatis and one-step estimators with state-specific weights. The estimated bias of the mean of the Markov path sum was small when censoring was independent of health, with or without memory: at most 0.2 weeks in A, B and E with 500 patients per arm and 0.4 weeks with 200 (Monte Carlo standard error at most 0.10 and 0.16). With memory and dropout that depended on health it was 1.0 weeks in D and 1.5 weeks in F (500 patients per arm). Sorting the doubly robust estimates changed the estimated bias by less than 0.35 points at any threshold of the curve; its largest value after sorting was 0.4 points. Sorting did not increase the error of the whole curve in any data set.

*Variants of the existing estimators.* Table S4 compares the doubly robust estimator with the two existing weighted estimators and with variants of each, all with state-specific weights. In the first variant of the Zhao–Tsiatis estimator one set of weights serves all thresholds; this is the formula of the doubly robust estimator without the prediction of the future. The root mean squared error of the doubly robust estimator was lower by up to about 13%. In the second variant the follow-up used for a threshold also ends when the threshold is out of reach, that is, when the outcome so far plus the remaining time at the largest reward among the states that can still be reached does not exceed it. It follows a modification that Khalil (2018) attributes to Wang (2001). This variant came close. The root mean squared error of the doubly robust estimator was at most 4% lower, and in one of 36 comparisons it was 0.1% higher; its error of the whole curve was 0.3–1.5% lower. The improved Zhao–Tsiatis estimator is equation (4) of Zhao and Tsiatis (1999). It adds a term based on an auxiliary variable, for which we used the outcome accumulated so far. In the notation of Section S6, with weights \(\hat G_i\) estimated for the threshold \(a\), let \(Z_i=\mathbf 1\{T_i(a)\text{ observed}\}/\hat G_i(T_i(a))\) and \(e_i(v)=A_i(0,v)/\hat G_i(v+1)\). Let \(Y^C_i(v)=1\) if patient \(i\) is at risk of censoring at the end of day \(v\) and has not passed \(a\), and let \(\bar e_i(v)\) be the mean of \(e_j(v)\) over the patients \(j\) at risk in the same group (all patients for common weights, the patients in the same state for state-specific weights). The estimator is

\[
\frac1n\sum_iZ_i+\frac{\hat C}n\sum_i\sum_v\{e_i(v)-\bar e_i(v)\}\,dM^C_i(v),\qquad
\hat C=\frac{\sum_i\sum_vY^C_i(v)\,d\hat\Lambda^C_i(v)\,Z_i\{e_i(v)-\bar e_i(v)\}}{\sum_i\sum_vY^C_i(v)\,d\hat\Lambda^C_i(v)\{e_i(v)-\bar e_i(v)\}^2}.
\]

All risk sets, weights and residuals are those of the threshold \(a\). A group is left out of the sums on a day on which everybody at risk in it is censored, and \(\hat C=0\) if its denominator is 0. With common weights this is the published estimator, including the published coefficient \(\hat C\) and the mean over the patients at risk, on the daily grid. The version with state-specific weights, which has one coefficient \(\hat C\) for all states, is our extension. With state-specific weights the root mean squared error of the doubly robust estimator was at most 4.2% lower and at one year at most 0.4% higher, and its error of the whole curve was 0.4–2.4% lower. At four years 4 of the 12 differences were within Monte Carlo error. With common weights, as published, and censoring that is independent of health (A, B, E), the doubly robust estimator with common weights had a root mean squared error at four years that was 1.6–4.4% lower and an error of the whole curve that was 1.2–2.5% lower (Monte Carlo standard error at most 0.7 and 0.4 percentage points).

In the first variant of the one-step estimator the prediction uses only patients who have not passed the threshold. In the second, all patients at risk of censoring in a state are first divided into thirds each week by the outcome accumulated so far, and the prediction uses the patients of the same third who are followed further and have not passed the threshold; it is 0 if there are none. The finer division did worse when few patients remained in a group: in scenario F with 200 patients per arm the error of the doubly robust estimator at four years was lower by 26%, compared with 11% for the first variant. Many of the small differences are within Monte Carlo error: of the 336 differences behind the ranges in Table S4, 92 were smaller than 1.96 Monte Carlo standard errors, 47 of them at one year and none for the whole curve.

*Weight of time after recurrence.* The weight 0.5 in the colon cancer trial is an assumption. Published utilities for relapsed or metastatic colorectal cancer range from 0.24 to 0.67 (Attard et al. 2010; Lee et al. 2017). Table S8 shows the comparison of the two arms for weights from 0 to 1.

*COVID-19 example.* Thirty-four of the 53 patients were ventilated at the start and 35 at some time. The data file gives the state at the start of treatment (day 0) and the days on which the state changed. A period from day \(s\) to day \(t\) covers the days \(s+1,\dots,t\), so day 1 is spent in the state at the start. Discharge and death are end points after which no ventilator days are added. Forty-seven records end before day 28, 30 of them with discharge or death. The other 17 patients are censored at the end of their last day. The outcome of a patient who is still under observation on day 28 is complete. To check the intervals in a sample of 53 patients, we drew 2,000 samples from a model with the daily transition and censoring rates observed in these data and five states: never ventilated, ventilated, weaned, discharged and dead. The analysis did not distinguish the weaned patients from those never ventilated, so the past was informative as in the data. With 53 patients the intervals of the doubly robust estimator contained the true value in 94.4% of samples for the mean, 95.4% for the proportion never ventilated, 95.0% and 94.7% for more than 7 and 14 days, 92.6% for more than 21 days and 90.3% for all 28 days. With 200 patients the coverage was 94.2–95.2%. The estimated bias of the doubly robust estimator was at most 0.24 points for the proportions and about 0.03 days for the mean. The Markov path sum underestimated the proportion never ventilated by 2.8 points with 53 and 2.9 points with 200 patients, in the same direction as in the data, with a coverage of 91.3% and 85.6%. In 600 of the samples of 53 patients we also calculated the bootstrap interval for the 95th percentile of the total for 20 patients, with 400 bootstrap samples each. The true value was 266 days. The interval contained it in 94.5% of the samples for the doubly robust estimator and in 94.3% for the Markov path sum. The estimates were on average 1.2 and 2.4 days too low.

## S11. Additional tables

**Table S1. Performance of eight estimators, 500 patients per arm**

<!-- TABLES1 -->

| Scenario | Estimator | Weights | Bias, 1 y | Cover, 1 y | Bias, 4 y | RMSE, 4 y | Cover, 4 y | Curve error | Bias, WP | RMSE, WP | Cover, WP |
|:------------------------|:-------------------|:---------------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|
| A. Markov, independent censoring | Kaplan–Meier | None | +0.4 | 93.0 | +2.0 | 3.5 | 89.0 | 5.0 | −0.2 | 2.2 | 95.2 |
|  | Zhao–Tsiatis | Common | +0.1 | 94.4 | +0.1 | 2.9 | 94.4 | 4.6 | −0.1 | 2.2 | 95.2 |
|  |  | By state | +0.1 | 94.6 | +0.1 | 2.8 | 94.8 | 4.5 | −0.1 | 2.1 | 95.0 |
|  | One-step | Common | +0.1 | 94.5 | +0.2 | 2.8 | 95.3 | 4.5 | −0.1 | 2.1 | 95.2 |
|  |  | By state | +0.1 | 94.5 | +0.2 | 2.8 | 95.3 | 4.5 | −0.1 | 2.1 | 95.2 |
|  | Markov path sum | None | +0.1 | 94.6 | +0.1 | 2.4 | 94.4 | 4.0 | −0.1 | 2.1 | 95.0 |
|  | Doubly robust path sum | Common | +0.1 | 94.4 | +0.1 | 2.7 | 95.1 | 4.4 | −0.1 | 2.1 | 94.8 |
|  |  | By state | +0.1 | 94.4 | +0.1 | 2.7 | 95.0 | 4.4 | −0.1 | 2.1 | 94.7 |
| B. Frailty, independent censoring | Kaplan–Meier | None | +0.3 | 93.8 | +2.0 | 3.4 | 88.8 | 5.1 | −0.2 | 2.2 | 95.4 |
|  | Zhao–Tsiatis | Common | 0.0 | 95.2 | +0.1 | 2.8 | 94.3 | 4.6 | 0.0 | 2.2 | 95.0 |
|  |  | By state | 0.0 | 95.3 | +0.1 | 2.7 | 94.6 | 4.5 | 0.0 | 2.1 | 95.2 |
|  | One-step | Common | 0.0 | 95.1 | +0.1 | 2.7 | 94.9 | 4.5 | 0.0 | 2.1 | 95.0 |
|  |  | By state | 0.0 | 95.1 | +0.1 | 2.7 | 95.0 | 4.5 | 0.0 | 2.1 | 95.1 |
|  | Markov path sum | None | 0.0 | 95.2 | +1.3 | 2.7 | 91.8 | 4.8 | +0.5 | 2.1 | 94.0 |
|  | Doubly robust path sum | Common | 0.0 | 95.2 | +0.1 | 2.7 | 94.6 | 4.4 | 0.0 | 2.0 | 95.3 |
|  |  | By state | 0.0 | 95.2 | +0.1 | 2.7 | 94.7 | 4.4 | 0.0 | 2.0 | 95.3 |
| C. Markov, state-dependent censoring | Kaplan–Meier | None | +1.4 | 85.0 | +7.9 | 8.5 | 23.0 | 10.5 | −0.3 | 2.2 | 94.4 |
|  | Zhao–Tsiatis | Common | +1.1 | 88.3 | +6.4 | 7.1 | 42.3 | 9.0 | −0.2 | 2.2 | 94.6 |
|  |  | By state | 0.0 | 95.0 | 0.0 | 2.9 | 95.6 | 4.7 | 0.0 | 2.1 | 95.4 |
|  | One-step | Common | +0.2 | 93.2 | +1.8 | 3.6 | 89.1 | 5.2 | −0.3 | 2.3 | 93.8 |
|  |  | By state | 0.0 | 94.8 | 0.0 | 3.1 | 95.7 | 4.8 | 0.0 | 2.2 | 95.1 |
|  | Markov path sum | None | 0.0 | 94.2 | 0.0 | 2.4 | 95.3 | 4.1 | 0.0 | 2.0 | 95.2 |
|  | Doubly robust path sum | Common | 0.0 | 95.0 | 0.0 | 2.7 | 95.4 | 4.5 | 0.0 | 2.1 | 94.8 |
|  |  | By state | 0.0 | 95.0 | 0.0 | 2.8 | 95.3 | 4.6 | 0.0 | 2.0 | 95.2 |
| D. Frailty, state-dependent censoring | Kaplan–Meier | None | +1.5 | 83.9 | +7.9 | 8.3 | 15.2 | 11.5 | −1.0 | 2.3 | 94.3 |
|  | Zhao–Tsiatis | Common | +1.2 | 86.9 | +6.7 | 7.2 | 30.6 | 10.0 | −0.8 | 2.3 | 95.0 |
|  |  | By state | +0.1 | 94.1 | +0.2 | 2.8 | 94.2 | 4.7 | −0.1 | 2.0 | 96.0 |
|  | One-step | Common | +0.3 | 91.9 | +1.9 | 3.5 | 85.9 | 5.2 | −0.4 | 2.1 | 95.1 |
|  |  | By state | +0.1 | 94.2 | +0.3 | 2.9 | 94.3 | 4.7 | −0.2 | 2.1 | 96.0 |
|  | Markov path sum | None | −0.1 | 94.7 | +2.0 | 3.2 | 87.4 | 5.0 | +0.3 | 2.1 | 95.3 |
|  | Doubly robust path sum | Common | −0.1 | 94.5 | +1.0 | 2.8 | 92.7 | 4.6 | −0.3 | 2.0 | 95.4 |
|  |  | By state | +0.1 | 94.3 | +0.2 | 2.7 | 94.2 | 4.6 | −0.1 | 2.0 | 95.8 |
| E. Trial patients, staggered entry | Kaplan–Meier | None | +0.4 | 93.1 | +4.5 | 5.2 | 59.1 | 7.2 | −0.9 | 2.0 | 93.0 |
|  | Zhao–Tsiatis | Common | 0.0 | 94.2 | 0.0 | 2.7 | 95.1 | 4.5 | 0.0 | 1.9 | 94.9 |
|  |  | By state | 0.0 | 94.6 | 0.0 | 2.4 | 95.2 | 4.2 | 0.0 | 1.8 | 95.1 |
|  | One-step | Common | 0.0 | 94.3 | 0.0 | 2.5 | 94.8 | 4.2 | 0.0 | 1.8 | 95.2 |
|  |  | By state | 0.0 | 94.4 | 0.0 | 2.5 | 95.2 | 4.2 | 0.0 | 1.8 | 95.1 |
|  | Markov path sum | None | +1.8 | 73.7 | −0.4 | 2.4 | 95.0 | 4.4 | −0.1 | 1.8 | 95.0 |
|  | Doubly robust path sum | Common | 0.0 | 94.3 | 0.0 | 2.4 | 95.4 | 4.1 | 0.0 | 1.8 | 95.0 |
|  |  | By state | 0.0 | 94.4 | 0.0 | 2.4 | 95.4 | 4.1 | 0.0 | 1.8 | 95.1 |
| F. Trial patients, dropout after recurrence | Kaplan–Meier | None | +2.7 | 57.1 | +17.2 | 17.4 | 0.0 | 26.1 | −3.1 | 3.6 | 55.7 |
|  | Zhao–Tsiatis | Common | +2.1 | 73.0 | +15.0 | 15.2 | 0.1 | 22.7 | −2.9 | 3.3 | 61.7 |
|  |  | By state | 0.0 | 94.2 | 0.0 | 2.3 | 95.8 | 4.3 | 0.0 | 1.7 | 95.4 |
|  | One-step | Common | +0.5 | 90.3 | +5.8 | 6.4 | 34.7 | 8.6 | −1.1 | 2.1 | 90.1 |
|  |  | By state | 0.0 | 94.3 | +0.1 | 2.6 | 96.1 | 4.5 | 0.0 | 1.7 | 95.2 |
|  | Markov path sum | None | +2.1 | 70.8 | −0.3 | 2.3 | 95.6 | 4.8 | −0.2 | 1.7 | 95.2 |
|  | Doubly robust path sum | Common | +0.5 | 92.6 | +0.1 | 2.3 | 95.4 | 4.4 | −0.1 | 1.7 | 95.3 |
|  |  | By state | 0.0 | 94.2 | 0.0 | 2.3 | 95.5 | 4.2 | 0.0 | 1.7 | 95.4 |

<!-- /TABLES1 -->

*Bias and root mean squared error (RMSE) in percentage points; coverage of 95% confidence intervals in percent. Curve error: mean area between the estimated and true distribution functions, in weeks. WP: win probability. 2,000 replicates per scenario. Kaplan–Meier: applied to accumulated time. Zhao–Tsiatis: censoring distribution estimated separately for each threshold. One-step: estimator of van der Laan and Hubbard (1999) with the current state as predictor. Weights: one censoring distribution for all patients (common) or one censoring hazard per health state (by state). Wald intervals with influence-function standard errors.*

**Table S2. Performance of eight estimators, 200 patients per arm**

<!-- TABLES2 -->

| Scenario | Estimator | Weights | Bias, 1 y | Cover, 1 y | Bias, 4 y | RMSE, 4 y | Cover, 4 y | Curve error | Bias, WP | RMSE, WP | Cover, WP |
|:------------------------|:-------------------|:---------------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|
| A. Markov, independent censoring | Kaplan–Meier | None | +0.4 | 94.2 | +1.9 | 4.8 | 92.8 | 7.4 | −0.1 | 3.5 | 94.3 |
|  | Zhao–Tsiatis | Common | 0.0 | 95.1 | 0.0 | 4.5 | 94.8 | 7.1 | 0.0 | 3.5 | 94.3 |
|  |  | By state | 0.0 | 94.9 | 0.0 | 4.4 | 95.0 | 7.1 | 0.0 | 3.4 | 95.0 |
|  | One-step | Common | 0.0 | 95.0 | 0.0 | 4.4 | 95.2 | 7.1 | 0.0 | 3.4 | 94.6 |
|  |  | By state | 0.0 | 95.0 | 0.0 | 4.4 | 95.2 | 7.1 | 0.0 | 3.4 | 94.8 |
|  | Markov path sum | None | 0.0 | 94.9 | 0.0 | 3.8 | 94.6 | 6.2 | −0.1 | 3.2 | 94.7 |
|  | Doubly robust path sum | Common | 0.0 | 95.0 | 0.0 | 4.2 | 95.2 | 6.9 | −0.1 | 3.3 | 95.0 |
|  |  | By state | 0.0 | 95.2 | 0.0 | 4.2 | 95.1 | 6.9 | 0.0 | 3.3 | 95.1 |
| B. Frailty, independent censoring | Kaplan–Meier | None | +0.2 | 93.6 | +1.7 | 4.7 | 92.8 | 7.4 | 0.0 | 3.6 | 94.3 |
|  | Zhao–Tsiatis | Common | −0.1 | 93.8 | −0.2 | 4.5 | 94.2 | 7.3 | +0.2 | 3.6 | 94.2 |
|  |  | By state | −0.2 | 93.7 | −0.2 | 4.4 | 94.7 | 7.2 | +0.2 | 3.5 | 94.2 |
|  | One-step | Common | −0.1 | 94.0 | −0.1 | 4.4 | 94.7 | 7.2 | +0.2 | 3.5 | 94.2 |
|  |  | By state | −0.1 | 94.0 | −0.1 | 4.4 | 94.7 | 7.2 | +0.2 | 3.5 | 94.1 |
|  | Markov path sum | None | −0.2 | 93.9 | +1.0 | 4.0 | 94.0 | 7.1 | +0.7 | 3.5 | 93.6 |
|  | Doubly robust path sum | Common | −0.1 | 93.8 | −0.1 | 4.2 | 94.2 | 7.0 | +0.2 | 3.3 | 94.0 |
|  |  | By state | −0.1 | 93.9 | −0.2 | 4.2 | 94.4 | 7.0 | +0.1 | 3.3 | 93.8 |
| C. Markov, state-dependent censoring | Kaplan–Meier | None | +1.5 | 87.9 | +8.1 | 9.3 | 57.4 | 11.9 | −0.4 | 3.6 | 94.2 |
|  | Zhao–Tsiatis | Common | +1.2 | 89.8 | +6.6 | 8.1 | 70.0 | 10.6 | −0.2 | 3.6 | 94.7 |
|  |  | By state | 0.0 | 94.4 | +0.2 | 4.8 | 93.7 | 7.6 | −0.1 | 3.3 | 94.5 |
|  | One-step | Common | +0.3 | 91.7 | +2.0 | 5.4 | 89.0 | 8.0 | −0.4 | 3.6 | 94.0 |
|  |  | By state | +0.1 | 94.2 | +0.3 | 5.0 | 94.0 | 7.7 | −0.1 | 3.5 | 95.1 |
|  | Markov path sum | None | +0.1 | 94.0 | +0.1 | 4.0 | 94.0 | 6.5 | −0.1 | 3.3 | 94.6 |
|  | Doubly robust path sum | Common | +0.1 | 94.2 | +0.2 | 4.4 | 94.6 | 7.2 | −0.1 | 3.3 | 94.1 |
|  |  | By state | +0.1 | 94.1 | +0.2 | 4.5 | 94.4 | 7.4 | −0.1 | 3.3 | 94.5 |
| D. Frailty, state-dependent censoring | Kaplan–Meier | None | +1.4 | 89.4 | +7.7 | 8.8 | 53.8 | 12.3 | −0.8 | 3.5 | 95.0 |
|  | Zhao–Tsiatis | Common | +1.2 | 91.2 | +6.5 | 7.8 | 66.4 | 11.0 | −0.6 | 3.5 | 95.5 |
|  |  | By state | 0.0 | 94.0 | −0.1 | 4.5 | 94.2 | 7.6 | 0.0 | 3.2 | 94.8 |
|  | One-step | Common | +0.2 | 92.3 | +1.7 | 5.0 | 88.6 | 7.8 | −0.2 | 3.4 | 94.7 |
|  |  | By state | +0.1 | 94.3 | +0.1 | 4.8 | 94.1 | 7.6 | 0.0 | 3.3 | 95.4 |
|  | Markov path sum | None | −0.1 | 94.0 | +1.8 | 4.4 | 91.6 | 7.2 | +0.4 | 3.3 | 94.8 |
|  | Doubly robust path sum | Common | −0.1 | 94.3 | +0.8 | 4.2 | 94.0 | 7.1 | −0.1 | 3.1 | 95.0 |
|  |  | By state | +0.1 | 94.3 | 0.0 | 4.4 | 94.3 | 7.4 | 0.0 | 3.1 | 94.8 |
| E. Trial patients, staggered entry | Kaplan–Meier | None | +0.3 | 93.6 | +4.4 | 6.0 | 81.3 | 8.6 | −0.8 | 3.0 | 94.7 |
|  | Zhao–Tsiatis | Common | −0.1 | 94.4 | −0.1 | 4.3 | 95.1 | 7.0 | 0.0 | 3.0 | 95.3 |
|  |  | By state | −0.1 | 94.4 | −0.2 | 3.9 | 94.4 | 6.5 | 0.0 | 2.8 | 95.3 |
|  | One-step | Common | −0.1 | 94.4 | −0.1 | 4.0 | 94.6 | 6.6 | 0.0 | 2.8 | 95.3 |
|  |  | By state | −0.1 | 94.5 | −0.1 | 4.0 | 94.6 | 6.6 | 0.0 | 2.8 | 95.3 |
|  | Markov path sum | None | +1.7 | 85.4 | −0.5 | 3.9 | 94.2 | 6.6 | −0.1 | 2.8 | 95.3 |
|  | Doubly robust path sum | Common | −0.1 | 94.6 | −0.2 | 3.9 | 94.4 | 6.5 | 0.0 | 2.8 | 95.5 |
|  |  | By state | −0.1 | 94.5 | −0.2 | 3.9 | 94.4 | 6.5 | 0.0 | 2.8 | 95.5 |
| F. Trial patients, dropout after recurrence | Kaplan–Meier | None | +2.7 | 76.9 | +17.2 | 17.6 | 0.7 | 26.1 | −3.1 | 4.1 | 78.9 |
|  | Zhao–Tsiatis | Common | +2.0 | 83.6 | +15.0 | 15.5 | 4.8 | 22.8 | −2.8 | 3.9 | 82.3 |
|  |  | By state | −0.1 | 93.5 | +0.1 | 3.7 | 94.6 | 6.9 | 0.0 | 2.8 | 95.2 |
|  | One-step | Common | +0.5 | 88.9 | +5.9 | 7.2 | 64.4 | 10.0 | −1.0 | 3.1 | 91.2 |
|  |  | By state | 0.0 | 93.3 | +0.5 | 4.3 | 94.8 | 7.2 | +0.1 | 2.8 | 95.4 |
|  | Markov path sum | None | +2.0 | 82.6 | −0.2 | 3.6 | 95.4 | 6.8 | −0.2 | 2.8 | 95.0 |
|  | Doubly robust path sum | Common | +0.5 | 91.9 | +0.1 | 3.6 | 95.0 | 6.6 | −0.1 | 2.8 | 95.2 |
|  |  | By state | 0.0 | 93.6 | 0.0 | 3.7 | 95.0 | 6.7 | 0.0 | 2.8 | 95.2 |

<!-- /TABLES2 -->

*Notes as in Table S1.*

**Table S3. Estimated probability of more than 2.5 quality-adjusted years, and largest bias over the whole curve, eight estimators**

<!-- TABLES3 -->

| Scenario | Estimator | Weights | Bias, n = 200 | RMSE, n = 200 | Cover, n = 200 | Largest bias, n = 200 | Bias, n = 500 | RMSE, n = 500 | Cover, n = 500 | Largest bias, n = 500 |
|:----------------------|:--------------------|:---------------|:---------|:---------|:---------|:------------------|:---------|:---------|:---------|:------------------|
| A. Markov, independent censoring | Kaplan–Meier | None | +0.8 | 3.9 | 93.8 | +2.1 (4.2 y) | +0.8 | 2.6 | 92.7 | +2.2 (4.3 y) |
|  | Zhao–Tsiatis | Common | 0.0 | 3.9 | 95.0 | +0.1 (4.7 y) | +0.1 | 2.5 | 94.7 | +0.1 (1.7 y) |
|  |  | By state | 0.0 | 3.9 | 95.2 | −0.1 (2.9 y) | +0.1 | 2.5 | 94.8 | +0.1 (3.8 y) |
|  | One-step | Common | 0.0 | 3.9 | 95.0 | +0.1 (4.7 y) | +0.1 | 2.5 | 94.7 | +0.2 (3.8 y) |
|  |  | By state | 0.0 | 3.9 | 95.0 | +0.1 (4.7 y) | +0.1 | 2.5 | 94.8 | +0.2 (3.8 y) |
|  | Markov path sum | None | 0.0 | 3.6 | 95.4 | 0.0 (0.2 y) | +0.1 | 2.3 | 94.7 | +0.1 (1.9 y) |
|  | Doubly robust path sum | Common | 0.0 | 3.8 | 94.9 | +0.1 (4.2 y) | +0.1 | 2.5 | 94.7 | +0.1 (1.7 y) |
|  |  | By state | 0.0 | 3.8 | 95.0 | +0.1 (4.2 y) | +0.1 | 2.5 | 94.7 | +0.1 (1.7 y) |
| B. Frailty, independent censoring | Kaplan–Meier | None | +0.6 | 3.7 | 94.2 | +2.1 (4.4 y) | +0.8 | 2.4 | 93.8 | +2.4 (4.4 y) |
|  | Zhao–Tsiatis | Common | −0.2 | 3.7 | 94.8 | −0.3 (3.4 y) | +0.1 | 2.3 | 95.2 | +0.1 (4.3 y) |
|  |  | By state | −0.3 | 3.7 | 94.8 | −0.3 (3.2 y) | +0.1 | 2.3 | 95.1 | +0.2 (4.3 y) |
|  | One-step | Common | −0.2 | 3.7 | 94.7 | −0.3 (3.4 y) | +0.1 | 2.3 | 95.0 | +0.2 (4.3 y) |
|  |  | By state | −0.2 | 3.7 | 94.7 | −0.2 (3.4 y) | +0.1 | 2.3 | 95.1 | +0.2 (4.3 y) |
|  | Markov path sum | None | +0.3 | 3.6 | 94.0 | −6.8 (5.0 y) | +0.6 | 2.3 | 94.3 | −6.8 (5.0 y) |
|  | Doubly robust path sum | Common | −0.2 | 3.7 | 94.7 | −0.3 (3.4 y) | +0.1 | 2.3 | 95.1 | +0.1 (4.3 y) |
|  |  | By state | −0.2 | 3.7 | 94.6 | −0.3 (3.4 y) | +0.1 | 2.3 | 94.8 | +0.1 (4.3 y) |
| C. Markov, state-dependent censoring | Kaplan–Meier | None | +3.3 | 5.0 | 83.8 | +9.4 (4.4 y) | +3.3 | 4.0 | 71.6 | +9.2 (4.4 y) |
|  | Zhao–Tsiatis | Common | +2.8 | 4.8 | 87.2 | +7.5 (4.3 y) | +2.8 | 3.7 | 78.6 | +7.3 (4.4 y) |
|  |  | By state | −0.2 | 4.3 | 93.9 | −0.2 (2.6 y) | −0.1 | 2.6 | 94.8 | −0.1 (4.9 y) |
|  | One-step | Common | +0.7 | 4.1 | 91.5 | +2.4 (5.0 y) | +0.7 | 2.6 | 91.8 | +2.4 (5.0 y) |
|  |  | By state | +0.1 | 4.2 | 94.4 | +0.3 (4.0 y) | 0.0 | 2.6 | 95.0 | −0.1 (4.9 y) |
|  | Markov path sum | None | 0.0 | 3.8 | 94.3 | +0.1 (3.9 y) | 0.0 | 2.4 | 95.3 | 0.0 (0.2 y) |
|  | Doubly robust path sum | Common | +0.1 | 4.0 | 94.2 | +0.2 (4.0 y) | 0.0 | 2.5 | 95.0 | −0.1 (4.9 y) |
|  |  | By state | +0.1 | 4.2 | 94.2 | +0.2 (4.0 y) | 0.0 | 2.6 | 95.1 | −0.1 (4.9 y) |
| D. Frailty, state-dependent censoring | Kaplan–Meier | None | +3.2 | 4.8 | 82.3 | +10.2 (4.6 y) | +3.4 | 4.0 | 67.0 | +10.3 (4.6 y) |
|  | Zhao–Tsiatis | Common | +2.7 | 4.6 | 85.9 | +8.4 (4.5 y) | +2.9 | 3.7 | 74.2 | +8.6 (4.6 y) |
|  |  | By state | −0.3 | 4.1 | 94.8 | −0.4 (2.1 y) | 0.0 | 2.5 | 94.3 | +0.2 (4.2 y) |
|  | One-step | Common | +0.5 | 3.9 | 92.1 | +2.0 (5.0 y) | +0.7 | 2.5 | 90.6 | +2.1 (5.0 y) |
|  |  | By state | 0.0 | 4.0 | 94.8 | +0.2 (4.4 y) | +0.1 | 2.5 | 94.6 | +0.3 (4.2 y) |
|  | Markov path sum | None | +0.6 | 3.7 | 94.2 | −6.0 (5.0 y) | +0.8 | 2.4 | 92.2 | −6.0 (5.0 y) |
|  | Doubly robust path sum | Common | +0.1 | 3.7 | 94.7 | +1.1 (5.0 y) | +0.3 | 2.4 | 94.2 | +1.3 (5.0 y) |
|  |  | By state | −0.1 | 4.0 | 94.8 | −0.1 (2.1 y) | +0.1 | 2.5 | 94.5 | +0.2 (4.3 y) |
| E. Trial patients, staggered entry | Kaplan–Meier | None | +1.9 | 4.1 | 91.8 | +4.7 (4.8 y) | +2.1 | 3.2 | 84.8 | +4.8 (4.8 y) |
|  | Zhao–Tsiatis | Common | −0.2 | 3.8 | 95.4 | −0.2 (2.5 y) | 0.0 | 2.5 | 95.6 | +0.1 (4.5 y) |
|  |  | By state | −0.2 | 3.7 | 94.8 | −0.2 (2.5 y) | 0.0 | 2.4 | 95.3 | −0.1 (2.7 y) |
|  | One-step | Common | −0.1 | 3.7 | 94.9 | −0.1 (4.5 y) | 0.0 | 2.4 | 95.2 | +0.1 (3.7 y) |
|  |  | By state | −0.1 | 3.7 | 95.0 | −0.2 (4.5 y) | 0.0 | 2.4 | 95.2 | +0.1 (3.7 y) |
|  | Markov path sum | None | +0.5 | 3.6 | 95.3 | −2.4 (3.7 y) | +0.6 | 2.3 | 93.9 | +2.3 (1.2 y) |
|  | Doubly robust path sum | Common | −0.1 | 3.6 | 95.0 | −0.2 (4.0 y) | 0.0 | 2.4 | 95.2 | +0.1 (0.7 y) |
|  |  | By state | −0.1 | 3.7 | 95.0 | −0.2 (4.0 y) | 0.0 | 2.4 | 95.2 | +0.1 (0.7 y) |
| F. Trial patients, dropout after recurrence | Kaplan–Meier | None | +10.3 | 10.9 | 18.8 | +17.9 (4.6 y) | +10.5 | 10.7 | 0.4 | +18.0 (4.6 y) |
|  | Zhao–Tsiatis | Common | +8.5 | 9.3 | 38.6 | +16.8 (5.0 y) | +8.7 | 9.0 | 5.1 | +16.8 (5.0 y) |
|  |  | By state | −0.6 | 4.3 | 93.0 | −0.7 (2.6 y) | −0.3 | 2.7 | 94.0 | −0.3 (2.6 y) |
|  | One-step | Common | +2.6 | 4.8 | 83.0 | +5.9 (4.0 y) | +2.7 | 3.7 | 73.8 | +5.8 (4.1 y) |
|  |  | By state | 0.0 | 4.2 | 94.0 | +0.5 (3.9 y) | +0.1 | 2.6 | 94.8 | +0.2 (3.1 y) |
|  | Markov path sum | None | +2.0 | 4.3 | 90.6 | +3.1 (2.7 y) | +2.2 | 3.2 | 84.7 | +3.2 (2.7 y) |
|  | Doubly robust path sum | Common | +1.4 | 4.1 | 92.3 | +2.1 (2.7 y) | +1.5 | 2.9 | 90.4 | +2.2 (2.7 y) |
|  |  | By state | 0.0 | 4.2 | 94.2 | +0.1 (3.9 y) | +0.1 | 2.6 | 94.8 | +0.1 (2.4 y) |

<!-- /TABLES3 -->

*Bias, root mean squared error (RMSE) and coverage of 95% confidence intervals in percentage points or percent; n is the number of patients per arm. Largest bias: the bias with the largest absolute value among the 520 thresholds between 0 and 5 years, with its position (Monte Carlo standard error at any threshold at most 0.12 points). Other notes as in Table S1.*

**Table S4. Doubly robust estimator compared with the two existing weighted estimators and their variants**

<!-- TABLES4 -->

| Estimator | Version | Largest bias | 1 y, n = 200 | 2.5 y, n = 200 | 4 y, n = 200 | Curve, n = 200 | 1 y, n = 500 | 2.5 y, n = 500 | 4 y, n = 500 | Curve, n = 500 |
|:-----------------|:------------------------|:---------------|:------------|:------------|:------------|:------------|:------------|:------------|:------------|:------------|
| Zhao–Tsiatis | Weights estimated for each threshold (Table 2) | −0.7 (F, 200) | −0.7 to −0.1 | −3.3 to −0.3 | −4.7 to −0.9 | −2.5 to −1.0 | −0.4 to +0.1 | −3.5 to −0.2 | −3.8 to −0.6 | −2.4 to −1.1 |
|  | One set of weights for all thresholds | −0.3 (B, 200) | −8.4 to −1.0 | −13.1 to −2.7 | −6.1 to −0.9 | −7.0 to −1.7 | −9.3 to −1.1 | −12.4 to −2.2 | −5.7 to −0.7 | −6.6 to −1.6 |
|  | For each threshold, follow-up ends when it is out of reach | −0.7 (F, 200) | −0.7 to −0.1 | −3.3 to −0.3 | −2.0 to −0.2 | −1.5 to −0.5 | −0.4 to +0.1 | −3.5 to −0.2 | −1.9 to 0.0 | −0.9 to −0.3 |
|  | Improved estimator of 1999, outcome so far as auxiliary variable | −1.1 (F, 200) | −1.1 to +0.3 | −3.4 to −0.1 | −4.2 to −0.6 | −2.4 to −0.5 | −0.7 to +0.4 | −3.7 to 0.0 | −2.8 to −0.3 | −1.5 to −0.4 |
| One-step | Prediction from all followed patients in the state (Table S1) | +0.5 (F, 200) | −0.8 to +0.2 | −1.2 to −0.1 | −14.0 to −1.5 | −7.3 to −1.1 | −0.6 to +0.2 | −0.6 to 0.0 | −9.0 to −1.7 | −6.2 to −1.3 |
|  | Prediction from those who have not passed the threshold | +0.9 (F, 200) | −0.6 to 0.0 | −1.7 to +0.1 | −10.7 to −1.2 | −5.9 to −1.1 | −0.5 to +0.1 | −0.6 to −0.1 | −7.7 to −1.1 | −4.0 to −1.1 |
|  | The same, within thirds of the outcome so far | +0.9 (F, 200) | −1.5 to −0.1 | −4.7 to −0.2 | −26.4 to −2.3 | −13.6 to −1.5 | −0.4 to +0.2 | −1.2 to +0.3 | −7.6 to −0.3 | −5.1 to −0.4 |

<!-- /TABLES4 -->

*Difference in error in percent when the doubly robust estimator is used instead of the estimator in the row, range over the six scenarios; negative values favor the doubly robust estimator. Columns 1 y, 2.5 y and 4 y: root mean squared error of the estimated probability above the threshold; curve: mean area between the estimated and the true distribution function; n is the number of patients per arm. All estimators use state-specific weights. Largest bias: over the scenarios, both sample sizes and 520 thresholds, in percentage points (scenario, patients per arm). Monte Carlo standard error of a difference, from the paired replicates: at most 1.5 percentage points for the three probabilities and 0.8 for the curve. The versions are defined in Section S10.*

**Table S5. Days on a ventilator within 28 days, 53 patients with severe COVID-19**

<!-- TABLES5 -->

| Quantity | Kaplan–Meier on ventilator days | Markov path sum | Doubly robust path sum |
|:------------------------------|:----------------------|:----------------------|:----------------------|
| Mean, days | 11.8 (8.8–14.8) | 9.9 (7.3–12.4) | 9.9 (7.3–12.5) |
| Never ventilated, % | 34.0 (21.2–46.7) | 30.0 (17.1–42.9) | 34.1 (21.4–46.9) |
| More than 7 days, % | 56.2 (42.8–69.7) | 53.8 (40.5–67.1) | 52.6 (39.1–66.1) |
| More than 14 days, % | 44.2 (30.0–58.4) | 33.3 (20.3–46.2) | 32.7 (19.7–45.8) |
| All 28 days, % | 19.0 (3.9–34.1) | 7.6 (0.0–16.9) | 11.0 (1.1–20.9) |
| Total for 20 patients, 95th percentile, days |  | 264 (207–320) | 268 (209–323) |

<!-- /TABLES5 -->

*Estimate (95% confidence interval). Markov and doubly robust path sum: Wald intervals with influence-function standard errors; state-specific censoring weights for the doubly robust path sum. Kaplan–Meier: applied to accumulated ventilator days, Greenwood standard errors; this method can be biased and is shown for comparison. Total for 20 patients: from the 20th power of the path sum (doubly robust: sorted distribution), percentile interval from 10,000 bootstrap samples of patients. In 4.8% of these samples a state that was still occupied according to the estimate had nobody under observation before day 28, and its later transitions were set to 0; without these samples the interval for the doubly robust estimate is 210–324 (Section S7).*

**Table S6. Baseline characteristics, colon cancer trial**

<!-- TABLES6 -->

| Characteristic | Observation | Levamisole | Levamisole + 5-FU |
|:--------------------------------------------|:--------------------|:--------------------|:----------------------|
| Patients, n | 315 | 310 | 304 |
| Age, years, mean ± SD | 59.45 ± 11.97 | 60.11 ± 11.65 | 59.70 ± 12.26 |
| Male sex, n (%) | 166 (52.7) | 177 (57.1) | 141 (46.4) |
| Obstruction of colon by tumor, n (%) | 63 (20.0) | 63 (20.3) | 54 (17.8) |
| Perforation of colon, n (%) | 9 (2.9) | 10 (3.2) | 8 (2.6) |
| Adherence to nearby organs, n (%) | 47 (14.9) | 49 (15.8) | 39 (12.8) |
| Positive lymph nodes, median [IQR] | 2.00 [1.00, 5.00] | 2.00 [1.00, 5.00] | 2.00 [1.00, 4.00] |
| More than 4 positive lymph nodes, n (%) | 87 (27.6) | 89 (28.7) | 79 (26.0) |
| Tumor differentiation, n (%) |  |  |  |
|  Well | 27 (8.8) | 37 (12.3) | 29 (9.7) |
|  Moderate | 229 (74.4) | 219 (73.0) | 215 (72.1) |
|  Poor | 52 (16.9) | 44 (14.7) | 54 (18.1) |
| Extent of local spread, n (%) |  |  |  |
|  Submucosa | 8 (2.5) | 3 (1.0) | 10 (3.3) |
|  Muscle | 38 (12.1) | 36 (11.6) | 32 (10.5) |
|  Serosa | 249 (79.0) | 259 (83.5) | 251 (82.6) |
|  Contiguous structures | 20 (6.3) | 12 (3.9) | 11 (3.6) |
| Long time from surgery to registration, n (%) | 91 (28.9) | 80 (25.8) | 76 (25.0) |
| Outcome known through 5 years, n (%) | 309 (98.1) | 308 (99.4) | 298 (98.0) |

<!-- /TABLES6 -->

*Values are mean ± SD, median [IQR] for the number of positive nodes, or n (%). Percentages exclude missing values. The number of nodes and the indicator of more than 4 nodes are shown as distributed; they disagree in 12 patients.*

*Course of the trial.* Within the five years 171, 165 and 115 patients of the three arms had a recurrence and 149, 144 and 111 died. In five patients (two under observation, three under the combination) recurrence and death were recorded on the same day, and we treated them as deaths without a period after recurrence. All 14 censored patients were disease-free at that time. On any day all disease-free patients have the same past. The doubly robust, one-step and Zhao–Tsiatis estimates with state-specific weights therefore coincide in this trial.

**Table S7. Quality-adjusted years within five years, colon cancer trial**

<!-- TABLES7 -->

| Comparison | Quantity | Estimator | Observation | Levamisole | Levamisole + 5-FU |
|:--------------|:------------------------|:----------------|:----------------------|:----------------------|:------------------------|
| One arm | Mean, years | Doubly robust path sum | 3.30 (3.11–3.49) | 3.28 (3.09–3.48) | 3.77 (3.58–3.96) |
|  |  | Markov path sum | 3.30 (3.11–3.49) | 3.28 (3.09–3.48) | 3.77 (3.58–3.96) |
|  | Median, years | Doubly robust path sum | 3.77 (3.02–4.52) | 3.41 (2.88–4.81) | 5.00 (maximum) |
|  |  | Markov path sum | 3.60 (3.04–4.51) | 3.59 (2.90–4.81) | 5.00 (maximum) |
|  | More than 1 year, % | Doubly robust path sum | 85.1 (81.1–89.0) | 86.1 (82.3–90.0) | 89.8 (86.4–93.2) |
|  |  | Markov path sum | 86.7 (83.2–90.3) | 86.7 (83.0–90.3) | 89.7 (86.4–93.0) |
|  | More than 3 years, % | Doubly robust path sum | 56.1 (50.6–61.6) | 52.9 (47.3–58.5) | 69.4 (64.2–74.6) |
|  |  | Markov path sum | 55.8 (50.4–61.2) | 54.3 (48.9–59.6) | 68.5 (63.4–73.6) |
|  | All 5 years, % | Doubly robust path sum | 42.4 (37.0–47.9) | 44.2 (38.6–49.7) | 59.2 (53.6–64.7) |
|  |  | Markov path sum | 42.4 (37.0–47.9) | 44.2 (38.6–49.7) | 59.2 (53.6–64.7) |
|  | Coherence \|φ\| | Doubly robust path sum | 0.49 (0.45–0.53) | 0.48 (0.44–0.52) | 0.55 (0.49–0.61) |
|  |  | Markov path sum | 0.50 (0.46–0.53) | 0.48 (0.44–0.51) | 0.56 (0.50–0.62) |
|  | Phase, years | Doubly robust path sum | 3.50 (3.21–3.78) | 3.46 (3.16–3.76) | 4.18 (3.97–4.38) |
|  |  | Markov path sum | 3.48 (3.19–3.76) | 3.46 (3.16–3.76) | 4.17 (3.96–4.37) |
| Versus observation | Difference in mean, years | Doubly robust path sum | Reference | −0.02 (−0.30 to 0.25) | 0.47 (0.20–0.74) |
|  |  | Markov path sum | Reference | −0.02 (−0.30 to 0.25) | 0.47 (0.20–0.74) |
|  | Better outcome, % | Doubly robust path sum | Reference | 40.8 (36.2–45.5) | 45.5 (40.6–50.4) |
|  |  | Markov path sum | Reference | 40.6 (36.0–45.3) | 45.4 (40.5–50.3) |
|  | Same outcome, % | Doubly robust path sum | Reference | 18.7 (15.4–22.1) | 25.1 (21.1–29.1) |
|  |  | Markov path sum | Reference | 18.8 (15.4–22.1) | 25.1 (21.1–29.1) |
|  | Win probability, % | Doubly robust path sum | Reference | 50.2 (45.9–54.6) | 58.1 (53.9–62.2) |
|  |  | Markov path sum | Reference | 50.0 (45.7–54.4) | 58.0 (53.8–62.2) |
|  | Gain of ≥1 year, % | Doubly robust path sum | Reference | 31.1 (26.9–35.3) | 37.1 (32.5–41.8) |
|  |  | Markov path sum | Reference | 31.1 (26.9–35.3) | 37.3 (32.7–42.0) |
|  | Loss of ≥1 year, % | Doubly robust path sum | Reference | 31.6 (27.3–35.8) | 22.7 (18.9–26.6) |
|  |  | Markov path sum | Reference | 31.4 (27.2–35.7) | 22.7 (18.9–26.5) |
|  | Phase shift, years | Doubly robust path sum | Reference | −0.03 (−0.45 to 0.38) | 0.68 (0.33–1.03) |
|  |  | Markov path sum | Reference | −0.02 (−0.44 to 0.39) | 0.69 (0.34–1.04) |

<!-- /TABLES7 -->

*Estimate (95% confidence interval). Doubly robust estimates use state-specific censoring weights. Wald intervals with influence-function standard errors; median from the sorted distribution function and its sorted pointwise limits (maximum: more than half of the patients reach all five years). Coherence and phase at the half-turn frequency; phase converted to years. Ties count as one half in the win probability. Markov check: <!-- MK7 -->Observation, largest gap 2.3 points, P = 0.090; Levamisole, largest gap 2.3 points, P = 0.092; Levamisole + 5-FU, largest gap 2.1 points, P = 0.030<!-- /MK7 -->.*

**Table S8. Levamisole + 5-FU versus observation under different weights for time after recurrence**

<!-- TABLES8 -->

| Weight of a year after recurrence | Difference in mean, years | Win probability, % | Gain of ≥1 year, % | Loss of ≥1 year, % | Phase shift, years |
|:--------------------------|:--------------------|:--------------------|:--------------------|:--------------------|:--------------------|
| 0 (disease-free time) | 0.63 (0.32–0.93) | 59.0 (54.9–63.2) | 38.3 (33.6–42.9) | 21.4 (17.8–25.1) | 1.06 (0.53–1.58) |
| 0.25 | 0.55 (0.26–0.83) | 58.5 (54.3–62.7) | 37.8 (33.1–42.4) | 22.2 (18.5–25.9) | 0.85 (0.43–1.28) |
| 0.50 (main analysis) | 0.47 (0.20–0.74) | 58.1 (53.9–62.2) | 37.1 (32.5–41.8) | 22.7 (18.9–26.6) | 0.68 (0.33–1.03) |
| 0.75 | 0.38 (0.13–0.64) | 57.7 (53.5–61.9) | 33.8 (29.3–38.4) | 22.1 (18.3–26.0) | 0.53 (0.23–0.84) |
| 1 (survival time) | 0.30 (0.05–0.56) | 55.3 (51.2–59.4) | 32.6 (28.0–37.1) | 21.9 (18.0–25.8) | 0.41 (0.14–0.69) |

<!-- /TABLES8 -->

*Doubly robust estimates with state-specific weights (95% confidence interval).*

**Table S9. Years alive and recorded as normal within five years, cirrhosis trial**

<!-- TABLES9 -->

| Comparison | Quantity | Estimator | Placebo | Prednisone |
|:--------------|:------------------------|:----------------|:------------------------|:------------------------|
| One arm | Mean, years | Doubly robust path sum | 2.08 (1.84–2.33) | 2.45 (2.20–2.71) |
|  |  | Markov path sum | 2.09 (1.84–2.34) | 2.44 (2.19–2.70) |
|  | Median, years | Doubly robust path sum | 1.78 (1.30–2.17) | 2.53 (1.89–3.31) |
|  |  | Markov path sum | 1.86 (1.34–2.20) | 2.50 (1.89–3.05) |
|  | More than 1 year, % | Doubly robust path sum | 62.6 (56.2–69.1) | 65.0 (58.8–71.2) |
|  |  | Markov path sum | 61.6 (55.9–67.4) | 65.6 (59.9–71.2) |
|  | More than 3 years, % | Doubly robust path sum | 33.3 (26.9–39.7) | 46.1 (39.3–52.9) |
|  |  | Markov path sum | 34.3 (28.3–40.4) | 44.6 (38.4–50.9) |
|  | All 5 years, % | Doubly robust path sum | 14.9 (10.2–19.7) | 15.8 (10.8–20.8) |
|  |  | Markov path sum | 7.6 (4.8–10.5) | 11.9 (8.5–15.3) |
|  | Coherence \|φ\| | Doubly robust path sum | 0.44 (0.37–0.50) | 0.37 (0.32–0.43) |
|  |  | Markov path sum | 0.46 (0.41–0.52) | 0.39 (0.35–0.43) |
|  | Phase, years | Doubly robust path sum | 1.81 (1.44–2.17) | 2.46 (1.98–2.94) |
|  |  | Markov path sum | 1.89 (1.54–2.25) | 2.43 (1.97–2.88) |
| Versus placebo | Difference in mean, years | Doubly robust path sum | Reference | 0.37 (0.02–0.73) |
|  |  | Markov path sum | Reference | 0.35 (−0.003 to 0.71) |
|  | Better outcome, % | Doubly robust path sum | Reference | 51.8 (46.3–57.2) |
|  |  | Markov path sum | Reference | 53.0 (47.5–58.5) |
|  | Same outcome, % | Doubly robust path sum | Reference | 6.6 (5.0–8.3) |
|  |  | Markov path sum | Reference | 4.3 (3.2–5.4) |
|  | Win probability, % | Doubly robust path sum | Reference | 55.1 (49.8–60.4) |
|  |  | Markov path sum | Reference | 55.2 (49.7–60.6) |
|  | Gain of ≥1 year, % | Doubly robust path sum | Reference | 39.4 (34.0–44.7) |
|  |  | Markov path sum | Reference | 38.8 (33.5–44.2) |
|  | Loss of ≥1 year, % | Doubly robust path sum | Reference | 29.7 (25.0–34.5) |
|  |  | Markov path sum | Reference | 29.4 (24.6–34.2) |
|  | Phase shift, years | Doubly robust path sum | Reference | 0.65 (0.05–1.26) |
|  |  | Markov path sum | Reference | 0.54 (−0.04 to 1.12) |

<!-- /TABLES9 -->

*Recorded as normal: the last prothrombin value measured at a visit was normal. Methods as in Table S7. Markov check: <!-- MK9 -->Placebo, largest gap 7.4 points, P < 0.001; Prednisone, largest gap 3.8 points, P = 0.292<!-- /MK9 -->.*

*Other estimates for the cirrhosis trial.* Within five years there were 231 recorded changes from normal to low and 278 from low to normal; a change recorded on the day of death (six patients) was not counted. At entry 55% had a low value. Follow-up ended early for 38 of 237 patients on placebo and 59 of 251 on prednisone. For the proportion with a normal value at every visit for five years the calculation without the Markov assumption gave 14.8% for placebo and 15.9% for prednisone (Table 5). The Zhao–Tsiatis and one-step estimators with state-specific weights do not use the Markov assumption either. They gave 15.6% and 15.7% for placebo and 15.2% for prednisone, with standard errors 5–6% larger than those of the doubly robust estimator.

**Table S10. Departures of the doubly robust estimate from a proper distribution**

<!-- TABLES10 -->

| Data set or arm | Lattice values | Values with negative mass, n (%) | Sum of negative mass, % | Largest rise above the running minimum, points | Largest change by rearrangement, points |
|:--------------------|:--------------|:--------------------|:------------------|:----------------------|:----------------------|
| COVID-19 |    29 | 10 (34) | 2.22 | 1.74 | 1.74 |
| Observation | 3,653 | 0 (0) | 0.00 | 0.00 | 0.00 |
| Levamisole | 3,653 | 0 (0) | 0.00 | 0.00 | 0.00 |
| Levamisole + 5-FU | 3,653 | 0 (0) | 0.00 | 0.00 | 0.00 |
| Placebo | 1,827 | 1,085 (59) | 3.54 | 0.16 | 0.16 |
| Prednisone | 1,827 | 1,066 (58) | 4.24 | 0.18 | 0.18 |

<!-- /TABLES10 -->

*Doubly robust estimates with state-specific weights; the total mass is 1 in every arm. Lattice values: values of accumulated time between 0 and the horizon on the grid of the analysis (days in the COVID-19 data and the cirrhosis trial, half days in the colon cancer trial). Rise and change refer to the estimated proportion of patients above a threshold.*

**Table S11. Results for the cirrhosis trial when the changes between two visits are placed differently**

<!-- TABLES11 -->

| Arm | Change between two visits placed | Mean, years | All 5 years, %: Markov | All 5 years, %: doubly robust | All 5 years, %: Kaplan–Meier | Largest absolute difference, points (P) | Hazard ratio |
|:------------|:--------------------------|:----------------|:----------------|:----------------|:----------------|:---------------|:----------------|
| Placebo | At the visit that found it (recorded histories) | 2.08 (1.84–2.33) | 7.6 (4.8–10.5) | 14.9 (10.2–19.7) | 14.8 (10.0–19.5) | 7.4 (< 0.001) | 2.38 (1.62–3.48) |
|  | Midway between the two visits | 2.07 (1.82–2.31) | 7.2 (4.5–9.9) | 14.0 (9.3–18.6) | 13.9 (9.3–18.5) | 6.9 (< 0.001) | 2.23 (1.54–3.23) |
|  | On the day after the earlier visit | 2.04 (1.79–2.29) | 6.9 (4.3–9.6) | 13.6 (9.0–18.2) | 13.6 (9.0–18.2) | 7.3 (< 0.001) | 3.04 (1.96–4.69) |
|  | Wherever the normal time becomes longest | 2.40 (2.14–2.67) | 10.1 (7.1–13.0) | 14.7 (10.0–19.5) | 14.8 (10.0–19.5) | 9.3 (< 0.001) | 1.46 (1.02–2.09) |
|  | Wherever the normal time becomes shortest | 1.72 (1.47–1.97) | 4.8 (2.3–7.2) | 13.9 (9.2–18.6) | 13.6 (9.0–18.2) | 9.2 (< 0.001) | 5.88 (3.57–9.67) |
|  | Not placed (Markov model for states seen only at visits) | 2.08 (1.83–2.28) | 3.0 (1.7–4.4) |  |  |  |  |
| Prednisone | At the visit that found it (recorded histories) | 2.45 (2.20–2.71) | 11.9 (8.5–15.3) | 15.8 (10.8–20.8) | 15.9 (10.9–20.9) | 3.8 (0.292) | 1.45 (0.96–2.18) |
|  | Midway between the two visits | 2.45 (2.19–2.71) | 11.6 (8.3–15.0) | 15.4 (10.5–20.4) | 15.6 (10.6–20.6) | 3.7 (0.258) | 1.46 (0.98–2.18) |
|  | On the day after the earlier visit | 2.41 (2.15–2.68) | 11.5 (8.1–14.8) | 15.7 (10.9–20.6) | 16.1 (11.0–21.1) | 4.2 (0.057) | 1.81 (1.18–2.79) |
|  | Wherever the normal time becomes longest | 2.73 (2.46–2.99) | 13.7 (10.3–17.1) | 15.7 (10.8–20.5) | 15.9 (10.9–20.9) | 11.1 (< 0.001) | 1.11 (0.74–1.66) |
|  | Wherever the normal time becomes shortest | 2.14 (1.88–2.40) | 9.3 (6.0–12.6) | 16.0 (11.0–21.1) | 16.1 (11.0–21.1) | 6.3 (0.003) | 2.85 (1.78–4.56) |
|  | Not placed (Markov model for states seen only at visits) | 2.45 (2.17–2.67) | 5.7 (3.3–8.0) |  |  |  |  |
| Prednisone versus placebo | At the visit that found it (recorded histories) | 0.37 (0.02–0.73) | 4.2 (−0.2 to 8.7) | 0.9 (−6.1 to 7.8) | 1.1 (−5.8 to 8.0) |  |  |
|  | Midway between the two visits | 0.38 (0.02–0.74) | 4.5 (0.2–8.8) | 1.5 (−5.3 to 8.3) | 1.7 (−5.1 to 8.5) |  |  |
|  | On the day after the earlier visit | 0.37 (0.01–0.74) | 4.5 (0.3–8.8) | 2.2 (−4.6 to 8.9) | 2.5 (−4.3 to 9.3) |  |  |
|  | Wherever the normal time becomes longest | 0.32 (−0.05 to 0.70) | 3.6 (−0.9 to 8.2) | 0.9 (−5.8 to 7.7) | 1.1 (−5.8 to 8.0) |  |  |
|  | Wherever the normal time becomes shortest | 0.42 (0.06–0.78) | 4.5 (0.4–8.6) | 2.1 (−4.8 to 9.0) | 2.5 (−4.3 to 9.3) |  |  |
|  | Not placed (Markov model for states seen only at visits) | 0.37 (0.03–0.69) | 2.7 (−0.1 to 5.4) |  |  |  |  |

<!-- /TABLES11 -->

*Estimate (95% confidence interval); prednisone versus placebo: difference in years or percentage points. First five rows of each block: the values describe the histories constructed with the given placement. Mean: years alive and normal within five years, doubly robust path sum with state-specific weights. All 5 years: alive and normal without interruption for five years, by the Markov path sum, the doubly robust path sum and the Kaplan–Meier estimate of the time to the first low value or death. Largest absolute difference: between the two path sums with common weights, over all thresholds, with the P value of the Markov check. Hazard ratio, an average over follow-up: change from normal to low after a return from a low value versus normal since entry. Last row of each block: Markov model for states seen only at visits; it estimates the time and the proportion with a normal index at all times, also between the visits. Definitions are in Section S7.*

**Table S12. Low value at the next visit after a normal value, by the values at earlier visits, cirrhosis trial**

<!-- TABLES12 -->

| Arm | Values at earlier visits | Pairs of visits (patients) | Low value at the next visit, n (%) | Index at the first visit, median | Months to the next visit, median | Odds ratio, adjusted for time | Odds ratio, also adjusted for the index |
|:------------|:----------------------|:--------------|:----------------|:-------------|:-------------|:-----------------|:-----------------|
| Placebo | All normal | 355 (103) | 50 (14.1) | 93 | 5.5 | Reference | Reference |
|  | One low value or more | 246 (91) | 75 (30.5) | 82 | 9.5 | 3.95 (2.40–6.51) | 3.00 (1.78–5.05) |
| Prednisone | All normal | 374 (98) | 45 (12.0) | 99 | 5.2 | Reference | Reference |
|  | One low value or more | 314 (103) | 66 (21.0) | 90 | 7.5 | 1.97 (1.22–3.17) | 1.56 (0.97–2.50) |

<!-- /TABLES12 -->

*Pairs of consecutive visits within five years, the first with a normal value. Odds ratios (95% confidence interval) from logistic regression with generalized estimating equations, independence working correlation and robust standard errors clustered by patient, adjusted for time since randomization and for the time between the two visits; last column also for the index at the first visit (Section S7).*

## References

Andersen, P. K., L. S. Hansen, and N. Keiding. 1991. Assessing the influence of reversible disease indicators on survival. *Statistics in Medicine* 10 (7):1061–67. doi:10.1002/sim.4780100706.

Attard, C. L., J. A. Maroun, K. Alloul, D. T. Grima, and L. M. Bernard. 2010. Cost-effectiveness of oxaliplatin in the adjuvant treatment of colon cancer in Canada. *Current Oncology* 17 (1):17–24. doi:10.3747/co.v17i1.436.

Beckermann, B. 2000. The condition number of real Vandermonde, Krylov and positive definite Hankel matrices. *Numerische Mathematik* 85 (4):553–77. doi:10.1007/PL00005392.

Christensen, E., P. Schlichting, L. Fauerholdt, E. Juhl, H. Poulsen, and N. Tygstrup. 1985. Changes of laboratory variables with time in cirrhosis: Prognostic and therapeutic significance. *Hepatology* 5 (5):843–53. doi:10.1002/hep.1840050523.

Gelber, R. D., R. S. Gelman, and A. Goldhirsch. 1989. A quality-of-life-oriented endpoint for comparing therapies. *Biometrics* 45 (3):781–95. doi:10.2307/2531683.

Hazard, D., K. Kaier, M. von Cube, M. Grodd, L. Bugiera, J. Lambert, and M. Wolkewitz. 2020. Joint analysis of duration of ventilation, length of intensive care, and mortality of COVID-19 patients: A multistate approach. *BMC Medical Research Methodology* 20 (1):206. doi:10.1186/s12874-020-01082-z.

Jackson, C. H. 2011. Multi-state models for panel data: The msm package for R. *Journal of Statistical Software* 38 (8):1–29. doi:10.18637/jss.v038.i08.

Khalil, H. 2018. Weighted estimators for the survival and cumulative hazard functions of quality adjusted lifetime. Master’s thesis, Arab American University.

Lee, J. Y., M. Ock, M.-W. Jo, W.-S. Son, H.-J. Lee, S.-H. Kim, H. J. Kim, and J. L. Lee. 2017. Estimating utility weights and quality-adjusted life year loss for colorectal cancer-related health states in Korea. *Scientific Reports* 7 (1):5571. doi:10.1038/s41598-017-06004-6.

Lin, D. Y., L. J. Wei, and Z. Ying. 1993. Checking the Cox model with cumulative sums of martingale-based residuals. *Biometrika* 80 (3):557–72. doi:10.1093/biomet/80.3.557.

Mao, L. 2026a. Aalen–Johansen as an augmented IPCW estimator. arXiv preprint arXiv:2611.32026.

Mao, L. 2026b. Conformal prediction for censored life history data. arXiv preprint arXiv:2611.15724.

Rizopoulos, D. 2010. JM: An R package for the joint modelling of longitudinal and time-to-event data. *Journal of Statistical Software* 35 (9):1–33. doi:10.18637/jss.v035.i09.

Robins, J. M., and A. Rotnitzky. 1992. Recovery of information and adjustment for dependent censoring using surrogate markers. In *AIDS epidemiology: Methodological issues*, ed. N. P. Jewell, K. Dietz, and V. T. Farewell, 297–331. Boston, MA: Birkhäuser. doi:10.1007/978-1-4757-1229-2_14.

Rytgaard, H. C., T. A. Gerds, and M. J. van der Laan. 2022. Continuous-time targeted minimum loss-based estimation of intervention-specific mean outcomes. *The Annals of Statistics* 50 (5):2469–91. doi:10.1214/21-AOS2114.

van der Laan, M. J., and A. Hubbard. 1999. Locally efficient estimation of the quality-adjusted lifetime distribution with right-censored data and covariates. *Biometrics* 55 (2):530–36. doi:10.1111/j.0006-341X.1999.00530.x.

Wang, J. 2001. Estimation of quality adjusted survival functions and mean lifetime medical cost. PhD diss., Southern Illinois University at Carbondale.

Zhao, H., and A. A. Tsiatis. 1997. A consistent estimator for the distribution of quality adjusted survival time. *Biometrika* 84 (2):339–48. doi:10.1093/biomet/84.2.339.

Zhao, H., and A. A. Tsiatis. 1999. Efficient estimation of the distribution of quality-adjusted survival time. *Biometrics* 55 (4):1101–7. doi:10.1111/j.0006-341X.1999.01101.x.
