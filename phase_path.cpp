// Phase-weighted path integral over patient histories (multi-state data on an integer time grid)
//
// A sojourn (x, e, f, to) means: state x during (e, f], transition x -> to at the end of day f (to = 0: end of observation).
// Within a day the order is: reward of the occupied state, then transitions, then censoring.
// Arrays are stored column-major: Y[x + K*d], dL[x + K*y + K*K*d], d = 0..m.
#include <Rcpp.h>
#include <complex>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
// [[Rcpp::plugins(openmp)]]
using namespace Rcpp;
typedef std::complex<double> cd;
static inline cd mul(const cd &a, const cd &b) {
  return cd(a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real());
}
static inline cd phase(double t) { return cd(std::cos(t), std::sin(t)); }

// Nelson-Aalen increments (off-diagonal) and numbers at risk
// [[Rcpp::export]]
List na_increments(IntegerVector state, IntegerVector entry, IntegerVector exit, IntegerVector to, NumericVector w, int K, int m) {
  NumericVector Y(K * (m + 1)), dL(K * K * (m + 1));
  std::vector<double> diff(K * (m + 2), 0.0);
  int S = state.size();
  for (int s = 0; s < S; s++) {
    int x = state[s] - 1;
    if (exit[s] <= entry[s]) continue;
    diff[x + K * (entry[s] + 1)] += w[s];
    diff[x + K * (exit[s] + 1)] -= w[s];
    if (to[s] > 0) dL[x + K * (to[s] - 1) + K * K * exit[s]] += w[s];
  }
  for (int x = 0; x < K; x++) {
    double cum = 0;
    for (int d = 0; d <= m; d++) { cum += diff[x + K * d]; Y[x + K * d] = std::fabs(cum) < 1e-9 ? 0 : cum; }
  }
  for (int d = 1; d <= m; d++) for (int x = 0; x < K; x++) for (int y = 0; y < K; y++) {
    double &v = dL[x + K * y + K * K * d];
    if (v > 0) v /= Y[x + K * d];
  }
  return List::create(_["Y"] = Y, _["dL"] = dL);
}

// Censoring hazard increments by state; risk set on day d = under observation and not absorbed after the transitions of day d.
// by_state = false: one hazard for all states.  If everyone at risk in a state is censored on one day, the hazard pooled over states is
// used there (0 if that is also 1); `subst` counts these state-days.
// [[Rcpp::export]]
List censor_hazard(IntegerVector state, IntegerVector entry, IntegerVector exit, IntegerVector to, NumericVector w,
                   LogicalVector absorbing, int K, int m, bool by_state) {
  std::vector<double> diff(K * (m + 2), 0.0), ev(K * (m + 1), 0.0);
  int S = state.size(), subst = 0;
  for (int s = 0; s < S; s++) {
    int x = state[s] - 1;
    if (absorbing[x]) continue;
    int a = std::max(entry[s], 1), b = std::min(to[s] > 0 ? exit[s] - 1 : exit[s], m - 1);
    if (b < a) continue;
    diff[x + K * a] += w[s]; diff[x + K * (b + 1)] -= w[s];
    if (to[s] == 0 && exit[s] < m) ev[x + K * exit[s]] += w[s];
  }
  NumericVector lam(K * (m + 1)), risk(K * (m + 1));
  LogicalVector pooled(K * (m + 1));
  std::vector<double> cum(K, 0.0);
  for (int d = 0; d <= m; d++) {
    double R = 0, E = 0;
    for (int x = 0; x < K; x++) { cum[x] += diff[x + K * d]; risk[x + K * d] = std::fabs(cum[x]) < 1e-9 ? 0 : cum[x]; R += cum[x]; E += ev[x + K * d]; }
    double all = E < R - 1e-9 ? E / R : 0.0;
    for (int x = 0; x < K; x++) {
      double num = ev[x + K * d], den = cum[x];
      bool none = num > 0 && num >= den - 1e-9;
      if (by_state && none) subst++;
      pooled[x + K * d] = !by_state || none;
      lam[x + K * d] = pooled[x + K * d] ? all : (num > 0 ? num / den : 0.0);
    }
    if (!by_state && E > 0 && E >= R - 1e-9) subst++;
  }
  return List::create(_["lam"] = lam, _["risk"] = risk, _["pooled"] = pooled, _["subst"] = subst);
}

// Path sum: psi_u(m), one row per u and one column per final state.  Real part of `expo` is a real tilt (0 = pure phase).
// [[Rcpp::export]]
ComplexMatrix path_sum(NumericVector dL, NumericVector r, NumericMatrix c, NumericVector pi0, NumericVector u, int m,
                       double tilt = 0.0, int threads = 1) {
  int K = r.size(), nu = u.size();
  std::vector<cd> out(nu * K);
  const double *L = dL.begin(), *R = r.begin(), *C = c.begin(), *P0 = pi0.begin(), *U = u.begin();
#pragma omp parallel for num_threads(threads) schedule(static)
  for (int j = 0; j < nu; j++) {
    cd z = tilt == 0.0 ? cd(0, U[j]) : cd(U[j] * tilt, 0);        // tilt != 0: weights exp(tilt*u*A), real
    std::vector<cd> psi(K), nxt(K), E(K), J(K * K);
    for (int x = 0; x < K; x++) { psi[x] = P0[x]; E[x] = std::exp(z * R[x]); for (int y = 0; y < K; y++) J[x + K * y] = std::exp(z * C[x + K * y]); }
    for (int d = 1; d <= m; d++) {
      const double *Ld = L + (size_t)K * K * d;
      for (int x = 0; x < K; x++) { psi[x] = mul(psi[x], E[x]); nxt[x] = psi[x]; }
      for (int x = 0; x < K; x++) for (int y = 0; y < K; y++) {
        double h = Ld[x + K * y];
        if (y != x && h > 0) { nxt[x] -= h * psi[x]; nxt[y] += h * mul(psi[x], J[x + K * y]); }
      }
      psi.swap(nxt);
    }
    for (int x = 0; x < K; x++) out[j + nu * x] = psi[x];
  }
  ComplexMatrix res(nu, K);
  for (int i = 0; i < nu * K; i++) { Rcomplex q; q.r = out[i].real(); q.i = out[i].imag(); res[i] = q; }
  return res;
}

// Same quantity without complex numbers: joint law of (X(m), A) by propagating the whole lattice of accumulated values
// [[Rcpp::export]]
NumericMatrix real_recursion(NumericVector dL, IntegerVector r, NumericVector pi0, int m, int N) {
  int K = r.size();
  std::vector<double> p(K * N, 0.0), q(K * N);
  for (int x = 0; x < K; x++) p[x] = pi0[x];
  for (int d = 1; d <= m; d++) {
    std::fill(q.begin(), q.end(), 0.0);
    for (int a = 0; a < N; a++) for (int x = 0; x < K; x++) { double v = p[x + K * a]; if (v != 0) q[x + K * (a + r[x])] += v; }
    p = q;
    const double *Ld = dL.begin() + (size_t)K * K * d;
    for (int x = 0; x < K; x++) for (int y = 0; y < K; y++) { double h = Ld[x + K * y]; if (y != x && h > 0) for (int a = 0; a < N; a++) { double v = q[x + K * a] * h; p[x + K * a] -= v; p[y + K * a] += v; } }
  }
  NumericMatrix out(K, N);
  std::copy(p.begin(), p.end(), out.begin());
  return out;
}

// Plug-in and doubly robust estimator with influence functions, for every frequency (u[0] must be 0).
// Sojourns must be sorted by subject (0-based id) and entry.  a0 = outcome accumulated before the sojourn.
// lamC, riskC, poolC: output of censor_hazard.  The doubly robust estimator is computed as B_x(0) plus the weighted daily increments of
// exp(iu A(0,d)) B(d).  Its influence function has three parts: the subject's own summand, the estimation of the transition
// probabilities and the estimation of the censoring hazards (Supplement S7).
// parts = true: also the doubly robust minus the plug-in estimate by type of transition, part[frequency, x, y] (the terms of Theorem 1 for one x and one y).
// [[Rcpp::export]]
List phase_estimate(IntegerVector id, IntegerVector state, IntegerVector entry, IntegerVector exit, IntegerVector to, NumericVector a0,
                    int n, NumericVector Y, NumericVector dL, NumericVector pi0, NumericVector r, NumericMatrix c, LogicalVector absorbing,
                    NumericVector lamC, NumericVector riskC, LogicalVector poolC, NumericVector u, int m, bool dr = true, bool infl = true, int threads = 1, bool parts = false) {
  int K = r.size(), nu = u.size(), S = state.size();
  std::vector<cd> phi(nu), phiD(nu), IF(infl ? (size_t)n * nu : 1), IFD(dr && infl ? (size_t)n * nu : 1), part(dr && parts ? (size_t)nu * K * K : 1);
  const double *L = dL.begin(), *R = r.begin(), *C = c.begin(), *P0 = pi0.begin(), *U = u.begin(), *Yp = Y.begin(), *lc = lamC.begin(), *rc = riskC.begin();
  std::vector<int> I(id.begin(), id.end()), X(state.begin(), state.end()), E0(entry.begin(), entry.end()), F(exit.begin(), exit.end()), T(to.begin(), to.end()), pc(poolC.begin(), poolC.end());
  std::vector<double> A0(a0.begin(), a0.end()), occ(K * (m + 1), 0.0);
  std::vector<bool> ab(K);
  for (int x = 0; x < K; x++) ab[x] = absorbing[x];
  // days a..b at the end of which the subject may be censored in this sojourn; Gx = censoring survival after day d in a fixed state;
  // Gi = subject-specific survival before day a, Gend = after day b
  std::vector<int> a(S), b(S);
  std::vector<double> Gx(K * (m + 1), 1.0), Gi(S, 1.0), Gend(S, 1.0);
  if (dr) {
    for (int x = 0; x < K; x++) for (int d = 1; d <= m; d++) Gx[x + K * d] = Gx[x + K * (d - 1)] * (1.0 - lc[x + K * d]);
    double g = 1.0;
    for (int s = 0; s < S; s++) {
      if (s == 0 || I[s] != I[s - 1]) g = 1.0;
      Gi[s] = g;
      int x = X[s] - 1;
      a[s] = std::max(E0[s], 1); b[s] = ab[x] ? a[s] - 1 : std::min(T[s] > 0 ? F[s] - 1 : F[s], m - 1);
      if (b[s] >= a[s]) g *= Gx[x + K * b[s]] / Gx[x + K * (a[s] - 1)];
      Gend[s] = g;
    }
  }
#pragma omp parallel for num_threads(threads) schedule(static)
  for (int j = 0; j < nu; j++) {
    double uj = U[j];
    std::vector<cd> E(K), J(K * K), B(K * (m + 1)), Z(K * (m + 1)), psi(K), nxt(K), g(K * (m + 1)), H(K * (m + 1));
    for (int x = 0; x < K; x++) { E[x] = phase(uj * R[x]); for (int y = 0; y < K; y++) J[x + K * y] = phase(uj * C[x + K * y]); B[x + K * m] = 1.0; }
    auto xi = [&](int x, int y, int d) { return mul(J[x + K * y], B[y + K * d]) - B[x + K * d]; };
    // backward amplitude B_x(u; d) = E[exp(iu A(d, m)) | X(d) = x], and Z = sum_y dL_xy xi_xy
    for (int d = m; d >= 1; d--) {
      const double *Ld = L + (size_t)K * K * d;
      for (int x = 0; x < K; x++) {
        cd v = 0;
        for (int y = 0; y < K; y++) { double h = Ld[x + K * y]; if (y != x && h > 0) v += h * xi(x, y, d); }
        Z[x + K * d] = v;
        B[x + K * (d - 1)] = mul(E[x], B[x + K * d] + v);
      }
    }
    cd ph = 0;
    for (int x = 0; x < K; x++) ph += P0[x] * B[x];
    phi[j] = ph;
    // one forward pass: amplitude before the transitions of each day, starting from psi and with a source added after each day;
    // g = amplitude * n / Y, H = running sum of g * Z
    auto forward = [&](const std::vector<cd> *source) {
      for (int d = 1; d <= m; d++) {
        const double *Ld = L + (size_t)K * K * d;
        for (int x = 0; x < K; x++) { psi[x] = mul(psi[x], E[x]); nxt[x] = psi[x]; }
        for (int x = 0; x < K; x++) {
          double yx = Yp[x + K * d];
          if (!source && j == 0) occ[x + K * d] = psi[x].real();
          g[x + K * d] = yx > 0 ? psi[x] * ((double)n / yx) : cd(0, 0);
          H[x + K * d] = H[x + K * (d - 1)] + mul(g[x + K * d], Z[x + K * d]);
          for (int y = 0; y < K; y++) { double h = Ld[x + K * y]; if (y != x && h > 0) { nxt[x] -= h * psi[x]; nxt[y] += h * mul(psi[x], J[x + K * y]); } }
        }
        if (source && d < m) for (int x = 0; x < K; x++) nxt[x] += (*source)[x + K * d];
        psi.swap(nxt);
      }
    };
    // contribution of the observed minus expected transitions of a sojourn, weighted by g
    auto resid = [&](int s) {
      int x = X[s] - 1; cd v = H[x + K * E0[s]] - H[x + K * F[s]];
      if (T[s] > 0) v += mul(g[x + K * F[s]], xi(x, T[s] - 1, F[s]));
      return v;
    };
    if (infl || j == 0) {
      for (int x = 0; x < K; x++) psi[x] = P0[x];
      forward(nullptr);
    }
    if (infl) for (int s = 0; s < S; s++) IF[I[s] + (size_t)n * j] += (s == 0 || I[s] != I[s - 1] ? B[X[s] - 1] - ph : cd(0, 0)) + resid(s);
    if (dr) {
      std::vector<cd> V(K * (m + 1)), cs(S), jump(S), D(n);
      for (int x = 0; x < K; x++) for (int d = 1; d <= m; d++) V[x + K * d] = V[x + K * (d - 1)] + mul(phase(uj * R[x] * d), Z[x + K * d]) / Gx[x + K * (d - 1)];
      for (int s = 0; s < S; s++) {
        int x = X[s] - 1;
        if (s == 0 || I[s] != I[s - 1]) D[I[s]] = B[x];
        if (ab[x]) continue;
        cs[s] = phase(uj * (A0[s] - R[x] * E0[s])) * (Gx[x + K * (a[s] - 1)] / Gi[s]);
        if (T[s] > 0) jump[s] = mul(phase(uj * (A0[s] + R[x] * (F[s] - E0[s]))), xi(x, T[s] - 1, F[s])) / Gend[s];
        D[I[s]] += jump[s] - mul(cs[s], V[x + K * F[s]] - V[x + K * E0[s]]);
      }
      cd mean = 0;
      for (int i = 0; i < n; i++) mean += D[i] / (double)n;
      phiD[j] = mean;
      if (parts) for (int x = 0; x < K; x++) for (int y = 0; y < K; y++) {
        if (ab[x] || y == x) continue;
        std::vector<cd> W(m + 1);
        for (int d = 1; d <= m; d++) { double h = L[x + K * y + (size_t)K * K * d]; W[d] = W[d - 1]; if (h > 0) W[d] += mul(phase(uj * R[x] * d), xi(x, y, d)) * (h / Gx[x + K * (d - 1)]); }
        cd v = 0;
        for (int s = 0; s < S; s++) if (X[s] - 1 == x) { v -= mul(cs[s], W[F[s]] - W[E0[s]]); if (T[s] - 1 == y) v += jump[s]; }
        part[j + (size_t)nu * (x + K * y)] = v / (double)n;
      }
      if (infl) {
        // CC, KK: sums over the subjects at risk of censoring at the end of day d of cs and of the constant part of their future increments
        std::vector<cd> CC(K * (m + 2)), KK(K * (m + 2)), WC(K * (m + 1)), src(K * (m + 1)), tc(K * (m + 1)), tp(m + 1), PC(K * (m + 1));
        cd rem = 0;
        for (int s = S - 1; s >= 0; s--) {
          if (s == S - 1 || I[s] != I[s + 1]) rem = 0;
          int x = X[s] - 1;
          if (ab[x]) continue;
          cd ks = rem + jump[s] - mul(cs[s], V[x + K * F[s]]);
          if (b[s] >= a[s]) {
            CC[x + K * a[s]] += cs[s]; CC[x + K * (b[s] + 1)] -= cs[s]; KK[x + K * a[s]] += ks; KK[x + K * (b[s] + 1)] -= ks;
            if (T[s] == 0 && F[s] < m) WC[x + K * F[s]] += cs[s];
          }
          rem += jump[s] - mul(cs[s], V[x + K * F[s]] - V[x + K * E0[s]]);
        }
        for (int d = 1; d < m; d++) {
          double all = 0, lp = 0; cd sum = 0;
          for (int x = 0; x < K; x++) all += rc[x + K * d];
          for (int x = 0; x < K; x++) {
            CC[x + K * d] += CC[x + K * (d - 1)]; KK[x + K * d] += KK[x + K * (d - 1)];
            if (rc[x + K * d] <= 0) continue;
            double l = lc[x + K * d], q = 1.0 / (1.0 - l);
            cd fut = (mul(V[x + K * d], CC[x + K * d]) + KK[x + K * d]) * q;                                   // derivative with respect to the censoring hazard
            if (pc[x + K * d]) { sum += fut; lp = l; } else tc[x + K * d] = fut / rc[x + K * d];
            src[x + K * d] = mul(phase(uj * R[x] * d), WC[x + K * d] - l * CC[x + K * d]) * (q / (n * Gx[x + K * (d - 1)]));  // coefficient of B_x(d) in the mean of D
          }
          if (all > 0) tp[d] = sum / all;
          for (int x = 0; x < K; x++) PC[x + K * d] = PC[x + K * (d - 1)] + lc[x + K * d] * tc[x + K * d] + lp * tp[d];
        }
        std::fill(psi.begin(), psi.end(), cd(0, 0));
        forward(&src);
        for (int i = 0; i < n; i++) IFD[i + (size_t)n * j] = D[i] - mean;
        for (int s = 0; s < S; s++) {
          int x = X[s] - 1; cd v = resid(s);
          if (b[s] >= a[s]) {
            v -= PC[x + K * b[s]] - PC[x + K * (a[s] - 1)];
            if (T[s] == 0 && F[s] < m) v += tc[x + K * F[s]] + tp[F[s]];
          }
          IFD[I[s] + (size_t)n * j] += v;
        }
      }
    }
  }
  auto vec = [](const std::vector<cd> &z) { ComplexVector v(z.size()); for (size_t i = 0; i < z.size(); i++) { v[i].r = z[i].real(); v[i].i = z[i].imag(); } return v; };
  ComplexVector rIF = vec(IF), rIFD = vec(IFD), rP = vec(part);
  if (infl) rIF.attr("dim") = Dimension(n, nu);
  if (infl && dr) rIFD.attr("dim") = Dimension(n, nu);
  return List::create(_["phi"] = vec(phi), _["phi_dr"] = vec(phiD), _["IF"] = rIF, _["IF_dr"] = rIFD, _["part"] = rP, _["occ"] = NumericVector(occ.begin(), occ.end()));
}

// Simulate histories on the time grid.  H = K x K per-step transition probabilities; worsen[x,y] = 1 if the transition
// probability is multiplied by the subject's frailty; cens = per-step censoring probability by state.
// [[Rcpp::export]]
DataFrame sim_history(IntegerVector start, NumericMatrix H, IntegerMatrix worsen, NumericVector frailty, NumericVector cens, LogicalVector absorbing, int m) {
  int n = start.size(), K = H.nrow();
  std::vector<int> id, st, en, ex, to;
  for (int i = 0; i < n; i++) {
    int x = start[i] - 1, e = 0; bool open = !absorbing[x];
    for (int d = 1; d <= m && open; d++) {
      double v = R::unif_rand(), cum = 0; int y = -1;
      for (int k = 0; k < K && y < 0; k++) if (k != x) { cum += H(x, k) * (worsen(x, k) ? frailty[i] : 1.0); if (v < cum) y = k; }
      if (y >= 0) { id.push_back(i); st.push_back(x + 1); en.push_back(e); ex.push_back(d); to.push_back(y + 1); x = y; e = d; if (absorbing[x]) { open = false; break; } }
      if (d < m && R::unif_rand() < cens[x]) { id.push_back(i); st.push_back(x + 1); en.push_back(e); ex.push_back(d); to.push_back(0); open = false; }
    }
    if (open) { id.push_back(i); st.push_back(x + 1); en.push_back(e); ex.push_back(m); to.push_back(0); }
  }
  return DataFrame::create(_["id"] = id, _["state"] = st, _["entry"] = en, _["exit"] = ex, _["to"] = to);
}

// Zhao-Tsiatis form of the estimator of P(A >= k), k = 1..L, with one set of censoring weights for all k (= doubly robust estimator without
// the future): a subject enters with the censoring weight of the day on which A reaches k.  Also returns influence functions, with estimated
// weights, of the linear functionals with coefficients Q (L x q).
// [[Rcpp::export]]
List zhao_tsiatis(IntegerVector id, IntegerVector state, IntegerVector entry, IntegerVector exit, IntegerVector to, IntegerVector r, LogicalVector absorbing,
                  NumericVector lam, int n, int m, bool by_state, NumericMatrix Q) {
  int S = state.size(), K = r.size(), Lk = Q.nrow(), q = Q.ncol();
  NumericVector surv(Lk); NumericMatrix IF(n, q);
  std::vector<double> T((size_t)n * (m + 1) * q, 0.0), num((size_t)q * K * (m + 1), 0.0), den(K * (m + 1), 0.0);
  std::vector<int> g((size_t)n * (m + 1), -1), cens(n, -1);
  int a = 0; double w = 1;
  for (int s = 0; s < S; s++) {
    int i = id[s], x = state[s] - 1;
    if (s == 0 || id[s - 1] != i) { a = 0; w = 1; }
    for (int d = entry[s]; d <= exit[s]; d++) {
      if (d > entry[s]) for (int k = a; k < std::min(a + r[x], Lk); k++) { surv[k] += w / n; for (int h = 0; h < q; h++) T[i + n * (d + (size_t)(m + 1) * h)] += w * Q(k, h); }
      if (d > entry[s]) a += r[x];
      bool risk = !absorbing[x] && d >= 1 && d < m && (d < exit[s] || to[s] == 0);          // may be censored at the end of day d
      if (risk) { g[i + (size_t)n * d] = by_state ? x : 0; if (d == exit[s]) cens[i] = d; else w /= 1.0 - lam[x + K * d]; }
    }
  }
  for (int i = 0; i < n; i++) for (int h = 0; h < q; h++) {
    double cum = 0;                                                                              // T becomes the total weighted contribution after day d
    for (int d = m; d >= 0; d--) { double &t = T[i + n * (d + (size_t)(m + 1) * h)], z = t; t = cum; cum += z; int y = g[i + (size_t)n * d]; if (y >= 0) num[h + q * (y + (size_t)K * d)] += t; }
    IF(i, h) = cum;
  }
  for (int d = 0; d <= m; d++) for (int i = 0; i < n; i++) { int y = g[i + (size_t)n * d]; if (y >= 0) den[y + K * d] += 1; }
  for (int h = 0; h < q; h++) {
    double mean = 0; for (int i = 0; i < n; i++) mean += IF(i, h) / n;
    for (int i = 0; i < n; i++) {
      IF(i, h) -= mean;
      for (int d = 1; d < m; d++) { int y = g[i + (size_t)n * d]; if (y >= 0) { double l = lam[y + K * d]; IF(i, h) += num[h + q * (y + (size_t)K * d)] / (den[y + K * d] * (1.0 - l)) * ((cens[i] == d) - l); } }
    }
  }
  return List::create(_["surv"] = surv, _["IF"] = IF);
}

// Original Zhao-Tsiatis estimator (1997) of P(A > k), k = 0..L-1, as described by van der Laan and Hubbard (1999, p. 535): the censoring
// distribution is estimated separately for every k, from the follow-up until A passes k (first day with A > k; the reward of a day is earned
// before a censoring at its end).  by_state (extension): one censoring hazard per state instead of one for all patients.  known (modification
// attributed to Wang, 2001): the follow-up used for k also ends when k is out of reach, that is, when the outcome so far plus the remaining days
// times the largest reward among the states that can still be reached (by transitions seen in the data) is at most k.  improved: estimator (4) of
// Zhao and Tsiatis (1999), which adds the censoring residuals weighted by an auxiliary variable, the outcome accumulated so far (e_i in their notation).
// IF: influence functions, with estimated weights, of sum_k Q(k, h) P(A > k).
// [[Rcpp::export]]
List zhao_tsiatis_refit(IntegerVector id, IntegerVector state, IntegerVector entry, IntegerVector exit, IntegerVector to, IntegerVector r, LogicalVector absorbing,
                        int n, int m, bool by_state, NumericMatrix Q, bool known = false, bool improved = false) {
  int S = state.size(), K = r.size(), q = Q.ncol(), top = std::min((int)Q.nrow(), max(r) * m);                       // A <= top always
  std::vector<int> st((size_t)n * (m + 1), -1), acc((size_t)n * (m + 1), 0), lim((size_t)n * (m + 1), 0), cens(n, -1), total(n, 0);
  std::vector<int> best(r.begin(), r.end());                                                           // largest reward among the states that can still be reached
  for (int j = 0; j < K; j++) for (int s = 0; s < S; s++) if (to[s] > 0) best[state[s] - 1] = std::max(best[state[s] - 1], best[to[s] - 1]);
  int a = 0;
  for (int s = 0; s < S; s++) {
    int i = id[s], x = state[s] - 1;
    if (s == 0 || id[s - 1] != i) a = 0;
    for (int d = entry[s]; d <= exit[s]; d++) {
      if (d > entry[s]) a += r[x];
      if (!absorbing[x] && d >= 1 && d < m && (d < exit[s] || to[s] == 0)) { size_t c = i + (size_t)n * d; st[c] = by_state ? x : 0; acc[c] = a; lim[c] = a + best[x] * (m - d); if (d == exit[s]) cens[i] = d; }
    }
    total[i] = a;
  }
  // cells: patients at risk of censoring at the end of a day, by state, sorted by the outcome so far; only days on which somebody is censored
  std::vector<bool> any(m + 1, false);
  for (int i = 0; i < n; i++) if (cens[i] > 0) any[cens[i]] = true;
  std::vector<std::vector<int>> who; std::vector<int> day;
  for (int d = 1; d < m; d++) if (any[d]) for (int x = 0; x < (by_state ? K : 1); x++) {
    std::vector<int> v;
    for (int i = 0; i < n; i++) if (st[i + (size_t)n * d] == x) v.push_back(i);
    std::stable_sort(v.begin(), v.end(), [&](int i, int j) { return acc[i + (size_t)n * d] < acc[j + (size_t)n * d]; });
    if (v.size()) { who.push_back(v); day.push_back(d); }
  }
  size_t C = who.size();
  std::vector<size_t> R(C, 0); std::vector<int> ev(C, 0); std::vector<std::vector<int>> in(C);         // risk set for k, and how many of it are censored
  std::vector<double> w(n), z(n), psi(n), v(n), e(n), add(n);
  NumericVector surv(Q.nrow()); NumericMatrix IF(n, q);
  for (int k = 0; k < top; k++) {
    std::fill(w.begin(), w.end(), 1.0);
    for (size_t c = 0; c < C; c++) {
      size_t nd = (size_t)n * day[c];
      for (; R[c] < who[c].size() && acc[who[c][R[c]] + nd] <= k; R[c]++) { in[c].push_back(who[c][R[c]]); ev[c] += cens[who[c][R[c]]] == day[c]; }
      if (known) { size_t j = 0; for (int i : in[c]) { if (lim[i + nd] > k) in[c][j++] = i; else ev[c] -= cens[i] == day[c]; } in[c].resize(j); }
      if (ev[c] > 0 && (size_t)ev[c] < in[c].size()) { double g = 1.0 - (double)ev[c] / in[c].size(); for (int i : in[c]) w[i] /= g; }
    }
    double mean = 0;
    for (int i = 0; i < n; i++) { z[i] = total[i] > k ? w[i] : 0.0; mean += z[i] / n; }
    surv[k] = mean;
    for (int i = 0; i < n; i++) psi[i] = z[i] - mean;
    for (size_t c = 0; c < C; c++) if (ev[c] > 0 && (size_t)ev[c] < in[c].size()) {
      double l = (double)ev[c] / in[c].size(), num = 0;
      for (int i : in[c]) num += z[i];
      num /= in[c].size() * (1.0 - l);
      for (int i : in[c]) psi[i] += num * ((cens[i] == day[c]) - l);
    }
    if (improved) {
      std::fill(v.begin(), v.end(), 1.0); std::fill(add.begin(), add.end(), 0.0);
      double num = 0, den = 0, sum = 0;
      for (size_t c = 0; c < C; c++) if (ev[c] > 0 && (size_t)ev[c] < in[c].size()) {
        double l = (double)ev[c] / in[c].size(), bar = 0;
        for (int i : in[c]) { v[i] /= 1.0 - l; e[i] = v[i] * acc[i + (size_t)n * day[c]]; bar += e[i] / in[c].size(); }
        for (int i : in[c]) { double t = e[i] - bar, a = t * ((cens[i] == day[c]) - l); num += l * z[i] * t; den += l * t * t; add[i] += a; sum += a; }
      }
      if (den > 0) { surv[k] += num / den * sum / n; for (int i = 0; i < n; i++) psi[i] += num / den * add[i]; }
    }
    for (int h = 0; h < q; h++) if (Q(k, h) != 0) for (int i = 0; i < n; i++) IF(i, h) += Q(k, h) * psi[i];
  }
  return List::create(_["surv"] = surv, _["IF"] = IF);
}

// One-step estimator of van der Laan and Hubbard (1999), eq. (6)-(12), with the censoring hazards `lam`.  surv[k] = P(A > k); IF = their
// influence curve for sum_k Q(k, h) P(A > k), centered at the first-stage estimate (6) as in eq. (7)-(12).  Working model for P(A <= k | past),
// re-estimated after every day with censoring: mean of the weighted outcomes (10) of the patients in the same state who are still followed
// (their S_OS1, p. 535).  groups >= 1: only those of them who have not passed k; groups > 1: and who are in the same quantile group.  The groups are
// formed before the restriction, from all patients at risk of censoring in the state on that day, by the outcome so far (ties stay together).
// A prediction without donors is 0.
// [[Rcpp::export]]
List one_step(IntegerVector id, IntegerVector state, IntegerVector entry, IntegerVector exit, IntegerVector to, IntegerVector r, LogicalVector absorbing,
              NumericVector lam, int n, int m, NumericMatrix Q, int groups = 0) {
  int S = state.size(), K = r.size(), q = Q.ncol(), top = std::min((int)Q.nrow(), max(r) * m);        // A <= top always
  std::vector<int> st((size_t)n * (m + 1), -1), acc((size_t)n * (m + 1), 0), cens(n, -1), total(n, 0);
  std::vector<double> G((size_t)n * (m + 1), 0.0), w(n, 0.0), F(top, 0.0);
  NumericMatrix IF(n, q);
  int a = 0; double g = 1;
  for (int s = 0; s < S; s++) {
    int i = id[s], x = state[s] - 1;
    if (s == 0 || id[s - 1] != i) { a = 0; g = 1; }
    for (int d = entry[s]; d <= exit[s]; d++) {
      if (d > entry[s]) a += r[x];
      if (!absorbing[x] && d >= 1 && d < m && (d < exit[s] || to[s] == 0)) {                          // may be censored at the end of day d
        size_t c = i + (size_t)n * d; st[c] = x; acc[c] = a; g *= 1.0 - lam[x + K * d]; G[c] = g;     // G: probability of being followed beyond day d
        if (d == exit[s]) cens[i] = d;
      }
    }
    total[i] = a; w[i] = cens[i] < 0 ? 1.0 / g : 0.0;
  }
  for (int i = 0; i < n; i++) if (w[i] > 0) for (int k = total[i]; k < top; k++) { F[k] += w[i] / n; for (int h = 0; h < q; h++) IF(i, h) -= w[i] * Q(k, h); }
  std::vector<double> first(q, 0.0), num(top), den(top), aug(top), C((size_t)(top + 1) * q);
  for (int h = 0; h < q; h++) for (int i = 0; i < n; i++) first[h] += IF(i, h) / n;                   // minus the first-stage estimate
  for (int d = 1; d < m; d++) for (int x = 0; x < K; x++) {
    double l = lam[x + K * d];
    if (absorbing[x] || l == 0) continue;
    std::vector<int> all;
    for (int i = 0; i < n; i++) if (st[i + (size_t)n * d] == x) all.push_back(i);
    size_t R = all.size(), from = 0, nd = (size_t)n * d;
    if (groups > 1) std::stable_sort(all.begin(), all.end(), [&](int i, int j) { return acc[i + nd] < acc[j + nd]; });
    for (int j = 1; j <= std::max(groups, 1) && from < R; j++) {
      size_t upto = j >= groups ? R : std::max(from, (R * j) / groups);
      while (upto > from && upto < R && acc[all[upto] + nd] == acc[all[upto - 1] + nd]) upto++;       // ties stay together
      if (upto == from) continue;
      std::fill(num.begin(), num.end(), 0.0); std::fill(den.begin(), den.end(), 0.0); std::fill(aug.begin(), aug.end(), 0.0);
      for (size_t e = from; e < upto; e++) {
        int i = all[e], b = acc[i + nd];
        if (cens[i] != d && (groups == 0 || b < top)) den[groups == 0 ? 0 : b] += 1;
        if (b < top) aug[b] += ((cens[i] == d) - l) / G[i + nd];
        if (w[i] > 0 && total[i] < top) num[total[i]] += w[i] * G[i + nd];
      }
      for (int k = 1; k < top; k++) { num[k] += num[k - 1]; den[k] += den[k - 1]; aug[k] += aug[k - 1]; }
      for (int h = 0; h < q; h++) C[top + (size_t)(top + 1) * h] = 0;
      for (int k = top - 1; k >= 0; k--) {
        double f = den[k] > 0 ? num[k] / den[k] : 0;
        F[k] += aug[k] * f / n;
        for (int h = 0; h < q; h++) C[k + (size_t)(top + 1) * h] = C[k + 1 + (size_t)(top + 1) * h] + Q(k, h) * f;
      }
      for (size_t e = from; e < upto; e++) {
        int i = all[e], b = acc[i + nd];
        if (b < top) for (int h = 0; h < q; h++) IF(i, h) -= ((cens[i] == d) - l) / G[i + nd] * C[b + (size_t)(top + 1) * h];
      }
      from = upto;
    }
  }
  NumericVector surv(Q.nrow());
  for (int k = 0; k < top; k++) surv[k] = 1 - F[k];
  for (int h = 0; h < q; h++) for (int i = 0; i < n; i++) IF(i, h) -= first[h];
  return List::create(_["surv"] = surv, _["IF"] = IF);
}
