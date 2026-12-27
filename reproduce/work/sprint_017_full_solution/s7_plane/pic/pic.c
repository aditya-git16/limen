/* 1D1V electrostatic particle code. Lengths in cells, speeds in cells per step, charge in macroparticles.
   Three populations: h = background electrons, c = emitted electrons not yet redrawn ("cold"), i = ions.
   Field: Gauss's law over nodal control volumes (half cells at the ends) from the wall charge outwards. */
#include <arm_neon.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

enum { HALF = 0, OPEN = 1, FULL = 2, PERIODIC = 3 };
enum { R_MIN = 0, R_FLAG = 1 };          /* influx at the potential minimum / flagged wall arrivals */
enum { HOT = 0, COLD = 1, ION = 2 };

typedef struct {
  int64_t N, mode, rule, win;            /* cells, geometry, influx rule, search window in cells */
  int64_t nh, nc, ni, cap;
  double *xh, *vh, *xc, *vc, *xi, *vi; uint8_t *fc, *mi;
  double *bg;                            /* fixed background charge per node (periodic test) */
  double ae, ai, volt;                   /* acceleration per unit field; volts per unit field and cell */
  double pe, pi, vte, vti, vem, gamma;
  double xfar, zone_e, zone_i, zone_b;   /* flag distance; no redraw (e, i) or birth below these positions */
  double rate_e, rate_i, vinj;           /* reservoir injection per step, ion injection speed */
  double sig1, sig2, res;                /* wall charges, net charge handed to the reservoir */
  double carry1, carry2, carry_e, carry_i;
  uint64_t s[4];
  double nlim_c, nlim_e, clim, vol;      /* largest allowed cold / total node counts, speed limit */
  double max_c, max_e, max_ve, max_vi, max_res, q0; /* running maxima, charge residual, initial charge */
  double *phi, *E, *re, *rc, *ri;        /* node values of the last solve */
  double *aphi, *ae_, *ac_, *ai_;        /* sums over steps */
  double *work;                          /* scratch, 16*(N+2) doubles */
  int64_t *dead; 
  double wl, wr;                         /* current well edges for tagging births */
  /* counters, reset by the caller */
  int64_t hit_e1, hit_c1, hit_i1, em1, elig1, hit_e2, hit_c2, hit_i2, em2, elig2, births, red_e, red_i;
  int64_t in_birth, in_red_e, in_red_i, lost_trapped, born_in, born_out;
  double sum_dip, sum_ew, zone_count; int64_t steps, status, xm1, xm2;
  double pl, zone_l; int64_t side;       /* sideways ion loss: chance per step for ions below zone_l, count */
  double smo; double fbk, *phis; double *phil, sml; int64_t gate; double wtrap, sum_wtrap; int64_t capt, capb, esc; double dmax, dv, xinj;  /* ions caught by a redraw, caught at birth, freed by a redraw */  /* gate: only ions held in the dip leak; phil = running mean of phi */               /* if smo > 0 the minimum is taken from a running mean of phi (weight smo per step) */
} Sim;

static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nxt(uint64_t *s) {                          /* xoshiro256++ */
  uint64_t r = rotl(s[0] + s[3], 23) + s[0], t = s[1] << 17;
  s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return r;
}
static inline double uni(uint64_t *s) { return ((nxt(s) >> 12) + 0.5) * 0x1p-52; }      /* open (0,1) */
static inline double gauss(uint64_t *s) { double r = sqrt(-2 * log(uni(s))); return r * cos(2 * M_PI * uni(s)); }
void seed_rng(Sim *S, uint64_t z) {
  for (int k = 0; k < 4; k++) { z += 0x9e3779b97f4a7c15ULL; uint64_t y = z;
    y = (y ^ (y >> 30)) * 0xbf58476d1ce4e5b9ULL; y = (y ^ (y >> 27)) * 0x94d049bb133111ebULL; S->s[k] = y ^ (y >> 31); }
}
void fill_gauss(Sim *S, double *v, int64_t n, double sd, double mean) { for (int64_t p = 0; p < n; p++) v[p] = mean + sd * gauss(S->s); }
void fill_uniform(Sim *S, double *x, int64_t n, double L) { for (int64_t p = 0; p < n; p++) x[p] = L * uni(S->s); }

static inline void dep(double *D, double x) { int64_t j = (int64_t)x; D[2 * j] += 1; D[2 * j + 1] += x - j; }
static inline void undep(double *D, double x) { int64_t j = (int64_t)x; D[2 * j] -= 1; D[2 * j + 1] -= x - j; }

/* One particle with a boundary, minimum-crossing or flag event. Returns 0 if absorbed. */
static inline int event(Sim *S, int sp, int64_t p, double X, double *Y, double *V) {
  double L = S->N; int alive = 1;
  if (S->mode == PERIODIC) { if (*Y < 0) *Y += L; if (*Y >= L) *Y -= L; return 1; }
  if (sp != ION && S->rule == R_MIN) {
    if (X > S->xm1 && *Y <= S->xm1) S->elig1++;
    if (S->mode == FULL && X < S->xm2 && *Y >= S->xm2) S->elig2++;
  }
  if (sp == COLD && *Y > S->xfar) S->fc[p] = 1;
  if (*Y <= 0) {
    alive = 0;
    if (sp == ION) { S->hit_i1++; S->sig1 += 1; if (S->mi[p] & 4) S->lost_trapped++; }
    else { S->sig1 -= 1; if (sp == HOT) S->hit_e1++; else S->hit_c1++;
      if (S->rule == R_FLAG && (sp == HOT || S->fc[p])) S->elig1++;
      if (S->rule == 2 && sp == HOT) S->elig1++; }        /* rule 2: never-emitted electrons only */
  } else if (*Y >= L) {
    if (S->mode == HALF) { *Y = 2 * L - *Y; *V = -*V; }
    else if (S->mode == OPEN) { alive = 0; S->res += sp == ION ? 1 : -1; }
    else { alive = 0;
      if (sp == ION) { S->hit_i2++; S->sig2 += 1; if (S->mi[p] & 4) S->lost_trapped++; }
      else { S->sig2 -= 1; if (sp == HOT) S->hit_e2++; else S->hit_c2++;
        if (S->rule == R_FLAG && (sp == HOT || S->fc[p])) S->elig2++;
        if (S->rule == 2 && sp == HOT) S->elig2++; } }
  }
  return alive;
}

/* Kick, drift, deposit. Rare events leave the two-at-a-time path. */
static inline __attribute__((always_inline)) int64_t push(Sim *S, int sp, double *x, double *v, int64_t n,
                                                          const double *F, double *D, double *vmax) {
  int64_t nd = 0, p = 0; const double L = S->N;
  const int minrule = sp != ION && S->rule == R_MIN && S->mode != PERIODIC, full = minrule && S->mode == FULL;
  const float64x2_t zero = vdupq_n_f64(0), hi = vdupq_n_f64(L), one = vdupq_n_f64(1),
    m1 = vdupq_n_f64(S->xm1), m2 = vdupq_n_f64(S->xm2), far = vdupq_n_f64(S->xfar);
  float64x2_t vm = zero;
  for (; p + 2 <= n; p += 2) {
    float64x2_t X = vld1q_f64(x + p), V = vld1q_f64(v + p); int64x2_t J = vcvtq_s64_f64(X);
    float64x2_t f = vsubq_f64(X, vcvtq_f64_s64(J));
    float64x2_t A = vld1q_f64(F + 2 * vgetq_lane_s64(J, 0)), B = vld1q_f64(F + 2 * vgetq_lane_s64(J, 1));
    V = vaddq_f64(V, vfmaq_f64(vzip1q_f64(A, B), vzip2q_f64(A, B), f));
    vm = vmaxq_f64(vm, vabsq_f64(V));
    float64x2_t Y = vaddq_f64(X, V);
    uint64x2_t bad = vorrq_u64(vcleq_f64(Y, zero), vcgeq_f64(Y, hi));
    if (minrule) bad = vorrq_u64(bad, vandq_u64(vcgtq_f64(X, m1), vcleq_f64(Y, m1)));
    if (full) bad = vorrq_u64(bad, vandq_u64(vcltq_f64(X, m2), vcgeq_f64(Y, m2)));
    if (sp == COLD) bad = vorrq_u64(bad, vandq_u64(vcleq_f64(X, far), vcgtq_f64(Y, far)));
    if (__builtin_expect(vmaxvq_u32(vreinterpretq_u32_u64(bad)) != 0, 0)) {
      double X_[2], y[2], u[2]; vst1q_f64(X_, X); vst1q_f64(y, Y); vst1q_f64(u, V);
      for (int k = 0; k < 2; k++) {
        if (event(S, sp, p + k, X_[k], y + k, u + k)) dep(D, y[k]); else S->dead[nd++] = p + k;
        x[p + k] = y[k]; v[p + k] = u[k];
      }
      continue;
    }
    vst1q_f64(x + p, Y); vst1q_f64(v + p, V);
    J = vcvtq_s64_f64(Y); f = vsubq_f64(Y, vcvtq_f64_s64(J));
    double *d0 = D + 2 * vgetq_lane_s64(J, 0), *d1 = D + 2 * vgetq_lane_s64(J, 1);
    vst1q_f64(d0, vaddq_f64(vld1q_f64(d0), vzip1q_f64(one, f)));
    vst1q_f64(d1, vaddq_f64(vld1q_f64(d1), vzip2q_f64(one, f)));
  }
  double m = vmaxvq_f64(vm);
  for (; p < n; p++) {
    double X = x[p]; int64_t j = (int64_t)X; double V = v[p] + F[2 * j] + F[2 * j + 1] * (X - j), Y = X + V;
    if (fabs(V) > m) m = fabs(V);
    if (event(S, sp, p, X, &Y, &V)) dep(D, Y); else S->dead[nd++] = p;
    x[p] = Y; v[p] = V;
  }
  if (m > *vmax) *vmax = m;
  for (int64_t k = nd - 1; k >= 0; k--) {                          /* fill holes from the back */
    int64_t q = S->dead[k]; n--; x[q] = x[n]; v[q] = v[n];
    if (sp == COLD) S->fc[q] = S->fc[n];
    if (sp == ION) S->mi[q] = S->mi[n];
  }
  return n;
}

static void nodes(const double *D, double *r, int64_t N, int periodic) {
  r[0] = 0; for (int64_t j = 0; j <= N; j++) r[j] = D[2 * j] - D[2 * j + 1];
  for (int64_t j = 0; j < N; j++) r[j + 1] += D[2 * j + 1];
  if (periodic) { r[0] += r[N]; r[N] = r[0]; }
}

void solve(Sim *S) {
  int64_t N = S->N; double *E = S->E, *phi = S->phi; const double *re = S->re, *rc = S->rc, *ri = S->ri, *bg = S->bg;
#define Q(j) (ri[j] + bg[j] - re[j] - rc[j])
  if (S->mode == PERIODIC) {
    double *f = S->work + 12 * (N + 2), g = 0, m = 0;
    for (int64_t j = 0; j < N; j++) { g += Q(j); f[j] = g; m += g; }
    m /= N; for (int64_t j = 0; j < N; j++) f[j] -= m;              /* zero mean field */
    for (int64_t j = 0; j < N; j++) E[j] = 0.5 * (f[j] + f[j ? j - 1 : N - 1]);
    E[N] = E[0]; phi[0] = 0; m = 0;
    for (int64_t j = 0; j < N; j++) { m += phi[j]; phi[j + 1] = phi[j] - f[j] * S->volt; }
    m /= N; for (int64_t j = 0; j <= N; j++) phi[j] -= m;
    return;
  }
  double g = S->sig1, p = 0; E[0] = g; phi[0] = 0; g += Q(0);
  for (int64_t j = 1; j < N; j++) { double h = g + Q(j); E[j] = 0.5 * (g + h); p -= g * S->volt; phi[j] = p; g = h; }
  p -= g * S->volt; phi[N] = p; E[N] = g + Q(N);
  double ref = S->mode == FULL ? phi[N / 2] : phi[N];
  for (int64_t j = 0; j <= N; j++) phi[j] -= ref;
}

void deposit_all(Sim *S) {
  int64_t N = S->N; double *W = S->work, *Dh = W, *Dc = W + 2 * (N + 2), *Di = W + 4 * (N + 2); memset(W, 0, 6 * (N + 2) * 8);
  for (int64_t p = 0; p < S->nh; p++) dep(Dh, S->xh[p]);
  for (int64_t p = 0; p < S->nc; p++) dep(Dc, S->xc[p]);
  for (int64_t p = 0; p < S->ni; p++) dep(Di, S->xi[p]);
  int per = S->mode == PERIODIC; nodes(Dh, S->re, N, per); nodes(Dc, S->rc, N, per); nodes(Di, S->ri, N, per); solve(S);
}

static inline int64_t gap(Sim *S, double lp) { double g = log(uni(S->s)) / lp; return g > 1e15 ? (int64_t)1e15 : (int64_t)g; }
static void emit(Sim *S, double *carry, int64_t elig, int right, double *Dc) {
  *carry += S->gamma * elig; int64_t m = (int64_t)*carry; *carry -= m;
  for (int64_t k = 0; k < m; k++) {
    double v = S->vem * sqrt(-2 * log(uni(S->s))), x = v * uni(S->s); int64_t q = S->nc++;
    if (x <= 0) x = 1e-14;
    S->xc[q] = right ? S->N - x : x; S->vc[q] = right ? -v : v; S->fc[q] = x > S->xfar; dep(Dc, S->xc[q]);
  }
  if (right) { S->sig2 += m; S->em2 += m; } else { S->sig1 += m; S->em1 += m; }
}

static inline int held(Sim *S, double x, double v) {          /* in the dip without the energy to leave */
  if (!S->gate || x >= S->wtrap) return 0;
  int64_t j = (int64_t)x; double f = x - j; return 0.5 * S->volt / S->ai * v * v + S->phil[j] * (1 - f) + S->phil[j + 1] * f < S->phil[0]; }

/* Advance nsteps, adding node values at the start of each step to the sums. Returns 0, or a gate code. */
int64_t run(Sim *S, int64_t nsteps) {
  const int64_t N = S->N; const double L = N; double *W = S->work, *Dh = W, *Dc = W + 2 * (N + 2), *Di = W + 4 * (N + 2),
    *Fe = W + 6 * (N + 2), *Fi = W + 8 * (N + 2);
  const int per = S->mode == PERIODIC;
  const double lpe = S->pe > 0 ? log1p(-S->pe) : 0, lpi = S->pi > 0 ? log1p(-S->pi) : 0;
  for (int64_t n = 0; n < nsteps; n++) {
    /* field of the last solve: diagnostics, minimum search, accelerations */
    double *phi = S->phi, *E = S->E;
    for (int64_t j = 0; j <= N; j++) { S->aphi[j] += phi[j]; S->ae_[j] += S->re[j]; S->ac_[j] += S->rc[j]; S->ai_[j] += S->ri[j]; }
    int64_t m = 0, w = S->win; const double *pm = phi;
    if (S->smo > 0) { for (int64_t j = 0; j <= w; j++) S->phis[j] += S->smo * (phi[j] - S->phis[j]); pm = S->phis; }
    for (int64_t j = 1; j <= w; j++) if (pm[j] < pm[m]) m = j;
    S->xm1 = m; S->sum_dip += phi[0] - phi[m]; S->sum_ew += E[0];
    if (S->mode == FULL) { m = N; for (int64_t j = N - 1; j >= N - w; j--) if (phi[j] < phi[m]) m = j; S->xm2 = m; }
    for (int64_t j = 0; j < N; j++) { Fe[2 * j] = S->ae * E[j]; Fe[2 * j + 1] = S->ae * (E[j + 1] - E[j]);
      Fi[2 * j] = S->ai * E[j]; Fi[2 * j + 1] = S->ai * (E[j + 1] - E[j]); }
    Fe[2 * N] = S->ae * E[N]; Fi[2 * N] = S->ai * E[N]; Fe[2 * N + 1] = Fi[2 * N + 1] = 0;
    memset(W, 0, 6 * (N + 2) * 8);
    int64_t e1 = S->elig1, e2 = S->elig2, i0 = S->hit_i1 + S->hit_i2; double ve = 0, vi = 0;
    S->nh = push(S, HOT, S->xh, S->vh, S->nh, Fe, Dh, &ve);
    if (S->nc) S->nc = push(S, COLD, S->xc, S->vc, S->nc, Fe, Dc, &ve);
    if (S->ni) S->ni = push(S, ION, S->xi, S->vi, S->ni, Fi, Di, &vi);
    if (ve > S->max_ve) S->max_ve = ve;
    if (vi > S->max_vi) S->max_vi = vi;
    int64_t lost = S->hit_i1 + S->hit_i2 - i0;
    /* velocity redraws: independent probability per particle, by geometric gaps */
    if (S->pe > 0) {
      for (int64_t p = gap(S, lpe); p < S->nh; p += 1 + gap(S, lpe)) {
        if (S->xh[p] < S->zone_e) continue;
        S->vh[p] = S->vte * gauss(S->s); S->red_e++; if (S->xh[p] < S->zone_count) S->in_red_e++; }
      int64_t nd = 0;
      for (int64_t p = gap(S, lpe); p < S->nc; p += 1 + gap(S, lpe)) if (S->xc[p] >= S->zone_e) S->dead[nd++] = p;
      for (int64_t k = nd - 1; k >= 0; k--) {
        int64_t p = S->dead[k], q = S->nh++; double x = S->xc[p]; S->xh[q] = x; S->vh[q] = S->vte * gauss(S->s);
        dep(Dh, x); undep(Dc, x); S->red_e++; if (x < S->zone_count) S->in_red_e++;
        S->nc--; S->xc[p] = S->xc[S->nc]; S->vc[p] = S->vc[S->nc]; S->fc[p] = S->fc[S->nc]; }
    }
    if (S->pi > 0) for (int64_t p = gap(S, lpi); p < S->ni; p += 1 + gap(S, lpi)) {
      if (S->xi[p] < S->zone_i) continue;
      int h0 = held(S, S->xi[p], S->vi[p]);
      S->vi[p] = S->vti * gauss(S->s); int h1 = held(S, S->xi[p], S->vi[p]); S->capt += h1 && !h0; S->esc += h0 && !h1; S->mi[p] |= 16 | 32; S->red_i++; if (S->xi[p] < S->zone_count) S->in_red_i++; }
    /* sideways loss: the ion leaves the wall region and rejoins the bulk as a thermal ion, so charge and number are kept */
    if (S->gate) {                       /* dip = from the wall out to where the running-mean potential first climbs back to the wall value */
      for (int64_t j = 0; j <= N; j++) S->phil[j] += S->sml * (phi[j] - S->phil[j]);
      int64_t j = 1; while (j < N && S->phil[j] < S->phil[0]) j++;
      S->wtrap = j > 1 && j < N ? j : 0; if (S->gate == 3) S->wtrap = S->dmax;       /* 3: always the layer dmax, whatever the state */
      if (S->gate == 2) { double top = S->phil[1]; for (int64_t k = 2; k <= N; k++) if (S->phil[k] > top) top = S->phil[k]; if (top - S->phil[0] < S->dv) S->wtrap = 0; }   /* 2: a real trap: the plasma rises above the wall by more than dv */   /* no dip unless the potential really climbs back */ S->sum_wtrap += S->wtrap; }
    if (S->pl > 0 && S->gate) { const double lpl = log1p(-S->pl), top = S->phil[0], K = 0.5 * S->volt / S->ai;
      for (int64_t p = gap(S, lpl); p < S->ni; p += 1 + gap(S, lpl)) {
        double y = S->xi[p]; if (y >= S->wtrap) continue;
        int64_t j = (int64_t)y; double f = y - j, u = S->phil[j] * (1 - f) + S->phil[j + 1] * f;
        if (K * S->vi[p] * S->vi[p] + u >= top) continue;                   /* enough energy to get out: passing, not held */
        const double from = S->gate > 1 && S->xinj > S->wtrap ? S->xinj : S->wtrap; double x = from + uni(S->s) * (L - from);   /* gates 2 and 3 return ions to the same region */ undep(Di, y); dep(Di, x);
        S->xi[p] = x; S->vi[p] = S->vti * gauss(S->s); S->mi[p] = 2 | 8; S->side++; } }
    else if (S->pl > 0) { const double lpl = log1p(-S->pl);
      for (int64_t p = gap(S, lpl); p < S->ni; p += 1 + gap(S, lpl)) {
        if (S->xi[p] >= S->zone_l) continue;
        double x = S->zone_l + uni(S->s) * (L - S->zone_l); undep(Di, S->xi[p]); dep(Di, x);
        S->xi[p] = x; S->vi[p] = S->vti * gauss(S->s); S->mi[p] = 2 | 8; S->side++; } }
    /* one colocated pair per lost ion */
    if (S->mode == HALF || S->mode == FULL) for (int64_t k = 0; k < lost; k++) {
      double x = S->zone_b + uni(S->s) * (L - S->zone_b); int64_t q = S->ni++, r = S->nh++; int in = x > S->wl && x < S->wr;
      S->xi[q] = x; S->vi[q] = S->vti * gauss(S->s); S->mi[q] = (in ? 1 : 2) | 8; dep(Di, x); S->capb += held(S, x, S->vi[q]);
      S->xh[r] = x; S->vh[r] = S->vte * gauss(S->s); dep(Dh, x);
      S->births++; if (in) S->born_in++; else S->born_out++; if (x < S->zone_count) S->in_birth++; }
    if (S->mode == OPEN) {
      S->carry_e += fmax(0, S->rate_e + S->fbk * (S->q0 - S->res)); int64_t k = (int64_t)S->carry_e; S->carry_e -= k; S->res += k;
      while (k--) { double v = -S->vte * sqrt(-2 * log(uni(S->s))), x = L + v * uni(S->s); int64_t q = S->nh++; S->xh[q] = x; S->vh[q] = v; dep(Dh, x); }
      S->carry_i += S->rate_i; k = (int64_t)S->carry_i; S->carry_i -= k; S->res -= k;
      while (k--) { double x = L - S->vinj * uni(S->s); int64_t q = S->ni++; S->xi[q] = x; S->vi[q] = -S->vinj; S->mi[q] = 2; dep(Di, x); }
    }
    if (S->gamma > 0) { emit(S, &S->carry1, S->elig1 - e1, 0, Dc); if (S->mode == FULL) emit(S, &S->carry2, S->elig2 - e2, 1, Dc); }
    /* densities, gates, charge ledger, next field */
    nodes(Dh, S->re, N, per); nodes(Dc, S->rc, N, per); nodes(Di, S->ri, N, per);
    double mc = 0, me = 0, q = 0;
    for (int64_t j = 1; j < N; j++) { double c = S->rc[j], t = c + S->re[j]; mc = fmax(mc, c); me = fmax(me, t); q += S->ri[j] - t; }
    q += S->ri[0] - S->re[0] - S->rc[0]; if (!per) q += S->ri[N] - S->re[N] - S->rc[N];
    double f = per ? 1 : 2; mc = fmax(mc, f * fmax(S->rc[0], S->rc[N])); me = fmax(me, f * fmax(S->re[0] + S->rc[0], S->re[N] + S->rc[N]));
    q = fabs(q + S->sig1 + S->sig2 + S->res - S->q0); if (q > S->max_res) S->max_res = q;
    if (mc > S->max_c) S->max_c = mc;
    if (me > S->max_e) S->max_e = me;
    solve(S); S->steps++;
    if (mc > S->nlim_c) return S->status = 1;
    if (me > S->nlim_e) return S->status = 2;
    if (ve >= S->clim || vi >= S->clim) return S->status = 3;
    if (S->nh + 1000 > S->cap || S->nc + 1000 > S->cap || S->ni + 1000 > S->cap) return S->status = 4;
  }
  return 0;
}

/* Trapped ions: total energy below thr inside the connected well (wl, wr). phi in volts; ke = volts per (cell/step)^2.
   out: trapped by origin [0..2], captured by birth / redraw / other, escaped by redraw / other, trapped and redrawn since tagging */
void well(Sim *S, const double *phi, double thr, double wl, double wr, double ke, int64_t *out) {
  memset(out, 0, 9 * 8); S->wl = wl; S->wr = wr;
  for (int64_t p = 0; p < S->ni; p++) {
    double x = S->xi[p]; uint8_t t = S->mi[p]; int in = 0;
    if (x > wl && x < wr) { int64_t j = (int64_t)x; double f = x - j; in = ke * S->vi[p] * S->vi[p] + phi[j] * (1 - f) + phi[j + 1] * f < thr; }
    int was = (t & 4) != 0;
    if (in) { out[t & 3]++; if (t & 32) out[8]++; if (!was) out[t & 8 ? 3 : t & 16 ? 4 : 5]++; } else if (was) out[t & 16 ? 6 : 7]++;
    S->mi[p] = (t & ~(4 | 8 | 16)) | (in ? 4 : 0);
  }
}
void clear_tags(Sim *S) { memset(S->mi, 0, S->ni); }

/* Kinetic energy with velocities advanced half a step to the time of the positions; field energy sum over faces. */
void energy(Sim *S, double *ke, double *fe) {
  double k = 0, g = 0; int64_t N = S->N;
  for (int64_t p = 0; p < S->nh; p++) { double x = S->xh[p]; int64_t j = (int64_t)x; double f = x - j,
    v = S->vh[p] + 0.5 * S->ae * (S->E[j] * (1 - f) + S->E[j + 1] * f); k += v * v; }
  for (int64_t j = 0; j < N; j++) { double e = (S->phi[j] - S->phi[j + 1]) / S->volt; g += e * e; }
  *ke = k; *fe = g;
}
void half_back(Sim *S) { for (int64_t p = 0; p < S->nh; p++) { double x = S->xh[p]; int64_t j = (int64_t)x; double f = x - j;
  S->vh[p] -= 0.5 * S->ae * (S->E[j] * (1 - f) + S->E[j + 1] * f); } }
