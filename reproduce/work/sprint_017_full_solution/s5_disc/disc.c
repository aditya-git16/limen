/* Sprint 017, built by mk.py from the strip code. AXISYMMETRIC disc: x from the wall (0) to a mirror (nx), y = RADIUS from the axis (0) to a mirror (ny); 2D3V.
   Original text: 2D2V electrostatic particle code: x from the wall (0) to a mirror (nx), y between two mirrors (0, ny). Lengths in cells, speeds in cells per step, charge in macroparticles.
   Potential 0 on plate A; plate B (share g[j] of wall node j) floats at vb. Electrons with cold=1 were emitted and never redrawn. */
#include <dispatch/dispatch.h>
#include <Accelerate/Accelerate.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define T 4
typedef struct { double x, y, u, v, w; } Part;   /* w: speed around the axis */
typedef struct {
  int64_t nx, ny, ne, ni, cap, nchunk; Part *e, *i; uint8_t *cold, *tag;
  double ae, ai, volt, pe, pi, vte, vti, vem, gamma, sml, xout, yout, ysrc;   /* emission only from y < ysrc; a tagged ion has left beyond xout or, sideways, beyond yout */
  double *phi, *ex, *ey, *rho, *phil, *aphi, *ani, *ane, *g, *ub, *cosm, *fwd; double cb, qb, vb, qa;
  uint64_t s[T][4];
  int64_t hit_ea, hit_eb, hit_ca, hit_cb, hit_ia, hit_ib, em, tagged, out_a, out_b, out_side, out_far, steps, status; double sum_tag, sum_vb, vmax, resid, flux, carry, gamb;    /* flux > 0: that many electrons per step leave the strip evenly, whatever arrives; gamb: yield of the neighbour */
  double xrep, vset; int64_t hold, fixb; uint8_t *st; double *acold, *trap, *xb, *cur; double cpeak, xel, fs[16], *lev; int64_t refl, nrefl;   /* sprint 017: refl = 1: an ion held in the dip that would cross the strip's edge outward at x < xrep is turned back (y mirrored, v reversed: energy kept); refl = 2: every ion crossing that line, either way; nrefl counts them */
  double *area, *lamr; double rref;   /* area: ring area of each node; lamr: radial eigenvalues; rref: radius in cells at which one cell holds ppc particles at density N0 */   /* lost ions come back at x > xrep; fixb: a supply between the plates keeps vb at vset (in units of volt); hold: count held ions, see below; xel: electrons are redrawn only at x > xel */
  /* cur: charge given to plate A, plate B by hot electrons (0, 1), emitted electrons coming back (2, 3), ions (4, 5), and the charge left behind by emission (6, 7), all in positive charges, shared as the voltages feel it. cpeak: most emitted electrons in any one cell after any step, those just emitted included.
     fs: strip against the outer half of the plasma, neighbour against it, the lowest potential over the inner half of the strip at 0 < x < xrep, and the depth of the well there (against the lower of its two rims: the strip, and the highest potential beyond the lowest point), each as sum, sum of squares, smallest, largest over the sampled moments (units of volt) */
} Sim;
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nxt(uint64_t *s) { uint64_t r = rotl(s[0] + s[3], 23) + s[0], t = s[1] << 17; s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return r; }
static inline double uni(uint64_t *s) { return ((nxt(s) >> 12) + 0.5) * 0x1p-52; }
static inline double gauss(uint64_t *s) { double r = sqrt(-2 * log(uni(s))); return r * cos(2 * M_PI * uni(s)); }
void seed_rng(Sim *S, uint64_t z) { for (int c = 0; c < T; c++) for (int k = 0; k < 4; k++) { z += 0x9e3779b97f4a7c15ULL; uint64_t y = z; y = (y ^ (y >> 30)) * 0xbf58476d1ce4e5b9ULL; y = (y ^ (y >> 27)) * 0x94d049bb133111ebULL; S->s[c][k] = y ^ (y >> 31); } }
#define AT(a, i, j) (a)[(i) * M + (j)]
static inline void dep(double *D, int64_t M, double x, double y, double q) { int64_t i = (int64_t)x, j = (int64_t)y; double f = x - i, h = y - j; double *d = D + i * M + j; d[0] += q * (1 - f) * (1 - h); d[1] += q * (1 - f) * h; d[M] += q * f * (1 - h); d[M + 1] += q * f * h; }
static inline double bil(const double *a, int64_t M, double x, double y) { int64_t i = (int64_t)x, j = (int64_t)y; double f = x - i, h = y - j; const double *d = a + i * M + j; return (1 - f) * ((1 - h) * d[0] + h * d[1]) + f * ((1 - h) * d[M] + h * d[M + 1]); }
/* Potential for charge q (row i, column j) and wall values w[j]: cosine transform along y, three-term elimination along x. Edge nodes carry half cells, so their charge counts twice. */
static void lap(const Sim *S, const double *q, const double *w, double *phi) {
  const int64_t N = S->nx, K = S->ny, M = K + 1; double *a = malloc(3 * (N + 1) * M * 8), *b = a + (N + 1) * M, *c = b + (N + 1) * M;
  for (int64_t i = 0; i <= N; i++) for (int64_t j = 0; j < M; j++) AT(a, i, j) = i ? AT(q, i, j) / S->area[j] * (i == N ? 2 : 1) : w[j];
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, N + 1, M, M, 1, a, M, S->fwd, M, 0, b, M);
  for (int64_t k = 0; k < M; k++) { double d = 2 + S->lamr[k], up = AT(b, 0, k), cp = 0; AT(c, 0, k) = 0;
    for (int64_t i = 1; i <= N; i++) { double lo = i == N ? 2 : 1, m = i == 1 ? d : d - lo * cp; double r = AT(b, i, k) + lo * up; up = AT(b, i, k) = r / m; cp = 1 / m; AT(c, i, k) = cp; }
    for (int64_t i = N - 1; i >= 1; i--) AT(b, i, k) += AT(c, i, k) * AT(b, i + 1, k); }
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, N + 1, M, M, 1, b, M, S->cosm, M, 0, phi, M); free(a);
}
/* Charge on wall node j that Gauss's law asks for */
static double wallq(const Sim *S, const double *p, const double *q, int64_t j) { const int64_t K = S->ny, M = K + 1; double f = S->area[j] * (p[j] - p[M + j]); if (j) f += .5 * (j - .5) * (p[j] - p[j - 1]); if (j < K) f += .5 * (j + .5) * (p[j] - p[j + 1]); return f - (q ? q[j] : 0); }
void setup(Sim *S) { const int64_t K = S->ny, M = K + 1;
  /* cosm (modes), fwd (their inverse) and lamr are filled by disc.py */
  double *z = calloc((S->nx + 1) * M, 8); lap(S, z, S->g, S->ub); free(z); S->cb = 0; for (int64_t j = 0; j < M; j++) S->cb += S->g[j] * wallq(S, S->ub, 0, j); }
void solve(Sim *S) { const int64_t N = S->nx, K = S->ny, M = K + 1; double *p = S->phi, w[M]; memset(w, 0, sizeof w); lap(S, S->rho, w, p); S->vb = 0;
  if (S->cb > 1e-12) { double q = 0; for (int64_t j = 0; j < M; j++) q += S->g[j] * wallq(S, p, S->rho, j); if (S->fixb) { double d = S->vset * S->cb + q - S->qb; S->qb += d; S->qa -= d; } S->vb = (S->qb - q) / S->cb; for (int64_t k = 0; k < (N + 1) * M; k++) p[k] += S->vb * S->ub[k]; }
  for (int64_t i = 0; i <= N; i++) for (int64_t j = 0; j < M; j++) {
    AT(S->ey, i, j) = j == 0 || j == K ? 0 : .5 * (AT(p, i, j - 1) - AT(p, i, j + 1));
    AT(S->ex, i, j) = i == N ? 0 : i ? .5 * (AT(p, i - 1, j) - AT(p, i + 1, j)) : wallq(S, p, S->rho, j) / S->area[j]; } }
void deposit(Sim *S) { const int64_t M = S->ny + 1; memset(S->rho, 0, (S->nx + 1) * M * 8); for (int64_t p = 0; p < S->ne; p++) dep(S->rho, M, S->e[p].x, S->e[p].y, -1); for (int64_t p = 0; p < S->ni; p++) dep(S->rho, M, S->i[p].x, S->i[p].y, 1); solve(S); }
void fill(Sim *S, int64_t n) { uint64_t *s = S->s[0]; S->ne = S->ni = n; for (int64_t p = 0; p < n; p++) { double x = S->nx * uni(s), y = S->ny * sqrt(uni(s)); S->e[p] = (Part){x, y, S->vte * gauss(s), S->vte * gauss(s), S->vte * gauss(s)}; S->i[p] = (Part){x, y, S->vti * gauss(s), S->vti * gauss(s), S->vti * gauss(s)}; S->cold[p] = S->tag[p] = 0; } deposit(S); }
/* Held ions: in front of the strip (y < ysrc, a whole number of cells), and unable to reach either side along x: energy below lev[j], the lower of the two rims of the well (the strip's value 0, or the highest running mean potential beyond the lowest point), and nearer than xb[j], where that value is first reached again. A well shallower than the ion temperature holds nothing (xb = 0). The well is looked for at x <= xrep only: farther out lies plasma, whose own slope is not a well in front of the strip. Leaving sideways is not part of the definition: it is what is counted.
   hold = 1: whole energy (u^2 + v^2), which a steady potential keeps; hold = 2: motion in x only, as in the 1D code.
   trap[kind * M + j]: 0 held ions summed over steps; 1 made (+) or freed (-) by a redraw; 2 born held; 3 hit the strip; 4 crossed the line y = j outward minus inward; 5 became held (+) or free (-) in flight; 6 every end of being held, whatever the cause. Change in column j = 1 + 2 - 3 + 5 - (4 at j + 1) + (4 at j). */
#define KIND 7
static inline int held(const Sim *S, const Part *r) { if (r->y >= S->ysrc || r->y >= S->ny || r->x >= S->xb[(int64_t)r->y]) return 0; return .5 * (r->u * r->u + (S->hold == 1 ? r->v * r->v + r->w * r->w : 0)) / S->ai + bil(S->phil, S->ny + 1, r->x, r->y) < S->lev[(int64_t)r->y]; }
static void edges(Sim *S) { const int64_t M = S->ny + 1, R = S->xrep > 0 ? (int64_t)fmin(S->nx, floor(S->xrep + 1e-6)) : S->nx; for (int64_t j = 0; j < M; j++) { int64_t m = 1; for (int64_t i = 2; i <= R; i++) if (AT(S->phil, i, j) < AT(S->phil, m, j)) m = i; double low = AT(S->phil, m, j), top = low; for (int64_t i = m + 1; i <= R; i++) top = fmax(top, AT(S->phil, i, j));
    double L = fmin(0, top); S->lev[j] = L; if (L - low <= S->vti * S->vti / S->ai) { S->xb[j] = 0; continue; } while (AT(S->phil, m, j) < L) m++; S->xb[j] = m; } }
void mark(Sim *S) { edges(S); for (int64_t p = 0; p < S->ni; p++) S->st[p] = held(S, S->i + p); }
static inline int64_t gap(uint64_t *s, double lp) { double g = log(uni(s)) / lp; return g > 1e15 ? (int64_t)1e15 : (int64_t)g; }
typedef struct { double q8[8]; int64_t nd, *dead, ne, ea, eb, ca, cb, ia, ib, oa, ob, os, of, nt; double *y, qb, vm; } Out;
int64_t run(Sim *S, int64_t nsteps, int64_t every) {
  const int64_t N = S->nx, K = S->ny, M = K + 1, G = (N + 1) * M; const double lpe = S->pe > 0 ? log1p(-S->pe) : 0, lpi = S->pi > 0 ? log1p(-S->pi) : 0; double *D = malloc(T * 2 * G * 8); Out *O = calloc(2 * T, sizeof(Out)); double *H = calloc(T * KIND * M, 8); int32_t *CN = S->hold ? malloc(T * N * K * 4) : NULL; if (S->hold) edges(S); int64_t lim = S->cap / T + 2; for (int c = 0; c < 2 * T; c++) { O[c].dead = malloc(lim * 8); O[c].y = malloc(lim * 8); }
  for (int64_t n = 0; n < nsteps && !S->status; n++) {
    dispatch_apply(T, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t c) {
      uint64_t s[4]; memcpy(s, S->s[c], 32); double *De = D + 2 * c * G, *Di = De + G, *h6 = H + c * KIND * M; int32_t *cn = CN ? CN + c * N * K : NULL; if (cn) memset(cn, 0, N * K * 4); memset(De, 0, 2 * G * 8);
      for (int sp = 0; sp < 2; sp++) { Out *o = O + 2 * c + sp; int64_t *dead = o->dead; double *ys = o->y; memset(o, 0, sizeof *o); o->dead = dead; o->y = ys; Part *P = sp ? S->i : S->e; int64_t np = sp ? S->ni : S->ne, a = np * c / T, b = np * (c + 1) / T; double k = sp ? S->ai : S->ae, lp = sp ? lpi : lpe, *W = sp ? Di : De; int64_t next = lp < 0 ? a + gap(s, lp) : b;
        for (int64_t p = a; p < b; p++) { Part r = P[p]; int64_t i = (int64_t)r.x, j = (int64_t)r.y; double f = r.x - i, h = r.y - j; int64_t m = i * M + j; double w0 = (1 - f) * (1 - h), w1 = (1 - f) * h, w2 = f * (1 - h), w3 = f * h; const double *X = S->ex + m, *Y = S->ey + m;
          r.u += k * (w0 * X[0] + w1 * X[1] + w2 * X[M] + w3 * X[M + 1]); r.v += k * (w0 * Y[0] + w1 * Y[1] + w2 * Y[M] + w3 * Y[M + 1]); double q = fmax(fabs(r.u), hypot(r.v, r.w)); if (q > o->vm) o->vm = q; double x0 = r.x, y0 = r.y; r.x += r.u;
          double v0 = r.v, w0_ = r.w; { double Y = y0 + r.v, Z = r.w, rn = sqrt(Y * Y + Z * Z), c_ = rn > 1e-12 ? Y / rn : 1, s_ = rn > 1e-12 ? Z / rn : 0, vv = r.v * c_ + r.w * s_; r.w = r.w * c_ - r.v * s_; r.v = vv; r.y = rn; } if (r.y >= K) { r.y = 2 * K - r.y - 1e-12; r.v = -r.v; } if (r.x >= N) { r.x = 2 * N - r.x - 1e-12; r.u = -r.u; }
          if (sp && S->refl && r.x > 0 && r.x < S->xrep && (y0 < S->ysrc) != (r.y < S->ysrc) && (S->refl == 2 || ((S->st[p] & 1) && y0 < S->ysrc))) { r.y = 2 * S->ysrc - r.y + (y0 < S->ysrc ? -1e-9 : 1e-9); r.v = -r.v; __atomic_fetch_add(&S->nrefl, 1, __ATOMIC_RELAXED); }
          if (r.x <= 0) { double z; { double t = x0 / (x0 - r.x); double yy = hypot(y0 + t * v0, t * w0_); if (yy >= K) yy = 2 * K - yy - 1e-12; z = yy; } int64_t jj = (int64_t)z; double B = S->g[jj] * (1 - (z - jj)) + S->g[jj + 1] * (z - jj); int onb = z >= S->ysrc; o->qb += sp ? B : -B; int kd = sp ? 4 : S->cold[p] ? 2 : 0; double sg = sp ? 1 : -1; o->q8[kd] += sg * (1 - B); o->q8[kd + 1] += sg * B; o->dead[o->nd++] = p;
            if (sp) { if (onb) o->ib++; else o->ia++; if (S->tag[p]) { if (onb) o->ob++; else o->oa++; } } else { int cold = S->cold[p]; if (onb) { o->eb++; o->cb += cold; } else { o->ea++; o->ca += cold; } if (!cold && (z < S->ysrc || S->gamb > 0)) o->y[o->ne++] = z; }
            if (sp && S->hold && S->st[p]) { h6[3 * M + (int64_t)y0]++; h6[6 * M + (int64_t)y0]++; } if (p == next) next = p + 1 + gap(s, lp); P[p] = r; continue; }
          int fresh = 0, mid = 0;
          if (p == next && !sp && r.x <= S->xel) next = p + 1 + gap(s, lp);
          else if (p == next) { if (sp && S->hold) mid = held(S, &r); double vt = sp ? S->vti : S->vte; r.u = vt * gauss(s); r.v = vt * gauss(s); r.w = vt * gauss(s); next = p + 1 + gap(s, lp); fresh = 1;
            if (!sp) S->cold[p] = 0; else if (!S->tag[p] && r.x < S->xout && r.y < S->ysrc && .5 * (r.u * r.u + r.v * r.v + r.w * r.w) / S->ai + bil(S->phil, M, r.x, r.y) < 0) { S->tag[p] = 1; o->nt++; } }
          if (sp && S->tag[p]) { if (r.x > S->xout) { S->tag[p] = 0; o->of++; } else if (r.y > S->yout) { S->tag[p] = 0; o->os++; } }
          if (sp && S->hold) { int was = S->st[p] & 1, now = held(S, &r); if (was || now || (fresh && mid)) { int64_t a0 = (int64_t)y0, a1 = (int64_t)r.y; int in = r.y < S->ysrc, from = y0 < S->ysrc;
            if (was && a1 != a0) h6[4 * M + (a1 > a0 ? a1 : a0)] += a1 > a0 ? 1 : -1; if (!fresh) mid = now; if (in && !from) { if (mid) h6[4 * M + a0]--; h6[M + a1] += now - mid; }
            if (in && from) { h6[5 * M + a1] += mid - was; h6[M + a1] += now - mid; } if (now) h6[a1]++; if (was && !now) h6[6 * M + (from ? a0 : a1)]++; S->st[p] = now ? (S->st[p] & 2) | 1 : 0; } }
          if (cn && !sp && S->cold[p]) cn[(int64_t)r.x * K + (int64_t)r.y]++;
          P[p] = r; dep(W, M, r.x, r.y, 1); } }
      memcpy(S->s[c], s, 32); });
    double *Q = D, *R = D + G; for (int c = 1; c < T; c++) { vDSP_vaddD(Q, 1, D + 2 * c * G, 1, Q, 1, G); vDSP_vaddD(R, 1, D + (2 * c + 1) * G, 1, R, 1, G); }
    uint64_t *s = S->s[0]; int64_t lost = 0; double vm = 0;
    for (int c = 0; c < T; c++) { Out *o = O + 2 * c, *q = o + 1; for (int k = 0; k < 8; k++) S->cur[k] += o->q8[k] + q->q8[k]; S->hit_ea += o->ea; S->hit_eb += o->eb; S->hit_ca += o->ca; S->hit_cb += o->cb; S->hit_ia += q->ia; S->hit_ib += q->ib; S->qb += o->qb + q->qb; S->qa += -(double)o->nd + q->nd - o->qb - q->qb; S->tagged += q->nt; S->out_a += q->oa; S->out_b += q->ob; S->out_side += q->os; S->out_far += q->of; lost += q->nd; vm = fmax(vm, fmax(o->vm, q->vm)); }
    for (int c = T - 1; c >= 0; c--) { Out *o = O + 2 * c, *q = o + 1; for (int64_t k = o->nd - 1; k >= 0; k--) { int64_t p = o->dead[k]; S->ne--; S->e[p] = S->e[S->ne]; S->cold[p] = S->cold[S->ne]; } for (int64_t k = q->nd - 1; k >= 0; k--) { int64_t p = q->dead[k]; S->ni--; S->i[p] = S->i[S->ni]; S->tag[p] = S->tag[S->ni]; if (S->hold) S->st[p] = S->st[S->ni]; } }
    int64_t fixed = 0; if (S->flux > 0) { S->carry += S->flux; fixed = (int64_t)S->carry; S->carry -= fixed; }
    for (int c = 0; c < T; c++) for (int64_t k = 0; k < (S->flux > 0 ? (c ? 0 : fixed) : O[2 * c].ne); k++) { double y = S->flux > 0 ? uni(s) * fmin(S->ysrc, K) : O[2 * c].y[k]; int64_t m = S->flux > 0 ? 1 : (int64_t)((y < S->ysrc ? S->gamma : S->gamb) + uni(s)); while (m--) { double u = S->vem * sqrt(-2 * log(uni(s))), v = S->vem * gauss(s), ww = S->vem * gauss(s), z = uni(s), x = fmax(u * z, 1e-12), Y = y + v * z, Z = ww * z, yy = sqrt(Y * Y + Z * Z), c_ = yy > 1e-12 ? Y / yy : 1, s_ = yy > 1e-12 ? Z / yy : 0, vv = v * c_ + ww * s_; ww = ww * c_ - v * s_; v = vv; if (yy >= K) { yy = 2 * K - yy - 1e-12; v = -v; } if (CN) CN[(int64_t)x * K + (int64_t)yy]++; S->cold[S->ne] = 1; S->e[S->ne++] = (Part){x, yy, u, v, ww}; dep(Q, M, x, yy, 1); S->em++; int64_t jj = (int64_t)y; double B = S->g[jj] * (1 - (y - jj)) + S->g[jj + 1] * (y - jj); S->qb += B; S->qa += 1 - B; S->cur[6] += 1 - B; S->cur[7] += B; } }
    if (CN) { int32_t mz[T] = {0}, *mx = mz; dispatch_apply(T, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t b) { for (int64_t k = N * K * b / T; k < (int64_t)(N * K * (b + 1) / T); k++) { int32_t v = 0; for (int c = 0; c < T; c++) v += CN[c * N * K + k]; if (v > mx[b]) mx[b] = v; } }); for (int b = 0; b < T; b++) if (mx[b] > S->cpeak) S->cpeak = mx[b]; }
    while (lost--) { double x = S->xrep + (N - S->xrep) * uni(s), y = K * sqrt(uni(s)); S->e[S->ne] = (Part){x, y, S->vte * gauss(s), S->vte * gauss(s), S->vte * gauss(s)}; S->cold[S->ne++] = 0; S->i[S->ni] = (Part){x, y, S->vti * gauss(s), S->vti * gauss(s), S->vti * gauss(s)}; if (S->hold && (S->st[S->ni] = held(S, S->i + S->ni))) { H[2 * M + (int64_t)y]++; H[(int64_t)y]++; } S->tag[S->ni++] = 0; dep(Q, M, x, y, 1); dep(R, M, x, y, 1); }
    vDSP_vsubD(Q, 1, R, 1, S->rho, 1, G); solve(S); for (int64_t k = 0; k < G; k++) S->phil[k] += S->sml * (S->phi[k] - S->phil[k]);
    if (n % every == 0) { vDSP_vaddD(S->aphi, 1, S->phi, 1, S->aphi, 1, G); vDSP_vaddD(S->ane, 1, Q, 1, S->ane, 1, G); vDSP_vaddD(S->ani, 1, R, 1, S->ani, 1, G); if (S->hold) { edges(S); double v[4] = {0, 0, 1e300, 0}, top = 0; double At = 0; for (int64_t j = 0; j < M; j++) At += S->area[j]; for (int64_t i = N / 2; i <= N; i++) for (int64_t j = 0; j < M; j++) v[0] -= AT(S->phi, i, j) * S->area[j]; v[0] /= At * (N + 1 - N / 2); v[1] = S->vb + v[0]; int64_t in = (int64_t)fmax(1, rint(fmin(S->ysrc, K) / 2)); for (int64_t i = 1; i < (S->xrep > 0 ? S->xrep : N / 2); i++) { double z = 0; for (int64_t j = 0; j < in; j++) z += AT(S->phi, i, j); z /= in; if (z < v[2]) v[2] = top = z; top = fmax(top, z); } v[3] = fmin(-v[2], top - v[2]);
      for (int q = 0; q < 4; q++) { double *f = S->fs + 4 * q; f[0] += v[q]; f[1] += v[q] * v[q]; f[2] = fmin(f[2], v[q]); f[3] = fmax(f[3], v[q]); } for (int64_t p = 0; p < S->ne; p++) if (S->cold[p]) dep(S->acold, M, S->e[p].x, S->e[p].y, 1); } int64_t t = 0; for (int64_t p = 0; p < S->ni; p++) t += S->tag[p]; S->sum_tag += t; S->sum_vb += S->vb; S->steps++; double q = S->qa + S->qb; for (int64_t k = 0; k < G; k++) q += S->rho[k]; S->resid = fmax(S->resid, fabs(q)); }
    if (vm > S->vmax) S->vmax = vm;
    if (vm >= 1) S->status = 3; if (S->ne + 2000 > S->cap || S->ni + 2000 > S->cap) S->status = 4;
  }
  if (S->hold) for (int c = 0; c < T; c++) for (int64_t k = 0; k < KIND * M; k++) S->trap[k] += H[c * KIND * M + k]; free(H); free(CN);
  for (int c = 0; c < 2 * T; c++) { free(O[c].dead); free(O[c].y); } free(O); free(D); return S->status;
}
