/* Same sums as follow.c. One class at a time in a small local column, classes shared between threads. J must be sorted. */
#include <dispatch/dispatch.h>
#include <stdlib.h>
#include <string.h>
void follow(long n, double *X, double *V, double *W, const long *J, long nJ, long N, double dx, const double *a, double nu, double dt, double cut, double xfar, double *R, double *hit, double *far, long threads) {
  const double L = N * dx, q = __builtin_exp(-nu * dt), r = (1 - q) / nu, u = 1 / dx, k = dt * u; const long parts = nJ > 1 ? threads : 1;
  long *at = malloc((nJ + 1) * sizeof(long)); { long p = 0; for (long j = 0; j <= nJ; j++) { while (p < n && J[p] < j) p++; at[j] = p; } }
  dispatch_apply(parts, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t part) { double *col = malloc(N * sizeof(double));
    for (long j = part; j < nJ; j += parts) { memset(col, 0, N * sizeof(double)); double h = 0, f = 0;
      for (long p = at[j]; p < at[j + 1]; p++) { double x = X[p] * u, v = V[p] * k, w = W[p], end = cut * w, top = 0;
        while (w > end) { long c = (long)x; if (c > N - 1) c = N - 1; col[c] += w; w *= q; v += a[c] * dt * k; x += v; if (x > N) { x = 2 * N - x; v = -v; } if (x > top) top = x; if (x <= 0) { h += w; if (top > xfar * u) f += w; break; } } }
      hit[j] = h; far[j] = f; for (long c = 0; c < N; c++) R[c * nJ + j] = col[c] * r; } free(col); }); free(at); (void)L; }
