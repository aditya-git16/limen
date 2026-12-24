/* Follow test electrons in a fixed potential. R[c*nJ+j]: time spent in cell c per electron of class j; hit, far: weight reaching the wall (far: also went past xfar). */
void follow(long n, double *X, double *V, double *W, const long *J, long nJ, long N, double dx, const double *a, double nu, double dt, double cut, double xfar, double *R, double *hit, double *far) {
  const double L = N * dx, q = __builtin_exp(-nu * dt), r = (1 - q) / nu;
  for (long p = 0; p < n; p++) { double x = X[p], v = V[p], w = W[p], end = cut * w; const long j = J[p]; int t = 0;
    while (w > end) { long c = (long)(x / dx); if (c > N - 1) c = N - 1; R[c * nJ + j] += w * r; w *= q; v += a[c] * dt; x += v * dt; if (x > L) { x = 2 * L - x; v = -v; } if (x > xfar) t = 1;
      if (x <= 0) { hit[j] += w; if (t) far[j] += w; break; } } } }
