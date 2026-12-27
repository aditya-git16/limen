"""mk.py: builds disc.c from s2_strip/pic4r/pic2d.c by listed changes (each must match exactly once). x: distance from the wall, y: radius r. Particles carry three velocities.
Node ring areas (hat function integrals, per 2 pi, in cells^2): A0 = 1/6, Aj = j, AK = K/2 - 1/6. Radial face at j+1/2 has r = j + 1/2."""
s=open('../s2_strip/pic4r/pic2d.c').read()
def R(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:90]);s=s.replace(a,b)
R("typedef struct { double x, y, u, v; } Part;","typedef struct { double x, y, u, v, w; } Part;   /* w: speed around the axis */")
R("  double pad_;","  double *area, *lamr; double rref;   /* area: ring area of each node; lamr: radial eigenvalues; rref: radius in cells at which one cell holds ppc particles at density N0 */")
# field solve
R("AT(a, i, j) = i ? AT(q, i, j) * (j == 0 || j == K ? 2 : 1) * (i == N ? 2 : 1) : w[j];","AT(a, i, j) = i ? AT(q, i, j) / S->area[j] * (i == N ? 2 : 1) : w[j];")
R("double d = 4 - 2 * cos(M_PI * k / K), up","double d = 2 + S->lamr[k], up")
R("const int64_t K = S->ny, M = K + 1; double hw = j == 0 || j == K ? .5 : 1, f = hw * (p[j] - p[M + j]); if (j) f += .5 * (p[j] - p[j - 1]); if (j < K) f += .5 * (p[j] - p[j + 1]);","const int64_t K = S->ny, M = K + 1; double f = S->area[j] * (p[j] - p[M + j]); if (j) f += .5 * (j - .5) * (p[j] - p[j - 1]); if (j < K) f += .5 * (j + .5) * (p[j] - p[j + 1]);")
R("  for (int64_t j = 0; j < M; j++) for (int64_t k = 0; k < M; k++) { double c = cos(M_PI * j * k / K); S->cosm[j * M + k] = c; S->fwd[k * M + j] = 2. / K * c * (j == 0 || j == K ? .5 : 1) * (k == 0 || k == K ? .5 : 1); }\n","  /* cosm (modes), fwd (their inverse) and lamr are filled by disc.py */\n")
R("wallq(S, p, S->rho, j) * (j == 0 || j == K ? 2 : 1); } }","wallq(S, p, S->rho, j) / S->area[j]; } }")
# start and held ions
R("double x = S->nx * uni(s), y = S->ny * uni(s); S->e[p] = (Part){x, y, S->vte * gauss(s), S->vte * gauss(s)}; S->i[p] = (Part){x, y, S->vti * gauss(s), S->vti * gauss(s)};","double x = S->nx * uni(s), y = S->ny * sqrt(uni(s)); S->e[p] = (Part){x, y, S->vte * gauss(s), S->vte * gauss(s), S->vte * gauss(s)}; S->i[p] = (Part){x, y, S->vti * gauss(s), S->vti * gauss(s), S->vti * gauss(s)};")
R("(S->hold == 1 ? r->v * r->v : 0)","(S->hold == 1 ? r->v * r->v + r->w * r->w : 0)")
# push: straight flight in the plane across the axis, then back to radius and radial/around speeds
R("double q = fmax(fabs(r.u), fabs(r.v)); if (q > o->vm) o->vm = q; double x0 = r.x, y0 = r.y; r.x += r.u; r.y += r.v;","double q = fmax(fabs(r.u), hypot(r.v, r.w)); if (q > o->vm) o->vm = q; double x0 = r.x, y0 = r.y; r.x += r.u;")
R("double v0 = r.v; if (r.y < 0) { r.y = -r.y; r.v = -r.v; } if (r.y >= K) { r.y = 2 * K - r.y - 1e-12; r.v = -r.v; }","double v0 = r.v, w0_ = r.w; { double Y = y0 + r.v, Z = r.w, rn = sqrt(Y * Y + Z * Z), c_ = rn > 1e-12 ? Y / rn : 1, s_ = rn > 1e-12 ? Z / rn : 0, vv = r.v * c_ + r.w * s_; r.w = r.w * c_ - r.v * s_; r.v = vv; r.y = rn; } if (r.y >= K) { r.y = 2 * K - r.y - 1e-12; r.v = -r.v; }")
R("double z = r.y; if (y0 != z) { double t = x0 / (x0 - r.x); double yy = fabs(y0 + t * v0); if (yy >= K) yy = 2 * K - yy - 1e-12; z = yy; }","double z; { double t = x0 / (x0 - r.x); double yy = hypot(y0 + t * v0, t * w0_); if (yy >= K) yy = 2 * K - yy - 1e-12; z = yy; }")
R("r.u = vt * gauss(s); r.v = vt * gauss(s); next","r.u = vt * gauss(s); r.v = vt * gauss(s); r.w = vt * gauss(s); next")
R(".5 * (r.u * r.u + r.v * r.v) / S->ai",".5 * (r.u * r.u + r.v * r.v + r.w * r.w) / S->ai")
# emission and return
R("double u = S->vem * sqrt(-2 * log(uni(s))), v = S->vem * gauss(s), z = uni(s), x = fmax(u * z, 1e-12), yy = y + v * z; if (yy < 0) { yy = -yy; v = -v; } if (yy >= K) { yy = 2 * K - yy - 1e-12; v = -v; }","double u = S->vem * sqrt(-2 * log(uni(s))), v = S->vem * gauss(s), ww = S->vem * gauss(s), z = uni(s), x = fmax(u * z, 1e-12), Y = y + v * z, Z = ww * z, yy = sqrt(Y * Y + Z * Z), c_ = yy > 1e-12 ? Y / yy : 1, s_ = yy > 1e-12 ? Z / yy : 0, vv = v * c_ + ww * s_; ww = ww * c_ - v * s_; v = vv; if (yy >= K) { yy = 2 * K - yy - 1e-12; v = -v; }")
R("S->e[S->ne++] = (Part){x, yy, u, v}; dep(Q","S->e[S->ne++] = (Part){x, yy, u, v, ww}; dep(Q")
R("y = K * uni(s); S->e[S->ne] = (Part){x, y, S->vte * gauss(s), S->vte * gauss(s)}; S->cold[S->ne++] = 0; S->i[S->ni] = (Part){x, y, S->vti * gauss(s), S->vti * gauss(s)};","y = K * sqrt(uni(s)); S->e[S->ne] = (Part){x, y, S->vte * gauss(s), S->vte * gauss(s), S->vte * gauss(s)}; S->cold[S->ne++] = 0; S->i[S->ni] = (Part){x, y, S->vti * gauss(s), S->vti * gauss(s), S->vti * gauss(s)};")
# the far plasma voltage is an area mean
R("for (int64_t k = N / 2 * M; k < G; k++) v[0] -= S->phi[k]; v[0] /= G - N / 2 * M;","double At = 0; for (int64_t j = 0; j < M; j++) At += S->area[j]; for (int64_t i = N / 2; i <= N; i++) for (int64_t j = 0; j < M; j++) v[0] -= AT(S->phi, i, j) * S->area[j]; v[0] /= At * (N + 1 - N / 2);")
s=s.replace("/* 2D2V electrostatic particle code: x from the wall (0) to a mirror (nx), y between two mirrors (0, ny).","/* Sprint 017, built by mk.py from the strip code. AXISYMMETRIC disc: x from the wall (0) to a mirror (nx), y = RADIUS from the axis (0) to a mirror (ny); 2D3V.\n   Original text: 2D2V electrostatic particle code: x from the wall (0) to a mirror (nx), y between two mirrors (0, ny).",1)
open('disc.c','w').write(s);print('disc.c written',len(s))
