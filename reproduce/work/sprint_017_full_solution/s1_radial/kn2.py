"""kn2.py RUN:C:rn ... : gum2+Tail against saved runs, first guess = saved profile (check, not blind)"""
import sys
from gum2 import *
from t2 import T14
V0={0:.2618,1:.197,2:.1785}
for a in sys.argv[1:]:
    n,C,rn=a.split(':');C=float(C);d=int(n[1]);s=Tail(d,rn=float(rn),nv=12,npos=3,nl=3);p=np.genfromtxt(T14+n+'.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);T=T[T>3000] if (T>3000).any() else T;P=np.array([p['phi'][p['t']==t] for t in T]);phi=P.mean(0);v=[obs(s,f)[0] for f in P]
    up=np.flatnonzero(phi[8:]>=phi[0]);Dr=(s.X[up[0]+8]-5)/30 if len(up) and s.X[up[0]+8]<s.S-3 else 0;o=solve(s,phi,C*V0[d]*s.cs**2/(s.nui*s.L**2),tmax=15.)
    print(f"{n:9s} C {C:5.2f} | V {o['V']:+.3f} run {np.mean(v):+.3f} (range {min(v):+.2f} {max(v):+.2f}) | D/L {o['D']:.2f} run {Dr:.2f} | ji/loss {o['ji']/max(o['los'],1e-12):.2f} | {'ok' if o['ok'] else 'NOT CONVERGED'} e {o['err']:.1e} cur {o['cur']:+.4f} it {o['it']} back {o['back']} {o['sec']:.0f}s",flush=True)
