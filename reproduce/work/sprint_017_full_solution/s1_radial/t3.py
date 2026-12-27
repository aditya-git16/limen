"""Where does the residual sit? Densities of the solver in the saved mean potential of a run, against the run's own densities. No iteration, seconds."""
import sys,numpy as np
from rks import *
from t2 import T14,V0
for a in sys.argv[1:]:
    n,C,rn=a.split(':');C=float(C);d=int(n[1]);s=Box(d,rn=float(rn));p=np.genfromtxt(T14+n+'.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);T=T[T>3000];g=[p[p['t']==t] for t in T];M=lambda c:np.mean([q[c] for q in g],0)
    phi=M('phi');r=g[0]['r']*5;print(n,'mesh same as run:',abs(r-s.X).max()<1e-3 if len(r)==len(s.X) else (len(r),len(s.X)));phi=np.interp(s.X,r,phi)
    nh,ne,jh,je=s.el(phi);ni,ji,rd,los,left=s.ion(phi,C*V0[d]*s.cs**2/(s.nui*s.L**2));N=np.interp(s.X,s.xc,ni);f=lambda c:np.interp(s.X,r,M(c))
    y=s.start(s.X,phi);o=s.res(np.r_[y,np.log(C*V0[d]*s.cs**2/(s.nui*s.L**2)) if C else -50.],True)
    print('  wall currents: hot %.4f emitted out %.4f ions %.4f | spline error of phi %.4f'%(jh,je,ji,abs(o['phi']-phi).max()));print('     x     phi   n_hot(run)     n_em(run)      n_i(run)    residual at knot')
    for i,k in enumerate(s.k):
        if i%2==0 and 0<i<s.n-1: print('  %5.2f %+.3f  %.3f (%.3f)  %.3f (%.3f)  %.3f (%.3f)  %+.3f'%(s.X[k]-5,phi[k],nh[k],f('nhot')[k],ne[k],f('nem')[k],N[k],f('nion')[k],o['q'][i]))
