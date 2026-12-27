"""One case with its convergence printed. t5.py RUN:C:rn"""
import sys,time,numpy as np
from t2 import *
n,C,rn=sys.argv[1].split(':');C=float(C);d=int(n[1]);kn=float(sys.argv[2]) if len(sys.argv)>2 else 1.
s=Box(d,rn=float(rn),knots=kn);r,p,ni=prof(n);nul=C*V0[d]*s.cs**2/(s.nui*s.L**2);ln=np.log(nul) if C else -50.;y=np.r_[s.start(r,p),ln]
y,e=s.newton(y,lambda z:(z[-1]-ln)*.1,verbose=1);o=s.res(y,True);np.save(f'st_{n}.npy',y)
print('V %+.3f D %.3f b %.3f rms %.4f max %.3f at knot x=%.2f'%(o['V'],o['rd'],o['b'],o['err'],o['errm'],s.xk[abs(o['q']).argmax()]-5));q=o['q'];print('largest residuals:',[(round(s.xk[i]-5,2),round(q[i],3)) for i in np.argsort(-abs(q))[:8]])
