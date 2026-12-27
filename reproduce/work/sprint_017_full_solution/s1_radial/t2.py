"""Known runs (in-sample, seen before): does the solver give their V and dip width? Starts from the saved mean profile only as a first guess."""
import sys,time,numpy as np
from rks import *
T14='/path/to/limen/work/sprint_016_complete_solution/track14_morales_crespo/r/'
def prof(n,T0=3000):
    p=np.genfromtxt(T14+n+'.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);T=T[T>T0] if (T>T0).any() else T[-3:];g=[p[p['t']==t] for t in T];return g[0]['r']*5,np.mean([a['phi'] for a in g],0),np.mean([a['nion'] for a in g],0)
V0={0:.2618,1:.197,2:.1785}
def run(n,d,C,rn,**k):
    s=Box(d,rn=rn,**k);nul=C*V0[d]*s.cs**2/(s.nui*s.L**2);r,p,ni=prof(n);y=np.r_[s.start(r,p),np.log(nul) if nul>0 else -50.];ln=y[-1]
    t=time.time();y,e=s.newton(y,lambda z:(z[-1]-ln)*.1,verbose=k.get('v',0) if 0 else 0);o=s.res(y,True)
    X=np.linspace(5,35,len(p)) ;ph=o['phi'];R=np.interp(r,s.X,ph);w=r**d*np.gradient(r);m=r>=20;Vr=p[0]-(p[m]*w[m]).sum()/w[m].sum();j=(r>6.5)&(p>p[0]);Dr=(r[j][0]-5)/30 if j.any() and r[j][0]<32 else 0
    print(f"{n:9s} d{d} C {C:5.2f} | V solver {o['V']:+.3f} run {Vr:+.3f} | D/L {o['rd']:.2f} run {Dr:.2f} | b {o['b']:.3f} run {p[0]-p.min():.3f} | Jion/loss {o['ji']/max(o['los'],1e-12) if nul else 0:.2f} | profile rms diff {np.sqrt(((R-p)**2)[(r<32)].mean()):.3f} | rms {o['err']:.4f} max {o['errm']:.3f} {time.time()-t:.0f}s left {o['left']}",flush=True)
    return s,y,o
if __name__=='__main__':
    for a in sys.argv[1:]: n,C,rn=a.split(':');run(n,int(n[1]),float(C),float(rn))
