"""gum.py: Gummel iteration for the equations of rks.py on the full mesh (no knots). Given phi: exact orbits give ion and electron densities. Then one nonlinear Poisson solve
in which ions answer like exp(-dphi/Tl) (Tl = local ion spread, at least Ti) and hot electrons like exp(dphi). The answer model only sets the path: at the fixed point dphi = 0 and the exact densities satisfy Poisson.
target: None = nul given; or a dip width D/L to hold, then nul is adjusted (this can follow a branch round a turning point)."""
import numpy as np
from scipy.linalg import solve_banded
from rks import *
def gummel(s,phi,nul,target=None,nit=150,rel=.6,tol=3e-4,tmax=45.,verbose=0,Tl=None,gain=.5,rw=.25,mem=6):
    X,dx,N=s.X,s.dx,s.N;Ac=s.vol/dx**2      # flux conductance r^d/dx
    vn=np.r_[s.vol[0]/2,(s.vol[1:]+s.vol[:-1])/2,s.vol[-1]/2];t0=time.time();Tl=2*s.Ti if Tl is None else Tl;h=[]
    phi=phi-phi[-1]
    for it in range(nit):
        nh,ne,jh,je=s.el(phi);ni,ji,rd,los,left=s.ion(phi,nul);qi=np.r_[ni[0]*s.vol[0]/2,(ni[1:]*s.vol[1:]+ni[:-1]*s.vol[:-1])/2,ni[-1]*s.vol[-1]/2]
        # wall potential from the current balance
        dw=s.Tem*np.log(max(je,1e-6)/max(jh-ji,1e-3));dw=np.clip(rw*dw,-.02,.02);p=phi.copy();p[0]+=dw
        for _ in range(30):
            d=p-phi;a=qi*np.exp(np.clip(-d/Tl,-30,30));b=nh*vn*np.exp(d);F=np.zeros(N+1);F[1:-1]=Ac[1:]*(p[2:]-p[1:-1])-Ac[:-1]*(p[1:-1]-p[:-2])+(a-b-ne*vn)[1:-1];D=-(Ac[1:]+Ac[:-1])-(a/Tl+b)[1:-1]
            M=np.zeros((3,N-1));M[0,1:]=Ac[1:-1];M[1]=D;M[2,:-1]=Ac[1:-1];u=solve_banded((1,1),M,-F[1:-1]);u=np.clip(u,-3*Tl,3*Tl);p[1:-1]+=u
            if abs(u).max()<1e-7: break
        d=p-phi;w=np.sqrt((d[1:-1]**2*dx[1:]).sum()/s.L);D_=(rd-s.R)/s.L if rd else 0.;h.append(w)
        # Anderson mixing: path only, the fixed point (d=0) is unchanged
        if not it: Xs,Ds=[],[]
        Xs.append(phi.copy());Ds.append(d.copy());Xs,Ds=Xs[-mem:],Ds[-mem:]
        if it>6 and len(Ds)>2 and target is None:
            dD=np.array([Ds[i+1]-Ds[i] for i in range(len(Ds)-1)]).T;dX=np.array([Xs[i+1]-Xs[i] for i in range(len(Xs)-1)]).T;W=np.sqrt(np.r_[dx[0],dx])[:,None];g=np.linalg.lstsq(np.vstack([W*dD,1e-2*np.linalg.norm(W*dD)*np.eye(dD.shape[1])]),np.r_[W[:,0]*d,np.zeros(dD.shape[1])],rcond=None)[0];st=rel*d-(dX+rel*dD)@g;m=abs(st).max();phi=phi+st*min(1,.02/m)
        else: phi=phi+rel*d
        if target is not None: nul*=np.exp(np.clip(gain*(D_-target),-.05,.05))       # wider dip than wanted: more loss narrows it
        if verbose and it%verbose==0: o=obs(s,phi);print('  it %3d dphi rms %.5f max %.4f at x=%.2f | V %+.4f D %.3f b %.3f je-jh+ji %+.4f nul %.4g %.0fs'%(it,w,abs(d).max(),X[abs(d).argmax()]-5,o[0],D_,phi[0]-phi.min(),je-jh+ji,nul,time.time()-t0),flush=True)
        if (w<tol and abs(je-jh+ji)<2e-3 and (target is None or abs(D_-target)<2e-3)) or time.time()-t0>tmax: break
    V=obs(s,phi)[0];return dict(phi=phi,nul=nul,V=V,D=D_,b=phi[0]-phi.min(),err=w,cur=je-jh+ji,ji=ji,los=los,it=it+1,ok=bool(w<tol and abs(je-jh+ji)<2e-3),ni=ni,nh=nh,ne=ne,sec=time.time()-t0,left=left)
def obs(s,phi):
    pc=.5*(phi[1:]+phi[:-1]);o=s.xc>=s.R+s.L/2;return phi[0]-(pc*s.vol)[o].sum()/s.vol[o].sum(),
if __name__=='__main__':
    from t2 import T14,V0
    n,C,rn=sys.argv[1].split(':');C=float(C);d=int(n[1]);s=Box(d,rn=float(rn),nv=12,nl=3,npos=3);p=np.genfromtxt(T14+n+'.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);T=T[T>3000];phi=np.mean([p['phi'][p['t']==t] for t in T],0);nul=C*V0[d]*s.cs**2/(s.nui*s.L**2)
    print(n,'run: V %+.3f'%obs(s,phi)[0]);o=gummel(s,phi,nul,verbose=15,tmax=40.);print({k:(round(float(o[k]),4)) for k in('V','D','b','err','cur','ji','los','it','ok','sec')});np.savez(f'g_{n}.npz',**o)
