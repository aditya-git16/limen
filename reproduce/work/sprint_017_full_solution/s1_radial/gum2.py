"""gum2.py: gum.py's loop with a guard. Same fixed point (dphi = 0, currents balanced). The best state so far is kept; when the error grows 4 times above it the loop goes back there, forgets its mixing history and halves the step."""
import numpy as np,time
from scipy.linalg import solve_banded
from tail import Tail
from gum import obs
def step(s,phi,nul,Tl,rw):
    N=s.N;Ac=s.vol/s.dx**2;vn=np.r_[s.vol[0]/2,(s.vol[1:]+s.vol[:-1])/2,s.vol[-1]/2]
    nh,ne,jh,je=s.el(phi);ni,ji,rd,los,left=s.ion(phi,nul);qi=np.r_[ni[0]*s.vol[0]/2,(ni[1:]*s.vol[1:]+ni[:-1]*s.vol[:-1])/2,ni[-1]*s.vol[-1]/2]
    dw=np.clip(rw*s.Tem*np.log(max(je,1e-6)/max(jh-ji,1e-3)),-.02,.02);p=phi.copy();p[0]+=dw
    for _ in range(30):
        d=p-phi;a=qi*np.exp(np.clip(-d/Tl,-30,30));b=nh*vn*np.exp(d);F=Ac[1:]*(p[2:]-p[1:-1])-Ac[:-1]*(p[1:-1]-p[:-2])+(a-b-ne*vn)[1:-1];D=-(Ac[1:]+Ac[:-1])-(a/Tl+b)[1:-1]
        M=np.zeros((3,N-1));M[0,1:]=Ac[1:-1];M[1]=D;M[2,:-1]=Ac[1:-1];u=np.clip(solve_banded((1,1),M,-F),-3*Tl,3*Tl);p[1:-1]+=u
        if abs(u).max()<1e-7: break
    return p-phi,dict(ji=ji,los=los,cur=je-jh+ji,D=(rd-s.R)/s.L if rd else 0.,ni=ni,nh=nh,ne=ne,left=left)
def solve(s,phi,nul,rel=.6,tol=2e-4,ctol=2e-3,tmax=30.,mem=6,rw=.3,verbose=0,nit=5000):
    phi=phi-phi[-1];t0=time.time();Tl=2*s.Ti;W=np.sqrt(np.r_[s.dx[0],s.dx]);best=None;rel0=rel;Xs,Ds,back=[],[],0
    for it in range(nit):
        d,o=step(s,phi,nul,Tl,rw);e=np.sqrt((d[1:-1]**2*s.dx[1:]).sum()/s.L);m=e+.1*abs(o['cur'])
        if best is None or m<best[0]: best=(m,phi.copy(),o,e);since=0
        else: since+=1
        if verbose and it%verbose==0: print('  it %3d e %.5f cur %+.4f V %+.4f D %.3f rel %.2f %.0fs'%(it,e,o['cur'],obs(s,phi)[0],o['D'],rel,time.time()-t0),flush=True)
        ok=e<tol and abs(o['cur'])<ctol
        if ok: best=(m,phi.copy(),o,e)
        if ok or time.time()-t0>tmax: break
        if m>4*best[0] and it>8: phi=best[1].copy();rel=max(rel*.5,.05);Xs,Ds=[],[];back+=1;continue
        if since==0 and rel<rel0: rel=min(rel*1.02,rel0)
        Xs.append(phi.copy());Ds.append(d.copy());Xs,Ds=Xs[-mem:],Ds[-mem:];st=rel*d
        if len(Ds)>3:
            dD=np.diff(np.array(Ds),axis=0).T;dX=np.diff(np.array(Xs),axis=0).T;A=W[:,None]*dD;g=np.linalg.lstsq(np.vstack([A,3e-2*np.linalg.norm(A)*np.eye(A.shape[1])]),np.r_[W*d,np.zeros(A.shape[1])],rcond=None)[0];st=rel*d-(dX+rel*dD)@g
        phi=phi+st*min(1,.02/abs(st).max())
    m,phi,o,e=best;return dict(phi=phi,nul=nul,V=obs(s,phi)[0],b=phi[0]-phi.min(),err=e,ok=bool(e<tol and abs(o['cur'])<ctol),it=it+1,back=back,sec=time.time()-t0,**o)
