"""exact tests of disc.c / disc.py"""
import sys
from disc import *
from scipy.special import jv,jn_zeros
bad=0
def ck(n,v,lim): 
    global bad;ok=v<=lim;bad+=not ok;print('%-62s %.3g (limit %.3g) %s'%(n,v,lim,'ok' if ok else 'FAIL'),flush=True)
# 1 field: J0(k r) sin(pi x/2L) type charge, second order
E=[]
for n in(40,80,160):
    s=Disc(1.,1.,1./n,1e-12,8);S=s.S;al=jn_zeros(1,1)[0];x=np.arange(n+1)/n;R,X=x[None,:],x[:,None];f=jv(0,al*R)*np.sin(np.pi*X/2);k2=al**2+np.pi**2/4;q=(k2*f/n**2)*s.a["area"];q[[0,-1]]*=.5;s.a["rho"][:]=q.ravel();lib.solve(S);E.append(abs(s.a["phi"].reshape(s.shape)-f).max())
ck('field: Bessel solution, error at 160 cells',E[2],2e-4);ck('field: order of convergence, |order-2|',abs(np.log2(E[1]/E[2])-2),.1)
# 2 disc of radius a at 0, the plane around at -1, empty half space: on the axis -x/sqrt(x^2+a^2)
n=320;s=Disc(1.,1.,1./n,1e-12,2,a=.08,joint=0.,wide=1e-6,cap=.01);x=np.arange(n+1)/n;u=-s.a["ub"].reshape(s.shape)[:,0];ex=-x/np.sqrt(x*x+.08**2);k=x<.12;ck('field: disc in a plane, on the axis x < 1.5 a',abs(u-ex)[k].max(),.02)
# 3 one free particle: straight line in 3D
s=Disc(1.,1.,.02,1e-12,1,a=None);S=s.S;S.gamma=0;S.ne,S.ni=1,1;S.ai=0;S.ae=0;p0=np.array([20.,30.3,.01,-.21,.13]);s.a["e"][0]=p0;s.a["i"][0]=[40,45,0,0,0];lib.deposit(S);S.xrep=S.xel=25;lib.run(S,180,10);e=s.a["e"][0];rr=np.hypot(p0[1]+180*p0[3],180*p0[4]);ck('orbit: free flight past the axis, radius after 180 steps',abs(e[1]-rr),1e-9);ck('orbit: angular momentum r w',abs(e[1]*e[4]-p0[1]*p0[4]),1e-9)
# 4 plasma oscillation along x between wall far away: quiet start, both species, ions fixed
n0=1e14;wp=np.sqrt(n0*QE*QE/EPS0/ME);h=2e-4;s=Disc(.02,.01,h,.05/wp,40,n0=n0,te=.01,ti=1e-6,mi=1e6,seed=3);S=s.S;S.gamma=0;nx,ny=S.nx,S.ny;g=np.random.default_rng(1);N=int(s.full);x=(np.arange(N)+.5)/N*nx;y=ny*np.sqrt((np.arange(N)*.6180339887)%1);S.ne=S.ni=N;s.a["i"][:N]=np.c_[x,y,0*x,0*x,0*x];s.a["e"][:N]=np.c_[np.clip(x+.05*np.sin(np.pi*x/nx),1e-6,nx-1e-6),y,0*x,0*x,0*x];lib.deposit(S);S.qa=-s.a["rho"].sum();b=np.sin(np.pi*np.arange(nx+1)/nx);H=[]
for k in range(700): lib.run(S,1,10);H.append((s.a["ex"].reshape(s.shape)*b[:,None]*s.a["area"]).sum())
H=np.array(H);H-=H.mean();z=np.flatnonzero(H[1:]*H[:-1]<0);t=z+H[z]/(H[z]-H[z+1]);w=np.pi/np.diff(t).mean()/.05;ck('plasma oscillation along x: |w/wpe - 1|',abs(w-1),.01);ck('charge residual (particles)',S.resid,1e-5)
# 5 emission, redraw, return run: numbers and charge stay
h=1.25e-4;vt,cs=np.sqrt(QE*20/ME),np.sqrt(QE*20/AMU);s=Disc(.05,.0065,h,8e-12,16,a=.005,gamma=2.,nue=8*vt/.1,nui=12*cs/.1,seed=5,vset=-40.);s.fill().share().count();n1=int(s.S.ni);o=s.go(8e-12*300);ck('full step: ions lost or made',abs(int(s.S.ni)-n1),0);ck('full step: charge residual',s.S.resid,1e-5);ck('full step: neighbour voltage error (V)',abs(o['vb']+40),1e-6);ck('full step: fastest particle, cells per step',s.S.vmax,1.);ck('uniform fill: density near axis and edge against 1',max(abs(s.dens(s.a["ani"]/s.S.steps)[200:,1:4].mean()-1),abs(s.dens(s.a["ani"]/s.S.steps)[200:,40:50].mean()-1)),.06)
print('ALL OK' if not bad else f'{bad} FAILED')
