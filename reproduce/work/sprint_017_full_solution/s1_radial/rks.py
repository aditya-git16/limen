"""rks.py: steady kinetic boundary solver for an emitting wall, plane d=0, cylinder d=1, sphere d=2. No fitted number, no particles, no waves.
Units: lambda_D, 1/w_pe, v_T=sqrt(Te/me), Te/e, density of the hot reservoir. Same box as cpic14d with clo=2 cxp=2 uni=1 (sprint 016 track 14).
Electrons: collisionless orbits, energy and angular momentum exact, hot Maxwellian enters at S, half Maxwellian emitted at R with flux J.
Ions: flights with angular momentum between resets (rate nui, to a Maxwellian Ti), loss nul inside the dip, lost and wall-hitting ions given back uniformly per volume beyond it.
Unknowns: phi at spline knots (phi(S)=0) and ln nul. Equations: Poisson in weak form, wall current = 0, and a continuation condition."""
import ctypes as C,numpy as np,sys,time
from pathlib import Path
from scipy.special import erfc,erfcx,erf,erfcinv
from scipy.interpolate import CubicSpline
_f=C.CDLL(str(Path(__file__).resolve().parent/'flightr.dylib')).flight;_f.restype=None
pd=lambda a:a.ctypes.data_as(C.c_void_p);I=C.c_int64
class Box:
    def __init__(s,d,R=5.,L=30.,J=1.,Tem=.2,Ti=.01,mi=1836.,rn=4.,nul=0.,N=300,dr=.05,nv=16,nl=4,npos=4,nlam=80,knots=1.,fill=1.):
        s.__dict__.update({k:v for k,v in locals().items() if k!='s'});s.cs=mi**-.5;s.nui=rn*s.cs/L;s.S=S=R+L
        b=(L-dr*N)/N**2;j=np.arange(N+1);s.X=X=R+dr*j+b*j*j;s.dx=np.diff(X);m=d+1;s.vol=(X[1:]**m-X[:-1]**m)/m;s.xc=.5*(X[1:]+X[:-1]);s.A=X**d
        t=np.r_[0,.08,.16,.26,.38,.52,.7,.9,1.15,1.45,1.8,2.2,2.7,3.3,4,4.8,5.8,7,8.3,9.7,11.2,12.8,14.5,16.3,18.1,20,21.8,23.5,25,26.2,27.1,27.8,28.4,28.85,29.2,29.45,29.62,29.75,29.86,30]*1.
        if knots>1: t=np.unique(np.r_[t,.5*(t[1:]+t[:-1])])
        t=t[t<=6].tolist()+(6+(t[t>6]-6)*(L-9)/(21)).tolist() if L!=30 else t
        t=np.array(t);t=t*L/t[-1];k=np.unique([np.argmin(abs(X-R-a)) for a in t]);s.k=k;s.xk=X[k];s.n=len(k)
        E=np.eye(s.n);s.P=np.array([CubicSpline(s.xk,e,bc_type='natural')(X) for e in E]).T;s.H=np.array([np.interp(X,s.xk,e) for e in E]).T;s.Hc=.5*(s.H[1:]+s.H[:-1]);s.dH=np.diff(s.H,axis=0)/s.dx[:,None];s.Ac=s.vol/s.dx
        s.wt=(s.Hc*s.vol[:,None]).sum(0)
        # classes of angular momentum: lam = L^2/2, exact weights at every r
        if d==0: s.lam=np.zeros(1);s.edge=None
        else: e=np.r_[0,np.geomspace(1e-4,12,nlam)]
        s.ze=None if d==0 else e
        # ion start points, frozen quadrature
        g=.6180339887;ii=np.arange(N);po=(np.arange(npos)+.5)/npos;h=nv//2;p=(np.arange(h)+.5)/h
        c,a,q,l,sg=np.meshgrid(ii,np.arange(npos),np.arange(h),np.arange(nl if d else 1),[1,-1],indexing='ij');c,a,q,l,sg=[z.ravel() for z in(c,a,q,l,sg)]
        f=(a+.5)/npos;x=(X[c]**m+f*(X[c+1]**m-X[c]**m))**(1/m);vt=np.sqrt(Ti/mi);sh=((a*g+l*g*g+.3)%1);u=vt*np.sqrt(2)*erfcinv(np.clip((q+sh)/h,1e-6,1-1e-9))
        fl=(l+((a*g+q*g*g+.5)%1))/(nl if d else 1);z=0*fl if d==0 else -np.log(1-np.clip(fl,0,1-1e-6)) if d==2 else np.array(erfcinv(1-np.clip(fl,0,1-1e-6))**2)
        s.i0=[np.ascontiguousarray(y,float) for y in(x,sg*u,2*z*vt**2*x**2)];s.ic=np.ascontiguousarray(c,np.int64);s.iw=np.full(len(x),1./(npos*h*2*(nl if d else 1)))
        s.g2=-(np.diff(X**-2.))/(2*s.dx) if d else np.zeros(N)
    def F(s,z): return 1-np.exp(-z) if s.d==2 else erf(np.sqrt(z))
    def el(s,phi,Xg=None):
        """hot and emitted density at the nodes, wall fluxes"""
        X=s.X;d=s.d;T=s.Tem;pw=phi[0]
        def one(TT,phi0,inward):
            # classes lam_k = z_k r0^2 TT with z measured at the birth radius for emission (R) or at R for hot electrons
            if d==0: lam=np.zeros(1);w=np.ones((1,len(X)))
            else: e=s.ze*TT*s.R**2*(1. if not inward else 1.);e=np.r_[e,s.ze[-1]*TT*s.R**2*np.geomspace(1.15,(s.S/s.R)**2,30)] if inward else e;q=s.F(e[:,None]/(TT*X[None,:]**2));w=np.diff(q,axis=0);lam=.5*(e[1:]+e[:-1])
            U=-phi[None,:]+lam[:,None]/X[None,:]**2;Bi=np.maximum.accumulate(U,1);Bo=np.maximum.accumulate(U[:,::-1],1)[:,::-1];return w,U,Bi,Bo,lam
        w,U,Bi,Bo,lam=one(1.,0.,True);q=lambda B:erfc(np.sqrt(np.maximum(B-U,0)))
        # hot: f = exp(-E), E = v^2/2 - phi, comes from S where phi = 0
        a=q(Bo);b=q(np.maximum(Bi,Bo));f=np.where(X>=X[np.argmin(phi)],1-q(np.minimum(Bi,Bo)),0.)*s.fill;nh=np.exp(phi)*(w*(a-.5*b+np.minimum(f,1-a))).sum(0);top=U.max(1);jh=.3989422804*np.exp(pw)*(w[:,0]*np.exp(-(top-U[:,0]))).sum()
        w,U,Bi,Bo,lam=one(T,pw,False);ex=np.exp((phi[None,:]-pw)/T);r=lambda B:np.sqrt(np.maximum(B-U,0)/T)
        y=lambda B:np.exp(np.clip((phi[None,:]-pw)/T-np.maximum(B-U,0)/T,-700,50))*erfcx(r(B));a=y(Bi);b=y(np.maximum(Bi,Bo));n0=s.J*np.sqrt(2*np.pi/T);ne=n0*(w*(a-.5*b)).sum(0);top=U.max(1);je=s.J*(w[:,0]*np.exp(-(top-U[:,0])/T)).sum()/w[:,0].sum()
        return nh,ne,jh,je
    def dip(s,phi):
        """first node beyond the first cell where phi is back at the wall value"""
        up=np.flatnonzero(phi[1:]>=phi[0])
        if not len(up) or up[0]==0: return 0.
        j=up[0]+1;x=s.X[j]-(phi[j]-phi[0])/max(phi[j]-phi[j-1],1e-12)*(s.X[j]-s.X[j-1]);return x if x<s.S-3 else 0.
    def ion(s,phi,nul):
        X=s.X;N=s.N;rd=s.dip(phi);z=np.clip((rd-X[:-1])/s.dx,0,1) if rd>0 else np.zeros(N);nt=s.nui+nul*z
        R=np.zeros((N,N));hit=np.zeros(N);left=np.zeros(1,np.int64);g1=-np.diff(phi)/(s.mi*s.dx);x,v,l2=s.i0
        _f(I(len(x)),pd(x),pd(v),pd(l2),pd(s.iw),pd(s.ic),I(N),pd(X),pd(g1),pd(np.ascontiguousarray(s.g2)),pd(nt),C.c_double(1e-3),I(20000),pd(R),pd(hit),pd(left))
        R*=(1-hit)/np.maximum(nt@R,1e-300)       # number balance exact
        sl=s.vol*(1-z);sl=sl/sl.sum()
        # s = nui n + sl (nul z.n + hit.s), n = R s
        A=np.eye(N)-s.nui*R-np.outer(sl,(nul*z)@R+hit);A=A.T@np.eye(N) if 0 else A;A[-1]=np.ones(N)@R;b=np.zeros(N);b[-1]=s.vol.sum();S=np.linalg.solve(A,b);n=R@S
        return n/s.vol,(hit@S)/s.R**s.d,rd,((nul*z)@n)/s.R**s.d,int(left[0])
    def res(s,y,full=False):
        phi=s.P@np.r_[y[:s.n-1],0.];nul=np.exp(y[s.n-1]) if y[s.n-1]>-40 else 0.;nh,ne,jh,je=s.el(phi);ni,ji,rd,los,left=s.ion(phi,nul);n=nh+ne;rho=ni-.5*(n[1:]+n[:-1])
        r=-(s.dH*(np.diff(phi)/s.dx*s.vol)[:,None]).sum(0)+(s.Hc*(rho*s.vol)[:,None]).sum(0);r=r/s.wt
        q=np.r_[(je-jh+ji)/.4,r[1:-1]]
        if not full: return q
        o=X=s.xc>=s.R+s.L/2;pc=.5*(phi[1:]+phi[:-1]);pl=(pc*s.vol)[o].sum()/s.vol[o].sum();bx=s.X>s.R+.5
        return dict(q=q,phi=phi,nh=nh,ne=ne,ni=ni,ji=ji,jh=jh,je=je,rd=(rd-s.R)/s.L if rd else 0.,V=phi[0]-pl,b=phi[0]-phi.min(),top=phi[bx].max()-phi[0],los=los,nul=nul,left=left,err=np.sqrt((q**2).mean()),errm=abs(q).max())
    def start(s,r,phi): y=np.interp(s.xk,r,phi);y=y-y[-1];return y[:-1]
    def coarse(s):
        """same mesh and knots, 8 times fewer ion flights and fewer electron classes: only used for the slope matrix"""
        if not hasattr(s,'_c'): s._c=Box(s.d,s.R,s.L,s.J,s.Tem,s.Ti,s.mi,s.rn,s.nul,s.N,s.dr,8,2 if s.d else 1,2,40,s.knots,s.fill)
        return s._c
    def jac(s,y,cond,h=2e-4,fine=False):
        k=s if fine else s.coarse();n=len(y);q0=k.res(y);J=np.empty((n,n));c0=cond(y)
        for c in range(n): hh=h if c<n-1 else .01;z=y.copy();z[c]+=hh;J[:-1,c]=(k.res(z)-q0)/hh;J[-1,c]=(cond(z)-c0)/hh
        return J
    def newton(s,y,cond,tol=2e-3,nmax=40,tmax=50.,verbose=0,lm=2.,J=None):
        """Levenberg-Marquardt with Broyden updates. Returns y, rms, J. Stops at tol, tmax or when three new slope matrices do not help."""
        f=lambda y:np.r_[s.res(y),cond(y)];nm=lambda q:np.sqrt((q**2).mean());q=f(y);t0=time.time();age=99 if J is None else 1;bad=0
        for it in range(nmax):
            e=nm(q)
            if verbose: print('   it %2d rms %.5f max %.4f (eq %d) wall %.3f nul %.4g rd %.3f lm %.2g age %d %.0fs'%(it,e,abs(q).max(),abs(q).argmax(),y[0],np.exp(y[-1]),max(s.dip(s.P@np.r_[y[:-1],0])-s.R,0)/s.L,lm,age,time.time()-t0),flush=True)
            if e<tol or time.time()-t0>tmax or bad>=3: break
            if J is None or age>=99: J=s.jac(y,cond,fine=bad>0);age=0
            ok=False;A=J.T@J;g=J.T@q
            for _ in range(5):
                dy=-np.linalg.solve(A+lm**2*np.eye(len(y)),g);z=y+dy;q2=f(z);e2=nm(q2)
                if e2<e*.995: ok=True;break
                lm=max(lm,.05)*3
            if ok:
                r=e2/e;J=J+np.outer(q2-q-J@dy,dy)/(dy@dy);y,q=z,q2;age+=1;bad=0
                if r<.7: lm*=.35
                if r>.9 and age>3: age=99
            else: bad+=age==0;age=99;lm=[2.,.5,5.][bad%3]
        s.J_=J;return y,nm(q)
