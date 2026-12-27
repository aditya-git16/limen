"""Steady 2D strip balance, sprint 014. Same equations as sprint 013 bvp.py; solver replaced: residual apart from preconditioner, Newton-Krylov, paired random numbers.
core.py el  START W th0 th1 [out]         frozen ions of START, electrons + Poisson
core.py full START W th0 th1 out [seed n] ions as well (Anderson)
core.py eig  STATE [seed nmodes]          growth rate"""
import time; T0=time.time()
import os,sys,ctypes as C; import numpy as np; from pathlib import Path
R_=Path(__file__).resolve().parents[3]; S13=R_/'work/sprint_013_solve/track1_2d_np_y'
QE,ME,EPS0,AMU=1.602176634e-19,9.1093837e-31,8.8541878128e-12,1.66053907e-27; N0,TE,TEM,TI,g=3.5e14,20.,float(os.environ.get('TEM','2.5')),.1,float(os.environ.get('YIELD','1.5'))
cs=np.sqrt(QE*TE/AMU); vte=np.sqrt(QE*TE/ME); vt=np.sqrt(QE*TI/AMU); nui=float(os.environ.get('NU','1'))*3*cs/.1; nue=8*vte/.1; vh=vte/np.sqrt(2*np.pi)
from scipy.linalg import cholesky_banded,cho_solve_banded; from scipy.special import erfcx
H_=Path(__file__).resolve().parent; Q=C.CDLL(str(H_/'ecol4.dylib')); FL=C.CDLL(str(H_/"flood.dylib")); WI=C.CDLL(str(H_/'gions.dylib')); WI.lifeg.restype=C.c_int64; GEO=int(os.environ.get('GEO','0')); SIDE=float(os.environ.get('SIDE','10'))*1e-3; VSET=os.environ.get('VSET',''); VSET=float(VSET) if VSET else None; FN,FD=int(os.environ.get('FN','4')),int(os.environ.get('FD','8')); D,I64,U64=C.c_double,C.c_int64,C.c_uint64; ptr=lambda a:a.ctypes.data_as(C.c_void_p)
REF=int(os.environ.get('REF','1')); ZONE=float(os.environ.get('ZONE','12.5'))*1e-3; FM=os.environ.get('FILLMODE','full'); SPLIT=int(os.environ.get('SPLIT','0'))
hx,xrep,xm,k0=.25e-3/REF,ZONE,ZONE+3.5e-3,QE*N0/EPS0; lx=1/hx**2; SS=10.; NN=REF
class Box:
    def __init__(s,W,th=(1.,1.),side=SIDE,hy=None,nu=1.):
        hy=.5e-3/REF if hy is None else hy; nc=4*REF; j=int(np.floor(W/2*1e-3/hy+1e-9)); s.JE=j; s.J0=nc; hc=(W/2*1e-3-(j-nc)*hy)/nc
        s.W=W; s.w=w=W/2*1e-3; s.Ly=w+side; s.NX=round(.05/hx); n2=round(side/hy); s.hy=hy; s.h1=hc; s.h2=hy; s.NY=j+n2; s.M=M=s.NY+1; s.x=np.arange(s.NX+1)*hx; dy=np.r_[np.full(nc,hc),np.full(j-nc+n2,hy)]; s.y=np.r_[0,np.cumsum(dy)]; s.nu=nu; s.wy=wy=np.r_[dy[0]/2,(dy[1:]+dy[:-1])/2,dy[-1]/2]/hy if not GEO else (np.r_[0,dy*(s.y[:-1]+2*s.y[1:])]+np.r_[dy*(2*s.y[:-1]+s.y[1:]),0])/6/hy/w      # disc: volume of the hat function, int r dr / (a hy)
        s.ramp=np.clip((s.y-w)/1e-3,0,1); fm=(s.y[:-1,None]+dy[:,None]*(np.arange(40)+.5)/40).ravel(); wt=np.repeat(dy/40,40)*(fm/w if GEO else 1.); sh=1-np.clip((fm-w)/1e-3,0,1); em=(fm<w)*1.; s.BC=(sh*wt).reshape(s.NY,40).sum(1)/wt.reshape(s.NY,40).sum(1); cl=np.repeat(np.arange(s.NY),40)+np.tile(np.arange(40)>=20,s.NY); c=np.bincount(cl,wt,M); s.BN=np.bincount(cl,sh*wt,M)/c; s.em=np.bincount(cl,em*wt,M)/c
        s.cell=np.ones((s.NX+1,M))*wy; s.cell[[0,-1]]*=.5; s.tot=s.NX*wy.sum(); s.K=K=round((ZONE+12.5e-3)/hx); xc=(np.arange(K)+.5)*hx; s.nue=np.where(xc>xrep,nue,0.)+1e-3; s.m=round(xm/hx); s.NB=s.m-1; s.th=np.array(th,float); s.nb=np.array([30,90,24,48,20],np.int32)*NN; s.I0=round(xrep/hx)
        bz=np.load(R_/'work/sprint_012_final/track1_zero_input_Wc/base.npz'); p=np.interp(s.x*1e3,bz['x'],bz['phi']-bz['phi'][0]); s.psi=p-p[s.m]
        if os.environ.get('PSI'):      # far profile from a saved 2D state: Te ln of the width-averaged, smoothed ion density
            from scipy.ndimage import gaussian_filter1d as g1; zz=np.load('out/'+os.environ['PSI']+'.npz'); yy=zz['y']; cw=np.r_[yy[1]-yy[0],yy[2:]-yy[:-2],yy[-1]-yy[-2]]; nn=(zz['d']*cw).sum(1)/cw.sum(); nn[-1]=nn[-3:-1].mean(); nn[0]=nn[1]; u_=((.05-zz['x'])/.04)**2; k_=(zz['x']>9e-3)&(zz['x']<.0499); pf=np.polynomial.Polynomial.fit(u_[k_],TE*np.log(np.maximum(nn[k_],1e-3)),4,domain=[0,1.1]); ln=pf(((.05-np.maximum(s.x,9e-3))/.04)**2); lo=np.interp(s.x,zz['x'],zz['phi'][:,0]); lo[:s.m]=lo[s.m]; ln=lo+float(os.environ.get('PSIA','.3'))*(ln-ln[s.m]-(lo-lo[s.m])); s.psi=ln-ln[s.m]
        NB=s.NB; s.ly=ly=1/(hy*dy)*((s.y[1:]+s.y[:-1])/2/w if GEO else 1.)
        cx=np.ones((NB,M))*wy; s.cx=cx; s.ww=cx.copy(); dg=2*lx*cx; dg[:,:-1]+=ly; dg[:,1:]+=ly; s.dg=dg; s.up=np.zeros((NB,M)); s.up[:,1:]=-ly; s.n1=NB*M; s.nu_=s.n1+2+K*M; s.far=slice(s.NX//2,None)
    # ---- electrons + Poisson; u = [phi interior, L = Te ln A, VB, SS*src]
    def pack(s,phi,L,VB,src): return np.r_[phi[1:s.m].ravel(),L,VB,SS*src.ravel()]
    def nm(s,d): return (d[s.m-2:s.m+3]*s.wy).sum()/s.wy.sum()/5
    def full(s,u,d):
        L,VB=u[s.n1],u[s.n1+1]; phi=np.empty((s.NX+1,s.M)); phi[0]=VB*s.ramp; phi[1:s.m]=u[:s.n1].reshape(s.NB,s.M); phi[s.m:]=(TE*np.log(s.nm(d))-L+s.psi[s.m:])[:,None]; return phi,L,VB,np.ascontiguousarray(u[s.n1+2:].reshape(s.M,s.K)/SS)
    def res(s,u,q,info=False):
        d,ht=q[:2]; phi,L,VB,src=s.full(u,d); A=np.exp(L/TE); M,K=s.M,s.K; pt=np.ascontiguousarray(phi[:K+1].T); NH,NC=np.zeros((M,K)),np.zeros((M,K)); hit,back=np.zeros(M),np.zeros(M); one=np.ones(M)
        Q.columns(M,K,D(hx),ptr(pt),ptr(s.nue),ptr(src),ptr(one),D(A),D(TE),D(TEM),ptr(s.nb),ptr(NH),ptr(NC),ptr(hit),ptr(back),ptr(s.th)); Gem=g*hit*s.em; NC*=Gem[:,None]; back*=Gem
        nd=lambda c:np.concatenate([c[:,:1],(c[:,1:]+c[:,:-1])/2,c[:,-1:]],1).T; nh=A*np.exp(phi/TE); nc=np.zeros_like(nh); nh[:K]=nd(NH)[:K]; nc[:K]=nd(NC)[:K]; fh,fc=s.fill(phi,A,hit*g); fh,fc=(fh*0,fc*0) if FM=='empty' else (fh*0,fc) if FM=='wall' else (fh,fc); nh[:s.I0+1]+=fh; nc[:s.I0+1]+=fc
        GA=(ht*s.BC).sum()*s.hy; GB=(ht*(1-s.BC)).sum()*s.hy; arr=(hit*s.BN*s.wy).sum()*s.hy; el=((hit*s.BN-Gem+back)*s.wy).sum()*s.hy; hB=(hit*(1-s.BN)*s.wy).sum()*s.hy; net=(el-GA)/arr; rv=.3*TE*np.log(max(GB,1.)/max(hB,1e-3))
        if VSET is not None: el=el+hB; net=(el-GA-GB)/arr; rv=VSET-VB
        if len(q)>2: s.hx_=np.exp(np.clip((q[2]-phi)/TI,-30,1))*q[3]; d=d+s.hx_
        f=phi[1:s.m]; Af=s.dg*f; Af[1:]-=lx*s.cx[1:]*f[:-1]; Af[:-1]-=lx*s.cx[1:]*f[1:]; Af[:,1:]-=s.ly*f[:,:-1]; Af[:,:-1]-=s.ly*f[:,1:]; Rr=k0*(d-nc-nh)[1:s.m]*s.ww-Af; Rr[0]+=lx*s.cx[0]*phi[0]; Rr[-1]+=lx*s.cx[-1]*phi[s.m]
        r=np.r_[Rr.ravel(),net,rv,SS*(NH+NC-src).ravel()]
        if not info: return r
        s.st=dict(phi=phi,nh=nh,nc=nc,hit=hit,back=back,Gem=Gem,A=A,arr=arr,el=el,net=net,V=-(phi[s.far]*s.cell[s.far]).sum()/s.cell[s.far].sum(),VB=VB,GA=GA); return r
    def fill(s,phi,A,em):
        """closed electrons, strip law: density = f0 (2 pi e/m) depth. wall-side rim: emission em at the exit, over the rim; plasma side: hot density at the rim"""
        n=(s.I0+1)*s.M; lv=np.zeros(n); ex=np.zeros(n,np.int32); sa=np.zeros(n,np.int32); FL.flood(ptr(np.ascontiguousarray(phi[:s.I0+1])),s.I0,s.M,ptr(lv),ptr(ex),ptr(sa)); dep=lv+phi[:s.I0+1].ravel(); o=np.zeros(n); h=o.copy(); k=np.flatnonzero(dep>1e-9); j=ex[k]; wl=j<s.M; jw=np.minimum(j,s.M-1); s.depth=dep.reshape(s.I0+1,s.M); s.wallrim=(ex<s.M).reshape(s.I0+1,s.M)
        o[k]=wl*em[jw]*s.em[jw]*np.exp(-(lv[k]+phi[0][jw])/TEM)*np.sqrt(2*np.pi*ME/(QE*TEM))*dep[k]/TEM; h[k]=(~wl)*A*np.exp(-lv[k]/TE)*dep[k]/TE; 
        if GEO: h[k]*=4/(3*np.sqrt(np.pi))*np.sqrt(dep[k]/TE); o[k]*=4/(3*np.sqrt(np.pi))*np.sqrt(dep[k]/TEM)      # disc: all three velocities are bound: flat f in a sphere, not a circle
        return h.reshape(s.I0+1,s.M),o.reshape(s.I0+1,s.M)
    def factor(s,u,q):
        r=s.res(u,q,True); t=s.st; phi,nh,nc=t['phi'],t['nh'],t['nc']; f=phi[1:s.m]; M,NB=s.M,s.NB; row=np.arange(1,NB+1)[:,None]; ib=f.argmin(0); pb=np.minimum(f.min(0),0); has=(f.min(0)<0)&(s.em>0); bey=(row-1>ib)|~has; sq=np.maximum(f-pb,1e-3)/TEM; cc=1/(np.sqrt(np.pi*sq)*erfcx(np.sqrt(sq)))-1; loc=nh[1:s.m]/TE; q_=nc[1:s.m]/TEM; ce=np.where(bey,np.minimum(cc,loc/np.maximum(q_,1e-12)),-1.); kap=k0*np.maximum(loc-ce*q_,0)+(k0*s.hx_[1:s.m]/TI if len(q)>2 else 0)
        B=np.zeros((M+1,s.n1)); B[M]=(s.dg+kap*s.ww).ravel(); B[M-1]=s.up.ravel(); B[0,M:]=(-lx*s.cx[1:]).ravel(); ch=(cholesky_banded(B,check_finite=False,overwrite_ab=True),False)
        J=np.flatnonzero(has); m=len(J); RH=np.zeros((s.n1,m+1)); g1=s.ww*k0*(nh+nc)[1:s.m]; g1[-1]+=lx*s.cx[-1]*TE; RH[:,0]=g1.ravel()
        for a,j in enumerate(J): RH[np.arange(NB)*M+j,1+a]=np.where(bey[:,j],s.ww[:,j]*k0*q_[:,j]*(1+ce[:,j]),0)
        Z=cho_solve_banded(ch,RH,check_finite=False); id_=ib[J]*M+J; Eb=Z[id_]; esc=((t['Gem']-t['back'])*s.wy*s.hy)[J]; hj=(t['hit']*s.BN*s.wy*s.hy)[J]; T=np.eye(m+1); T[:m,:m]+=Eb[:,1:]; T[:m,m]=Eb[:,0]; T[m,:m]=(-esc/TEM+(hj-esc)/TE)/t['arr']; T[m,m]=max(t['el']/t['arr'],.05); s.pc=(ch,Z,id_,np.linalg.inv(T),m); return r
    def prec(s,r):
        ch,Z,id_,Ti,m=s.pc; z=cho_solve_banded(ch,r[:s.n1],check_finite=False); so=Ti@np.r_[z[id_],-r[s.n1]]; o=np.empty_like(r); o[:s.n1]=z-Z[:,0]*so[m]-Z[:,1:]@so[:m]; o[s.n1]=TE*so[m]; o[s.n1+1]=r[s.n1+1]; o[s.n1+2:]=r[s.n1+2:]; return o
    def gm(s,mv,b,m=30,tol=.03):
        be=np.linalg.norm(b); V=[b/be]; H=np.zeros((m+1,m))
        for j in range(m):
            w=mv(V[j])
            for _ in (0,1):
                for i in range(j+1): c=V[i]@w; H[i,j]+=c; w=w-c*V[i]
            H[j+1,j]=np.linalg.norm(w); e=np.zeros(j+2); e[0]=be; y,*_=np.linalg.lstsq(H[:j+2,:j+1],e,rcond=None); rr=np.linalg.norm(H[:j+2,:j+1]@y-e)/be
            if rr<tol or time.time()-T0>s.tmax: break
            V.append(w/H[j+1,j])
        s.smin=np.linalg.svd(H[:j+2,:j+1],compute_uv=False)[-1]; return sum(a*v for a,v in zip(y,V)),j+1,rr
    tmax=23.
    def jv(s,u,q,r0,eps=2e-4):
        def f(v): h=eps/max(np.abs(v).max(),1e-30); return s.prec(s.res(u-h*v,q)-s.res(u+h*v,q))/(2*h)       # -P dR/du
        return f
    def relax(s,u,q,k):
        for _ in range(k): u=u.copy(); u[s.n1+2:]+=s.res(u,q)[s.n1+2:]
        return u
    def merit(s,p): return np.sqrt((p[:s.n1]**2).mean())+abs(p[s.n1])+abs(p[s.n1+1])+.2*np.sqrt((p[s.n1+2:]**2).mean())
    def newton(s,u,q,it=12,tol=.01,m=25,ver=1,off=None,cap=2.5):
        off=0. if off is None else off; u=s.relax(u,q,12); r=s.factor(u,q)-off; p=s.prec(r); n0=s.merit(p); hist=[]
        for k in range(it):
            t=s.st; e=np.abs(p[:s.n1+2]).max(); hist.append((e,t['V'],t['net']))
            if ver: print('  it %d resid %.4f V (merit %.4f) net %+.4f V %.2f VB %.1f b %.3f hump %.2f | %.1fs'%(k,e,n0,t['net'],t['V'],t['VB'],s.bar(t['phi']),s.hump(t['phi']),time.time()-T0),flush=True)
            if e<tol and (not np.isscalar(off) or abs(t['net'])<1e-3): s.ok=True; return u,hist
            if time.time()-T0>s.tmax: break
            du,j,rr=s.gm(s.jv(u,q,r),p,m); du*=min(1,cap/np.abs(du[:s.n1]).max(),cap/max(abs(du[s.n1]),1e-9)); a=1.; best=(1e9,)
            for _ in range(7):
                u1=s.relax(u+a*du,q,4) if np.isscalar(off) else u+a*du; n1=s.merit(s.prec(s.res(u1,q)-off))
                if n1<best[0]: best=(n1,a,u1)
                if n1<n0*(1-.1*a): break
                a*=.5
            if ver: print('     gmres %d, left %.2f, smallest sv %.3g, step %.3f'%(j,rr,s.smin,best[1]),flush=True)
            u=best[2]; r=s.factor(u,q)-off; p=s.prec(r); n0=s.merit(p)
        s.ok=False; return u,hist
    def bar(s,phi): return max(-phi[1:s.m,0].min(),0)
    def hump(s,phi): f=phi[4:s.m,0]; return (np.maximum.accumulate(f)-f).max()
    # ---- ions
    def ions(s,phi,n=9000,seed=1,Ts=0.,cap=1):
        if SPLIT==0 and Ts==0: return s.wions(phi,n,seed)
        sz=(s.NX+1)*s.M; a,b,h=np.zeros(sz),np.zeros(sz),np.zeros(s.NY); S=np.zeros((cap,4),np.float32); ns=0
        if Ts==0: I_.lifes(U64(seed),I64(n),SPLIT,D(xrep+.5e-3),ptr(np.ascontiguousarray(phi)),s.NX,s.NY,D(hx),D(s.h1),D(s.h2),s.J0,D(2.5e-9),D(QE/AMU),D(vt),D(nui*s.nu),D(xrep),D(s.w),D(10e-3),D(15e-6),ptr(a),ptr(b),ptr(h),D(xrep+1.5e-3))
        else: ns=I_.life(U64(seed),I64(n),ptr(np.ascontiguousarray(phi)),s.NX,s.NY,D(hx),D(s.h1),D(s.h2),s.J0,D(2.5e-9),D(QE/AMU),D(vt),D(nui*s.nu),D(xrep),D(s.w),D(10e-3),D(15e-6),D(Ts),ptr(S),I64(cap))
        if Ts>0: s.S=S[:ns]; return
        c=s.tot/(a.sum()+b.sum()); sh=(s.NX+1,s.M); s.he=b.reshape(sh)*c/s.cell; s.held=(b.sum()*c)*hx*s.hy*1e6/(s.W/2); s.S=S[:ns]
        return (a+b).reshape(sh)*c/s.cell,h*c*hx
    def wions(s,phi,n,seed,Ts=0.,cap=0,E=None,fn=None,fd=None,xs=None):
        """as ions(), weighted ions of wions.c (FN copies at x < xrep + .5 mm, FD copies after a redraw at x < 6 mm, y < W/2 + 1 mm)"""
        sh=(s.NX+1,s.M); a,b,h,sd=np.zeros(sh),np.zeros(sh),np.zeros(s.NY),np.zeros(3); S=np.zeros((cap,6),np.float32) if cap else None
        ns=WI.lifeg(GEO,U64(seed),I64(n),fn or FN,fd or FD,D(xs or xrep+.5e-3),D(6e-3),D(s.w+1e-3),ptr(np.ascontiguousarray(phi)),s.NX,s.NY,D(hx),D(s.h1),D(s.h2),s.J0,D(2.5e-9),D(QE/AMU),D(vt),D(nui*s.nu),D(xrep),D(s.w),D(10e-3),D(15e-6),D(xrep+1.5e-3 if not cap else 1.),ptr(a),ptr(b),ptr(h),ptr(sd),D(Ts),ptr(S) if cap else None,I64(cap),ptr(E) if E is not None else None,None)
        s.turn=h.sum()/(a.sum()+b.sum()); c=s.tot/(a.sum()+b.sum()); s.he=b*c/s.cell; s.held=(b.sum()*c)*hx*s.hy*1e6/(s.W/2); s.side=sd/b.sum()/nui if b.sum()>0 else sd*0; s.S=S[:ns] if cap else None; s.time=a.sum()+b.sum()
        return (a+b)*c/s.cell,h*c*hx
def ymap(y,w,wo):
    """old y for new y (mm): shifted outside and within 3 mm of the edge (less for narrow strips), stretched in between"""
    k=min(3.,.6*w,.6*wo); return np.where(y<w-k,y*(wo-k)/(w-k),wo+(y-w))
def load(f,B):
    """start state from a file, interpolated in x, mapped in y with the strip edge kept"""
    z=np.load(f); wo=float(z['W'])/2; w=B.W/2; y=B.y*1e3; yo=z['y']*1e3; xo=z['x']; ys=np.clip(ymap(y,w,wo),0,yo[-1])
    ip=lambda F,xa=None,xb=None:np.array([np.interp(ys,yo,r) for r in (F if xa is None else np.array([np.interp(xb,xa,c) for c in F.T]).T)])
    ycell=(yo[1:]+yo[:-1])/2; ht=np.interp(np.clip(ymap((B.y[1:]+B.y[:-1])*500,w,wo),0,yo[-1]),ycell,z['ht']); d=ip(z['d'],xo,B.x); d*=B.tot/(d*B.cell).sum(); xco=(xo[1:]+xo[:-1])[:z['src'].shape[1]]/2; xc=(np.arange(B.K)+.5)*hx; src=ip(z['src'].T,xco,xc).T; phi=ip(z['phi'],xo,B.x); L=float(z['L']) if 'L' in z else TE*float(z['lnA']); return B.pack(phi,L,float(z['VB']),src),(d,ht)
def save(f,B,u,q,**k): phi,L,VB,src=B.full(u,q[0]); np.savez(f,W=B.W,y=B.y,x=B.x,phi=phi,L=L,VB=VB,src=src,d=q[0],ht=q[1],th=B.th,u=u,**k)
