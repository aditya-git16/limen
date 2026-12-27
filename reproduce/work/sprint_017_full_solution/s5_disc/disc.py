"""disc.py: driver of disc.c (axisymmetric, 2D3V). Emitting disc of radius a (y < a) in the plane x = 0, around it a second plate (ring) that floats by itself or is held at vset. Volts relative to the disc (0).
Density unit n0. ppc particles per cell at radius rref (default a/2); the number per cell grows with the radius, all particles weigh the same."""
import ctypes as C,hashlib,subprocess
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
QE,ME,EPS0,AMU=1.602176634e-19,9.1093837e-31,8.8541878128e-12,1.66053907e-27
_h=Path(__file__).resolve().parent;_l=_h/f"libdisc_{hashlib.sha256((_h/'disc.c').read_bytes()).hexdigest()[:8]}.dylib"
if not _l.exists(): subprocess.run(["cc","-O3","-mcpu=native","-ffp-contract=fast","-shared","-fPIC","-DACCELERATE_NEW_LAPACK","-framework","Accelerate","-o",str(_l),str(_h/"disc.c")],check=True)
lib=C.CDLL(str(_l));i64,dbl,PD,PV=C.c_int64,C.c_double,C.POINTER(C.c_double),C.c_void_p;F=lambda n,t:[(k,t) for k in n.split()]
COUNT="hit_ea hit_eb hit_ca hit_cb hit_ia hit_ib em tagged out_a out_b out_side out_far";NODE="phi ex ey rho phil aphi ani ane ub"
class Sim(C.Structure): _fields_=F("nx ny ne ni cap nchunk",i64)+F("e i cold tag",PV)+F("ae ai volt pe pi vte vti vem gamma sml xout yout ysrc",dbl)+F("phi ex ey rho phil aphi ani ane g ub cosm fwd",PD)+F("cb qb vb qa",dbl)+[("s",C.c_uint64*16)]+F(COUNT+" steps status",i64)+F("sum_tag sum_vb vmax resid flux carry gamb xrep vset",dbl)+F("hold fixb",i64)+[("st",PV)]+F("acold trap xb cur",PD)+F("cpeak xel",dbl)+[("fs",dbl*16),("lev",PD),("refl",i64),("nrefl",i64),("area",PD),("lamr",PD),("rref",dbl)]
P=C.POINTER(Sim)
for n,a in dict(run=[P,i64,i64],setup=[P],solve=[P],deposit=[P],fill=[P,i64],seed_rng=[P,C.c_uint64],mark=[P]).items(): getattr(lib,n).argtypes=a;getattr(lib,n).restype=i64 if n=="run" else None
class Disc:
    def __init__(s,lx,lr,h,dt,ppc,a=None,n0=3.5e14,te=20.,tem=2.5,ti=.1,mi=1.,gamma=0.,nue=0.,nui=0.,seed=1,xrep=12.5e-3,vset=None,rref=None,joint=.5e-3,cap=2.2,wide=1e-3):
        S=s.S=Sim();nx,ny=round(lx/h),round(lr/h);s.h,s.dt,s.n0,s.ppc,s.te,s.tem,s.mi=h,dt,n0,ppc,te,tem,mi;s.shape=(nx+1,ny+1);G=(nx+1)*(ny+1);M=ny+1;S.nx,S.ny=nx,ny;s.a_=a;s.rref=rref if rref else (a if a else lr)/2/h;S.rref=s.rref;s.full=nx*ny*ny/2/s.rref*ppc;S.cap=int(cap*s.full)+5000
        S.volt=QE*n0*h*h*s.rref/(ppc*EPS0);S.ae,S.ai=(q/m*S.volt*(dt/h)**2 for q,m in((-QE,ME),(QE,mi*AMU)));v=lambda T,m:np.sqrt(QE*T/m)*dt/h;S.vte,S.vem,S.vti=v(te,ME),v(tem,ME),v(ti,mi*AMU);S.gamma=gamma;S.pe,S.pi=1-np.exp(-nue*dt),1-np.exp(-nui*dt);S.sml=dt/1e-7
        s.a={k:np.zeros(G) for k in NODE.split()}|{k:np.zeros(M*M) for k in("cosm","fwd")}|{"acold":np.zeros(G),"trap":np.zeros(7*M),"xb":np.zeros(M),"lev":np.zeros(M),"cur":np.zeros(8),"st":np.zeros(S.cap,np.uint8),"area":np.zeros(M),"lamr":np.zeros(M),"g":np.zeros(M),"e":np.zeros((S.cap,5)),"i":np.zeros((S.cap,5)),"cold":np.zeros(S.cap,np.uint8),"tag":np.zeros(S.cap,np.uint8)}
        for k,b in s.a.items(): setattr(S,k,b.ctypes.data if k in("e","i","cold","tag","st") else b.ctypes.data_as(PD))
        j=np.arange(M);A=j.astype(float);A[0]=1/6;A[-1]=ny/2-1/6;f=j[:-1]+.5;L=np.diag(np.r_[f,0]+np.r_[0,f])-np.diag(f,1)-np.diag(f,-1);lam,V=eigh(L,np.diag(A));lam[0]=0;V[:,0]=1/np.sqrt(A.sum());s.a["area"][:]=A;s.a["lamr"][:]=lam;s.a["cosm"][:]=V.ravel();s.a["fwd"][:]=(V*A[:,None]).T.ravel()
        s.t=0.;y=j*h;S.ysrc=1e9 if a is None else a/h;S.yout=1e9;S.xout=10e-3/h;s.a["g"][:]=0 if a is None else np.clip((y-a-joint)/wide+.5,0,1);S.xrep=S.xel=xrep/h;lib.setup(S);lib.seed_rng(S,seed)
        if vset is not None: S.fixb=1;S.vset=vset/S.volt
    def dens(s,q): d=np.asarray(q).reshape(s.shape)*s.rref/(s.ppc*s.a["area"]);d[[0,-1]]*=2;return d
    def fill(s): lib.fill(s.S,int(s.full));s.a["phil"][:]=s.a["phi"];return s
    def load(s,f,seed=7):
        """start from a planar state (x, y, vx, vy): particles are drawn from it, spread evenly over the disc's area, the speed around the axis is drawn afresh (hot, cold or ion temperature)"""
        z=np.load(f);S=s.S;assert int(z["nx"])==S.nx and abs(float(z["h"])-s.h)<1e-12;r=np.random.default_rng(seed);k=S.ny**2/2/s.rref*s.ppc/64/float(z["ny"])
        for n,c in(("e","ne"),("i","ni")):
            b=z[n];m=int(round(len(b)*k));q=r.permutation(np.resize(np.arange(len(b)),m)) if m>len(b) else r.choice(len(b),m,replace=False);T=np.where(z["cold"][q],S.vem,S.vte) if n=="e" else S.vti;setattr(S,c,m);s.a[n][:m]=np.c_[b[q,0],S.ny*np.sqrt(r.random(m))*(1-1e-12),b[q,2],b[q,3],T*r.standard_normal(m)]
            if n=="e": s.a["cold"][:m]=z["cold"][q]
        lib.deposit(S);S.qa=-s.a["rho"].sum();s.a["phil"][:]=s.a["phi"];return s
    def share(s): S=s.S;g=s.a["g"];lib.deposit(S);tot=-s.a["rho"].sum();S.qb=0;fx,S.fixb=S.fixb,0;lib.solve(S);S.qb=-S.vb*S.cb;S.qa=tot-S.qb;S.fixb=fx;lib.solve(S);s.a["phil"][:]=s.a["phi"];return s
    def count(s,how=1): s.S.hold=how;assert abs(s.S.ysrc-round(s.S.ysrc))<1e-9;lib.mark(s.S);return s
    def dump(s,f): S=s.S;np.savez(f,**{k:s.a[k][:n] for k,n in(("e",S.ne),("i",S.ni),("cold",S.ne),("tag",S.ni),("st",S.ni))},phil=s.a["phil"],rho=s.a["rho"],phi=s.a["phi"],ex=s.a["ex"],ey=s.a["ey"],xb=s.a["xb"],lev=s.a["lev"],rng=np.array(S.s[:],np.uint64),q=[S.qa,S.qb,S.vb,S.carry],t=s.t,nx=S.nx,ny=S.ny,h=s.h)
    def resume(s,f):
        z=np.load(f);S=s.S;assert(int(z["nx"]),int(z["ny"]),float(z["h"]))==(S.nx,S.ny,s.h);S.ne,S.ni=len(z["e"]),len(z["i"])
        for k in("e","i","cold","tag","st","phil","rho","phi","ex","ey","xb","lev"): s.a[k][:len(z[k])]=z[k]
        S.s[:]=[int(v) for v in z["rng"]];S.qa,S.qb,S.vb,S.carry=map(float,z["q"]);s.t=float(z["t"]);return s
    def go(s,time,every=10):
        S=s.S;n=round(time/s.dt);c0={k:getattr(S,k) for k in COUNT.split()};S.steps=0;S.sum_tag=S.sum_vb=0
        for k in("aphi","ani","ane","acold","trap","cur"): s.a[k][:]=0
        S.cpeak=0;S.fs[:]=[0,0,1e300,-1e300]*4;code=lib.run(S,n,every);m=max(1,S.steps);s.t+=n*s.dt;o={k:getattr(S,k)-v for k,v in c0.items()};o["cold_limit"]=EPS0*s.tem/QE/(4*s.h**2)/s.n0
        if S.hold: o["ncold"]=s.dens(s.a["acold"]/m);o["cold_local"]=o["ncold"][:,3:].max();o["trap"]=s.a["trap"].reshape(7,-1).copy();o["trap"][0]/=n;f=np.array(S.fs[:]).reshape(4,4);f[:,0]/=m;f[:,1]=np.maximum(f[:,1]/m-f[:,0]**2,0)**.5;o["fast"]=f*S.volt
        o["cur"]=s.a["cur"].copy();o.update(t=s.t,code=code,phi=(s.a["aphi"]/m).reshape(s.shape)*S.volt,ni=s.dens(s.a["ani"]/m),ne=s.dens(s.a["ane"]/m),vb=S.sum_vb/m*S.volt,resid=S.resid,vmax=S.vmax,qa=S.qa,qb=S.qb);return o
