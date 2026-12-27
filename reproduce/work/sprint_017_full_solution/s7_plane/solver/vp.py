"""Driver of vp.c. Units mm, ns, V, N0=3.5e14. class Slab: state + run(us) -> records."""
import ctypes as C,numpy as np,os,time,json;from pathlib import Path;from scipy.special import erf
H=Path(__file__).resolve().parent;_l=C.CDLL(str(H/('vpn.dylib' if os.environ.get('NOISE') else 'vpl.dylib' if os.environ.get('LINE') else 'vp.dylib')));_l.run.restype=None;p_=lambda a:a.ctypes.data_as(C.c_void_p)
QM=.175882001;QI1=QM*9.1093837e-31/1.66053907e-27;KQ=1.602176634e-19*3.5e14/8.8541878128e-12*1e-6;TE=20.;VT=np.sqrt(QM*TE);NUE=8*VT/100.
def maxw(vm,M,T,qm):e=np.linspace(-vm,vm,M+1)/np.sqrt(2*qm*T);m=np.diff(erf(e))/2;return (m/m.sum()/(2*vm/M)).astype(np.float32)
def emi(vm,M,T,qm):
    e=np.linspace(-vm,vm,M+1);v=(e[1:]+e[:-1])/2;g=np.where(v>0,np.exp(-np.maximum(e[:-1],0)**2/(2*qm*T))-np.exp(-np.maximum(e[1:],0)**2/(2*qm*T)),0.);return (g/g.sum()/np.maximum(v,1e-9)/(2*vm/M)*(v>0)).astype(np.float32)
class Slab:
    def __init__(s,tem=2.5,g=1.5,q=0.,nu=1.,mi=1.,N=400,NV=256,NC=512,NI=320,dt=.2,dti=2.,vh=8.5,vc=4.25,vi=.08,L=50.,ti=.1,avg=20.,eps=0.,f=0.,nue=1.,freeze=0,per=0,W=0.,kq=1.):
        s.a=dict(tem=tem,g=g,q=q,nu=nu,mi=mi,N=N,NV=NV,NC=NC,NI=NI,dt=dt,dti=dti,vh=vh,vc=vc,vi=vi,L=L,ti=ti,avg=avg,eps=eps,f=f,nue=nue,freeze=freeze,per=per,W=W,kq=kq);s.setup()
        s.fh,s.fc,s.fi=[np.zeros((N,m),np.float32) for m in(NV,NC,NI)];s.phil=np.zeros(N+1);s.phi=np.zeros(N+1);s.st=np.zeros(8);s.old=np.zeros(N+1);s.ex=np.zeros(N)
    def setup(s):
        for k,v in s.a.items():setattr(s,k,v)
        s.qi=QI1/s.mi;s.cs=np.sqrt(s.qi*TE);s.nui=s.nu*3*s.cs/100.;s.dx=s.L/s.N;s.x=np.arange(s.N+1)*s.dx;s.xc=(s.x[1:]+s.x[:-1])/2;s.viu=s.vi/np.sqrt(s.mi);s.dvh,s.dvc,s.dvi=2*s.vh/s.NV,2*s.vc/s.NC,2*s.viu/s.NI
        s.Mh,s.Me,s.Mi=maxw(s.vh,s.NV,TE,QM),emi(s.vc,s.NC,s.tem,QM),maxw(s.viu,s.NI,s.ti,s.qi)
    def set(s,**k):s.a.update(k);s.setup();return s
    def fill(s,ni=None):n=np.ones(s.N) if ni is None else ni/ni.mean();s.fi[:]=n[:,None]*s.Mi;s.fh[:]=n[:,None]*s.Mh;s.fc[:]=0;return s
    def dens(s):return s.fh.sum(1,dtype=float)*s.dvh,s.fc.sum(1,dtype=float)*s.dvc,s.fi.sum(1,dtype=float)*s.dvi
    def go(s,nion):
        K=round(s.dti/s.dt);N=s.N;P=np.array([s.dx,s.dt,s.vh,s.vc,s.viu,KQ*s.kq,1-np.exp(-s.nue*NUE*s.dt),s.g,1-np.exp(-s.nui*s.dti),1-np.exp(-s.q*s.nui*s.dti),s.dt/s.avg,s.eps,2*np.pi*s.f*1e-3,s.freeze,s.per,QM,s.qi,s.W]);av=np.zeros(5*(N+1));av[4*(N+1):]=s.old;out=np.zeros((nion,10))
        _l.run(p_(s.fh),p_(s.fc),p_(s.fi),C.c_int64(N),p_(np.array([s.NV,s.NC,s.NI],np.int64)),p_(P),C.c_int64(nion),C.c_int64(K),p_(s.Mh),p_(s.Me),p_(s.Mi),p_(s.ex),p_(s.phi),p_(s.phil),p_(s.st),p_(out),p_(av));s.old=av[4*(N+1):].copy();av=av[:4*(N+1)].reshape(4,-1)/nion;return out,av[0],av[1,:N],av[2,:N],av[3,:N]
    def save(s,f,**k):np.savez(f,a=json.dumps(s.a),fh=s.fh,fc=s.fc,fi=s.fi,phil=s.phil,phi=s.phi,st=s.st,old=s.old,ex=s.ex,**k)
    def lims(s,out):return dict(dx_cold=float(s.dx/np.sqrt(s.tem/KQ/max(out[:,7].max(),1e-9))),wpdt=float(np.sqrt(QM*KQ*out[:,8].max())*s.dt))
def load(f,**k):
    z=np.load(f);a=json.loads(str(z['a']));s=Slab(**a)
    for n in('fh','fc','fi','phil','phi','st','old','ex'):getattr(s,n)[...]=z[n]
    if k:s.set(**k)
    return s
