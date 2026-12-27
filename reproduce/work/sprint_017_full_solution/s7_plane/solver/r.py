"""r.py TAG us key=val ... [from=TAG] [seed=amp] [sk=mode]: one run or its continuation (same TAG continues). Records every 10 ns: t us, V, hits, leak (N0 cs), d, hot hits (N0 vT), clearance, max cold, max e; mean phi, nh, nc, ni each 10 ns / 100 ns."""
import sys,time,os
if any(a.startswith('W=') and float(a[2:])>0 for a in sys.argv):os.environ['NOISE']='1'
LIN=[a.split('=') for a in sys.argv if a.startswith('lin=')];sys.argv=[a for a in sys.argv if not a.startswith('lin=')]   # lin=ef,STATE: e linear electrons, i linear ions about the saved wave-free STATE
if LIN:os.environ['LINE']='1'
import vp;from vp import *
T0=time.time();tag,T=sys.argv[1],float(sys.argv[2]);kw={};src='';seed=0.;lim=280.;rs=1;ini=''
for z in sys.argv[3:]:
    k,v=z.split('=')
    if k=='from':src=v
    elif k=='seed':seed=float(v)
    elif k=='ini':ini=v
    elif k=='rs':rs=int(v)
    elif k=='lim':lim=float(v)
    else:kw[k]=type(Slab.__init__.__defaults__[list(Slab.__init__.__code__.co_varnames[1:]).index(k)])(v)
R=str(H.parent/'runs')+'/';f=R+tag+'.npz';H_=[];PH=[];PR=[]
if os.path.exists(f):
    s=load(f);z=np.load(R+tag+'_h.npz');H_,PH,PR=[list(z[k]) for k in('H','PH','PR')];t0=float(z['t0'])
elif src:
    s=load(R+src+'.npz');o=dict(s.a);n={k:kw[k] for k in('N','NV','NC','NI') if k in kw and kw[k]!=o[k]}
    if n:                                                     # refine: copy values into split cells
        q=Slab(**{**o,**kw})
        for nm,m in(('fh','NV'),('fc','NC'),('fi','NI')):
            f0=getattr(s,nm);b=q.a[m]//o[m];a=q.N//o['N'];g=np.repeat(f0,a,0)
            if b>1:v=(np.arange(q.a[m])+.5)/b-.5;w=np.arange(o[m]);g=np.stack([np.interp(v,w,r) for r in g])
            getattr(q,nm)[:]=g
        q.st[:]=s.st;q.phil[:]=np.interp(q.x,s.x,s.phil);s=q
    else:s.set(**kw)
    t0=s.st[0];s.st[2:]=0
elif ini:
    s=Slab(**kw);z=np.load(H/('init_%s.npz'%ini));xm=(z['X'][1:]+z['X'][:-1])/2;A=lambda n:np.interp(s.xc,xm,n)[:,None];ni=A(z['ni']);k=s.N/ni.sum();s.fi[:]=ni*k*s.Mi;s.fc[:]=0;s.fh[:]=A(z['ne'])*k*s.Mh;s.phil[:]=np.interp(s.x,z['X'],z['phi']);t0=0.
else:
    s=Slab(**kw).fill();t0=0.
if seed and not os.path.exists(f):
    g=np.random.default_rng(rs).normal(size=s.N);g-=g.mean();s.fi*=(1+seed*g)[:,None].astype(np.float32);s.old[:]=0
if s.W>0:assert os.environ.get('NOISE');vp._l.seedn(C.c_uint32(rs*7919+int(s.st[0])))
if LIN:
    m_,b_=LIN[0][1].split(',');z0=load(str(H.parent/'runs')+'/'+b_+'.npz');assert z0.N==s.N and z0.NC==s.NC;vp._l.setlin(int('e' in m_),int('i' in m_),p_(z0.fh),p_(z0.fc),p_(z0.fi),p_(z0.phi))
n0=[d.sum()*s.dx for d in s.dens()];s0=s.st.copy();m=max(1,round(10/s.dti));mx=[]
while (s.st[0]-t0)*1e-3<T-1e-6 and time.time()-T0<lim:
    pr=np.zeros((3,s.N))
    for j in range(10):
        o,p,nh,nc,ni=s.go(m);mx.append(o[:,7:9].max(0));H_.append([(s.st[0]-t0)*1e-3,o[:,1].mean(),o[:,2].mean()/s.cs,o[:,3].mean()/s.cs,o[:,4].mean(),o[:,5].mean()/VT,o[:,6].mean(),o[:,1].std()]);PH.append(p.astype(np.float32));pr+=np.array([nh,nc,ni])/10
    PR.append(pr.astype(np.float32))
    if not np.isfinite(p).all():print('NAN');break
wall=time.time()-T0;h=np.array(H_);s.save(f);np.savez(R+tag+'_h.npz',H=h,PH=np.array(PH),PR=np.array(PR),t0=t0,a=json.dumps(s.a));n1=[d.sum()*s.dx for d in s.dens()];mx=np.max(mx,0) if mx else np.zeros(2);t=h[-1,0];k=h[:,0]>.5*t;D=s.st-s0
print('%-14s%s t %.2f us Tem %g g %g q %g nu x%g mi %g N%d/%d/%d/%d dt %g | V 2nd half %+.3f (%+.3f %+.3f) sd %.3f last %+.3f | hits %.3f leak %.3f clear %.2f d %.1f | dx/cold %.2f wp dt %.2f | n: ions %.5f->%.5f, e change %.4f vs born-lost %.4f clip %d | %.0f s'%(tag,' NOISE W%g rs%d'%(s.W,rs) if s.W>0 else ' LINEAR %s'%LIN[0][1] if LIN else '',t,s.tem,s.g,s.q,s.nu,s.mi,s.N,s.NV,s.NC,s.NI,s.dt,h[k,1].mean(),h[(h[:,0]>.5*t)&(h[:,0]<=.75*t),1].mean(),h[h[:,0]>.75*t,1].mean(),h[k,1].std(),h[-1,1],h[k,2].mean(),h[k,3].mean(),h[k,6].mean(),h[k,4].mean(),s.dx/np.sqrt(s.tem/KQ/max(mx[0],1e-9)),np.sqrt(QM*KQ*mx[1])*s.dt,n0[2],n1[2],n1[0]+n1[1]-n0[0]-n0[1],D[4]+D[5]-D[2]-D[3],D[7],wall),flush=True)
