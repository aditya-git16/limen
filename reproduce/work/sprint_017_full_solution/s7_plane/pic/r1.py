"""r1.py TAG key=value...  One particle run (pic.c copy, unchanged), one thread, with checkpoint; the same command continues it.
keys: tem g q mi nu(multiplier) dx(um) dt(ps) ppc end(us) seed start(fill|inv|slab:FILE) avg(ns, running mean of the dip rule) gate lim(s, wall-clock limit)"""
import sys,time,json,os,ctypes as C,numpy as np; from pic import *
T0=time.time(); tag=sys.argv[1]; a=dict(tem=2.5,g=1.5,q=0.,mi=1.,nu=1.,dx=125.,dt=10.,ppc=60,end=8.,seed=1,start='fill',avg=20.,gate=1,lim=3300.,rec=50.)
for s_ in sys.argv[2:]: k,v=s_.split('='); a[k]=type(a[k])(v) if not isinstance(a[k],str) else v
L=.1; vt=np.sqrt(QE*20/ME); mi=a['mi']*AMU; cs=np.sqrt(QE*20/mi); nui=a['nu']*3*cs/L; f='runs/'+tag; os.makedirs('runs',exist_ok=True)
s=Run(L/2,a['dx']*1e-6,a['dt']*1e-12,a['ppc'],gamma=a['g'],nue=8*vt/L,nui=nui,ti=.1,te=20.,tem=a['tem'],mi=mi,seed=a['seed'],window=.04); S=s.S; S.rule=2; S.xfar=1e9; SC=[(n,t) for n,t in Sim._fields_ if t in(C.c_int64,C.c_double)]; H=[]; P=[]
def leak(): S.gate=a['gate']; S.sml=1. if a['avg']==0 else s.dt/(a['avg']*1e-9); s.arr['phil'][:]=s.arr['phi']; S.pl=1-np.exp(-a['q']*nui*s.dt)
def save():
    np.savez(f+'.tmp.npz',H=H,P=P,t=s.t,cfg=json.dumps(a),rng=np.array(list(S.s),np.uint64),**{'i_'+n:getattr(S,n) for n,_ in SC},**{'a_'+n:v[:max(S.nh,S.nc,S.ni)] if n in PART+['fc','mi'] else v for n,v in s.arr.items() if n not in('work','dead')}); os.replace(f+'.tmp.npz',f+'.npz')
if os.path.exists(f+'.npz'):
    z=np.load(f+'.npz'); o=json.loads(str(z['cfg'])); assert all(o[k]==a[k] for k in a if k not in('end','lim')),'other settings under this tag'; H=[tuple(h) for h in z['H']]; P=list(z['P']); s.t=float(z['t']); [setattr(S,n,int(z['i_'+n]) if t is C.c_int64 else float(z['i_'+n])) for n,t in SC]
    for i in range(4): S.s[i]=int(z['rng'][i])
    for n in s.arr:
        if 'a_'+n in z.files: s.arr[n][:len(z['a_'+n])]=z['a_'+n]
elif a['start'].startswith('slab:'):                       # particles drawn from a solver state (X, ni, ne, nc); field from their own charge
    z=np.load(a['start'][5:]); r=np.random.default_rng(a['seed']); X=z['X']/s.dx; d=np.diff(X)
    def put(n,xn,vn,h): c=np.r_[0,np.cumsum(n*d)]; m=round(c[-1]*s.ppc); s.arr[xn][:m]=np.clip(np.interp((np.arange(m)+r.random(m))/m*c[-1],c,X),1e-9,s.N-1e-9); s.arr[vn][:m]=h(m); return m
    S.ni=put(z['ni'],'xi','vi',lambda m:S.vti*r.standard_normal(m)); S.nh=put(z['ne']-z['nc'],'xh','vh',lambda m:S.vte*r.standard_normal(m)); S.nc=put(z['nc'],'xc','vc',lambda m:abs(S.vem*r.standard_normal(m))); S.sig1=S.nh+S.nc-S.ni; s.arr['mi'][:S.ni]=2; lib.deposit_all(S); leak()
else:
    s.fill(); leak()
    if a['start']=='inv': S.pl=0.; s.go(6e-6*np.sqrt(a['mi'])); s.t=0.; leak()
n=s.N; last=time.time(); bad=''
while s.t<a['end']*1e-6-1e-12 and S.status==0 and time.time()-T0<a['lim']:
    o=s.go(a['rec']*1e-9); p=o['phi']; H.append((s.t*1e6,p[0]-p[n//2:].mean(),o['wtrap']*1e3,p[0]-p.min(),o['side'],o['hit_i1'],o['hit_e1'],p.max()-p[0])); P.append(np.float32(np.r_[p[::max(1,n//100)]-p[n//2:].mean(),o['ni'][::max(1,n//100)],o['nh'][::max(1,n//100)],o['nc'][::max(1,n//100)]]))
    if time.time()-last>120: save(); last=time.time()
save(); h=np.array(H); j_=h[:,0]>.5*h[-1,0]; PP=np.array(P,float)[j_].mean(0).reshape(4,-1); U=vt/cs; hc=np.array(H)[j_].mean(0); T=h[-1,0]; m=lambda u,v:h[(h[:,0]>u*T)&(h[:,0]<=v*T),1].mean(); l=s.limits(); r=dict(tag=tag,**a,t=T,V=m(.5,1),V1=m(.5,.75),V2=m(.75,1),sd=h[h[:,0]>.5*T,1].std(),Vmin=h[h[:,0]>.5*T,1].min(),Vmax=h[h[:,0]>.5*T,1].max(),barrier=h[h[:,0]>.5*T,3].mean(),dip=h[h[:,0]>.5*T,2].mean(),hits_N0cs=hc[5]*U,leak_N0cs=hc[4]*U,S_N0cs=(hc[4]+hc[5])*U,hot_hits_N0vT=hc[6],done=bool(T>=a['end']-1e-3),wpedt=float(np.sqrt(S.max_e/s.ppc*3.5e14*QE**2/EPS0/ME)*s.dt),dx_over_cold=float(.5*np.sqrt(l['cold_max']/l['cold_allowed'])),**{k:float(v) for k,v in l.items()})
np.savetxt(f+'_mean.csv',np.c_[np.arange(PP.shape[1])*max(1,n//100)*s.dx*1e3,PP.T],delimiter=',',fmt='%.5g',comments='',header='x_mm,phi_minus_plasma_V,ni_N0,nhot_N0,ncold_N0'); np.savetxt(f+'_hist.csv',np.c_[h[:,[0,1,3]],h[:,5]*U,h[:,4]*U,h[:,2]],delimiter=',',fmt='%.5g',comments='',header='t_us,V,b,ion_hits_N0cs,leak_N0cs,dip_edge_mm'); json.dump(r,open(f+'.json','w'),indent=0,default=float); print('%-26s Tem/Te %.3f g %.2f q %.3f mi %g nu x%g ppc %d %s seed %d | t %.1f us V %+.3f (%+.3f, %+.3f) sd %.2f [%.2f, %.2f] | hits %.3f leak %.3f b %.2f | dx/cold Debye %.2f wpe dt %.2f vmax %.2f charge %.0e status %d %s %.0f s'%(tag,a['tem']/20,a['g'],a['q'],a['mi'],a['nu'],a['ppc'],a['start'][:9],a['seed'],T,r['V'],r['V1'],r['V2'],r['sd'],r['Vmin'],r['Vmax'],r['hits_N0cs'],r['leak_N0cs'],r['barrier'],r['dx_over_cold'],r['wpedt'],l['vmax_dt_dx'],l['charge_residual'],S.status,'' if r['done'] else 'UNFINISHED',time.time()-T0),flush=True)
