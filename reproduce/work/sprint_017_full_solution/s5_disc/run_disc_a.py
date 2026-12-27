"""run_disc.py OUT us key=val ... : emitting disc (radius a mm, default 5) with a ring around it (to a + 1.5 mm, then a mirror), 2.5 eV, yield 2, nu_i x4: the settings of the strip runs r40, r00.
keys: a (mm), vset (V, ring minus disc), refl (2 = ions cannot cross r = 5 mm at x < 12.5 mm), seed, ppc (at r = 2.5 mm), from (end file)."""
import sys,time,json
from disc import *
out,us=sys.argv[1],float(sys.argv[2]);O=dict(a.split('=') for a in sys.argv[3:]);t0=time.time();f='/path/to/limen/sim/runs/006/start_scl_t2.5.npz';h=1.25e-4;a=float(O.get('a',5))*1e-3;vt,cs=np.sqrt(QE*20/ME),np.sqrt(QE*20/AMU);nui=12*cs/.1;ppc=int(O.get('ppc',64));seed=int(O.get('seed',31))
s=Disc(.05,a+1.5e-3,h,8e-12,ppc,a=a,tem=2.5,gamma=2.,nue=8*vt/.1,nui=nui,seed=seed,vset=float(O['vset']));s.load(f,seed).share().count();S=s.S;S.refl=int(O.get('refl',0))
if 'from' in O: s.resume(O['from']);s.t=0.;lib.mark(S)
A=s.a['area'];N,K=S.nx,S.ny;far=N//2;js=round(a/h);x10=round(12.5e-3/h);wA=A/A.sum();wd=A[:js+1]/A[:js+1].sum();uni=ppc/s.rref;H=[];Pm=[];Ni=[];Nc=[];FL=[];NM='t wall ring dip held redraw born to_disc edge flight ends cold_local cold_limit resid top turned'.split()
for k in range(round(us*10)):
    g=[s.go(1e-8) for _ in range(10)];assert all(q['code']==0 for q in g),[q['code'] for q in g];p=sum(q['phi'] for q in g)/10;ni=sum(q['ni'] for q in g)/10;nc=sum(q['ncold'] for q in g)/10;T=sum(q['trap'] for q in g);b=(p[far:]@wA).mean();pr=p[:,:js+1]@wd;q=T.copy();q[0]/=10
    H.append((s.t,-b,g[-1]['vb']-b,pr[1:x10].min(),q[0,:js].sum()/uni,q[1].sum()/uni,q[2].sum()/uni,q[3].sum()/uni,q[4,js]/uni,q[5].sum()/uni,q[6].sum()/uni,nc[:,3:].max(),g[-1]['cold_limit'],s.S.resid,pr[round(1e-3/h):].max(),S.nrefl));Pm.append(p.astype(np.float32));Ni.append(ni.astype(np.float32));Nc.append(nc.astype(np.float32));FL.append(q[:,:js+1]/uni)
    if k%5==4 or k==round(us*10)-1:
        a_=np.array(H[-5:]);n=a_[:,4].mean()*nui*len(a_)*1e-7+1e-12;print(f"{out} refl {S.refl} turned {S.nrefl} | {s.t*1e6:.1f} us [{time.time()-t0:.0f}s] disc {a_[:,1].mean():.2f} V, ring {a_[:,2].mean():.2f} V, dip {a_[:,3].mean():.2f} V, held {a_[:,4].mean():.0f} | per held ion and nu_i: redraw {a_[:,5].sum()/n:.2f} in flight {a_[:,9].sum()/n:.2f} to disc {a_[:,7].sum()/n:.2f} past the edge {a_[:,8].sum()/n:.2f} | emitted density {a_[:,11].max():.2f} of {a_[-1,12]:.2f} resid {a_[-1,13]:.1e}",flush=True)
        np.savez(out+'.npz',H=np.array(H),names=NM,phi=np.array(Pm),ni=np.array(Ni[-20:]).mean(0),ncold=np.array(Nc[-20:]).mean(0),flows=np.array(FL),h=h,a=a,nui=nui,ppc=ppc,area=A)
s.dump(out+'_end.npz');json.dump(dict(argv=sys.argv[1:],seed=seed,h=h,dt=8e-12,us=us),open(out+'.json','w'))
