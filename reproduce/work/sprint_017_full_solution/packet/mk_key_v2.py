"""mk_key_v2.py: fresh points for PACKET_RADIAL_V2 (cylinder R 6, sphere R 8; Tem 0.20, K 12.25). Settings fixed here BEFORE solving; no particle run exists or was made at them.
Choice of the loss: same descent as FORECAST_WALLS (start C 24 / 40, 7% steps), stopped after 6 / 8 steps: C 15.53 and 22.38, at least 2.2 times the highest C_end seen for the shape (7.0, 9.6).
The solver's answers go to sealed/KEY_RADIAL_V2.json only; the screen shows convergence, never V or D.
  mk_key_v2.py solve P2_v2|P3_v2 std|fine      mk_key_v2.py join"""
import sys,os,json,hashlib,time,tempfile
h=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,h+'/../s1_radial');import numpy as np
from gum import *
W=dict(P2_v2=dict(d=1,R=6.,C0=24.,n=6),P3_v2=dict(d=2,R=8.,C0=40.,n=8));Tem=.20;rn=3.5;TMP=os.environ['KEYTMP'];r4=lambda x:float('%.4g'%x)
def Vpacket(r,phi,d,R,L=30.):
    m=d+1;v=(r[1:]**m-r[:-1]**m)/m;c=.5*(r[1:]+r[:-1]);p=.5*(phi[1:]+phi[:-1]);o=c>=R+L/2;return phi[0]-(p*v)[o].sum()/v[o].sum()
if sys.argv[1]=='solve':
    n,g=sys.argv[2:4];w=W[n];fl=dict(std=dict(nv=12,nl=3,npos=3),fine=dict(nv=16,nl=4,npos=4));mk=lambda k:Box(w['d'],rn=rn,R=w['R'],Tem=Tem,**fl[k])
    s0=mk('std');u=(s0.X-s0.R)/s0.L;z=gummel(s0,.2*np.exp(-(s0.X-s0.R)/.5)*(1-u),0.,tmax=25.,nit=2000,tol=2e-4);assert z['ok'],'V0 not converged'
    V0=z['V'];f=lambda C:r4(C*V0*s0.cs**2/(s0.nui*s0.L**2));a,b=f(w['C0']),f(w['C0']*.93**w['n']);s=mk(g)
    phi=-.62*np.clip(1-u,0,1)**1.5+.35*np.exp(-(s.X-s.R)/.25);phi-=phi[-1]*u;t0=time.time()
    for q in(a,(a*b)**.5,b):
        o=gummel(s,phi,q,tmax=45.,nit=5000,tol=2e-4)
        if o['D']>0: phi=o['phi']
    assert abs(Vpacket(s.X,o['phi'],w['d'],w['R'])-o['V'])<1e-12
    json.dump(dict(V=float(o['V']),D_over_L=float(o['D']),err=float(o['err']),cur=float(o['cur']),ok=bool(o['ok']),dip=bool(o['D']>0),start=a,target=b,V0=float(V0),r=s.X.tolist(),phi=o['phi'].tolist()),open(f'{TMP}/{n}_{g}.json','w'))
    print(n,g,'dip state:',o['D']>0,'| strict (<2e-4, current <2e-3):',o['ok'],'err %.1e'%o['err'],'| loss start %.4g target %.4g'%(a,b),'%.0fs'%(time.time()-t0))
else:
    out=dict(note='Solver predictions for PACKET_RADIAL_V2, locked before any run. Primary: fine flights. V by the formula of the packet, D/L = (r_d-R)/L.',marks=dict(dip_share_min=.5,V=.04,D_over_L=.06))
    for n in W:
        a,b=[json.load(open(f'{TMP}/{n}_{g}.json')) for g in('fine','std')];assert a['ok'] and b['ok'] and a['dip'] and b['dip'] and a['target']==b['target'],n;print(n,'two sets of flights agree: V within 0.01 %s, D/L within 0.02 %s'%(abs(a['V']-b['V'])<.01,abs(a['D_over_L']-b['D_over_L'])<.02));out[n]=dict(setting=dict(**W[n],L=30.,Tem=Tem,K=12.25,nu_i=float(rn/np.sqrt(1836)/30)),prediction=a,standard_flights=b)
    open(h+'/sealed/KEY_RADIAL_V2.json','w').write(json.dumps(out))
