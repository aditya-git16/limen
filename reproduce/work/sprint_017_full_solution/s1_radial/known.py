"""Solver against ALL saved runs of the box (known beforehand: a check, not a blind test). First guess = saved mean profile. Output known.csv"""
import sys,time
from gum import *
from t2 import T14,V0
L='K0_c2.80:2.80:4 K0_c3.74:3.74:4 K0_c4.67:4.67:4 M0_C6.5:6.54:4 K0_hi:9.35:4 K1_f0.5:2.78:4 K1_f1.25:6.95:4 M1_C9.3:9.3:4 K1_f2.5:13.9:4 K2_f1.25:9.31:4 M2_C18.6:18.6:4 M2_C27:27:4 M2_C40:40:4'.split()
if len(sys.argv)>1: L=sys.argv[1:]
rows=[];t0=time.time()
for a in L:
    n,C,rn=a.split(':');C=float(C);d=int(n[1]);s=Box(d,rn=float(rn),nv=12,nl=3,npos=3);p=np.genfromtxt(T14+n+'.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);T=T[T>3000] if (T>3000).any() else T;P=np.array([p['phi'][p['t']==t] for t in T]);phi=P.mean(0);Vr=obs(s,phi)[0]
    up=np.flatnonzero(phi[8:]>=phi[0]);Dr=(s.X[up[0]+8]-5)/30 if len(up) and s.X[up[0]+8]<s.S-3 else 0
    o=gummel(s,phi,C*V0[d]*s.cs**2/(s.nui*s.L**2),tmax=9.,nit=400,tol=2e-4);print(f"{n:9s} d{d} C {C:5.2f} | V solver {o['V']:+.3f} run {Vr:+.3f} | D/L solver {o['D']:.2f} run {Dr:.2f} | b {o['b']:.3f} run {phi[0]-phi.min():.3f} | Jion/loss {o['ji']/max(o['los'],1e-12):.2f} | {'converged' if o['ok'] else 'NOT CONVERGED'} dphi {o['err']:.1e} it {o['it']} {o['sec']:.0f}s",flush=True);rows.append([n,d,C,rn,o['V'],Vr,o['D'],Dr,o['b'],int(o['ok'])]);np.savez('g_%s.npz'%n,**o)
    if time.time()-t0>50: print('time cap');break
open('known_%s.csv'%('all' if len(sys.argv)<2 else 'part'),'w').write('run,d,C,nui_L_over_cs,V_solver,V_run,D_solver,D_run,b_solver,converged\n'+'\n'.join(','.join(map(str,r)) for r in rows)+'\n')
