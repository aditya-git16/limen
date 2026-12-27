"""states.py WALL C1,C2,...: solver states (gum.py, unchanged) on the dip branch at given C, written as potential files for cpicz. Starts from br_*.npz of the wall or from its generic start through C values."""
import sys,time,numpy as np
from rks import Box
from gum import gummel,obs
cs=1836**-.5;W={'A':(1,10.,3.,.2,.2071),'B':(2,10.,3.,.2,.1926),'C':(1,5.,4.,.1,.1018),'D':(2,3.,4.,.2,.2063),'G':(2,5.,2.5,.15,.1447),'H':(1,3.,3.5,.25,.2516)}
F={'A':'d1_K9_R10','B':'d2_K9_R10','C':'d1_K16_Tem0.1','D':'d2_K16_R3','G':'d2_K6.25_Tem0.15','H':'d1_K12.25_R3_Tem0.25'}
k=sys.argv[1];d,R,rn,Tem,V0=W[k];s=Box(d,R=R,rn=rn,Tem=Tem,nv=12,nl=3,npos=3);z=np.load(f'br_{F[k]}.npz');phi=z['phi'];nu=lambda C:C*V0*cs**2/(rn*cs/s.L)/s.L**2
print(k,'start from C %.2f'%z['C'],flush=True)
if len(sys.argv)>3:   # generic dip start at a high C, as in branch.py, then down
    Cn=float(sys.argv[3]);u=(s.X-s.R)/s.L;phi=-.62*np.clip(1-u,0,1)**1.5+.35*np.exp(-(s.X-s.R)/.25);phi-=phi[-1]*u;o=gummel(s,phi,nu(Cn),tmax=14.,nit=500,tol=2e-4);phi=o['phi'];print('  generic start C %.2f V %+.4f D/L %.3f err %.0e'%(Cn,o['V'],o['D'],o['err']),flush=True);ok=o['D']>0
else: Cn=float(z['C']);ok=True
for C in map(float,sys.argv[2].split(',')):
    t=time.time();m=max(1,int(np.ceil(abs(np.log(C/Cn))/float(sys.argv[4] if len(sys.argv)>4 else .07))))
    for q in range(1,m+1):
        o=gummel(s,phi,nu(Cn*(C/Cn)**(q/m)),tmax=14.,nit=500,tol=2e-4)
        if o['D']==0 or o['err']>3e-3: print('  lost on the way at C %.2f D %.2f err %.0e'%(Cn*(C/Cn)**(q/m),o['D'],o['err']));ok=False;break
        phi=o['phi']
    if not ok: break
    Cn=C;print('  C %.2f V %+.4f D/L %.3f err %.1e %.0fs'%(C,o['V'],o['D'],o['err'],time.time()-t),flush=True);np.savetxt(f'pic/st_{k}{C:g}.txt',phi)
