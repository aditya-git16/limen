"""smoke.py: the disc from the real start file for a few hundred steps: numbers per cell, densities, speed of the code, wall refl"""
import time
from disc import *
f='/path/to/limen/sim/runs/006/start_scl_t2.5.npz';vt,cs=np.sqrt(QE*20/ME),np.sqrt(QE*20/AMU)
for refl in(0,2):
    s=Disc(.05,.0065,1.25e-4,8e-12,64,a=.005,tem=2.5,gamma=2.,nue=8*vt/.1,nui=12*cs/.1,seed=31,vset=-40.);s.load(f,31).share().count();S=s.S;S.refl=refl;ni=int(S.ni);t=time.time();o=s.go(8e-12*600);dt=time.time()-t;j=round(.005/s.h)
    print(f"refl {refl}: ions {ni} electrons {S.ne} | code {o['code']} ions kept {int(S.ni)==ni} resid {S.resid:.1e} vmax {S.vmax:.2f} | far density axis {o['ni'][200:,0:4].mean():.3f} mid {o['ni'][200:,15:30].mean():.3f} edge {o['ni'][200:,45:].mean():.3f} | ring minus disc {o['vb']:.2f} V | disc against far {-(o['phi'][200:]@s.a['area']/s.a['area'].sum()).mean():+.2f} V | ions past r=a {o['trap'][4,j]:.0f} turned {S.nrefl} | {dt/600*1e3:.1f} ms per step, 1 us = {dt/600*125000/60:.0f} min on {__import__('os').environ['OMP_NUM_THREADS']} core")
