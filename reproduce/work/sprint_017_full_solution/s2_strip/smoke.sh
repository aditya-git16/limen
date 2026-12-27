#!/bin/bash
# code check for FORECAST_REFL, 6 threads: (a) refl=0 equals the unchanged pic4 bit for bit, (b) refl=2 turns ions back and none crosses
cd "$(dirname "$0")"; export PYTHONDONTWRITEBYTECODE=1
perl -e 'alarm 170;exec @ARGV' /path/to/limen/venv/bin/python - <<'P'
import sys,subprocess,json,numpy as np
from pathlib import Path
T=Path('../../sprint_016_complete_solution/track12_strip_delay').resolve();W=r'''
import sys;sys.path.insert(0,sys.argv[1]);sys.dont_write_bytecode=True
from pic2d import *
refl=int(sys.argv[2]);h=1.25e-4;vt,cs=np.sqrt(QE*20/ME),np.sqrt(QE*20/AMU);nui=3*cs/.1*4
s=Run2D(.05,.0065,h,8e-12,64,tem=2.5,gamma=2.,nue=8*vt/.1,nui=nui,seed=11);s.geometry(.005,True,joint=.5e-3);S=s.S;S.xrep=S.xel=12.5e-3/h;S.fixb=1;S.vset=-40/S.volt;s.count(1);s.resume(sys.argv[3]);lib.mark(S)
if refl:S.refl=refl
y0=None;bad=0
if refl:
    n=S.ni;a=s.a['i'][:n].copy()
g=s.go(2e-8 if not refl else 8e-12*200)
out=dict(ne=int(S.ne),ni=int(S.ni),vb=S.vb,qa=S.qa,qb=S.qb,phi=float(np.abs(s.a['phi']).sum()),e=float(s.a['e'][:S.ne].sum()),i=float(s.a['i'][:S.ni].sum()),resid=S.resid,code=g['code'],edge=float(g['trap'][4,40]))
if refl:out['nrefl']=int(S.nrefl)
print('OUT',__import__('json').dumps(out))
'''
def r(lib,refl): p=subprocess.run([sys.executable,'-c',W,str(lib),str(refl),str(T/'r40_end.npz')],capture_output=True,text=True);l=[x for x in p.stdout.splitlines() if x.startswith('OUT')];return json.loads(l[0][4:]) if l else sys.exit(p.stderr[-1500:])
a,b=r(T/'pic4',0),r(Path('pic4r').resolve(),0);print('old',a);print('new',b);print('IDENTICAL' if a==b else 'DIFFERENT');c=r(Path('pic4r').resolve(),2);print('refl=2',c);print('mirror works' if c['nrefl']>0 and c['edge']==0 else 'MIRROR FAULT')
P
