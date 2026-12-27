from pathlib import Path
import hashlib
from datetime import datetime,timezone
print("""# Packet 2 independent observations
""",datetime.now(timezone.utc).isoformat(),"""
Before unsealing. P1–3 blind. RULE_v2 disclosed disc and strip comparison numbers. No comparison used to select scored runs. All are packet-window observations, provisional. Seed counts 2,2,2,2,1,1,1 under Rule 4 due to the 2D cost. See full traces and hashed configurations below.

|Point|Seed|Total steps|V|Dip share|Width|Side rate|dx/λ max|ωdt total|ωdt cold|CFL|Charge error (macros)|Limits|
|---|---|---|---|---|---|---|---|---|---|---|---|---|""")
logs=sorted(Path('.').glob('P*.log'))
assert len(logs)==11
for f in logs:
 p,seed,_=f.name.split('.')
 lines=f.read_text().splitlines()
 assert lines[-1].startswith('DONE') and 'INVALID' not in f.read_text()
 a=lines[-2].split()
 rate=width='—'
 if p.startswith('P1'):
  b=lines[-4].split()
  step=b[0];V=a[1];share=a[3];width=a[7];limits=b[7:12]
  assert lines[0]=='unit PASS' and step=='1200000'
 elif p in ('P2','P3'):
  b=lines[-3].split()
  step=a[0];V,width,share=[format((float(a[i])+float(b[i]))/2,'.12g') for i in (3,4,5)]
  assert a[2]==b[2]=='1250' and 'charged field PASS' in lines and int(step)==(6250000 if p=='P2' else 5875000)
  limits=a[6:11]
 else:
  assert a[0]=='score' and lines[0].startswith('quadratic') and int(a[1])==dict(P4=656000,P5a=800000,P5b=960000)[p]
  step,V,share,rate=a[1],a[3],a[5],a[8];limits=a[9:14]
 db,wp,wc,cf,err=map(float,limits)
 assert db<=.5 and wp<=.2 and wc<=.2 and cf<1 and err<1e-5
 print('|'.join(['',p,seed,step,V,share,width,rate,*limits,'PASS','']))
print("""
V in volts except P2/P3 in Te/e. Width is unconditional mm on plane and unconditional D/L in radial runs. P1a SCL and P1b inverse on both seeds by packet 1 definitions (last 6 µs). P2 and P3 use last 2500, including zero-width intervals. Both radial shapes meet dip share locally but cylinder 1821 is intermittent, with width changing from 0.633 to 0.404 across read halves. No claim of steady convergence. Sphere widths are much steadier. Targets reached by 0.93 factor with final clamp. P2 ends at t=50000 and P3 at 47000.

P4 includes 16000 preparation steps and 640000 measurement-path steps. Read final 320000. Prep axis well 0.08106140948 V. Read V halves −44.81380433, −44.79929177 and rates 2.275161813, 2.24631943. Axis share in table, any emitter column share 1. A very shallow intermittent central well differs from off-axis trapping. P5 starts uniform with identical chunk streams. Read last 160000 steps. Open dip kept including endpoint. Mirrored still has an axial well, the mirror only closes the near-wall portion. No causal claim beyond this matched intervention. Strip V halves −14.30108652, −14.02398977 and −0.6307360541, −0.07571607428. Fluctuations, especially reflected, preclude a stationary-state inference. One seed cannot establish reproducibility. No continuum extrapolation. Limits use actual deposited cold densities including declared disc cloud shape. No hidden timestep changes.

Failed and superseded attempts excluded. priority/ four step-zero nice guards. ledger/ first radial batch missing external replacement charge (three assertion failures and one stopped). gather/ second batch stopped on doubled space-charge force. coarse/ disc 32 particles/cell invalid at step 281, dx/λ=0.504655003611. prep/ disc 96 particles/cell no axial dip at step 80000. Replay verified identical first block for the earlier admissible start.""")
def first(f):return next(x for x in Path(f).read_text().splitlines() if x.startswith('block '))
assert first('prep/P4.1841.log')==first('P4.1841.log')
print('\n## Frozen configuration and evidence hashes\n\n```')
for f in sorted(Path('.').rglob('*')):
 if f.is_file() and not f.name.startswith('BLIND') and f.name not in ('RESEARCH_LOG.md','SHA256SUMS','OUTSIDE_AUDIT_018.md','FINAL_VERDICT_018.md'):
  print(hashlib.sha256(f.read_bytes()).hexdigest(),f)
print('```\n\n## Pre-lock log and diagnostic traces\n')
for f in [Path('RESEARCH_LOG.md'),*sorted(Path('.').rglob('*.log'))]:
 print('###',f,'\n\n```text\n'+f.read_text()+'```\n')
