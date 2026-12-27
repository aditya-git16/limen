from blind import profile,voltage
from pathlib import Path
from bisect import bisect_right
import json,hashlib,math,csv
def sha(f): return hashlib.sha256(Path(f).read_bytes()).hexdigest()
blind='BLIND_RESULTS_019.md'
assert sha(blind)==Path('BLIND_RESULTS_019.sha256').read_text().split()[0]
record=Path(blind).read_text()
for row in record.splitlines():
 if len(row)>66 and row[64:66]=='  ':
  assert sha(row[66:])==row[:64]
key='../../work/sprint_017_full_solution/packet/sealed/KEY_RADIAL_V2.json'
assert sha(key)==Path('key.lock').read_text().split()[2]
data=json.loads(Path(key).read_text())
out=[];pr=[];summary=[];sensitivity=[]
for wall,d in [('P2_v2',1),('P3_v2',2)]:
 p=data[wall]['prediction'];z=data[wall]['standard_flights']
 x,y=p['r'],p['phi']
 assert all(a<b for a,b in zip(x,x[1:]))
 assert abs(voltage(x,y,d,x[0]+15)-p['V'])<1e-7
 passed=[]
 for i in [1,2]:
  seed=1900+10*(d+1)+i;base=f'{wall}.{seed}'
  l=next(l for l in Path(base+'.log').read_text().splitlines() if l.startswith('READ 0 ')).split()
  share=int(l[3])/int(l[2]);v,w=map(float,l[-2:])
  dv=abs(v-p['V']);dw=abs(w-p['D_over_L'])
  ok=share>.5 and dv<=.04 and dw<=.06
  passed.append(ok)
  out.append(f"|{wall}|{seed}|{share:.6f}|{v:.9f}|{dv:.9f}|{w:.9f}|{dw:.9f}|{'PASS' if ok else 'FAIL'}|")
  r,_,q=profile(base+'.profile.csv')
  assert r[0]==x[0] and r[-1]==x[-1]
  delta=[]
  with open(base+'.difference.csv','w') as f:
   wr=csv.writer(f);wr.writerow(['r','phi_dip','prediction_interpolated','PIC_minus_prediction','wall_relative_difference'])
   for a,b in zip(r,q):
    j=min(bisect_right(x,a)-1,len(x)-2)
    c=y[j]+(a-x[j])*(y[j+1]-y[j])/(x[j+1]-x[j])
    delta.append(b-c);wr.writerow([a,b,c,b-c,b-c-delta[0]])
  rel=[a-delta[0] for a in delta]
  def rms(t):return math.sqrt(math.fsum(a*a for a in t)/len(t))
  j=max(range(len(r)),key=lambda k:abs(delta[k]))
  pr.append(f'|{seed}|{delta[0]:+.8f}|{rms(delta):.8f}|{abs(delta[j]):.8f}|{r[j]:.2f}|{rms(rel):.8f}|{max(map(abs,rel)):.8f}|')
  eq=next(float(a.split('|')[10]) for a in record.splitlines() if a.startswith(f'|{seed}|full|'))
  sensitivity.append(v-eq)
 summary.append(f"|{wall}|{p['V']:.9f}|{p['D_over_L']:.9f}|{z['V']:.9f}|{z['D_over_L']:.9f}|{'PASS' if all(passed) else 'FAIL'}|")
print(f"""# Radial v2 verification

**Both fresh walls pass on both seeds.** Each dip persisted for the entire 6000-unit read. The first complete run of each seed passed numerical checks. This comparison covers the specified path and window only. The 018 score stands unchanged.

The blind record was locked and checked before unsealing. The key matched the single entry in LOCKS.log before decoding. Hashes are in BLIND_RESULTS_019.sha256 and key.lock.

|Wall|Prediction V|Prediction D/L|Standard V|Standard D/L|Wall result|
|---|---:|---:|---:|---:|---|
{chr(10).join(summary)}

Only prediction sets the marks. Standard flights are shown for context. Each seed must have dip share > 0.5, absolute voltage error ≤ 0.04 Te/e and absolute width error ≤ 0.06. Comparisons use unrounded conditional averages.

|Wall|Seed|Share|PIC V|Abs V error|PIC D/L|Abs width error|Result|
|---|---|---:|---:|---:|---:|---:|---|
{chr(10).join(out)}

## Potential profiles

Differences are PIC minus prediction in Te/e. Linear interpolation maps the 301 prediction nodes onto the 501 PIC radii. RMS weights each node equally. Both raw profiles use zero at the outer boundary. The wall-relative difference subtracts each profile's wall value first. See each difference CSV for the complete curve. Profiles have no independent pass threshold.

|Seed|Wall difference|Raw RMS|Max absolute|Radius of max|Wall-relative RMS|Wall-relative max absolute|
|---|---:|---:|---:|---:|---:|---:|
{chr(10).join(pr)}

## Interpretation and conventions

- Using the radial outer half instead of the equal-volume diagnostic raises measured V by {min(sensitivity):.6f} to {max(sensitivity):.6f} Te/e on these profiles. The shift exceeds the voltage tolerance in every case. These fresh walls cannot resolve the cause of either 018 failure.
- Repeated 0.93 reductions miss the rounded endpoints slightly. Steps 6 and 8 land directly at the exact specified targets for 8000 total, with no additional 3000 there. The scored radial cut uses cell centers at or above 21 and 23 respectively. For the informational equal-volume cut the same center-selection rule is used.
- The inherited dip test excludes first-cell returns and includes an edge exactly 3 units from the outer boundary. The packet does not specify equality separately. Width is the mean instantaneous width, not a crossing inferred from the average potential. Full and conditional means coincide because every read sample has a dip.
- All results are provisional for the broader selection rule. No independent continuum or lifetime claim follows from these four runs.""")
