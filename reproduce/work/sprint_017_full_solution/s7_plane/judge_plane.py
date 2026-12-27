"""Judge FORECAST_PLANE once."""
import json,os,sys,numpy as np
if os.path.exists('judge_plane.txt'): sys.exit('judged already')
F=dict(A1=-4.87,A2=-2.78,A3=-1.70,A4=-4.55,A5=-5.26,A6=-3.01,A7=-1.55,A8=-2.51,A9=3.40,A10=2.61);R=dict(A1=-1.97,A2=-1.43,A3=-.87,A4=-2.42,A5=-2.91,A6=-1.89,A7=-.62,A8=-1.99,A9=2.77,A10=.46);o=[];S=[];M=[];Q=[];void=0
for n,f in F.items():
    try: r=json.load(open(f'pic/runs/{n}.json'));h=np.genfromtxt(f'pic/runs/{n}_hist.csv',delimiter=',',names=True);bad=[] 
    except Exception as e: o.append(f'{n}: no run ({e})');void+=1;continue
    if r['t']<11.99: bad.append('short')
    if r['dx_over_cold']>.5: bad.append('cells')
    if r['wpedt_true' if 'wpedt_true' in r else 'wpedt']>.2: bad.append('plasma frequency')
    if r['vmax_dt_dx']>=1: bad.append('crossing')
    k=h['t_us']>6;V=h['V'][k].mean();s=V*f>0;m=abs(V-f)<=max(.4,.15*abs(f));q=abs(V-R[n])<=max(.4,.15*abs(R[n]))
    o.append(f"{n}: V {V:+.2f} (sd {h['V'][k].std():.2f}; 6-9 {h['V'][(h['t_us']>6)&(h['t_us']<=9)].mean():+.2f}, 9-12 {h['V'][h['t_us']>9].mean():+.2f}) solver {f:+.2f} formula {R[n]:+.2f} | state {'right' if s else 'WRONG'} volts {'right' if m else 'WRONG'} formula volts {'right' if q else 'wrong'} | dip open {(h['dip_edge_mm'][k]>0).mean():.2f} | dx/cold {r['dx_over_cold']:.2f} wpe dt {r['wpedt']:.3f} cross {r['vmax_dt_dx']:.2f} {'VOID '+' '.join(bad) if bad else ''}")
    if bad: void+=1;continue
    S.append(s);M.append(m);Q.append(q)
s,m=sum(S),sum(M);o.append(f'state {s}, volts {m}, formula volts {sum(Q)}, void {void}')
o.append('VERDICT: '+('NOT DECIDED (voids)' if void>2 else 'PASS' if s>=9 and m>=8 else 'REFUTED' if s<7 or m<=5 else 'NOT DECIDED'));print('\n'.join(o));open('judge_plane.txt','w').write('\n'.join(o)+'\n')
