"""Judge FORECAST_END. Copy of the locked judge_end.py with ONE change: the completeness check reads the end time from the run record, because the last profile is at t 4800 (tprof 250 is rounded to 300). Marks unchanged."""
import os,sys,numpy as np
if os.path.exists('judge_end2.txt'): sys.exit('judged already')
out=[];ok=[];low=[];hi=[];bad=False
for k,R,d,C0,n,Ce in(('H',3,1,10.35,10,7.0),('B',10,2,8.9,7,7.2),('S',5,2,13.,11,7.7)):
    L=[]
    for i in range(1,n+1):
        try:
            p=np.genfromtxt(f'pic/r/E{k}{i}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);h=np.genfromtxt(f'pic/r/E{k}{i}.csv',delimiter=',',names=True);assert h['t'][-1]>4999;g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8);assert g<=1
        except Exception as e: out.append(f'{k}{i}: no valid run ({e})');bad=True;break
        r=p['r'][p['t']==T[0]]*R;o=r>=R+15;w=r[o]**d*np.gradient(r)[o];D=[];V=[]
        for t in T[T>2500]: f=p['phi'][p['t']==t];j=(r>R+1.5)&(f>f[0]);D.append((r[j][0]-R)/30 if j.any() else 1.);V.append(f[0]-(f[o]*w).sum()/w.sum())
        D=np.array(D);V=np.array(V);m=D<.9;L.append((C0*.93**i,m.mean(),V[m].mean() if m.any() else V.mean(),D[m].mean() if m.any() else 1.))
    dip=[a for a in L if a[1]>.5];first=next((a[0] for a in L if a[1]<=.5),None);last=min([a[0] for a in L if a[0]>(first or 0)] or [C0]);mid=None if first is None else .5*(last+first);x=None if mid is None else mid/Ce-1
    ok.append(x is not None and -.10<=x<=.25);hi.append(x is not None and x>.4);low.append(any(a[0]<.85*Ce for a in dip));out.append(f'{k}: '+' '.join('%.1f:%.2f/%+.2f/%.2f'%a for a in L)+f' | dip lost between C {last:.2f} and {first if first is None else round(first,2)} | solver {Ce} | '+('never lost' if x is None else f'{100*x:+.0f}%')+f' | rested below 0.85 C_end: {low[-1]}')
v='INCOMPLETE' if bad else 'REFUTED' if any(low) or sum(hi)>=2 else 'PASS' if sum(ok)>=2 else 'NOT DECIDED'
out.append('stage = C:share with dip/V/D over L');out.append('VERDICT: '+v);print('\n'.join(out));open('judge_end2.txt','w').write('\n'.join(out)+'\n')
