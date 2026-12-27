"""Judge FORECAST_END3 once."""
import os,sys,numpy as np
if os.path.exists('judge_end4.txt'): sys.exit('judged already')
out=[];X={};low=False;bad=[]
for k,R,d,C0,a,n,Ce in(('Sc',5,2,45.,0,29,7.7),('Sd',5,2,45.,0,29,7.7)):
    L=[]
    for i in range(a,n+1):
        try:
            p=np.genfromtxt(f'pic/r/{k}{i}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);h=np.genfromtxt(f'pic/r/{k}{i}.csv',delimiter=',',names=True);assert h["t"][-1]>(2999 if C0*.93**i>15 else 4999);g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8);assert g<=1,'limit %.2f'%g
        except Exception as e: out.append(f'{k}{i}: no valid run ({e})');bad.append(k);break
        r=p['r'][p['t']==T[0]]*R;o=r>=R+15;w=r[o]**d*np.gradient(r)[o];D=[];V=[]
        for t in T[T>(1500 if C0*.93**i>15 else 2500)]: f=p['phi'][p['t']==t];j=(r>R+1.5)&(f>f[0]);D.append((r[j][0]-R)/30 if j.any() else 1.);V.append(f[0]-(f[o]*w).sum()/w.sum())
        D=np.array(D);V=np.array(V);m=D<.9;L.append((C0*.93**i,m.mean(),V[m].mean() if m.any() else V.mean(),D[m].mean() if m.any() else 1.))
    if k in bad: continue
    if k[0]=='S' and L[2][1]<=.5: bad.append(k);out.append(k+': no dip at C 39, void')
    first=next((q[0] for q in L if q[1]<=.5 and q[0]<39),None);last=min([q[0] for q in L if q[1]>.5 and q[0]>(first or 0)] or [C0]);x=None if first is None else .5*(last+first)/Ce-1;lo=any(q[1]>.5 and q[0]<.85*Ce for q in L);low|=lo;X[k]=x
    out.append(f'{k}: '+' '.join('%.1f:%.2f/%+.2f/%.2f'%q for q in L)+f' | dip lost between C {last:.2f} and {first if first is None else round(first,2)} | solver {Ce} | '+('never lost' if x is None else f'{100*x:+.0f}%')+f' | rested below 0.85 C_end: {lo}')
inn=lambda k:k not in bad and X.get(k) is not None and -.10<=X[k]<=.25;hi=lambda k:k not in bad and X.get(k) is not None and X[k]>.4
out+=['stage = C:share with dip/V/D over L','S: '+('NOISE' if inn('Sc') and inn('Sd') else 'SOLVER WRONG THERE' if hi('Sc') and hi('Sd') else 'NOT DECIDED'),'Necessary condition: '+('REFUTED' if low else 'stands')]
print('\n'.join(out));open('judge_end4.txt','w').write('\n'.join(out)+'\n')
