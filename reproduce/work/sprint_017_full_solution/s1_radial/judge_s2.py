"""Judge FORECAST_S2 once (reading as judge_s1.py)."""
import os,sys,numpy as np
if os.path.exists('judge_s2.txt'): sys.exit('judged already')
out=[]
for n,t0 in(('G1',3000),('G2',3000),('G3',12000)):
    p=np.genfromtxt(f'pic/r/{n}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);r=p['r'][p['t']==T[0]]*5;P=np.array([p['phi'][p['t']==t] for t in T]);P=np.array([P[max(0,i-1):i+2].mean(0) for i in range(len(P))])[T>t0]
    o=r>=20;w=r[o]**2*np.gradient(r)[o];V=P[:,0]-(P[:,o]*w).sum(1)/w.sum();D=[]
    for f in P: j=(r>6.5)&(f>f[0]);D.append((r[j][0]-5)/30 if j.any() else 1.)
    D=np.array(D);q=D<.9;h=np.genfromtxt(f'pic/r/{n}.csv',delimiter=',',names=True);g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8)
    s,v,x=q.mean(),V[q].mean() if q.any() else np.nan,D[q].mean() if q.any() else np.nan;out.append(f'{n}: t to {T[-1]:.0f}, share with dip {s:.2f} | V in dip phase {v:+.3f} D/L {x:.2f} | plain mean V {V.mean():+.3f} | worst guard {g:.2f} of limit')
assert T[-1]>23999
a,b=abs(v+.003)<=.04,abs(x-.79)<=.08
out.append('VERDICT: '+('VOID' if g>=1 else 'PASS' if s>=.5 and (a or b) else 'REFUTED' if s<.1 else 'NOT DECIDED'));print('\n'.join(out));open('judge_s2.txt','w').write('\n'.join(out)+'\n')
