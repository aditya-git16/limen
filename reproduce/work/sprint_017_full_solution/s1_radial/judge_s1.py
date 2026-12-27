"""Judge FORECAST_S1 once."""
import os,sys,numpy as np
if os.path.exists('judge_s1.txt'): sys.exit('judged already')
from gum import Box
F={'S1':(1,-.0602,.702),'S2':(1,-.0029,.790),'S3':(0,.196,None)};out=[];st=[];mk=[]
for n,(dip,Vf,Df) in F.items():
    p=np.genfromtxt(f'pic/r/{n}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);assert T[-1]>23999,n+' too short';r=p['r'][p['t']==T[0]]*5;P=np.array([p['phi'][p['t']==t] for t in T]);P=np.array([P[max(0,i-1):i+2].mean(0) for i in range(len(P))])[T>12000]
    o=r>=20;w=r[o]**2*np.gradient(r)[o];V=P[:,0]-(P[:,o]*w).sum(1)/w.sum();D=[]
    for f in P: j=(r>6.5)&(f>f[0]);D.append((r[j][0]-5)/30 if j.any() else 1.)
    D=np.array(D);q=D<.9;sh=q.mean();h=np.genfromtxt(f'pic/r/{n}.csv',delimiter=',',names=True);g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8)
    s=(sh>=.5 if dip else sh<=.1) and g<1;m=q if dip else ~q;v=V[m].mean() if m.any() else np.nan;st.append(s);mk+=[s,bool(abs(v-Vf)<=.04)]
    if dip: mk.append(bool(m.any() and abs(D[m].mean()-Df)<=.08))
    out.append(f'{n}: share with dip {sh:.2f} | V in forecast state {v:+.3f} (solver {Vf:+.3f}) | D/L {D[q].mean() if q.any() else float("nan"):.2f} (solver {Df}) | plain mean V {V.mean():+.3f} | worst guard {g:.2f} of limit | state {"right" if s else "WRONG"}')
out.append(f'states {sum(st)} of 3, marks {sum(mk)} of 8: '+('PASSED' if all(st) and sum(mk)>=6 else 'MISSED'));print('\n'.join(out));open('judge_s1.txt','w').write('\n'.join(out)+'\n')
