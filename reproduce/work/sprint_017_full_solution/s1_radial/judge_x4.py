"""Judge FORECAST_X4 once. Left = the first of 3 profiles in a row (3-profile means, 500 apart) in the other state."""
import os,sys,numpy as np
if os.path.exists('judge_x4.txt'): sys.exit('judged already')
out=[];life=[]
for k,R,i,dip in(('D',3,2,1),('B',10,4,1),('A',10,1,0),('C',5,1,0)):
    p=np.genfromtxt(f'pic/r/X{k}{i}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);assert T[-1]>27999,k;r=p['r'][p['t']==T[0]]*R;P=np.array([p['phi'][p['t']==t] for t in T]);P=np.array([P[max(0,j-1):j+2].mean(0) for j in range(len(P))]);o=r>=R+15;d=1 if k in 'AC' else 2;w=r[o]**d*np.gradient(r)[o];V=P[:,0]-(P[:,o]*w).sum(1)/w.sum();D=[]
    for f in P: j=(r>R+1.5)&(f>f[0]);D.append((r[j][0]-R)/30 if j.any() else 1.)
    D=np.array(D);q=(D<.9)==bool(dip);n=[j for j in range(len(q)-2) if not q[j:j+3].any()];t=T[n[0]] if n else np.inf;life.append(t);h=np.genfromtxt(f'pic/r/X{k}{i}.csv',delimiter=',',names=True);g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8);m=T<=min(t,28000);m[0]=False
    out.append(f'X_{k}: start state {"dip" if dip else "no dip"} left at t {t:.0f} | while it lasted V {V[m].mean():+.3f} D/L {D[m].mean():.2f} | guard {g:.2f} | V at '+' '.join('%d:%+.2f'%(T[j]/1000,V[j]) for j in np.linspace(0,len(T)-1,8).astype(int)))
a=sum(t>=16000 for t in life);b=sum(t<12000 for t in life);out.append(f'kept to 16000: {a}, left before 12000: {b}: '+('NOISE SHOWN' if a>=3 else 'WAVES SHOWN' if b>=3 else 'NOT DECIDED'));print('\n'.join(out));open('judge_x4.txt','w').write('\n'.join(out)+'\n')
