"""time line of every stage of the loops: V and D/L at 8 moments (3-profile means)"""
import numpy as np
for k,R in dict(A=10,B=10,C=5,D=3).items():
    for s in('h','g','U','m','L','E','W'):
        p=np.genfromtxt(f'pic/r/{k}{s}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);r=p['r'][p['t']==T[0]]*R;P=np.array([p['phi'][p['t']==t] for t in T]);P=np.array([P[max(0,i-1):i+2].mean(0) for i in range(len(P))]);o=r>=R+15;d=1 if k in 'AC' else 2;w=r[o]**d*np.gradient(r)[o];V=P[:,0]-(P[:,o]*w).sum(1)/w.sum();D=[]
        for f in P: j=(r>R+1.5)&(f>f[0]);D.append((r[j][0]-R)/30 if j.any() else 1.)
        i=np.unique(np.linspace(0,len(T)-1,8).astype(int));print(k+s,' '.join('%d:%+.2f/%.2f'%(T[a]/1000,V[a],D[a]) for a in i))
