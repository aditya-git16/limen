"""Descent of the particle runs against the solver branch, state by state (after the verdicts)."""
import numpy as np
def seg(k,i,R,d,t0):
    p=np.genfromtxt(f'pic/r/{k}{i}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);r=p['r'][p['t']==T[0]]*R;o=r>=R+15;w=r[o]**d*np.gradient(r)[o];D=[];V=[]
    for t in T[T>t0]: f=p['phi'][p['t']==t];j=(r>R+1.5)&(f>f[0]);D.append((r[j][0]-R)/30 if j.any() else 1.);V.append(f[0]-(f[o]*w).sum()/w.sum())
    return np.mean(V),np.std(V),np.mean(D),np.min(D),np.max(D)
S=lambda f:np.genfromtxt(f,delimiter=',',names=True)
for k,R,d,C0,n,f,u in(('Sc',5,2,45.,18,'br_d2_K16.csv',1),('Sd',5,2,45.,18,'br_d2_K16.csv',1),('Ha',3,1,10.35,3,'br_d1_K12.25_R3_Tem0.25.csv',1),('Ba',10,2,8.9,1,'br_d2_K9_R10.csv',1)):
    b=S(f);b=b[np.argsort(b['C'])];b=b[b['D_over_L']>0];print(k,'  C: V (sd) D/L (min max) | solver V, D/L at the same C')
    for i in range(0 if k[0]=='S' else 1,n+1,2 if k[0]=='S' else 1):
        C=C0*.93**i;v=seg(k,i,R,d,1500 if C>15 else 2500);print('  %5.2f: %+.3f (%.3f) %.3f (%.3f %.3f) | %+.3f %.3f'%(C,*v,np.interp(C,b['C'],b['V']),np.interp(C,b['C'],b['D_over_L'])))
