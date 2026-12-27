import numpy as np
from t2 import T14
from rks import Box
for n in 'K0_hi K0_c4.67 M0_C6.5 K1_f0.5 K1_f2.5 M1_C9.3 K2_f0.5 M2_C27 M2_C40'.split():
    d=int(n[1]);s=Box(d);p=np.genfromtxt(T14+n+'.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);w=np.r_[s.dx[0]/2,(s.dx[1:]+s.dx[:-1])/2,s.dx[-1]/2]*s.X**d
    c=[(p['nion'][p['t']==t]*w).sum()/s.vol.sum() for t in T];q=np.genfromtxt(T14+n+'.csv',delimiter=',',names=True)
    print(n,'ion content / uniform density 1: first %.4f last %.4f | end layer share of content beyond S-0.3: %.3f | particles first %d last %d'%(c[0],c[-1],np.mean([(p['nion'][p['t']==t]*w)[s.X>s.S-.3].sum() for t in T])/s.vol.sum(),q['nio'][0],q['nio'][-1]))
