"""plane, collisionless electrons, K 16: does the loop settle? prints a run of the iteration from the saved K0_hi and from the generic dip"""
from gum import *
from tail import Tail
from t2 import T14
s=Tail(0,rn=4.,nv=12,npos=3);nul=lambda C:C*.2546*s.cs**2/(s.nui*s.L**2);u=(s.X-s.R)/s.L
p=np.genfromtxt(T14+'K0_hi.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);phi=np.mean([p['phi'][p['t']==t] for t in T[len(T)//2:]],0);print('run K0_hi V %+.3f'%obs(s,phi)[0],flush=True)
o=gummel(s,phi,nul(9.35),verbose=40,tmax=14.,nit=1200,tol=2e-4);print('A',o['V'],o['D'],o['err'],o['cur'],o['ok'])
o=gummel(s,phi,nul(9.35),verbose=40,tmax=14.,nit=1200,tol=2e-4,mem=1,rel=.25,rw=.08);print('B slow',o['V'],o['D'],o['err'],o['cur'],o['ok'])
