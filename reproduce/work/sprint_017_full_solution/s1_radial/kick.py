"""was the held state in charge balance? net charge (ions - electrons) under the held field (t 3000 to 5000) against what the held potential needs, and the first moves after release"""
import numpy as np
from states_w import W
for n,k in(('ZA1','A'),('ZA2','A'),('ZC','C'),('ZH','H'),('ZD1','D'),('ZD2','D'),('ZG1','G'),('ZG2','G')):
    d,R,*_=W[k];p=np.genfromtxt(f'pic/r/{n}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);r=p['r'][p['t']==T[0]]*R;m=lambda c,a,b:np.mean([p[c][p['t']==t] for t in T if a<t<=b],0)
    f=m('phi',3000,5000);rho=m('nion',3000,5000)-m('nem',3000,5000)-m('nhot',3000,5000);h=np.diff(r);E=-np.diff(f)/h;rf=.5*(r[1:]+r[:-1]);need=np.zeros_like(r);need[1:-1]=np.diff(rf**d*E)/(rf[1:]-rf[:-1])/r[1:-1]**d
    b=lambda q:' '.join('%+.4f'%q[(r-R>a)&(r-R<=c)].mean() for a,c in((.5,3),(3,8),(8,15),(15,22),(22,28)));e=' '.join('%.0f:%+.2f'%(t,p['phi'][p['t']==t][0]-p['phi'][(p['t']==t)&(np.tile(r,len(T))>R+15)].mean()) for t in T if 4900<t<=6300)
    print(f"{n} net charge by depth 0.5-3,3-8,8-15,15-22,22-28: {b(rho)}\n    needed by the potential:                       {b(need)}\n    V after release: {e}")
