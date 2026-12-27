"""waves.py: how much of the wall's voltage comes from waves? Ion momentum balance, exact in the time mean: the mean of <nE> differs from <n><E> by the push of the fluctuations.
Contribution of a term f to V = -(outer-half mean of the integral of f from R+1 outwards). Second half of each stage. Measured minus solver should equal the wave part if waves are the cause."""
import numpy as np
W={'I':(0,5.,9.,'br_d0_K12.25_R5_Tem0.15.csv'),'J':(1,7.,24.,'br_d1_K12.25_R7_Tem0.15.csv'),'K':(2,7.,40.,'br_d2_K12.25_R7_Tem0.25.csv')}
print('stage C | V run  V solver  difference | wave part of V | rms of dphi in time at mid gap | ions n_out')
for k,L in(('I',(0,1,2,3,4,5,6,7,8,9,11,15,20)),('J',(0,4,8,10,12,14,16,20)),('K',(0,5,10,14,17,20))):
    d,R,C0,f=W[k];b=np.genfromtxt('../s1_radial/'+f,delimiter=',',names=True);b=b[b['D_over_L']>0];b=b[np.argsort(b['C'])]
    for i in L:
        q=np.genfromtxt(f'../s1_radial/pic/r/W{k}{i}.mom.csv',delimiter=',',names=True);T=np.unique(q['t']);h=T[T>T[-1]/2];g=lambda c:np.mean([q[c][q['t']==t] for t in h],0);r=q['r'][q['t']==T[0]];n=g('n');nE=g('nE')
        p=np.genfromtxt(f'../s1_radial/pic/r/W{k}{i}.prof.csv',delimiter=',',names=True);P=np.array([p['phi'][p['t']==t] for t in h]);x=p['r'][p['t']==T[0]]*R;phi=P.mean(0);E=-np.diff(phi)/np.diff(x);dr=np.diff(x)
        wv=np.where((r>R+1)&(r<R+29.5),nE/np.maximum(n,.02)-E,0);Phi=-np.r_[0,np.cumsum(-wv*dr)]    # part of phi carried by the waves: dphi/dr=-(E)=wave term...
        o=x>=R+15;w=x[o]**d*np.gradient(x)[o];m=lambda y:(y[o]*w).sum()/w.sum();V=phi[0]-m(phi);C=C0*.93**i;vs=np.interp(C,b['C'],b['V']) if C>=b['C'].min() else np.nan
        j=np.searchsorted(x,R+15);print(f"{k}{i} {C:5.1f} | {V:+.3f} {vs:+.3f} {V-vs:+.3f} | {-m(Phi):+.3f} | {(P-P[:,:1])[:,j].std():.3f} | {n[(r>R+15)&(r<R+27)].mean():.2f}")
