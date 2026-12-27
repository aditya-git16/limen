import time,numpy as np
from rks import *
# checks with known answers
for d in(0,1,2):
    s=Box(d);X=s.X
    nh,ne,jh,je=s.el(0*X);g=np.ones_like(X) if d==0 else (1-2/np.pi*np.arcsin(5/X)/2 if d==1 else .5*(1+np.sqrt(1-(5/X)**2)));em=.5*np.sqrt(2*np.pi/.2)*(1 if d==0 else 2/np.pi*np.arcsin(5/X) if d==1 else 1-np.sqrt(1-(5/X)**2))
    if d==0: g=g*.5
    print('d',d,'flat: hot err %.1e emitted err %.1e  jh %.5f je %.5f'%(abs(nh-g).max(),abs(ne-em).max(),jh,je))
    t=time.time();n,ji,rd,l,left=s.ion(0*X-0.,0.);print('   ions, flat, reflecting outside only: n min %.4f max %.4f hit flux %.4g (thermal .399 vt=%.4g) time %.2fs flights %d left %d'%(n.min(),n.max(),ji,.3989*np.sqrt(.01/1836),time.time()-t,len(s.ic),left))
