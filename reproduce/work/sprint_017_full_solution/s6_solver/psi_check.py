import os;os.environ.update(GEO='1',SIDE='1.5',NU='4',VSET='-40',YIELD='2')
import sys
from core_g import *
B=Box(10.);p0=B.psi.copy();x=B.x*1e3;z=np.load('../s5_disc/d40.npz');P=z['phi'][20:].mean(0)@z['area']/z['area'].sum();P=np.interp(x,np.arange(401)*.125,P);P-=P[B.m];C_=[]
for f in sys.argv[1:]: os.environ['PSI']=f;C_.append(Box(10.).psi)
for i in range(B.m,B.NX+1,24): print('%.1f mm: base %.2f own'%(x[i],p0[i]),' '.join('%.2f'%c[i] for c in C_),'particles %.2f'%P[i])
