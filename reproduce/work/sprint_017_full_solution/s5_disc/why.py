"""why.py: after the verdict. The sideways slope of the dip, read from the saved mean fields of d40 (2 to 5 us)."""
import numpy as np
z=np.load('d40.npz');k=list(z['names']);H=z['H'];t=H[:,0]*1e6;h=float(z['h']);a=float(z['a']);js=round(a/h);w=t>2;p=z['phi'][w].mean(0);x=np.arange(p.shape[0])*h*1e3;y=np.arange(p.shape[1])*h*1e3
print('held mean %.0f'%H[w,k.index('held')].mean(),'nui %.3g'%float(z['nui']))
print('  y mm  phi_min  at x mm | phi at x=1,2,3,5 mm | ni at min, ncold at min')
for j in range(0,js+13,4):
    c=p[1:100,j];i=c.argmin()+1;print('%6.2f %8.3f %7.3f |'%(y[j],p[i,j],x[i]),' '.join('%7.2f'%p[round(q/h/1e3),j] for q in(1,2,3,5)),'| %.3f %.3f'%(z['ni'][i,j],z['ncold'][i,j]))
f=z['flows'][w].sum(0)
print('flows shape',z['flows'].shape,'names',k[4:11]);print('held by radius',np.round(z['flows'][w].mean(0)[0][::4],1))
