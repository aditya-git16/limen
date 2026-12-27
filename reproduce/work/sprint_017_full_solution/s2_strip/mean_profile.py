"""Time-mean potential in front of the strip's centre, read after the verdicts (no mark hangs on it). Wall = 0, volts."""
import numpy as np
S='../../sprint_016_complete_solution/track12_strip_delay/'
print('run | neighbour below strip | window us | plasma (outer half) - wall | minimum of the mean profile, at mm | mean profile back at wall level at mm | momentary: share of frames with a minimum below -0.5 V that closes inside 25 mm')
for n,dv,a,b in((S+'r00.npz',0,3,5),(S+'r00b.npz',0,8,10),('a05.npz',.5,5,7),('a3.npz',3,5,7),('a6.npz',6,5,7),('a10.npz',10,5,7),(S+'r40.npz',40,3,5),('f40.npz','40, exit closed',4,6)):
    z=np.load(n);t=z['H'][:,0]*1e6;P=np.asarray(z['phi'],float)
    if len(P)!=len(t): print(n,'frames',len(P),'times',len(t)); continue
    u=(t>a+1e-6)&(t<b+1e-6);c=P[u][:,:,0];c=c-c[:,:1];x=np.arange(c.shape[1])*float(z['h'])*1e3
    m=c.mean(0);h=len(x)//2;j=int(m[:h].argmin());r=np.where(m[j:]>=0)[0];cl=[]
    for q in c:
        i=int(q[:200].argmin());cl.append(q[i]<-.5 and (q[i:200]>=0).any())
    print(f"{n.split('/')[-1]} | {dv} | {a}-{b} ({u.sum()} frames) | {m[h:].mean():+.2f} | {m[j]:.2f} at {x[j]:.2f} | {'%.1f'%x[j+r[0]] if len(r) else 'never'} | {np.mean(cl):.2f}")
