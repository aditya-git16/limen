"""strip_depth.py: after-the-fact. Depth of the axial well in front of the strip's centre, read in our SAVED frames as Codex 018 reads it:
rim = the lower of wall and highest potential beyond the minimum; depth = rim - minimum, column at y = 0, averaged over the frames of the window.
Codex smooths over 20 ns; our frames are momentary, one every 0.1 us. No run."""
import numpy as np,os
h=os.path.dirname(os.path.abspath(__file__));S=h+'/../../../sprint_016_complete_solution/track12_strip_delay/'
for n,f,a,b in(('exit open r40',S+'r40.npz',4,5),('exit open c40',h+'/../../s2_strip/c40.npz',1,2),('exit closed f40',h+'/../../s2_strip/f40.npz',5,6)):
    z=np.load(f);t=z['H'][:,0]*1e6;P=np.asarray(z['phi'],float);u=(t>a+1e-6)&(t<b+1e-6);D=[]
    if len(P)!=len(t): print(n,'frames and times differ',P.shape,t.shape);continue
    for q in P[u][:,:,0]:
        m=int(q[:len(q)//2].argmin());D.append(max(0.,min(q[0],q[m:].max())-q[m]))
    c=P[u][:,:,0].mean(0);m=int(c[:len(c)//2].argmin());print(f'{n}: {a} to {b} us, {u.sum()} frames, depth {np.mean(D):.2f} V (sd {np.std(D):.2f}); depth of the mean profile {min(c[0],c[m:].max())-c[m]:.2f} V')
print('Codex 018: open 0.94 V, closed 2.61 V (last microsecond, 20 ns mean)')
