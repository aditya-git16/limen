"""outer_mean.py: after-the-fact diagnostic to Codex 018, P2 and P3. Arithmetic on SAVED profiles only; no run, no solve.
Question: how much does V (wall minus mean outer potential) move if the 'outer half' starts at the equal-volume radius (PACKET.md, radial.c) instead of R + L/2 (gum.py, judge_walls.py)?
Both means are weighted by volume. The locked verdict of Codex 018 is not touched."""
import numpy as np,os
h=os.path.dirname(os.path.abspath(__file__));S=os.path.join(h,'..');R,L=7.,30.
rmid=lambda d:((R**(d+1)+(R+L)**(d+1))/2)**(1/(d+1))
def V(r,q,d,r0):    # exact volume integral of the piecewise linear profile from r0 to the edge
    x=np.unique(np.r_[r0,r[r>r0],np.linspace(r0,r[-1],4001)]);p=np.interp(x,r,q);m=.5*(x[1:]+x[:-1]);w=m**d*np.diff(x);return q[0]-(.5*(p[1:]+p[:-1])*w).sum()/w.sum()
codex={'P2':((-.07903712696,.5186574),(-.09044440453,.5937088)),'P3':((-.1557475138,.7485703),(-.15380095025,.7500649))}
key={'P2':(-.0492,.661),'P3':(-.0552,.748)}
for P,k,d,i,tag in(('P2','J',1,14,'br_d1_K12.25_R7_Tem0.15'),('P3','K',2,12,'br_d2_K12.25_R7_Tem0.25')):
    f=f'{S}/pic/r/W{k}{i}.prof.csv';p=np.genfromtxt(f,delimiter=',',names=True);T=np.unique(p['t'])
    b=R+L/2;c=rmid(d);A=[];B=[];D=[]
    for t in T[T>T[-1]/2]:
        j=p['t']==t;r=p['r'][j]*R;q=p['phi'][j];z=(r>R+1.5)&(q>q[0]);D.append((r[z][0]-R)/L if z.any() else 1.);A.append(V(r,q,d,b));B.append(V(r,q,d,c))
    A,B,D=map(np.array,(A,B,D));s=(B-A).mean();print(f'{P} wall {k} stage {i}: equal-volume radius {c:.3f}, R+L/2 = {b:g}; {len(A)} saved profiles, t {T[T>T[-1]/2][0]:.0f} to {T[-1]:.0f}, dip in {np.mean(D<.9):.2f}, r mesh {r[0]:.3f}..{r[-1]:.3f}')
    print(f'  our particle run: V(R+L/2) {A.mean():+.4f}   V(equal volume) {B.mean():+.4f}   shift {s:+.4f} (sd over profiles {(B-A).std():.4f})   D/L {D[D<.9].mean():.3f}')
    z=np.load(f'{S}/{tag}.npz');X,q=z['X'],z['phi'];a,e=V(X,q,d,b),V(X,q,d,c);print(f'  steady solver, only saved profile (C_end {float(z["C"]):.2f}, not this setting): {a:+.4f} -> {e:+.4f}, shift {e-a:+.4f}')
    for n,(v,w) in enumerate(codex[P]): g=v-key[P][0];print(f'  Codex seed {n+1}: V {v:+.4f}, key {key[P][0]:+.4f}, gap {g:+.4f}; explained by the shift {s:+.4f} = {100*s/g:.0f}%, left {g-s:+.4f} (mark 0.04); against our run read the same way {v-B.mean():+.4f}; D/L {w:.3f}, key {key[P][1]}')
print('Trend of the shift along the saved stages of our runs with a dip in every saved profile (second half of each stage):')
for k,d,C0,n in(('J',1,24.,15),('K',2,40.,19)):
    o=[]
    for i in range(1,n):
        p=np.genfromtxt(f'{S}/pic/r/W{k}{i}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);a=[];ok=1
        for t in T[T>T[-1]/2]: j=p['t']==t;r=p['r'][j]*R;q=p['phi'][j];z=(r>R+1.5)&(q>q[0]);ok&=z.any() and (r[z][0]-R)/L<.9;a.append(V(r,q,d,rmid(d))-V(r,q,d,R+L/2))
        if ok: o.append('C %.1f: %+.3f'%(C0*.93**i,np.mean(a)))
    print(' ',k,'; '.join(o))
