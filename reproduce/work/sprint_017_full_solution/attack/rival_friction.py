"""Attack 1: does the closed friction law (no inertia, no kinetics) fit the fresh walls J and K as well as the solver? Same marks as N1: V within 0.04 Te, D/L within 0.06.
Friction law: dphi/dr = (nui nul/cs^2) * [enclosed held volume - returned volume]/r^d, density even, return even by volume beyond the edge D; phi(D)=phi(wall). V0 thin wall layer: phi jumps by -V0 at the wall."""
import re,numpy as np
from scipy.optimize import brentq
W={'J':(1,7.,24.,.1550),'K':(2,7.,40.,.2416)};L=30.
def law(C,d,R,V0):
    S=R+L;r=np.linspace(R,S,6001);v=(r**(d+1)-R**(d+1))/(d+1);A=C*V0/L**2
    def phi(D):
        vD=np.interp(D,r,v);h=np.where(r<=D,v,vD*(v[-1]-v)/(v[-1]-vD))/r**d*A;return -V0+np.r_[0,np.cumsum((h[1:]+h[:-1])/2*np.diff(r))]
    f=lambda D:np.interp(D,r,phi(D));g=np.linspace(R+.5,S-1e-3,300);y=np.array([f(x) for x in g])
    if y.max()<0: return V0,1.
    i=np.argmax(y>0);D=brentq(f,g[i-1],g[i]) if i else g[0];p=phi(D);o=r>=R+15;return -(p[o]*r[o]**d).sum()/(r[o]**d).sum(),(D-R)/L
for l in open('../s1_radial/judge_walls.txt'):
    k=l[0]
    if k not in W or l[1]!=':': continue
    d,R,C0,V0=W[k];q=re.findall(r'([\d.]+):([\d.]+)/([+-][\d.]+)/([\d.]+)\(([+-][\d.]+)/([\d.]+)\)',l);n=a=b=0;E=[];G=[]
    for i,(C,s,V,D,Vs,Ds) in enumerate(q):
        if i==0 or float(s)<=.5: continue
        C=C0*.93**i;V,D,Vs,Ds=map(float,(V,D,Vs,Ds));v,dd=law(C,d,R,V0);n+=1;a+=abs(V-Vs)<=.04 and abs(D-Ds)<=.06;b+=abs(V-v)<=.04 and abs(D-dd)<=.06;E.append((V-v,D-dd));G.append((V-Vs,D-Ds))
        if i%4==1: print(k,'C %.1f run %+.3f/%.2f solver %+.3f/%.2f friction law %+.3f/%.2f'%(C,V,D,Vs,Ds,v,dd))
    r=lambda z:np.sqrt((np.array(z)**2).mean(0));print(k,'stages',n,'| solver inside',a,'rms %.3f %.3f'%tuple(r(G)),'| friction law inside',b,'rms %.3f %.3f'%tuple(r(E)))
