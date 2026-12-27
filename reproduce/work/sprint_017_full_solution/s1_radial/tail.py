"""tail.py: Box with the fast tail of the ion restarts resolved. Same equations as rks.py (locked, unchanged).
Why: rks.py draws nv/2 equal shares of the Maxwellian per direction. The fastest share stands for all faster ions, so an ion can never climb out of a trough deeper than a few Ti.
In the plane the potential drops from the plasma (+0.12) to the source plane (0) in the last cell: all ions ended there, a false absorbing state. Here the fastest share is split into decades down to 1e-10."""
from rks import *
class Tail(Box):
    def __init__(s,*a,dec=9,**k):
        super().__init__(*a,**k);h=s.nv//2;e=np.r_[np.arange(h)/h,1-10.**-np.arange(1,dec+1)/h,1.];w=np.diff(e);n=len(w);d=s.d;m=d+1;X=s.X;N=s.N;nl=s.nl if d else 1;npos=s.npos;g=.6180339887
        c,a_,q,l,sg=[z.ravel() for z in np.meshgrid(np.arange(N),np.arange(npos),np.arange(n),np.arange(nl),[1,-1],indexing='ij')]
        f=(a_+.5)/npos;x=(X[c]**m+f*(X[c+1]**m-X[c]**m))**(1/m);vt=np.sqrt(s.Ti/s.mi);sh=(a_*g+l*g*g+.3)%1;up=(1-e[q])-sh*w[q];up=np.where(q==n-1,w[q]*.4,up);u=vt*np.sqrt(2)*erfcinv(np.clip(up,1e-14,1-1e-6))
        # erfcinv(p): p = share of ions faster than u. e counts from slow to fast, so p = 1 - position
        fl=(l+((a_*g+q*g*g+.5)%1))/nl;z=0*fl if d==0 else -np.log(1-np.clip(fl,0,1-1e-6)) if d==2 else np.array(erfcinv(1-np.clip(fl,0,1-1e-6))**2)
        s.i0=[np.ascontiguousarray(y,float) for y in(x,sg*u,2*z*vt**2*x**2)];s.ic=np.ascontiguousarray(c,np.int64);s.iw=np.ascontiguousarray(w[q]/(npos*2*nl))
if __name__=='__main__':
    from gum import *
    for d in(0,1,2):
        s=Tail(d,rn=4.,nv=12,npos=3,nl=3);v2=(s.iw*(s.i0[1]**2)).sum()/s.iw.sum()*s.mi/s.Ti;ni=s.ion(np.zeros(s.N+1),0.)[0];b=Box(d,rn=4.,nv=12,npos=3,nl=3);w2=(b.iw*(b.i0[1]**2)).sum()/b.iw.sum()*b.mi/b.Ti
        print('d',d,'weight per cell %.6f  <v^2>/Ti %.4f (old %.4f, exact 1)  flat potential: ni %.4f..%.4f'%(s.iw.sum()/s.N,v2,w2,ni.min(),ni.max()))
    # trough test: Boltzmann density in a fixed potential, reflecting everywhere but the wall kept out of reach
    s=Tail(0,rn=4.,nv=12,npos=3);x=(s.X-s.R)/s.L;phi=.12*np.sin(np.pi*x)**2*1.+.3*np.exp(-(s.X-s.R)/.3);phi-=phi[-1];ni=s.ion(phi,0.)[0];b=np.exp(-.5*(phi[1:]+phi[:-1])/s.Ti);k=(s.xc>7)&(s.xc<33);r=np.log(ni[k]/b[k]);print('trough 12 Ti deep: spread of ln(ni/Boltzmann) %.3f; old code %.3g'%(np.ptp(r),np.ptp(np.log(np.maximum(Box(0,rn=4.,nv=12,npos=3).ion(phi,0.)[0][k],1e-30)/b[k]))))
