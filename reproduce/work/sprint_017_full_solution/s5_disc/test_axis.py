"""where does the field error sit, and does it follow h^2 log h (known for ring grids with linear weights at the axis)?"""
from disc import *
from scipy.special import jv,jn_zeros
al=jn_zeros(1,1)[0];k2=al**2+np.pi**2/4;T=[]
for n in(40,80,160,320):
    s=Disc(1.,1.,1./n,1e-12,2,cap=.02);S=s.S;x=np.arange(n+1)/n;R,X=x[None,:],x[:,None];f=jv(0,al*R)*np.sin(np.pi*X/2);q=(k2*f/n**2)*s.a["area"];q[[0,-1]]*=.5;s.a["rho"][:]=q.ravel();lib.solve(S);d=abs(s.a["phi"].reshape(s.shape)-f);T.append((n,d[:,0].max(),d[:,n//8:].max()))
for a,b in zip(T,T[1:]): print('cells %d -> %d: axis error %.2e order %.2f, error/(h^2 ln n) %.3f -> %.3f | beyond r = 1/8: %.2e order %.2f'%(a[0],b[0],b[1],np.log2(a[1]/b[1]),a[1]*a[0]**2/np.log(a[0]),b[1]*b[0]**2/np.log(b[0]),b[2],np.log2(a[2]/b[2])))
