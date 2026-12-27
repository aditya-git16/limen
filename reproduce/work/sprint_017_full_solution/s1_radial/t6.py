"""Is the residual smooth, and is the Newton step a descent direction? (one Jacobian)"""
import numpy as np,time
from t2 import *
d=2;s=Box(d,rn=4.);r,p,ni=prof('M2_C27');nul=27*V0[d]*s.cs**2/(s.nui*s.L**2);y=np.r_[s.start(r,p),np.log(nul)];f=s.res;q=f(y);n=len(y)-1
print('one residual %.3fs'%(lambda t:(f(y),time.time()-t)[1])(time.time()))
for c in(8,16,24,32,36):
    e=np.eye(n+1)[c];print('knot x=%.2f |dq/h| for h=1e-4..1e-2:'%(s.xk[c]-5),' '.join('%.2f'%(np.linalg.norm(f(y+h*e)-q)/h) for h in(1e-4,3e-4,1e-3,3e-3,1e-2)),'| angle to h=1e-4:',' '.join('%.2f'%((lambda a,b:a@b/np.linalg.norm(a)/np.linalg.norm(b))(f(y+h*e)-q,f(y+1e-4*e)-q)) for h in(3e-4,1e-3,3e-3,1e-2)))
for h in(2e-4,2e-3):
    J=np.array([(f(y+h*np.eye(n+1)[c])-q)/h for c in range(n)]).T;u,S,v=np.linalg.svd(J)
    print('h',h,'singular values',S[:3].round(1),S[-6:].round(3))
    for lm in(0,.3,3.):
        dy=-np.linalg.solve(J.T@J+lm**2*np.eye(n),J.T@q);print('  lm %.1f max step %.3f at x=%.2f |'%(lm,abs(dy).max(),s.xk[abs(dy).argmax()]-5),' '.join('%g:%.4f'%(t,np.sqrt((f(y+np.r_[t*dy,0])**2).mean())) for t in(0,.01,.03,.1,.3,1)))
