import numpy as np,ctypes as C,time
from gi import *
T='/path/to/limen/work/sprint_016_complete_solution/track12_strip_delay/';h=1.25e-4;nu=5.2714e6
z=np.load(T+'r40.npz');P=z['phi'][20:].mean(0)
# 1. strip: identical to the old code
W=C.CDLL(T+'wions.dylib');W.lifew.restype=C.c_int64;ph=np.ascontiguousarray(P,float);A,B=np.zeros_like(ph),np.zeros_like(ph);t=np.zeros(52);s=np.zeros(3);W.lifew(C.c_uint64(5),I(2000),4,8,D(13e-3),D(6e-3),D(6e-3),p_(ph),400,52,D(h),D(h),D(h),52,D(2.5e-9),D(QE/AMU),D(np.sqrt(QE*.1/AMU)),D(nu),D(.0125),D(.005),D(.01),D(280e-6),D(1.),p_(A),p_(B),p_(t),p_(s),D(0.),None,I(0),None,None)
a,b,t2,s2=ions(P,h,.005,nu,0,2000,5);print('1. strip against the old mover: largest relative difference %.1e'%(np.abs(a+b-A-B).max()/(A+B).max()),'OK' if np.abs(a+b-A-B).max()<1e-9*(A+B).max() else 'BAD')
# 2. disc: isothermal ions between a barrier and the far mirror settle to exp(-phi/Ti)
y=np.arange(53)*h;x=np.arange(401)*h;for_=lambda f:np.where(x[:,None]<1e-3,8.,0)+f[None,:]
for nm,f in(('flat',0*y),('bowl 0.15 V',.15*(y/y[-1])**2),('hill 0.15 V',-.15*(y/y[-1])**2)):
    a,b,t,s=ions(for_(f),h,.005,nu,1,3000,3,tmax=150e-6,FN=1,FD=1);d=(a+b)[120:].sum(0)/hat(y,1);r=np.exp(-f/.1);d/=(d*hat(y,1)).sum();r/=(r*hat(y,1)).sum();e=d/r-1;v=hat(y,1);print('2. disc, %s: density / exp(-phi/Ti) - 1: rms by volume %.4f, inner fifth %.4f'%(nm,np.sqrt((e**2*v).sum()/v.sum()),(e*v)[:11].sum()/v[:11].sum()),'OK' if np.sqrt((e**2*v).sum()/v.sum())<.03 else 'BAD')
