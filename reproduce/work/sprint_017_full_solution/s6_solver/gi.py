"""gi.py: python side of gions.c. Uniform grid in y (h1 = h2)."""
import ctypes as C,numpy as np
from pathlib import Path
QE,AMU=1.602176634e-19,1.66053907e-27;L=C.CDLL(str(Path(__file__).resolve().parent/'gions.dylib'));L.lifeg.restype=C.c_int64;D,I=C.c_double,C.c_int64;p_=lambda a:a.ctypes.data_as(C.c_void_p)
def hat(y,geo):
    """volume of the hat function of each node (disc: int r dr)"""
    h=np.diff(y);v=np.zeros(len(y))
    if geo: v[1:]+=h*(y[:-1]+2*y[1:])/6;v[:-1]+=h*(2*y[:-1]+y[1:])/6
    else: v[1:]+=h/2;v[:-1]+=h/2
    return v
def ions(phi,h,w,nui,geo,n=20000,seed=1,FN=4,FD=8,Ti=.1,xrep=12.5e-3,xh=10e-3,dt=2.5e-9,tmax=280e-6,xf=1.):
    phi=np.ascontiguousarray(phi,float);NX,NY=phi.shape[0]-1,phi.shape[1]-1;a,b=np.zeros_like(phi),np.zeros_like(phi);t=np.zeros(NY);s=np.zeros(3)
    L.lifeg(geo,C.c_uint64(seed),I(n),FN,FD,D(xrep+.5e-3),D(6e-3),D(w+1e-3),p_(phi),NX,NY,D(h),D(h),D(h),NY,D(dt),D(QE/AMU),D(np.sqrt(QE*Ti/AMU)),D(nui),D(xrep),D(w),D(xh),D(tmax),D(xf),p_(a),p_(b),p_(t),p_(s),D(0.),None,I(0),None,None)
    return a,b,t,s
