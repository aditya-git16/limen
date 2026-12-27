"""branch2.py d rn C1,C2,... [Tem= J= R= L= gap=3 cap=55]: dip state from a generic start, solved at the listed losses one after the other (gum2 + Tail; no run is read). C = f = nul nui L^2/(cs^2 V0), V0 from the solver's own no-loss state.
gap: a dip closer than this to the outer edge counts as none (the particle code uses 3)."""
import sys,time
from gum2 import *
kw={k:float(v) for k,v in(a.split('=') for a in sys.argv[4:])};cap=kw.pop('cap',55.);gap=kw.pop('gap',3.);d,rn=int(sys.argv[1]),float(sys.argv[2]);t0=time.time()
class B(Tail):
    def dip(s,phi):
        up=np.flatnonzero(phi[1:]>=phi[0])
        if not len(up) or up[0]==0: return 0.
        j=up[0]+1;x=s.X[j]-(phi[j]-phi[0])/max(phi[j]-phi[j-1],1e-12)*(s.X[j]-s.X[j-1]);return x if x<s.S-gap else 0.
s=B(d,rn=rn,nv=8,npos=3,nl=3,**kw);u=(s.X-s.R)/s.L;z=solve(s,.2*np.exp(-(s.X-s.R)/.5)*(1-u),0.,tmax=8.);V0=z['V'];print('d%d K %g gap %g %s V0 %.4f %s %.0fs'%(d,rn*rn,gap,kw,V0,z['ok'],z['sec']),flush=True)
phi=-.62*np.clip(1-u,0,1)**1.5+.35*np.exp(-(s.X-s.R)/.25);phi-=phi[-1]*u
for C in map(float,sys.argv[3].split(',')):
    if time.time()-t0>cap-6: print('time cap');break
    o=solve(s,phi,C*V0*s.cs**2/(s.nui*s.L**2),tmax=min(14.,cap-(time.time()-t0)));print('  C %6.2f V %+.4f D/L %.3f b %.3f %s e %.0e cur %+.4f it %d back %d %.0fs'%(C,o['V'],o['D'],o['b'],'ok' if o['ok'] else 'NC',o['err'],o['cur'],o['it'],o['back'],o['sec']),flush=True)
    if o['D']: phi=o['phi']
