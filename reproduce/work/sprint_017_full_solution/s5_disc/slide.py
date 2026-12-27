"""slide.py: sideways loss of held ions over a strip (d=0) and a disc (d=1), same law. Ions are born evenly per area with temperature Ti, restart at rate nui where they are, and slide in psi(y) = -x_eff (E0(y) - E0(0)), E0 = field of the neighbour at the plate without plasma, from the codes' own field solver for the box used (ring or side plate 1.5 mm, mirror at 6.5 mm, 1 mm joint).
x_eff is set ONCE, so that the strip gives r40's measured loss past the edge; the disc then follows with no further number. Losses in units of nui."""
import sys
from disc import *
sys.path.insert(0,'../s2_strip/pic4r');import importlib.util as iu
sp=iu.spec_from_file_location('pic2d',str(Path(__file__).resolve().parent.parent/'s2_strip/pic4r/pic2d.py'));p2=iu.module_from_spec(sp);sp.loader.exec_module(p2)
h=1.25e-4;a=.005;L=.0065;q_m=QE/AMU;cs=np.sqrt(QE*20/AMU);nui=12*cs/.1
D=Disc(.05,L,h,8e-12,2,a=a,cap=.05);ud=D.a['ub'].reshape(D.shape);S=p2.Run2D(.05,L,h,8e-12,2,cap=.05);S.geometry(a,True,joint=.5e-3);us=S.a['ub'].reshape(S.shape)
y=np.arange(D.shape[1])*h;fit=lambda u:-(-3*u[0]+4*u[1]-u[2])/(2*h)      # field at the plate per volt of the neighbour below 0: phi = -dV*u
def E0(u): e=(-3*u[0]+4*u[1]-u[2])/(2*h);return e
Es,Ed=E0(us),E0(ud);k=[0,8,16,24,32,38];print('field per dV at y (mm):',(y[k]*1e3).round(2),'\n strip',Es[k].round(1),'\n disc ',Ed[k].round(1),'| endless plane: strip centre %.1f, disc centre %.1f'%(2/np.pi/a,1/a))
def rate(E,d,dV,xe,n=20000,seed=1,Ti=.1,T=6.):
    """steady state by long run of n ions: an ion past the edge is counted and replaced by a fresh birth. Returns losses per ion and nui."""
    g=np.random.default_rng(seed);dt=.004/nui*2;vt=np.sqrt(q_m*Ti);m=d+1;new=lambda k:(a*(g.random(k)**(1/m)),vt*g.standard_normal(k),vt*g.standard_normal(k)*(d==1));y0,v,w=new(n);dE=np.gradient(E,h);c=0;N=round(T/nui/dt)
    for i in range(N):
        v+=q_m*dV*xe*np.interp(y0,y,dE)*dt;Y=y0+v*dt;Z=w*dt;r=np.hypot(Y,Z) if d else abs(Y)
        if d: v,w=(v*Y+w*Z)/np.maximum(r,1e-12),(w*Y-v*Z)/np.maximum(r,1e-12)
        else: v=np.where(Y<0,-v,v)
        y0=r;o=y0>=a
        if i>N//3: c+=o.sum()
        y0[o],v[o],w[o]=new(o.sum());z=g.random(n)<nui*dt;k_=z.sum();v[z]=vt*g.standard_normal(k_);w[z]=vt*g.standard_normal(k_)*(d==1)
    return c/n/((N-N//3-1)*dt*nui)
if __name__=='__main__':
    print('no field, thermal drift alone: strip %.3f disc %.3f'%(rate(Es,0,0,0),rate(Ed,1,0,0)))
    target=.232;lo,hi=1e-6,1e-3
    for _ in range(14): x=(lo*hi)**.5;r=rate(Es,0,40.,x);lo,hi=(x,hi) if r<target else (lo,x)
    print('strip: loss %.3f (r40, 2 to 5 us: 0.22, 0.22, 0.24; c40 0.19 to 0.29) needs x_eff %.4f mm = %.4f a'%(target,x*1e3,x/a))
    for t in(.20,.265):
        lo,hi=1e-6,1e-3
        for _ in range(12): z=(lo*hi)**.5;r=rate(Es,0,40.,z);lo,hi=(z,hi) if r<t else (lo,z)
        print('   strip loss %.3f -> x_eff %.4f a -> disc %.3f'%(t,z/a,rate(Ed,1,40.,z)))
    print('disc at the same x_eff: loss %.3f (seed 2: %.3f), ratio to the strip %.2f'%(rate(Ed,1,40.,x),rate(Ed,1,40.,x,seed=2),rate(Ed,1,40.,x)/target))
