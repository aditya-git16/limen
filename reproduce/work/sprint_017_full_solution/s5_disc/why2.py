"""why2.py: after the verdict, a diagnosis, not a test. The sliding law of slide.py with the sideways slope MEASURED in each run (lowest potential in front of the plate, 1 to 40 cells, against y), for strip r40/c40 and disc d40.
Births: evenly per area where a dip exists (deeper than cut)."""
import numpy as np,sys
from slide import rate,q_m,nui as NU,h as H0
import slide
T='../../sprint_016_complete_solution/track12_strip_delay/r40.npz'
def prof(f,t0=2.):
    z=np.load(f);k=list(z['names']);H=z['H'];t=H[:,0]*1e6;w=t>t0;P=z['phi'];
    p=P[w].mean(0) if len(P)==len(t) else P[-max(1,len(P)//2):].mean(0)
    h=float(z['h']);js=round(.005/h);m=np.array([p[1:40,j].min() for j in range(p.shape[1])]);i=np.array([p[1:40,j].argmin()+1 for j in range(p.shape[1])])
    e=H[w,k.index('edge')].sum()/(H[w,k.index('held')].mean()*float(z['nui'])*w.sum()*np.median(np.diff(H[:,0])));wall=H[w,k.index('wall' if 'wall' in k else k[1])].mean()
    return dict(m=m,i=i,h=h,js=js,loss=e,wall=wall,nui=float(z['nui']),y=np.arange(len(m))*h,z=z)
def go(p,d,cut,n=20000,T=6.,Ti=.1,seed=1):
    """as slide.rate, but psi(y) measured and births only where psi < -cut"""
    a=.005;nu=p['nui'];y=p['y'];psi=np.minimum(p['m'],0);dE=-np.gradient(psi,p['h']);g=np.random.default_rng(seed);dt=.002/nu;vt=np.sqrt(q_m*Ti);y0i=y[np.flatnonzero(psi<-cut)[0]] if cut else 0.
    def new(k): u=g.random(k);r=(y0i**2+u*(a*a-y0i**2))**.5 if d else y0i+u*(a-y0i);return r,vt*g.standard_normal(k),vt*g.standard_normal(k)*(d==1)
    Y0,v,w=new(n);c=0;N=round(T/nu/dt)
    for i in range(N):
        v+=q_m*np.interp(Y0,y,dE)*dt;Y=Y0+v*dt;Z=w*dt;r=np.hypot(Y,Z) if d else abs(Y)
        if d: v,w=(v*Y+w*Z)/np.maximum(r,1e-12),(w*Y-v*Z)/np.maximum(r,1e-12)
        else: v=np.where(Y<0,-v,v)
        Y0=r;o=Y0>=a
        if i>N//3: c+=o.sum()
        Y0[o],v[o],w[o]=new(o.sum());q=g.random(n)<nu*dt;s=q.sum();v[q]=vt*g.standard_normal(s);w[q]=vt*g.standard_normal(s)*(d==1)
    return c/n/((N-N//3-1)*dt*nu),y0i
S,D=prof(T),prof('d40.npz')
for n,p,d,E in(('strip r40',S,0,slide.Es),('disc d40',D,1,slide.Ed)):
    js=p['js'];y=p['y'];print('\n%s: V %.2f, measured loss %.3f, nui %.3g'%(n,p['wall'],p['loss'],p['nui']));print('  y mm   ',' '.join('%7.1f'%(q*1e3) for q in y[:js+1:4]));print('  phi_min',' '.join('%7.3f'%q for q in p['m'][:js+1:4]));print('  x_min  ',' '.join('%7.3f'%(q*p['h']*1e3) for q in p['i'][:js+1:4]))
    dE=(E-E[0])[:js+1:4]*40;xe=-(p['m'][:js+1:4]-p['m'][0])[1:]/dE[1:]/.005;print('  x_eff/a        ',' '.join('%7.3f'%q for q in xe))
    for cut in(0,.05,.1,.2): r=go(p,d,cut);print('  sliding law with this slope, births where dip > %.2f V (from %.2f mm): loss %.3f'%(cut,r[1]*1e3,r[0]))
