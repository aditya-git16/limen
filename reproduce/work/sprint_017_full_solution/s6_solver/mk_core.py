"""core_g.py and solve_g.py from sprint 016 track 12 core.py and solve3.py by exact-once replacements. New: GEO=1 (disc: y is a radius), SIDE (mm, half width of the neighbour plate), VSET (V, neighbour held at VSET below/above the strip, pair floats together: one current balance). Without them: the old equations."""
T='/path/to/limen/work/sprint_016_complete_solution/track12_strip_delay/'
def build(src,dst,L):
    s=open(T+src).read()
    for a,b in L: assert s.count(a)==1,(s.count(a),a);s=s.replace(a,b)
    open(dst,'w').write(s)
build('core.py','core_g.py',[
 ("I_=C.CDLL(str(H_/'ions.dylib')); ",""),("I_.life.restype=C.c_int64; WI=C.CDLL(str(H_/'wions.dylib')); WI.lifew.restype=C.c_int64;","WI=C.CDLL(str(H_/'gions.dylib')); WI.lifeg.restype=C.c_int64; GEO=int(os.environ.get('GEO','0')); SIDE=float(os.environ.get('SIDE','10'))*1e-3; VSET=os.environ.get('VSET',''); VSET=float(VSET) if VSET else None;"),
 ("def __init__(s,W,th=(1.,1.),side=10e-3,","def __init__(s,W,th=(1.,1.),side=SIDE,"),
 ("s.wy=wy=np.r_[dy[0]/2,(dy[1:]+dy[:-1])/2,dy[-1]/2]/hy","s.wy=wy=np.r_[dy[0]/2,(dy[1:]+dy[:-1])/2,dy[-1]/2]/hy if not GEO else (np.r_[0,dy*(s.y[:-1]+2*s.y[1:])]+np.r_[dy*(2*s.y[:-1]+s.y[1:]),0])/6/hy/w      # disc: volume of the hat function, int r dr / (a hy)"),
 ("wt=np.repeat(dy/40,40); sh=","wt=np.repeat(dy/40,40)*(fm/w if GEO else 1.); sh="),
 ("s.BC=sh.reshape(s.NY,40).mean(1)","s.BC=(sh*wt).reshape(s.NY,40).sum(1)/wt.reshape(s.NY,40).sum(1)"),
 ("s.tot=s.NX*s.Ly/hy","s.tot=s.NX*wy.sum()"),
 ("s.ly=ly=1/(hy*dy)","s.ly=ly=1/(hy*dy)*((s.y[1:]+s.y[:-1])/2/w if GEO else 1.)"),
 ("net=(el-GA)/arr; rv=.3*TE*np.log(max(GB,1.)/max(hB,1e-3))","net=(el-GA)/arr; rv=.3*TE*np.log(max(GB,1.)/max(hB,1e-3))\n        if VSET is not None: el=el+hB; net=(el-GA-GB)/arr; rv=VSET-VB"),
 ("return h.reshape(s.I0+1,s.M),o.reshape(s.I0+1,s.M)","\n        if GEO: h[k]*=4/(3*np.sqrt(np.pi))*np.sqrt(dep[k]/TE); o[k]*=4/(3*np.sqrt(np.pi))*np.sqrt(dep[k]/TEM)      # disc: all three velocities are bound: flat f in a sphere, not a circle\n        return h.reshape(s.I0+1,s.M),o.reshape(s.I0+1,s.M)"),
 ("ln=np.interp(s.x,zz['x'],g1(TE*np.log(np.maximum(nn,1e-3)),1.5e-3/(zz['x'][1]-zz['x'][0]),mode='nearest'))","u_=((.05-zz['x'])/.04)**2; k_=(zz['x']>9e-3)&(zz['x']<.0499); pf=np.polynomial.Polynomial.fit(u_[k_],TE*np.log(np.maximum(nn[k_],1e-3)),4,domain=[0,1.1]); ln=pf(((.05-np.maximum(s.x,9e-3))/.04)**2); lo=np.interp(s.x,zz['x'],zz['phi'][:,0]); lo[:s.m]=lo[s.m]; ln=lo+float(os.environ.get('PSIA','.3'))*(ln-ln[s.m]-(lo-lo[s.m]))"),   # smooth, even about the far mirror: raw ion noise times Te would trap ions
 ("ns=WI.lifew(U64(seed)","ns=WI.lifeg(GEO,U64(seed)"),
])
build('solve3.py','solve_g.py',[("from core import *","from core_g import *"),("TEM=TEM,YIELD","GEO=GEO,SIDE=SIDE*1e3,VSET=np.nan if VSET is None else VSET,VBv=i['VB'],TEM=TEM,YIELD")])
