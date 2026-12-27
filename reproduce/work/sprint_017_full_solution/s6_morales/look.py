"""look.py NAMES: state of runs. Second half: V, drift, phi_v (mean profile, r<S/2), currents."""
import numpy as np,sys,warnings;warnings.simplefilter('ignore')
def st(n):
    s=np.genfromtxt(n+'.csv',delimiter=',',names=True,invalid_raise=False);k=len(s)
    h=s[k//2:];a,b=s[k//2:3*k//4]['Vw'].mean(),s[3*k//4:]['Vw'].mean()
    B=[x['Vw'].mean() for x in np.array_split(h,8)];se=np.std(B,ddof=1)/8**.5
    r=dict(t=s['t'][-1],V=h['Vw'].mean(),se=se,drift=b-a,rms=h['Vw'].std(),G=h['G'].mean(),Jh=h['Jhot'].mean(),Ji=h['Jion'].mean(),nS=h['nS'].mean(),ret=h['ret'].mean(),N=h['Ncl'].mean(),birth=h['birth'].mean(),wp=s['wpdt'].max(),dl=s['drl'].max(),cfl=s['cfl'].max(),bal=s['bal'].max())
    try:
        p=np.genfromtxt(n+'.prof.csv',delimiter=',',names=True,invalid_raise=False);tt=[t for t in np.unique(p['t']) if t>s['t'][-1]/2]
        q=np.mean([np.array([p[p['t']==t][c] for c in('r','phi','nem','nhot','nion','ncloud')]) for t in tt],0);m=q[0]<q[0].max()/2
        i=np.argmin(np.where(m,q[1],9));r.update(pv=q[1][i],rv=q[0][i],prof=q)
    except Exception as e: r.update(pv=np.nan,rv=np.nan,prof=None)
    return r
if __name__=='__main__':
    for n in sys.argv[1:]:
        try:r=st(n)
        except Exception as e: print(n,e);continue
        net=(r['G']+r['Ji']-r['Jh'])/r['Jh'];print(f"{n:9s} t {r['t']:.0f} V {4*r['V']:+.3f}+-{4*r['se']:.3f} V drift {4*r['drift']:+.3f} rms {4*r['rms']:.2f} phi_v {4*r['pv']:+.3f} at {r['rv']:.2f}R | G {r['G']:.4f} Jhot {r['Jh']:.4f} Jion {r['Ji']:.5f} net {net:+.4f} | held {r['N']:.3f} nS {r['nS']:.3f} | V(Jion) {4*np.log(r['Ji']*np.sqrt(2*np.pi)):+.2f} | guards {r['dl']:.2f} {r['wp']:.2f} {r['cfl']:.2f} {r['bal']:.1e}")
