"""hump.py RUN...: V, lowest and highest mean potential in the box (V), and the wall against the plasma in front of it"""
import sys,numpy as np
from look import st
for n in sys.argv[1:]:
    r=st('r/'+n);q=r['prof'];x=q[0];p=4*q[1];V=4*r['V'];m=(x>1.05*1.504)&(x<.9*x.max()) if x.max()>5 else (x>1.05)&(x<.9*x.max());i=np.argmax(np.where(m,p,-9));print(f"{n}: t {r['t']:.0f} V {V:+.3f} drift {4*r['drift']:+.3f} rms {4*r['rms']:.3f} | lowest near probe {4*r['pv']:+.3f} | highest in the box {p[i]:+.3f} at r {x[i]:.2f} | profile "+' '.join(f'{x[j]:.1f}:{p[j]:+.2f}' for j in np.linspace(0,len(x)-1,12).astype(int))+f" | guards {r['dl']:.2f} {r['wp']:.2f} {r['cfl']:.2f}")
