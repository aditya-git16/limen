"""Judge FORECAST_M once."""
import os,sys,numpy as np
if os.path.exists('judge_m.txt'): sys.exit('judged already')
out=[];M=[];ref=False
for n in('q2300','qn2300'):
    p=np.genfromtxt(f'r/{n}.prof.csv',delimiter=',',names=True,invalid_raise=False);s=np.genfromtxt(f'r/{n}.csv',delimiter=',',names=True,invalid_raise=False);T=np.unique(p['t']);d=np.array([p['nion'][p['t']==t].max() for t in T]);te=s['t'][-1];log=open(n+'.log').read();gd='GUARD' in log
    V=np.array([4*s['Vw'][(s['t']>t-1000)&(s['t']<=t)].mean() for t in T]);L=np.array([4*p['phi'][(p['t']==t)&(p['r']<p['r'].max()/2)].min() for t in T]);g=d[-1]/d[0];m1=bool(g>3);m2=bool(gd and te<29900 and 'wpdt' in log);dip=(V-L>.2)&(V<0);M.append((m1,m2));h=d[len(d)//2:];ref|=bool(te>29900 and h.max()/h.min()<1.2)
    out.append(f'{n}: end t {te:.0f} | density '+' '.join('%.0fk:%.1f'%(t/1000,x) for t,x in zip(T,d))+f' | V '+' '.join('%+.2f'%v for v in V)+f' | M1 {m1} (x{g:.1f}) M2 {m2} dip left {bool(dip[0] and not dip.all()) if n=="qn2300" else "-"} | {log.strip()[-90:]}')
out.append('VERDICT: '+('NO STEADY STATE AT THE PRINTED RATE' if all(a and b for a,b in M) else 'REFUTED' if ref else 'NOT DECIDED'));print('\n'.join(out));open('judge_m.txt','w').write('\n'.join(out)+'\n')
