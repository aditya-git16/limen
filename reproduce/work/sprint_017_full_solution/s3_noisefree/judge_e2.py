"""Judge FORECAST_E2 once. Limits: dx/cold <= .5, wp dt <= .2, from the run lines."""
import os,re,sys,numpy as np
if os.path.exists('judge_e2.txt'): sys.exit('judged already')
F={'F1':1.078,'F2':.714,'F3':.332,'F4':.332};L=open('runs.log').read();o=[];S={}
for n,V0 in F.items():
    H=np.load(f'runs/{n}_h.npz')['H'];t,V=H[:,0],H[:,1];assert t[-1]>7.98,n+' too short';l=[q for q in L.splitlines() if q.startswith(n+' ')][-1];dc,wp=map(float,re.search(r'dx/cold ([\d.]+) wp dt ([\d.]+)',l).groups());v=V[t>t[-1]-.2].mean();m=V[t>t[-1]-4].mean()
    roll=np.array([V[(t>a)&(t<=a+.2)].mean() for a in np.arange(0,t[-1]-.2,.05)]);falls=(roll<V0/2).any();S[n]='VOID' if dc>.5 or wp>.2 else 'falls' if falls else 'stays' if abs(m-V0)<=.15 else 'neither'
    o.append(f'{n}: V last 0.2 us {v:+.3f}, last 4 us {m:+.3f} (V0 {V0}), lowest 0.2-us mean {roll.min():+.3f}, lowest V {V.min():+.3f}, loss taken (leak) max {H[:,3].max():.3g}, gate open max {H[:,4].max():.2f} mm, dx/cold {dc}, wp dt {wp}: {S[n]}')
o.append('VERDICT: '+('PASS' if all(S[k]=='stays' for k in('F1','F2','F4')) else 'REFUTED' if 'falls' in(S['F1'],S['F2']) else 'NOT DECIDED'));print('\n'.join(o));open('judge_e2.txt','w').write('\n'.join(o)+'\n')
