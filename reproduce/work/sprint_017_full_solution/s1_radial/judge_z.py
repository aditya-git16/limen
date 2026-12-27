"""Judge FORECAST_Z once."""
import os,sys,numpy as np
if os.path.exists('judge_z.txt'): sys.exit('judged already')
F=[('ZA1',10,1,-.044,.72),('ZA2',10,1,.025,.82),('ZC',5,1,.002,.77),('ZH',3,1,.065,.86),('ZD1',3,2,-.037,.75),('ZD2',3,2,.021,.83),('ZG1',5,2,-.022,.77),('ZG2',5,2,.020,.85),('ZA0',10,1,None,None),('ZH0',3,1,None,None),('ZD0',3,2,None,None),('ZG0',5,2,None,None)];out=[];st=go=mk=0
for n,R,d,Vf,Df in F:
    try:
        p=np.genfromtxt(f'pic/r/{n}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);assert T[-1]>14999,'too short';r=p['r'][p['t']==T[0]]*R;P=np.array([p['phi'][p['t']==t] for t in T]);P=np.array([P[max(0,j-1):j+2].mean(0) for j in range(len(P))])
        h=np.genfromtxt(f'pic/r/{n}.csv',delimiter=',',names=True);g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8)
    except Exception as e: out.append(f'{n}: WRONG, no valid run ({e})');continue
    o=r>=R+15;w=r[o]**d*np.gradient(r)[o];V=P[:,0]-(P[:,o]*w).sum(1)/w.sum();D=[]
    for q in P: j=(r>R+1.5)&(q>q[0]);D.append((r[j][0]-R)/30 if j.any() else 1.)
    D=np.array(D);tl=' '.join('%.0fk:%+.2f/%.2f'%(T[j]/1000,V[j],D[j]) for j in np.searchsorted(T,[4000,6000,8000,10000,12000,14000]))
    if Vf is None: m=D[T>12000]>=.9;a=int(m.mean()>=.9 and g<=1);go+=a;out.append(f'{n}: no dip {m.mean():.2f} of the time | guard {g:.2f} | {"gone, right" if a else "WRONG"} | {tl}')
    else:
        q=T>7000;m=D[q]<.9;a=int(m.mean()>=.9 and g<=1);v=V[q][m].mean() if m.any() else np.nan;x=D[q][m].mean() if m.any() else np.nan;b=int(abs(v-Vf)<=.03);c=int(abs(x-Df)<=.06);st+=a;mk+=b+c
        out.append(f'{n}: dip {m.mean():.2f} of the time | V {v:+.3f} (solver {Vf:+.3f}) {"ok" if b else "MISS"} | D/L {x:.2f} ({Df}) {"ok" if c else "MISS"} | guard {g:.2f} | {"stays, right" if a else "WRONG"} | {tl}')
out.append(f'stay {st} of 8, gone {go} of 4, marks {mk} of 16: '+('PASS' if st>=7 and go==4 and mk>=13 else 'REFUTED' if st<5 or go<2 else 'NOT DECIDED'));print('\n'.join(out));open('judge_z.txt','w').write('\n'.join(out)+'\n')
