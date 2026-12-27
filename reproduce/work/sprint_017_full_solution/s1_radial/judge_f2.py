"""Judge FORECAST_F2 once."""
import os,sys,numpy as np
if os.path.exists('judge_f2.txt'): sys.exit('judged already')
F=[('AL','A6',10,1,1,.025,.82),('DU','D4',3,2,1,-.037,.75),('DL','D7',3,2,1,.008,.81),('GU','G4',5,2,1,-.027,.75),('GL','G7',5,2,1,.010,.83),('HU','H4',3,1,1,-.044,.74),('HL','H6',3,1,1,.007,.80),('GW','GW1',5,2,0,.146,None),('HW','HW1',3,1,0,.252,None)];out=[];st=mk=0
for n,f,R,d,dip,Vf,Df in F:
    try:
        p=np.genfromtxt(f'pic/r/Y{f}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);assert T[-1]>15999,'too short';r=p['r'][p['t']==T[0]]*R;P=np.array([p['phi'][p['t']==t] for t in T]);P=np.array([P[max(0,j-1):j+2].mean(0) for j in range(len(P))])[T>4000]
        h=np.genfromtxt(f'pic/r/Y{f}.csv',delimiter=',',names=True);g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8)
    except Exception as e: out.append(f'{n}: WRONG, no valid run ({e})');continue
    o=r>=R+15;w=r[o]**d*np.gradient(r)[o];V=P[:,0]-(P[:,o]*w).sum(1)/w.sum();D=[]
    for q in P: j=(r>R+1.5)&(q>q[0]);D.append((r[j][0]-R)/30 if j.any() else 1.)
    D=np.array(D);m=(D<.9)==bool(dip);a=int(m.mean()>=.9 and g<1);v=V[m].mean() if m.any() else np.nan;x=D[m].mean() if m.any() else np.nan;b=int(abs(v-Vf)<=.03);c=int(Df is not None and abs(x-Df)<=.06);st+=a;mk+=a+b+c
    out.append(f'{n}: forecast state {m.mean():.2f} of the time | V {v:+.3f} (solver {Vf:+.3f}) {"ok" if b else "MISS"} | D/L {x:.2f} ({Df}) {"ok" if c else "-" if Df is None else "MISS"} | guard {g:.2f} | state {"right" if a else "WRONG"}')
out.append(f'states {st} of 9, marks {mk} of 25: '+('PASS' if st>=8 and mk>=21 else 'REFUTED' if st<6 else 'NOT DECIDED'));print('\n'.join(out));open('judge_f2.txt','w').write('\n'.join(out)+'\n')
