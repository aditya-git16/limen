"""Judge FORECAST_F once."""
import os,sys,numpy as np
if os.path.exists('judge_f.txt'): sys.exit('judged already')
F={'A':(10,(-.044,.715),(.025,.821),.208),'B':(10,(-.040,.734),(.019,.832),.193),'C':(5,(-.052,.575),(.001,.764),.103),'D':(3,(-.037,.748),(.008,.810),.207)};TT=dict(U=14000,L=14000,E=8000,W=14000);out=[];st=mk=0;uw=0;nv=0
for k,(R,U,L,V0) in F.items():
    ok={}
    for s in 'ULEW':
        dip=s in 'UL';Vf,Df={'U':U,'L':L}.get(s,(V0,None));tol=.025 if k=='C' else .04
        try:
            p=np.genfromtxt(f'pic/r/{k}{s}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);assert T[-1]>TT[s]-1,'too short'
            r=p['r'][p['t']==T[0]]*R;P=np.array([p['phi'][p['t']==t] for t in T]);P=np.array([P[max(0,i-1):i+2].mean(0) for i in range(len(P))])[T>TT[s]/2];o=r>=R+15;d=1 if k in 'AC' else 2;w=r[o]**d*np.gradient(r)[o];V=P[:,0]-(P[:,o]*w).sum(1)/w.sum();D=[]
            for f in P: j=(r>R+1.5)&(f>f[0]);D.append((r[j][0]-R)/30 if j.any() else 1.)
            D=np.array(D);q=D<.9;h=np.genfromtxt(f'pic/r/{k}{s}.csv',delimiter=',',names=True);g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8)
        except Exception as e: out.append(f'{k}{s}: VOID ({e})');nv+=1;ok[s]=False;continue
        sh=q.mean();a=(sh>=.5 if dip else sh<=.1) and g<1;m=q if dip else ~q;v=V[m].mean() if m.any() else np.nan;x=D[m].mean() if dip and m.any() else np.nan;ok[s]=bool(a);st+=a;mk+=a+(abs(v-Vf)<=tol)+(dip and abs(x-Df)<=.08)
        out.append(f'{k}{s}: dip share {sh:.2f} | V {v:+.3f} (solver {Vf:+.3f}) | D/L {x:.2f} ({Df}) | guard {g:.2f} | state {"right" if a else "WRONG"}')
    uw+=ok['U'] and ok['W']
out.append(f'states {st} of 16, U and W both right in {uw} of 4 walls, marks {mk} of 40, void {nv}: '+('PASS' if st>=14 and uw>=3 and mk>=32 else 'REFUTED' if st<11 else 'NOT DECIDED'));print('\n'.join(out));open('judge_f.txt','w').write('\n'.join(out)+'\n')
