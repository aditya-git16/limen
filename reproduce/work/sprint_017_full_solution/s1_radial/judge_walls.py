"""Judge FORECAST_WALLS once."""
import os,sys,numpy as np
if os.path.exists('judge_walls.txt'): sys.exit('judged already')
out=[];N={};void=[]
for k,R,d,C0,n,Ce,f in(('I',5,0,9.,22,2.32,'br_d0_K12.25_R5_Tem0.15.csv'),('J',7,1,24.,26,4.24,'br_d1_K12.25_R7_Tem0.15.csv'),('K',7,2,40.,22,9.55,'br_d2_K12.25_R7_Tem0.25.csv')):
    b=np.genfromtxt(f,delimiter=',',names=True);b=b[b['D_over_L']>0];b=b[np.argsort(b['C'])];L=[]
    for i in range(n+1):
        C=C0*.93**i;te=6000 if i==0 else 3000 if C>2*Ce else 5000
        try:
            p=np.genfromtxt(f'pic/r/W{k}{i}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);h=np.genfromtxt(f'pic/r/W{k}{i}.csv',delimiter=',',names=True);assert h['t'][-1]>te-1;g=max(h['drl'].max()/.5,h['wpdt'].max()/.2,h['cfl'].max(),h['bal'].max()/1e-8);assert g<=1,'limit %.2f'%g
        except Exception as e: out.append(f'{k}{i}: no valid run ({e})');void.append(k);break
        r=p['r'][p['t']==T[0]]*R;o=r>=R+15;w=r[o]**d*np.gradient(r)[o];D=[];V=[]
        for t in T[T>te/2]: q=p['phi'][p['t']==t];j=(r>R+1.5)&(q>q[0]);D.append((r[j][0]-R)/30 if j.any() else 1.);V.append(q[0]-(q[o]*w).sum()/w.sum())
        D=np.array(D);V=np.array(V);m=D<.9;L.append((C,m.mean(),V[m].mean() if m.any() else V.mean(),D[m].mean() if m.any() else 1.,np.interp(C,b['C'],b['V']),np.interp(C,b['C'],b['D_over_L'])))
    if k in void: continue
    if L[2][1]<=.5: void.append(k);out.append(k+': no dip in the third stage, void')
    s=[q for q in L[1:] if q[1]>.5];g=[abs(q[2]-q[4])<=.04 and abs(q[3]-q[5])<=.06 for q in s if q[0]>=Ce];last=min([q[0] for q in s] or [C0]);N[k]=(len(g)>0 and sum(g)>=.8*len(g),last>=.85*Ce,last<=1.8*Ce)
    out.append(f'{k}: '+' '.join('%.1f:%.2f/%+.3f/%.2f(%+.3f/%.2f)'%q for q in L)+f' | dip down to C {last:.2f}, solver end {Ce} | {sum(g)} of {len(g)} stages inside | rms V {np.sqrt(np.mean([(q[2]-q[4])**2 for q in s])):.3f} D/L {np.sqrt(np.mean([(q[3]-q[5])**2 for q in s])):.3f} | plane law inside: {sum(abs(q[3]-(2/q[0])**.5)<=.06 for q in s)} | N1 N2 N3 {N[k]}')
v='VOID in '+','.join(void) if void else 'PASS' if all(all(q) for q in N.values()) else 'REFUTED' if any(not q[1] for q in N.values()) or sum(not q[0] for q in N.values())>=2 else 'NOT DECIDED'
out+=['stage = C:share with dip/V/D over L(solver V/D)','VERDICT: '+v];print('\n'.join(out));open('judge_walls.txt','w').write('\n'.join(out)+'\n')
