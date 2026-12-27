"""Judge FORECAST_DISC2 once."""
import numpy as np,os,sys
if os.path.exists('judge_disc2.txt'): sys.exit('judged already')
z=np.load('d55.npz');k=list(z['names']);H=z['H'];t=H[:,0]*1e6;assert t[-1]>3.99,'too short';c=lambda q:H[:,k.index(q)];u=t>2+1e-6;h=float(z['h']);A=z['area'];n=round(1e-3/h)+1
V=c('wall')[u].mean();loss=c('edge')[u].sum()/(c('held')[u].mean()*float(z['nui'])*u.sum()*1e-7);P=z['phi'][u].mean(0);dip=-(P[1:round(5e-3/h),:n].min(0)@A[:n])/A[:n].sum();void=c('cold_local').max()>c('cold_limit')[-1]
M=[bool(-48.5<=V<=-40.5),bool(1.78<=loss<=2.40),bool(dip<.15)];v='VOID' if void else 'PASS' if all(M) else 'REFUTED' if not 1.46<=loss<=2.72 or abs(V+44.5)>8 else 'NOT DECIDED'
o=f"d55: V {V:+.2f} (sd {c('wall')[u].std():.2f}) loss {loss:.3f} dip inner 1 mm {dip:.3f} V | half-us V {' '.join('%+.1f'%q for q in c('wall').reshape(-1,5).mean(1))} | held sd {100*c('held')[u].std()/c('held')[u].mean():.1f}% | emitted density {c('cold_local').max():.2f} of {c('cold_limit')[-1]:.2f}\nsolver: V -44.47 loss 2.09\nmarks G1 to G3: {' '.join(map(str,M))}\nVERDICT: {v}";print(o);open('judge_disc2.txt','w').write(o+'\n')
