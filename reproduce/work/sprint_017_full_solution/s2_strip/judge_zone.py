"""Judge FORECAST_ZONE once."""
import numpy as np,os,sys
if os.path.exists('judge_zone.txt'): sys.exit('judged already')
o=[];v=''
for n in('a10','a6'):
    z=np.load(n+'.npz');k=list(z['names']);H=z['H'];t=H[:,0]*1e6;assert t[-1]>6.99,n+' too short';c=lambda q:H[:,k.index(q)];h=c('wall').reshape(-1,5).mean(1);u=t>5+1e-6;m=c('wall')[u].mean();bad=c('cold_local').max()>float(z['limit'])
    o.append(f"{n}: mean V 5 to 7 us {m:+.2f}, loss {c('edge')[u].sum()/max(c('held')[u].mean()*float(z['nui'])*u.sum()*1e-7,1e-9):.4f}, held sd {c('held')[u].std()/max(c('held')[u].mean(),1e-9):.2f}, emitted density {c('cold_local').max():.2f} | half-us V {' '.join('%+.1f'%q for q in h)}")
    if n=='a10': v='VOID' if bad else 'REFUTED' if (h[10:]>0).any() else 'PASS' if m<-4 else 'NOT DECIDED'
o.append('VERDICT: '+v);print('\n'.join(o));open('judge_zone.txt','w').write('\n'.join(o)+'\n')
