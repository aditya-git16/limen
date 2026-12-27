"""Judge FORECAST_DISC once."""
import numpy as np,os,sys
if os.path.exists('judge_disc.txt'): sys.exit('judged already')
def R(n):
    z=np.load(n+'.npz');k=list(z['names']);H=z['H'];t=H[:,0]*1e6;assert t[-1]>4.99,n+' too short';c=lambda q:H[:,k.index(q)];w=t>4+1e-6;u=t>2+1e-6;e=c('edge')[u].sum()/(c('held')[u].mean()*float(z['nui'])*u.sum()*1e-7);q=t>3+1e-6
    return dict(V=c('wall')[w].mean(),sd=c('wall')[w].std(),loss=e,parts=[c('edge')[(t>a+1e-6)&(t<=a+1+1e-6)].sum()/(c('held')[(t>a+1e-6)&(t<=a+1+1e-6)].mean()*float(z['nui'])*1e-6) for a in(2,3,4)],slope=np.polyfit(t[q],c('wall')[q],1)[0],top=c('top')[w].mean(),cold=c('cold_local').max(),lim=c('cold_limit')[-1],half=[c('wall')[(t>a+1e-6)&(t<=a+.5+1e-6)].mean() for a in np.arange(0,5,.5)])
a,b=R('d40'),R('d40m');M=[bool(a['V']<-8),bool(.5<=a['loss']<=.67),bool(b['V']>-3 and b['V']>=a['V']+8)];void=a['cold']>a['lim'] or b['cold']>b['lim']
v='VOID' if void else 'PASS' if all(M) else '; '.join(q for q in('SIDE-LOSS LAW REFUTED' if not .4<=a['loss']<=.8 else '','CAUSE REFUTED' if b['V']<-8 and b['slope']<.5 else '') if q) or 'NOT DECIDED'
o='\n'.join([f"{n}: V {r['V']:+.2f} sd {r['sd']:.2f} slope {r['slope']:+.2f} V/us top {r['top']:+.2f} | loss past the rim {r['loss']:.3f} (by us {' '.join('%.2f'%q for q in r['parts'])}) | emitted density {r['cold']:.2f} of {r['lim']:.2f} | half-us V {' '.join('%+.1f'%q for q in r['half'])}" for n,r in(('d40',a),('d40m',b))]+['marks D1 to D3: '+' '.join(map(str,M)),'VERDICT: '+v]);print(o);open('judge_disc.txt','w').write(o+'\n')
