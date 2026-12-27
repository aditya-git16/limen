"""Judge FORECAST_SWITCH once."""
import numpy as np,os,sys
if os.path.exists('judge_switch.txt'): sys.exit('judged already')
def R(n):
    z=np.load(n+'.npz');k=list(z['names']);H=z['H'];t=H[:,0]*1e6;assert t[-1]>6.99,n+' too short';c=lambda q:H[:,k.index(q)];h5=c('wall').reshape(-1,5).mean(1);u=t>5+1e-6;w=t>6+1e-6
    return dict(h=h5,m57=c('wall')[u].mean(),m67=c('wall')[w].mean(),sl=np.polyfit(t[u],c('wall')[u],1)[0],loss=c('edge')[u].sum()/max(c('held')[u].mean()*float(z['nui'])*u.sum()*1e-7,1e-9),void=c('cold_local').max()>float(z['limit']),cold=c('cold_local').max())
a,b=R('a3'),R('a05');W1=bool(a['m57']<-2 and (a['h'][10:]<0).all());W2=bool(b['m67']>-1)
v='VOID' if a['void'] or b['void'] else 'BRACKETED' if W1 and W2 else 'RULE REFUTED' if a['m57']>-1 or (b['m67']<-3 and b['sl']<.5) else 'NOT DECIDED'
o='\n'.join(f"{n}: mean V 5 to 7 us {r['m57']:+.2f}, 6 to 7 us {r['m67']:+.2f}, slope {r['sl']:+.2f} V/us, loss {r['loss']:.4f}, emitted density {r['cold']:.2f} | half-us V {' '.join('%+.1f'%q for q in r['h'])}" for n,r in(('a3',a),('a05',b)))+f'\nW1 {W1} W2 {W2}\nVERDICT: {v}';print(o);open('judge_switch.txt','w').write(o+'\n')
