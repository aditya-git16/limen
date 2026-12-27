"""judge_refl.py: FORECAST_REFL, once."""
import numpy as np,os,sys
if os.path.exists('judge_refl.txt'): sys.exit('judged already')
def R(n,a,b):
    z=np.load(n+'.npz',allow_pickle=True);k=[str(q) for q in z['names']];H=z['H'];t=H[:,0]*1e6;w=(t>a+1e-6)&(t<=b+1e-6);assert t[-1]>b-.01,n+' too short'
    V=H[:,k.index('wall')];P=z['phi'][w];h=float(z['h'])*1e3;js=round(float(z['w'])/float(z['h']));p=P[:,:,:js+1].mean((0,2));x=np.arange(len(p))*h;half=[V[(t>q+1e-6)&(t<=q+.5+1e-6)].mean() for q in np.arange(0,b,.5)]
    return V[w].mean(),V[w].std(),p[x>=1].max()-p[0],H[w,k.index('edge')].sum()/max(H[w,k.index('held')].mean()*float(z['nui'])*w.sum()*1e-7,1e-12),half,H[:,k.index('cold_local')].max(),float(z['limit']),abs(H[:,k.index('resid')]).max(),t,V
f=R('f40',5,6);c=R('c40',1,2);t,V=f[8],f[9];q=t>4+1e-6;sl=np.polyfit(t[q],V[q],1)[0];M=[f[0]>-2,c[0]<-12,0<=f[0]<=2,f[2]<=.1];void=f[5]>f[6] or c[5]>c[6]
v='VOID' if void else 'CAUSE SHOWN'+(', FULL PASS' if all(M) else '') if M[0] and M[1] else 'REFUTED' if f[0]<-8 and sl<.5 else 'NOT DECIDED'
o='\n'.join([f'{n}: V {a[0]:+.2f} sd {a[1]:.2f} | top beyond 1 mm {a[2]:+.2f} V | past the edge per held ion and nu_i {a[3]:.3f} | half-us means '+' '.join('%+.1f'%u for u in a[4])+f' | emitted density {a[5]:.2f} of {a[6]:.2f} | resid {a[7]:.1e}' for n,a in(('f40',f),('c40',c))]+[f'slope of f40 over 4 to 6 us {sl:+.2f} V/us','marks M1 to M4: '+' '.join(str(bool(m)) for m in M),'VERDICT: '+v]);print(o);open('judge_refl.txt','w').write(o+'\n')
