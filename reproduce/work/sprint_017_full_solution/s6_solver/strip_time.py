"""Is r40 (and c40, d40) steady? Wall voltage, held ions, side loss per 0.2 us; then the loss solver on windows; ion flux arriving at the zone edge."""
from gi import *
T='/path/to/limen/work/sprint_016_complete_solution/track12_strip_delay/'
for nm,f,geo in(('r40',T+'r40.npz',0),('c40','../s2_strip/c40.npz',0),('d40','../s5_disc/d40.npz',1)):
    z=np.load(f);k=list(z['names']);H=z['H'];nu=float(z['nui']);g=lambda q:H[:,k.index(q)]
    n=len(H)//4*4;b=lambda a:a[:n].reshape(-1,4).mean(1);he=b(g('held'));lo=b(g('edge'))/he/nu/1e-7
    print(nm,'per 0.4 us\n  V   ',' '.join('%6.1f'%q for q in b(g('wall'))),'\n  held',' '.join('%6.0f'%q for q in he),'\n  loss',' '.join('%6.2f'%q for q in lo));print('  0.1 us sd of V %.2f, held %.1f%%'%(g('wall')[20:].std(),100*g('held')[20:].std()/g('held')[20:].mean()))
z=np.load(T+'r40.npz');P=z['phi'];h=float(z['h']);nu=float(z['nui']);y=np.arange(53)*h;v=hat(y,0);N=z['nis'];q=[(0,8),(8,16),(16,24),(24,32),(32,40)]
bx=lambda A:' '.join('%.2f'%((A[1:25,i:j]*v[i:j]).sum()/24/v[i:j].sum()) for i,j in q)
for a_,b_ in((20,30),(30,40),(40,50),(20,50)):
    a,b,_,sd=ions(P[a_:b_].mean(0),h,.005,nu,0,20000,1);c=400*v.sum()/(a.sum()+b.sum());cell=np.ones((401,53))*v;cell[[0,-1]]/=2;print('r40 %d to %d: solver loss %.3f, measured %.3f | ni solver %s | particles %s | beyond 12.5 mm solver %.2f particles %.2f'%(a_,b_,sd[0]/b.sum()/nu,z['H'][a_:b_,8].sum()/(z['H'][a_:b_,4].mean()*nu*1e-7*(b_-a_)) if k else 0,bx((a+b)*c/cell),bx(N[a_:b_].mean(0)),(((a+b)*c/cell)[110:390]*v).sum()/280/v.sum(),(N[a_:b_].mean(0)[110:390]*v).sum()/280/v.sum()))
print(list(z['names']))
