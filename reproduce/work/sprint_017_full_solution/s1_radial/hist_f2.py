import numpy as np
C={'A':(10,1,(14,11,9,8,7.2,6.4,5.7)),'D':(3,2,(45,34,27,21,17.8,16,14.5,13.2)),'G':(5,2,(28,22,18,15.5,14,12.8,11.8,11)),'H':(3,1,(24,19,15.5,13.5,12.04,11.2,10.35))}
for k,(R,d,cs) in C.items():
    for i,c in enumerate(cs):
        p=np.genfromtxt(f'pic/r/Y{k}{i}.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);r=p['r'][p['t']==T[0]]*R;o=r>=R+15;w=r[o]**d*np.gradient(r)[o];L=[]
        for t in T[1:]:
            f=p['phi'][p['t']==t];j=(r>R+1.5)&(f>f[0]);L.append((t,f[0]-(f[o]*w).sum()/w.sum(),(r[j][0]-R)/30 if j.any() else 1.))
        n=max(1,len(L)//8);print(k,i,'C',c,'| '+' '.join('%.1fk:%+.2f/%.2f'%(t/1000,v,x) for t,v,x in L[::n]))
        if i>3 and k in 'ADG' and np.mean([x for _,_,x in L])>.95: break
