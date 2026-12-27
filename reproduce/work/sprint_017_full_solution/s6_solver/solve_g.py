"""Steady strip state at fixed W. solve.py START W OUT draw ions [nbasis=10] [tmax=280] [h=6e-3]
START: file in out/ (any width or grid). Slow patterns from Arnoldi (central differences, images smoothed over 1 mm), then Anderson mixing preconditioned with the exact step in them.
Environment: REF (1, 2) grid, FILLMODE (full, empty, wall), SPLIT, ZONE (mm). Marks: PLAN.md."""
from core_g import *
from scipy.ndimage import gaussian_filter as gf
a=sys.argv; W=float(a[2]); seed=int(a[4]); n=int(a[5]); opt=dict(s.split('=') for s in a[6:]); mk=int(opt.get('nbasis',10)); TM=float(opt.get('tmax',280)); h0=float(opt.get('h',6e-3)); tl=lambda:time.time()-T0
B=Box(W); B.tmax=TM; sh=(B.NX+1,B.M); nd=sh[0]*sh[1]; RG=((B.x<6e-3)[:,None])*(np.arange(B.M)<=B.JE+1); mu=lambda he,phi:phi+TI*np.log(np.maximum(he,1e-4)); wt=np.sqrt(B.cell/B.cell.sum()); near=np.s_[4*REF:56*REF]; s_=B.cell[near]*(np.arange(B.M)<=B.JE)
z=np.load('out/'+a[1]+'.npz'); u,q=load('out/'+a[1]+'.npz',B); u,hh=B.newton(u,q,it=25,tol=5e-3,ver=0); phi=B.full(u,q[0])[0]; print('start %s: electrons %s %.4f V, V %.2f | %.1fs'%(a[1],B.ok,hh[-1][0],hh[-1][1],tl()),flush=True)
d,ht=B.ions(phi,n,seed); he=B.he*RG; 
if 'he' in z and not opt.get('fresh'):      # held and free density of the start itself, not one ion pass later
    f_='out/'+a[1]+'.npz'; w0=dict(np.load(f_)); tmp='out/_t%d.npz'%os.getpid(); np.savez(tmp,**{**w0,'d':w0['he']}); H_o=load(tmp,B)[1][0]; os.remove(tmp); H_o*=RG; H_o*=w0['held']/max((H_o*B.cell).sum()*hx*B.hy*1e6/(W/2),1e-9); he=H_o; d=q[0]; ht=q[1]
if 'prev' in opt:      # secant predictor from PREV through START
    zp=np.load('out/'+opt['prev']+'.npz'); up,qp=load('out/'+opt['prev']+'.npz',B); la=(W-float(z['W']))/(float(z['W'])-float(zp['W'])); np.savez('out/_p%d.npz'%os.getpid(),**{**dict(zp),'d':zp['he']}); hp=load('out/_p%d.npz'%os.getpid(),B)[1][0]*RG; os.remove('out/_p%d.npz'%os.getpid()); hp*=float(zp['held'])/max((hp*B.cell).sum()*hx*B.hy*1e6/(W/2),1e-9)
    pp=B.full(up,qp[0])[0]; m1,m0=mu(he,phi),mu(hp,pp); u=u+la*(u-up); d=np.maximum(d-he+la*((d-he)-(qp[0]-hp)),0); phi=B.full(u,q[0])[0]; ht=ht+la*(ht-qp[1]); he=np.exp((m1+la*(m1-m0)-phi)/TI)*(he>1e-4); d=d+he; print('secant %.2f from %s'%(la,opt['prev']))
x=np.r_[np.maximum(d-he,0).ravel(),mu(he,phi).ravel(),ht/cs*.5]; WS=lambda he:np.r_[wt.ravel(),(wt*np.clip(he,3e-3,2.)/TI).ravel(),np.full(B.NY,.3/np.sqrt(B.NY))]; sc=WS(he)
def F(x,u,tol):
    q=(np.maximum(x[:nd],1e-5).reshape(sh),np.maximum(x[2*nd:],1e-3)*cs*2,x[nd:2*nd].reshape(sh),RG); r=B.factor(u,q); p=B.prec(r); e=np.abs(p[:B.n1+2]).max()
    for i in range(12):
        if e<tol: break
        du,j,rr=B.gm(B.jv(u,q,r),p,25,.02); du*=min(1,1.5/np.abs(du[:B.n1]).max()); u=u+du; r=B.factor(u,q); p=B.prec(r); e=np.abs(p[:B.n1+2]).max()
    p2=B.st['phi']; hx0=B.hx_.copy(); st=dict(B.st); d,ht=B.ions(p2,n,seed); he=B.he*RG; mis=d-q[0]-hx0; n0=d[8*REF:16*REF,0].mean()
    f=np.r_[(d-he-q[0]).ravel(),(mu(he,p2)-q[2]).ravel(),ht/cs*.5-x[2*nd:]]; fl=(ht/cs*.5-x[2*nd:])*.3/np.sqrt(B.NY); return f,u,dict(m=np.sqrt(((mis*wt)**2).sum()+(fl**2).sum()),he1=he,e=e,V=st['V'],VB=st['VB'],held=B.held,side=B.side,rn=np.sqrt(((mis*wt)**2).sum())/n0,nr=(mis[near]*s_).sum()/(d[near]*s_).sum(),phi=p2,n0=n0,d=q[0]+hx0,he=hx0,ht=q[1],r=st['GA']/st['arr'])
sg=(1e-3/hx,1e-3/B.hy); C_=B.cell.copy(); C_[[0,-1]]*=2; C_[:,[0,-1]]*=2; gg=lambda e:gf(e,sg,mode='mirror')
def basis(x,u,m,f_=None):
    he0=np.maximum(B.full(u,np.ones(sh))[0]*0+np.exp(np.clip((x[nd:2*nd].reshape(sh)-i0['phi'])/TI,-30,1))*RG,1e-5)
    def S(v): v=v/sc; o=v.copy(); o[:nd]=(gg(v[:nd].reshape(sh)*C_)/gg(C_)).ravel(); o[nd:2*nd]=(gg(v[nd:2*nd].reshape(sh)*he0)/gg(he0)*RG).ravel(); o[2*nd:]=gf(v[2*nd:],sg[1],mode='reflect'); return o*sc
    v=S(np.r_[np.zeros(nd),RG.ravel()*1.,np.zeros(B.NY)]*sc) if f_ is None else S(f_*sc); V=[v/np.linalg.norm(v)]; Hm=np.zeros((m+1,m))
    for j in range(m):
        w=S((F(x+h0*V[j]/sc,u,3e-4)[0]-F(x-h0*V[j]/sc,u,3e-4)[0])*sc/(2*h0)+V[j])
        for _ in (0,1):
            for i in range(j+1): c=V[i]@w; Hm[i,j]+=c; w=w-c*V[i]
        Hm[j+1,j]=np.linalg.norm(w); V.append(w/Hm[j+1,j])
        if tl()>(.45 if f_ is None else .85)*TM: break
    m=j+1; ev=np.linalg.eigvals(Hm[:m,:m]); ev=ev[np.argsort(-ev.real)]; print('   %d slow patterns, static gains %s | %.1fs'%(m,' '.join('%.2f%+.2fi'%(e.real,e.imag) for e in ev[:5]),tl()),flush=True); return np.array(V[:m]),Hm[:m,:m],ev
f,u,i0=F(x,u,2e-3); H=[]; ev=np.zeros(1)
if mk: V,Hj,ev=basis(x,u,mk); m=len(V); Cj=np.linalg.solve(np.eye(m)-Hj,Hj); P=lambda g:.6*g+V.T@(Cj@(V@g)+.4*(V@g))
else: P=lambda g:.4*g
# secant steps from the best point so far; a step that raises the residual is not taken, only its information is kept
nrm=lambda f:np.linalg.norm(f); X=[];FQ=[]; good=k=0; po=i0['phi']; ho=i0['held']; xb=x.copy(); fb=None; al=1.; since=0; LIM=int(opt.get('stall',40)); xt=x; nre=0; mb=9.; MS=[]; mu_=0; REN=int(opt.get('renew',9)); hist=[]
while True:
    f,un,i=F(xt,u,1e-3); k+=1; dp=np.abs(i['phi']-po)[:B.m].max(); dh=abs(i['held']-ho); X.append(xt*1.); FQ.append(f.copy()); MS.append(i['m']); acc=fb is None or i['m']<mb
    if fb is not None and not acc and since>=REN and tl()<.8*TM and nre<3 and mk and good<3:      # stuck: new slow patterns, started from the residual, at the best point
        nre+=1; h0*=[3,1/9,3][nre-1]; i0=ib; sc=WS(np.maximum(ib['he1'],ib['he'])); V,Hj,ev=basis(xb,u,mk,fb); m=len(V); Cj=np.linalg.solve(np.eye(m)-Hj,Hj); X=[xb*1.]; FQ=[fb*1.]; MS=[mb]; al=1.; since=0; xt=xb+P(fb*sc)/sc; hist.append(k); continue
    if acc:
        since=0 if i['m']<.98*mb else since+1; mb=i['m']; xb=xt.copy(); fb=f.copy(); u=un; ib=i; po=i['phi']; ho=i['held']; al=min(1.,2.5*al); B.fill(po,1.,np.ones(B.M)); H.append((i['V'],i['held'],i['rn'],i['nr'],i['e'],dp,dh,B.depth.max(),B.wallrim.ravel()[B.depth.argmax()],B.hump(po),i['n0'],i['r'],i['VB'],i['side'][0],B.bar(po)))
        ok=i['e']<.01 and i['rn']<.005 and abs(i['nr'])<.001 and dp<.02 and dh<.005; good=good+1 if ok else 0
    else: since+=1; al=max(al*.35,.04)
    if k<4 or k%10==0 or good==3: print('%3d %s |f| %.5f V %.3f N_s %.4f | ion rms %.4f near %+.4f dphi %.3f dN %.4f el %.4f | closed %.3f %s hump %.3f | step %.2f | %.1fs'%(k,'+' if acc else '-',i['m'],i['V'],i['held'],i['rn'],i['nr'],dp,dh,i['e'],B.depth.max(),'wall' if H[-1][8] else 'plasma',H[-1][9],al,tl()),flush=True)
    if (good>=3 and (since>=6 or (i["rn"]<3e-4 and acc))) or tl()>TM or since>LIM: break
    wl=WS(np.maximum(ib['he1'],ib['he'])); o=np.argsort([np.linalg.norm((X_-xb)*wl) for X_ in X])[1:]; o=[c for c in o if MS[c]<3*mb][:12]
    if len(o): dF=np.array([(FQ[c]-fb)*wl for c in o]).T; dU=np.array([FQ[c]-fb for c in o]).T; dX=np.array([X[c]-xb for c in o]).T; no=np.linalg.norm(dF,axis=0)+1e-30; ga=np.linalg.lstsq(dF/no,fb*wl,rcond=1e-2)[0]/no; g=fb-dU@ga; s=-dX@ga
    else: g=fb.copy(); s=np.zeros_like(xb)
    s=s+P(g*sc)/sc; s=al*s; s[nd:2*nd]=np.clip(s[nd:2*nd],-.15,.15); s[:nd]=np.clip(s[:nd],-.1,.1); xt=xb+s
x=xb; i=ib
h=np.array(H); l=h[-3:]; met=good>=3; print('RESULT %s W %.3f draw %d ions %d ref %d fill %s zone %g | V %.3f (%.3f) N_s %.4f (%.4f) | ion rms %.4f near %+.4f dphi %.3f el %.4f | closed %.3f V hump %.3f V neighbour %.1f n_c %.3f r %.4f | side Q %.3f barrier %.3f | %d passes, start %s | %s'%(a[3],W,seed,n,REF,FM,ZONE*1e3,l[:,0].mean(),np.ptp(l[:,0]),l[:,1].mean(),np.ptp(l[:,1]),l[:,2].max(),np.abs(l[:,3]).max(),l[:,5].max(),l[:,4].max(),l[-1,7],l[-1,9],l[-1,0]+l[-1,12],l[-1,10],l[-1,11],l[-1,13],l[-1,14],k,a[1],'MARKS MET' if met else 'MARKS MISSED'),flush=True)
save('out/'+a[3]+'.npz',B,u,(i['d'],i['ht']),he=i['he'],H=h,seed=seed,n=n,held=l[:,1].mean(),V_=l[:,0].mean(),met=met,ref=REF,fillmode=FM,NU=nui/(3*cs/.1),PSI=os.environ.get('PSI',''),GEO=GEO,SIDE=SIDE*1e3,VSET=np.nan if VSET is None else VSET,VBv=i['VB'],TEM=TEM,YIELD=float(os.environ.get('YIELD','1.5')),FN=FN,FD=FD,zone=ZONE*1e3,start=a[1],gains=ev); print('%.1f s'%tl())
