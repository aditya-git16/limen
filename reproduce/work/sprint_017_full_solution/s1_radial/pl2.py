"""plane: catch the iteration where the loop jumps and print what changed"""
from gum import *
from t2 import T14
s=Box(0,rn=4.,nv=12,npos=3);nul=9.35*.2546*s.cs**2/(s.nui*s.L**2)
p=np.genfromtxt(T14+'K0_hi.prof.csv',delimiter=',',names=True);T=np.unique(p['t']);phi=np.mean([p['phi'][p['t']==t] for t in T[len(T)//2:]],0)
R=[];e0,i0=s.el,s.ion
def el(f): r=e0(f);R.append([f.copy(),*r]);return r
def ion(f,n): r=i0(f,n);R[-1]+=list(r);return r
s.el,s.ion=el,ion;o=gummel(s,phi,nul,tmax=9.,nit=600,tol=2e-4)
E=[];k=None
for i in range(1,len(R)): E.append(abs(R[i][0]-R[i-1][0]).max())
E=np.array(E);j=next(i for i in range(20,len(E)) if E[i]>6*np.median(E[max(0,i-20):i]));print('jump after iteration',j,'steps',E[j-4:j+3].round(4))
for i in range(j-3,j+4):
    f,nh,ne,jh,je,ni,ji,rd,los,left=R[i];g=int(np.argmax(f));print(i,'wall %.4f min %.4f at %.2f | max %.4f at %.2f | second min beyond 5: %.4f at %.1f | rd %.2f jh %.4f je %.4f ji %.2e | ni range %.3f..%.3f'%(f[0],f.min(),s.X[f.argmin()]-5,f.max(),s.X[g]-5,f[s.X>12].min(),s.X[s.X>12][f[s.X>12].argmin()]-5,rd-5 if rd else 0,jh,je,ji,ni.min(),ni.max()),flush=True)
for a in(1,2,5):
    q=R[j+1][a]-R[j][a];m=abs(q).argmax();print({1:'hot',2:'emitted',5:'ions'}[a],'largest change %.4f at x %.2f'%(q[m],s.X[m]-5))
f=R[j][0];print('outer profile x,phi:',' '.join('%.0f:%.4f'%(x,np.interp(x+5,s.X,f)) for x in range(10,31,2)))
