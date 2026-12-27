"""How far must the neighbour go below the strip before held ions can leave sideways? From r00 (equal voltages, dip phase at the start) and the empty-box field of the neighbour. Known runs only."""
import sys;sys.path.insert(0,'../s5_disc');import os
from gi import *
T='/path/to/limen/work/sprint_016_complete_solution/track12_strip_delay/'
sys.path.insert(0,'../s2_strip/pic4r');from pic2d import Run2D
S=Run2D(.05,.0065,1.25e-4,8e-12,2,cap=.05);S.geometry(.005,True,joint=.5e-3);ub=S.a['ub'].reshape(S.shape)
z=np.load(T+'r00.npz');k=list(z['names']);H=z['H'];g=lambda q:H[:,k.index(q)];h=float(z['h']);nu=float(z['nui']);Pa=z['phi'];y=np.arange(53)*h*1e3
print('r00 V per 0.5 us',g('wall').reshape(-1,5).mean(1).round(1));print('held',g('held').reshape(-1,5).mean(1).round(0));print('loss',(g('edge').reshape(-1,5).sum(1)/(g('held').reshape(-1,5).mean(1)*nu*5e-7)).round(3))
for a_,b_ in((0,5),(5,10),(10,15),(15,20)):
    P=Pa[a_:b_].mean(0);m=P[1:40].min(0);i=P[1:40].argmin(0)+1;print('%.1f to %.1f us: lowest phi over y (mm 0 2 4 5 5.5 6 6.5):'%(a_/10,b_/10),' '.join('%.2f'%m[round(q/.125)] for q in(0,2,4,5,5.5,6,6.5)),'x',' '.join('%.2f'%(i[round(q/.125)]*.125) for q in(0,2,4,5,6)))
    for dV in(0,.3,1,2,5):
        # added field unscreened: upper bound for the neighbour's reach
        a,b,_,sd=ions(P-dV*np.clip(ub,0,1),h,.005,nu,0,400,1,tmax=30e-6);print('   neighbour %.1f V lower (field unscreened): loss %.4f'%(dV,sd[0]/max(b.sum(),1e-30)/nu),end=';')
    print()
