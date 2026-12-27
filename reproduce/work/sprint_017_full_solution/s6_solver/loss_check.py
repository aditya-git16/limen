"""Ions of gions.c in the measured mean fields (2 to 5 us) of strip r40 and disc d40: loss past the edge per held ion and nu_i, held content, ion density. No free number. Known runs: a check of the ion half of the solver, not a forecast.
Depth cut: the particle code counts no held ion in a column whose dip is shallower than Ti (0.1 V)."""
from gi import *
T='/path/to/limen/work/sprint_016_complete_solution/track12_strip_delay/'
for nm,f,geo in(('strip r40',T+'r40.npz',0),('disc d40','../s5_disc/d40.npz',1)):
    z=np.load(f);k=list(z['names']);H=z['H'];t=H[:,0]*1e6;w=t>2+1e-6;P=z['phi'][w].mean(0);h=float(z['h']);nu=float(z['nui']);y=np.arange(P.shape[1])*h;v=hat(y,geo);js=round(.005/h);meas=H[w,k.index('edge')].sum()/(H[w,k.index('held')].mean()*nu*w.sum()*1e-7);R=[]
    for s in(1,2):
        a,b,_,sd=ions(P,h,.005,nu,geo,30000,s);c=400*v.sum()/(a.sum()+b.sum());cell=np.ones_like(P)*v;cell[[0,-1]]/=2;R.append((sd[0]/b.sum()/nu,b.sum()*c,sd[2]/b.sum()/nu));d=(a+b)*c/cell;he=b*c/cell
    unit=v[:js].sum()/js/h if 0 else 1
    print('\n%s: loss past the edge %.3f %.3f (measured %.3f), other ends %.3f'%(nm,R[0][0],R[1][0],meas,R[0][2]))
    held_m=H[w,k.index('held')].mean()*(h if not geo else h*h*(.005/2/h))  # PIC: in particles / ppc; strip: cells
    print('   held content: solver %.1f cells, particles %.1f'%(R[0][1]/(h if not geo else h*2.5e-3),H[w,k.index('held')].mean()))
    m=z['ni'];q=[(0,8),(8,16),(16,24),(24,32),(32,40)];bx=lambda A:' '.join('%.2f'%((A[1:25,i:j]*v[i:j]).sum()/24/v[i:j].sum()) for i,j in q)
    print('   mean ion density 0 to 3 mm, five bands from the centre: solver %s | particles %s'%(bx(d),bx(m)));print('   held density of the solver                              : %s'%bx(he))
