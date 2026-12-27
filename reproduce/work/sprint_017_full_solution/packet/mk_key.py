"""Points of the packet: loss rates to give out (raw, so that no V0 of ours is needed) and the solver's sealed answers."""
import numpy as np,json
nui=1.5*7/3*0+3.5/np.sqrt(1836)/30;L=30.;cs2=1/1836;out={}
for k,f,V0,C0,n in(('P1 plane','br_d0_K12.25_R5_Tem0.15.csv',.1991,9.,10),('P2 cylinder','br_d1_K12.25_R7_Tem0.15.csv',.1550,24.,14),('P3 sphere','br_d2_K12.25_R7_Tem0.25.csv',.2416,40.,12)):
    b=np.genfromtxt('../s1_radial/'+f,delimiter=',',names=True);b=b[b['D_over_L']>0];b=b[np.argsort(b['C'])];C=C0*.93**n;nul=lambda c:c*V0*cs2/(nui*L*L)
    out[k]=dict(C=round(C,3),nu_loss_start=float('%.5g'%nul(C0)),nu_loss_target=float('%.5g'%nul(C)),V=round(float(np.interp(C,b['C'],b['V'])),4),D_over_L=round(float(np.interp(C,b['C'],b['D_over_L'])),3))
out['P4 disc']=dict(V=-44.47,V_other=[-44.36,-44.78],loss=2.09,loss_other=[2.08,2.17],source='s5_disc/FORECAST_DISC2.md')
out['P5 strip']=dict(open='V below -8 V, dip stays',closed='V above -3 V',source='s2_strip/FORECAST_REFL.md')
json.dump(out,open('sealed/KEY_SOLVER.json','w'),indent=1);print(json.dumps({k:{q:v[q] for q in v if 'nu_' in q} for k,v in out.items()},indent=0),nui)
