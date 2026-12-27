"""goz.py NAME: runs of FORECAST_Z. Second argument: print only."""
import sys,os,race
B={'A':dict(d=1,R=10.,rn=3.,Tem=.2,V0=.2071,wi=.0375),'C':dict(d=1,R=5.,rn=4.,Tem=.1,V0=.1018,wi=.03),'D':dict(d=2,R=3.,rn=4.,Tem=.2,V0=.2063,wi=.336),'G':dict(d=2,R=5.,rn=2.5,Tem=.15,V0=.1447,wi=.4),'H':dict(d=1,R=3.,rn=3.5,Tem=.25,V0=.2516,wi=.027)}
Z={'ZA1':('A',8.,'8'),'ZA2':('A',5.7,'5.7'),'ZC':('C',5.5,'5.5'),'ZH':('H',8.4,'8.4'),'ZD1':('D',17.8,'17.8'),'ZD2':('D',12.,'12'),'ZG1':('G',14.,'14'),'ZG2':('G',10.2,'10.2'),'ZA0':('A',3.4,'5.7'),'ZH0':('H',5.3,'8.4'),'ZD0':('D',7.1,'12'),'ZG0':('G',6.5,'10.2')}
n=sys.argv[1];k,C,f=Z[n];b=B[k];race.R=b['R'];race.nui=b['rn']*race.cs/race.L;nul=C*b['V0']*race.cs**2/(race.nui*race.L**2)
l=race.line('r/'+n,b['d'],nul,seed=800+list(Z).index(n),t=15000,Vw0=0);wi={0:.003,1:.03,2:.4}[b['d']]
l=l.replace(f'wi={wi/1}',f"wi={b['wi']/4}").replace('clo=1','clo=2').replace('Tem=.2',f"Tem={b['Tem']}").replace('nem=12 nho=24','nem=48 nho=96').replace('tprof=1000','tprof=250')
if k=='C': l=l.replace('dr=.05 dt=.05','dr=.05 dt=.04')
l+=f' tfix=5000 vfix=st_{k}{f}.txt wall=2400';assert os.path.exists(f'st_{k}{f}.txt') and f"wi={b['wi']/4}" in l and 'nem=48' in l and f"Tem={b['Tem']}" in l and f"R={b['R']}" in l
print(l) if len(sys.argv)>2 else os.execv('./cpicz',['./cpicz']+l.split())
