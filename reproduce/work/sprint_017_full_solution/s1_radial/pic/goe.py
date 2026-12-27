"""goe.py WALL STAGE : FORECAST_END. Third argument: print only."""
import sys,os,race
B={'H':dict(d=1,R=3.,rn=3.5,Tem=.25,V0=.2516,wi=.027/4,x=4,s='r/YH6.ck',C=10.35,n=10),'B':dict(d=2,R=10.,rn=3.,Tem=.2,V0=.1926,wi=.59/4,x=4,s='r/XB4.ck',C=8.9,n=7),'S':dict(d=2,R=5.,rn=4.,Tem=.2,V0=.1785,wi=.4,x=1,s='r/G3.ck',C=13.,n=11)}
k=sys.argv[1]
if sys.argv[2]=='n': print(B[k]['n']);sys.exit()
i=int(sys.argv[2]);b=B[k];C=b['C']*.93**i;race.R=b['R'];race.nui=b['rn']*race.cs/race.L;nul=C*b['V0']*race.cs**2/(race.nui*race.L**2)
l=race.line(f'r/E{k}{i}',b['d'],nul,seed=900+40*'HBS'.index(k)+i,t=5000,Vw0=0);wi={0:.003,1:.03,2:.4}[b['d']]
l=l.replace(f'wi={wi/1}',f"wi={b['wi']}").replace('clo=1','clo=2').replace('Tem=.2',f"Tem={b['Tem']}").replace('nem=12 nho=24',f"nem={12*b['x']} nho={24*b['x']}").replace('tprof=1000','tprof=250').replace(' uni=1','')+' from='+(b['s'] if i==1 else f'r/E{k}{i-1}.ck')+' fnul=1 wall=1200'
assert f"wi={b['wi']}" in l and f"R={b['R']}" in l;print('C %.2f'%C,l) if len(sys.argv)>3 else os.execv('./cpic14d',['./cpic14d']+l.split())
