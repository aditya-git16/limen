"""goe3.py CHAIN STAGE : FORECAST_END3 (goe2.py with chains Sc, Sd: start C 45, t 3000 per stage above C 15). Chains Sa, Sb (sphere S, 4x particles, own start, two seeds), Ha (cylinder H), Ba (sphere B) with new seeds. Third argument: print only."""
import sys,os,race
B={'H':dict(d=1,R=3.,rn=3.5,Tem=.25,V0=.2516,wi=.027/4,s='r/YH6.ck',C=10.35,n=9),'B':dict(d=2,R=10.,rn=3.,Tem=.2,V0=.1926,wi=.59/4,s='r/XB4.ck',C=8.9,n=7),'S':dict(d=2,R=5.,rn=4.,Tem=.2,V0=.1785,wi=.4/4,s=None,C=45.,n=29)}
k=sys.argv[1];b=B[k[0]]
if sys.argv[2]=='n': print(*range(0 if b['s'] is None else 1,b['n']+1));sys.exit()
i=int(sys.argv[2]);C=b['C']*.93**i;race.R=b['R'];race.nui=b['rn']*race.cs/race.L;nul=C*b['V0']*race.cs**2/(race.nui*race.L**2);fresh=i==0
l=race.line(f'r/{k}{i}',b['d'],nul,seed=1500+40*('Sc','Sd').index(k)+i,t=6000 if fresh else 3000 if C>15 else 5000,Vw0=-1 if fresh else 0);wi={0:.003,1:.03,2:.4}[b['d']]
l=l.replace(f'wi={wi/1}',f"wi={b['wi']}").replace('clo=1','clo=2').replace('Tem=.2',f"Tem={b['Tem']}").replace('nem=12 nho=24','nem=48 nho=96').replace('tprof=1000','tprof=250')
if not fresh: l=l.replace(' uni=1','')+' from='+(b['s'] if i==1 and b['s'] else f'r/{k}{i-1}.ck')+' fnul=1'
l+=' wall=1200';assert f"wi={b['wi']}" in l and f"R={b['R']}" in l and 'nem=48' in l and (fresh or 'uni=1' not in l);print('C %.2f'%C,l) if len(sys.argv)>3 else os.execv('./cpic14d',['./cpic14d']+l.split())
