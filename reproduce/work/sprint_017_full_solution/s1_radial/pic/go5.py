"""go5.py KEY NUMBER : stages of FORECAST_F2 (4 times the particles, small steps). Third argument: print only."""
import sys,os,race
B={'A':dict(d=1,R=10.,rn=3.,Tem=.2,V0=.2071,wi=.0375),'D':dict(d=2,R=3.,rn=4.,Tem=.2,V0=.2063,wi=.336),'G':dict(d=2,R=5.,rn=2.5,Tem=.15,V0=.1447,wi=.4),'H':dict(d=1,R=3.,rn=3.5,Tem=.25,V0=.2516,wi=.027)}
CH={'A':((14.,6000),(11.,3000),(9.,3000),(8.,3000),(7.2,3000),(6.4,4000),(5.7,16000)),'D':((45.,6000),(34.,3000),(27.,3000),(21.,4000),(17.8,16000),(16.,3000),(14.5,4000),(13.2,16000)),
'G':((28.,6000),(22.,3000),(18.,3000),(15.5,4000),(14.,16000),(12.8,3000),(11.8,4000),(11.,16000)),'H':((24.,6000),(19.,3000),(15.5,3000),(13.5,4000),(12.04,16000),(11.2,4000),(10.35,16000)),'GW':((4.,4000),(14.,16000)),'HW':((4.,4000),(12.04,16000))}
k,i=sys.argv[1],int(sys.argv[2]);b=B[k[0]];C,t=CH[k][i];race.R=b['R'];race.nui=b['rn']*race.cs/race.L;nul=C*b['V0']*race.cs**2/(race.nui*race.L**2)
l=race.line(f'r/Y{k}{i}',b['d'],nul,seed=600+20*list(CH).index(k)+i,t=t,Vw0=0 if 'W' in k else -1);wi={0:.003,1:.03,2:.4}[b['d']]
l=l.replace(f'wi={wi/1}',f"wi={b['wi']/4}").replace('clo=1','clo=2').replace('Tem=.2',f"Tem={b['Tem']}").replace('nem=12 nho=24','nem=48 nho=96').replace('tprof=1000','tprof=500')
if i: l=l.replace(' uni=1','')+f' from=r/Y{k}{i-1}.ck fnul=1'
l+=' wall=2400';assert f"wi={b['wi']/4}" in l and 'nem=48' in l and f"Tem={b['Tem']}" in l and f"R={b['R']}" in l
print(l) if len(sys.argv)>3 else os.execv('./cpic14d',['./cpic14d']+l.split())
