"""go4.py KEY STAGE : FORECAST_X4, four times the particles, otherwise go2.py's settings"""
import sys,os,race
B={'A':dict(d=1,R=10.,rn=3.,Tem=.2,V0=.2071,wi=.0375),'B':dict(d=2,R=10.,rn=3.,Tem=.2,V0=.1926,wi=.59),'C':dict(d=1,R=5.,rn=4.,Tem=.1,V0=.1018,wi=.03),'D':dict(d=2,R=3.,rn=4.,Tem=.2,V0=.2063,wi=.336)}
CH={'D':((45.,6000),(22.,3000),(17.8,28000)),'B':((22.,6000),(15.,3000),(12.,3000),(10.3,3000),(8.9,28000)),'A':((3.6,4000),(8.,28000)),'C':((3.1,4000),(10.2,28000))}
k,i=sys.argv[1],int(sys.argv[2]);b=B[k];C,t=CH[k][i];race.R=b['R'];race.nui=b['rn']*race.cs/race.L;nul=C*b['V0']*race.cs**2/(race.nui*race.L**2)
l=race.line(f'r/X{k}{i}',b['d'],nul,seed=400+20*'ABCD'.index(k)+i,t=t,Vw0=-1 if k in 'BD' else 0);wi={0:.003,1:.03,2:.4}[b['d']]
l=l.replace(f'wi={wi/1}',f"wi={b['wi']/4}").replace('clo=1','clo=2').replace('Tem=.2',f"Tem={b['Tem']}").replace('nem=12 nho=24','nem=48 nho=96').replace('tprof=1000','tprof=500')
if k=='C': l=l.replace('dr=.05 dt=.05','dr=.04 dt=.04')
if i: l=l.replace(' uni=1','')+f' from=r/X{k}{i-1}.ck fnul=1'
l+=' wall=2400';assert f"wi={b['wi']/4}" in l and 'nem=48' in l
print(l) if len(sys.argv)>3 else os.execv('./cpic14d',['./cpic14d']+l.split())
