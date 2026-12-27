"""gow.py WALL STAGE : FORECAST_WALLS. Third argument: print only. Four times the particles; loss lowered 7% per stage."""
import sys,os,race
B={'I':dict(d=0,R=5.,Tem=.15,V0=.1991,wi=.003/4,C=9.,Ce=2.32,n=22),'J':dict(d=1,R=7.,Tem=.15,V0=.1550,wi=.033/4,C=24.,Ce=4.24,n=26),'K':dict(d=2,R=7.,Tem=.25,V0=.2416,wi=.47/4,C=40.,Ce=9.55,n=22)}
k=sys.argv[1];b=B[k]
if sys.argv[2]=='n': print(*range(b['n']+1));sys.exit()
i=int(sys.argv[2]);C=b['C']*.93**i;race.R=b['R'];race.nui=3.5*race.cs/race.L;nul=C*b['V0']*race.cs**2/(race.nui*race.L**2);t=6000 if i==0 else 3000 if C>2*b['Ce'] else 5000
l=race.line(f'r/W{k}{i}',b['d'],nul,seed=1700+40*'IJK'.index(k)+i,t=t,Vw0=-1 if i==0 else 0);wi={0:.003,1:.03,2:.4}[b['d']]
l=l.replace(f'wi={wi/1}',f"wi={b['wi']}").replace('clo=1','clo=2').replace('Tem=.2',f"Tem={b['Tem']}").replace('nem=12 nho=24','nem=48 nho=96').replace('tprof=1000','tprof=250')
if i: l=l.replace(' uni=1','')+f' from=r/W{k}{i-1}.ck fnul=1'
l+=' wall=1200';assert f"wi={b['wi']}" in l and f"R={b['R']}" in l and 'nem=48' in l and f"Tem={b['Tem']}" in l;print('C %.2f'%C,l) if len(sys.argv)>3 else os.execv('./cpic14d',['./cpic14d']+l.split())
