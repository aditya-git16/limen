"""go2.py KEY STAGE : one stage of the fresh loops of FORECAST_F. Physics code cpic14d unchanged. Prints the command if a third argument is given."""
import sys,os,race
B={'A':dict(d=1,R=10.,rn=3.,Tem=.2,V0=.2071,wi=.0375),'B':dict(d=2,R=10.,rn=3.,Tem=.2,V0=.1926,wi=.59),'C':dict(d=1,R=5.,rn=4.,Tem=.1,V0=.1018,wi=.03),'D':dict(d=2,R=3.,rn=4.,Tem=.2,V0=.2063,wi=.336)}
Cs={'A':(14.,10.,8.,6.7,5.7,3.6,8.),'B':(22.,15.,12.,10.3,8.9,5.7,12.),'C':(20.,12.5,10.2,7.5,5.6,3.1,10.2),'D':(45.,22.,17.8,15.3,13.2,7.5,17.8)}
ST=('h','g','U','m','L','E','W');Ts=(6000,3000,14000,3000,14000,8000,14000)
k,st=sys.argv[1],sys.argv[2];b=B[k];i=ST.index(st);race.R=b['R'];race.nui=b['rn']*race.cs/race.L;nul=Cs[k][i]*b['V0']*race.cs**2/(race.nui*race.L**2);seed=200+20*'ABCD'.index(k)+i
l=race.line(f'r/{k}{st}',b['d'],nul,seed=seed,t=Ts[i],Vw0=-1);wi={0:.003,1:.03,2:.4}[b['d']];l=l.replace(f'wi={wi/1}',f"wi={b['wi']}").replace('clo=1','clo=2').replace('Tem=.2',f"Tem={b['Tem']}")
if k=='C': l=l.replace('dr=.05 dt=.05','dr=.04 dt=.04')
if i: l=l.replace(' uni=1','')+f' from=r/{k}{ST[i-1]}.ck fnul=1'
l+=' wall=700';assert f"wi={b['wi']}" in l and f"R={b['R']}" in l
print(l) if len(sys.argv)>3 else os.execv('./cpic14d',['./cpic14d']+l.split())
