"""go.py NAME d nul seed from t : one run of the unchanged radial particle code (K 16), started from a checkpoint copied here"""
import sys,os,race
n,d,nul,seed,fr,t=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),sys.argv[5],float(sys.argv[6]);race.nui=4*race.cs/race.L
l=race.line('r/'+n,d,nul,seed=seed,t=t).replace(' uni=1','').replace('clo=1','clo=2')+f' from=r/{fr}.ck fnul=1 wall=1500'
print(l) if len(sys.argv)>7 else os.execv('./cpic14d',['./cpic14d']+l.split())
