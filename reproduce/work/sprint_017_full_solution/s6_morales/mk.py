"""mk.py: lines of the rerun of Morales Crespo Fig. 7 at the ionisation rate AS PRINTED (nuz 8.641e-4 w_pe, ten times the earlier runs). All else as in LEV2.txt / NIGHT.txt of track 14."""
import case as c
L={'q2300':(2300,.02,'u2200',51),'q2200':(2200,.02,'u2150',52),'qn2300':(2300,.02,'n2300',53),'qn2500':(2500,.011,'n2500',54)}
def line(k,t=30000):
    T,dt,f,sd=L[k];tw=round(100/dt)*dt;return f"r/{k} d=1 R=1.50396 S=12 N=400 dr=0.0039 dt={dt} J={c.J(T):.6g} Tem={c.tem(T):.6g} TiT=0.006463 mi=72820.7 cx=1 cxp=1 lamD=9.35104 nuz={c.nuz_printed:.5g} emx=8 resv=1 flo=5 t={t} tw={tw:.8g} tprof={10*tw:.8g} nem=24 nho=32 wi=0.006 ki=40 split=1 seed={sd} from=r/start_{f}.ck wall=3000"
def pilot(n,nz,seed): return c.line('r/'+n,2300,mi=1836,t=8000,seed=seed,dr0=.0039,nz=nz)+' wall=900'
if __name__=='__main__':
    import sys
    print(line(sys.argv[1]) if sys.argv[1] in L else pilot(sys.argv[1],{'pt':c.nuz_tenth,'pp':c.nuz_printed}[sys.argv[1]],61))
