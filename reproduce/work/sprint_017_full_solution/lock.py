"""lock.py FILE...  Fix forecasts before the runs that test them: hash + computer clock into ../LOCKS.log, file made read-only.
lock.py --check   Check every lock."""
import hashlib,os,sys,time
here=os.path.dirname(os.path.abspath(__file__));L=os.path.join(here,'LOCKS.log');h=lambda f:hashlib.sha256(open(f,'rb').read()).hexdigest()
if sys.argv[1]=='--check':
    bad=0
    for l in open(L):
        t,x,f=l.rstrip('\n').split('  ');ok=os.path.exists(os.path.join(here,f)) and h(os.path.join(here,f))==x;bad+=not ok;print('OK ' if ok else 'BAD',t,f)
    sys.exit(bad)
old=open(L).read() if os.path.exists(L) else ''
for f in sys.argv[1:]:
    r=os.path.relpath(os.path.abspath(f),here);assert '  '+r+'\n' not in old,f'{r} is locked already; write a new file'
    x=h(f);os.chmod(f,0o444);open(L,'a').write(f'{time.strftime("%Y-%m-%d %H:%M:%S")}  {x}  {r}\n');print(x,r)
