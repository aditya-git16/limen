from pathlib import Path
from math import fsum,isclose,isfinite,nan
import csv,hashlib,datetime
def voltage(r,p,d,mid):
    cells=[((a**(d+1)-b**(d+1))/(d+1),(x+y)/2)
           for b,a,x,y in zip(r,r[1:],p,p[1:]) if (a+b)/2>=mid]
    return p[0]-fsum(w*z for w,z in cells)/fsum(w for w,z in cells)
def profile(path):
    with open(path) as f:
        reader=csv.reader(f)
        assert next(reader)==['r','phi','phi_dip']
        return list(zip(*[list(map(float,row)) for row in reader]))
def main():
    limits=[];rows=[]
    for seed in [1921,1922,1931,1932]:
        d=1 if seed<1930 else 2
        R=4+2*d
        base=f'P{d+1}_v2.{seed}'
        log=Path(base+'.log').read_text().splitlines()
        assert 'charged field PASS' in log and log[-1]=='DONE'
        blocks=[list(map(float,x.split())) for x in log if x[0].isdigit()]
        length=29 if d==1 else 35
        assert len(blocks)==length
        start,target=(.001082,.0007003) if d==1 else (.001715,.0009595)
        for i,b in enumerate(blocks):
            expected=start if i<6 else target if i>=length-8 else start*.93**(1+(i-6)//3)
            assert b[0]==(i+1)*125000 and isclose(b[1],expected,rel_tol=1e-8)
        peaks=[max(b[j] for b in blocks) for j in range(6,11)]
        db,wp,wc,cf,err=peaks
        assert db<=.5 and max(wp,wc)<=.2 and cf<1 and err<1e-5
        limits.append([base,80000,int(blocks[-1][0]),*peaks])
        records=[];profiles=[]
        for t,(label,suf) in enumerate(zip(['full','first','second'],['','.first','.second'])):
            rec=next(l.split() for l in log if l.startswith(f'READ {t} '))
            n,m=map(int,rec[2:4])
            assert n==(375000 if t else 750000) and 0<=m<=n
            va,wa,vc,wc=map(float,rec[4:])
            r,p,q=profile(base+suf+'.profile.csv')
            assert len(r)==501 and all(abs(x-R-.06*j)<1e-12 for j,x in enumerate(r))
            eq=((R**(d+1)+(R+30)**(d+1))/2)**(1/(d+1))
            for val,arr,num in [(va,p,n),(vc,q,m)]:
                if num:
                    assert all(map(isfinite,arr)) and abs(arr[-1])<1e-8
                    assert abs(val-voltage(r,arr,d,R+15))<1e-8
            if m: assert abs(wc*m/n-wa)<1e-9
            rows.append([seed,label,m,n,m/n,vc,wc,va,wa,voltage(r,q,d,eq),voltage(r,p,d,eq)])
            profiles.append((p,q));records.append((n,m))
        for col in [0,1]:
            total,a,b=[v[col] for v in records];assert total==a+b
            if a and b:
                assert max(abs(z-(x*a+y*b)/total) for z,x,y in zip(*(p[col] for p in profiles)))<1e-8
    def table(head,data):
        print('|'+head+'|');print('|'+'---|'*len(head.split('|')))
        for row in data: print('|'+'|'.join(format(x,'.13g') if isinstance(x,float) else str(x) for x in row)+'|')
    print('# Blind radial v2 results\n\nLocked observations prepared',datetime.datetime.now(datetime.timezone.utc).isoformat())
    print("""
All four first attempts completed within limits. P2_v2 is the cylinder at R=6, P3_v2 the sphere at R=8. Independent 018 code with requested packet changes. Provisional finite-window measurements, no key access. Voltage is in Te/e. Each seed must meet share >0.5, conditional voltage error ≤0.04 and conditional width error ≤0.06.

## Run limits
""")
    table('Case.seed|Ions|Steps|Max dx/λ_em|Max ωdt total|Max ωdt emitted|Max CFL|Max charge residual (macros)',limits)
    print("""
Charged-shell and integer ledger assertions passed in every run. Entries are cumulative peaks at log precision. Mesh spacing 0.06, dt 0.008. See logs for core tests and 1000-unit blocks.

## Observations
""")
    table('Seed|Window|Dip steps|Steps read|Share|V dip|D/L dip|V all|D/L all|V equal-volume dip|V equal-volume all',rows)
    print("""
The scored V uses shell volumes and cell endpoint averages over centers at or beyond R+15. Dip columns include only times with an accepted dip. Whole-window width includes zeros. Equal-volume columns use the same cell-center mask with the cut replaced by [(R^(d+1)+(R+30)^(d+1))/2]^(1/(d+1)). Those columns are diagnostic only.

Full read is target time [2000,8000), halves [2000,5000) and [5000,8000). Each profile CSV contains r, unconditional mean potential and dip-conditioned mean potential. All 501 nodes are present. Profile-derived radial voltages and recombined half profiles were checked to 1e-8. The target counts as the last reduction and lasts 8000 total. The final factor enforces the exact packet target. For comparison use prediction interpolated to PIC nodes, raw and wall-relative, with no added score threshold.

## Frozen evidence SHA-256

```""")
    for f in sorted(Path('.').iterdir()):
        if f.is_file() and (f.name.startswith('P') or f.suffix in ['.c','.h','.diff','.sh'] or f.name in ['radial','tests','blind.py','adapt.py']):
            print(hashlib.sha256(f.read_bytes()).hexdigest(),f)
    print('```')
if __name__=='__main__':main()
