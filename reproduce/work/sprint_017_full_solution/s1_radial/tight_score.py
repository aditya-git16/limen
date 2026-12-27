"""Runs J and K against the tightly solved states (tight_*.txt). After the verdict; the verdict stays with the forecast curve."""
import re,numpy as np
W=open('judge_walls.txt').read().splitlines()
for k,ce in(('J',4.24),('K',9.55)):
    s=np.array([list(map(float,m)) for m in re.findall(r'([\d.]+):([\d.]+)/([+-][\d.]+)/([\d.]+)\(([+-][\d.]+)/([\d.]+)\)',next(q for q in W if q.startswith(k+':')))])[1:];s=s[s[:,1]>.5]
    print(k,'forecast curve: rms V %.4f D %.4f, inside %d of %d'%(np.sqrt(np.mean((s[:,2]-s[:,4])**2)),np.sqrt(np.mean((s[:,3]-s[:,5])**2)),(( abs(s[:,2]-s[:,4])<=.04)&(abs(s[:,3]-s[:,5])<=.06)).sum(),len(s)))
    for g in('std','fine'):
        t=np.array([[float(x) for x in m] for m in re.findall(r'C +([\d.]+) .*?again V (\S+) D/L (\S+) err',open(f'tight_{k}{g}.txt').read())]);t=t[t[:,2]>0][::-1];V=np.interp(s[:,0],t[:,0],t[:,1]);D=np.interp(s[:,0],t[:,0],t[:,2]);dv,dd=s[:,2]-V,s[:,3]-D
        print(' ',g,'rms V %.4f D %.4f, inside %d of %d | largest dV %.3f dD %.3f'%(np.sqrt((dv**2).mean()),np.sqrt((dd**2).mean()),((abs(dv)<=.04)&(abs(dd)<=.06)).sum(),len(s),abs(dv).max(),abs(dd).max()))
