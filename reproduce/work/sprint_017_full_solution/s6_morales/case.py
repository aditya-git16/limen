"""case.py: physical numbers of the paper -> code units. line(Tw,...) gives the arguments of one cpic14 run."""
import math
kB=1.380649e-23;e=1.602176634e-19;me=9.1093837e-31;eps=8.8541878e-12;amu=1.66053907e-27
Te=4.;n0=2e15;rw=.5e-3;Tg=300.;P=.01;MAr=39.948*amu/me
lD=math.sqrt(eps*Te/(n0*e));wpe=math.sqrt(n0*e*e/eps/me);R=rw/lD;TiT=kB*Tg/e/Te
lamD=1/(9.65e6*P/Tg)/lD
nuz_printed=22.59e11*Te**.59*math.exp(-17.44/Te)*P/Tg/wpe     # eq (5a) as printed
nuz_tenth=nuz_printed/10                                      # prefactor that the paper's own Fig. 2 and text need
Jr=n0*e*math.sqrt(Te*e/(2*math.pi*me));AR=6.0e5;Wf=4.5
gam=lambda T:AR*T*T*math.exp(-Wf*e/kB/T)/Jr                   # emission / random plasma-electron flux
J=lambda T:gam(T)/math.sqrt(2*math.pi);tem=lambda T:kB*T/e/Te
def line(name,Tw,mi=MAr,t=20000,seed=1,S=12,N=400,frm='',nz=nuz_tenth,fine=1,dts=1,nem=24,wi=.006,nho=32,extra='',lam=lamD,Ti=TiT,dr0=None):
    n=2.5066*J(Tw)/math.sqrt(tem(Tw));dr=min(.02,.42*math.sqrt(tem(Tw)/max(n,1)))/fine;dr=dr0 or dr;dt=min(.02,.17/math.sqrt(1+n))/dts
    dt=float('%.3g'%dt);tw=round(100/dt)*dt;ki=40
    s=f"{name} d=1 R={R:.6g} S={S} N={int(N*fine)} dr={dr:.4g} dt={dt:g} J={J(Tw):.6g} Tem={tem(Tw):.6g} TiT={Ti:.6g} mi={mi:.6g} cx=1 cxp=1 lamD={lam:.6g} nuz={nz*math.sqrt(MAr/mi):.5g} emx=8 resv=1 flo=5 t={t} tw={tw:.8g} tprof={10*tw:.8g} nem={nem} nho={nho} wi={wi} ki={ki} split=1 seed={seed}"
    return s+(f" from={frm}" if frm else " uni=1")+(" "+extra if extra else '')
if __name__=='__main__':
    print(f'lD {lD*1e3:.4f} mm  R/lD {R:.4f}  lam_c {lamD:.3f} lD  nuz printed {nuz_printed:.3e} tenth {nuz_tenth:.3e} w_pe  TiT {TiT:.5f} Jr {Jr:.1f} A/m2 mi {MAr:.0f} cs {1/math.sqrt(MAr):.5f}')
    for T in range(2000,2751,50): print(T,'gamma %.3f J %.4f Tem/Te %.5f'%(gam(T),J(T),tem(T)))
