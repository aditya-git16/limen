from gum import *
q=np.load('br_d2_K16.npz');s=Box(2,rn=4.,nv=12,nl=3,npos=3);p=np.load('g_M2_C27.npz')['phi']
for n,nul in(('S1',.000645704),('S2',.000451299),('S3',.000260365)):
    o=gummel(s,p,nul,tmax=14.,nit=600,tol=2e-4);print(n,'nul %.6g V %+.4f D/L %.3f b %.3f ok %s cur %+.4f %.0fs'%(nul,o['V'],o['D'],o['b'],o['ok'],o['cur'],o['sec']),flush=True)
    if o['D']: p=o['phi']
