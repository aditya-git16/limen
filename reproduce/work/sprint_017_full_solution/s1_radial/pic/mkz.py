"""mkz.py: cpicz.c = cpic14d.c + one option. vfix=FILE (N+1 potentials at the mesh points) tfix=T: until time T the potential is held at the file's values, wall included; the particles move, collide, are lost and given back as usual. After T the field is free. Without vfix: the old program."""
s=open('cpic14d.c').read()
def R(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a);s=s.replace(a,b)
R("   field(Vw,Q);\n   if(nul>0)for","   field(Vw,Q);if(tn<tfix){Vw=VF[0];for(int j=0;j<=N;j++)V[j]=VF[j];for(int j=0;j<N;j++)E[j]=-(V[j+1]-V[j])/D[j];}\n   if(nul>0)for")
R(" double Qc[NM];\n"," double Qc[NM];static double VF[NM];double tfix=arg(c,v,\"tfix\",0);if(tfix>0){FILE*g=fopen(sarg(c,v,\"vfix\",\"\"),\"r\");if(!g)exit(11);for(int j=0;j<=N;j++)if(fscanf(g,\"%lf\",VF+j)!=1)exit(12);fclose(g);for(int j=0;j<=N;j++)V[j]=VF[j];for(int j=0;j<N;j++)E[j]=-(V[j+1]-V[j])/D[j];Vw=VF[0];if(nul>0)for(int j=0;j<=N;j++)Vs[j]=VF[j];jmin=0;for(int j=0;j<=N;j++)if(V[j]<V[jmin])jmin=j;}\n")
open('cpicz.c','w').write(s)
