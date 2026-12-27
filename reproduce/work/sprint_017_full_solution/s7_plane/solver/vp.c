/* Noise-free half slab: Vlasov-Poisson, f_hot, f_cold (emitted), f_ion on x (cells) by v. Units mm, ns, V, N0. float32, conservative 5th-order shifts. f stored [x][v]. */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
typedef float F; typedef int64_t I;
static void coef(double d,double*c){ /* new_i = sum_{k=-3..2} c[k+3] f[i+k]; shift by d in [0,1) to the right; mass flux from the 5th-order interpolated primitive */
  double w[5],p[6];const double X[6]={-3,-2,-1,0,1,2};double t=-d;
  for(int j=0;j<6;j++){double l=1;for(int m=0;m<6;m++)if(m!=j)l*=(t-X[m])/(X[j]-X[m]);p[j]=l;}
  for(int g=0;g<5;g++){double s=0;for(int j=g+1;j<6;j++)s+=p[j];w[g]=(g<3?1:0)-s;}
  for(int k=0;k<6;k++)c[k]=0;for(int g=0;g<5;g++){c[g+1]-=w[g];c[g]+=w[g];}c[3]+=1;}
#define PAD 160
#define GR 40
typedef struct{I M;double vm,dv,qm;F*f,*g;F*c;I*q;double*L;F*gl,*gr;double lost;I nr,*r0;double clip;}Sp; /* c: 6 coef rows by v; q: whole-cell shift by v; L: loss weights [2GR][M]; ranges of equal q */
static void setsp(Sp*s,I N,double dx,double dt){I M=s->M;s->dv=2*s->vm/M;s->c=malloc(6*M*4);s->q=malloc(M*8);s->L=calloc(2*GR*M,8);s->gl=malloc(GR*M*4);s->gr=malloc(GR*M*4);s->r0=malloc((M+1)*8);s->nr=0;s->g=malloc(N*M*4);s->clip=0;
  for(I j=0;j<M;j++){double v=-s->vm+(j+.5)*s->dv,u=v*dt/dx,c[6];I q=(I)floor(u);coef(u-q,c);s->q[j]=q;for(int k=0;k<6;k++)s->c[k*M+j]=c[k];if(j==0||q!=s->q[j-1])s->r0[s->nr++]=j;
    for(I m=-GR;m<GR;m++){double C=0;for(int k=0;k<6;k++)if(m-(k-3)+q>=0)C+=c[k];s->L[(m+GR)*M+j]=(m>=0)-C;}}s->r0[s->nr]=M;}
static void freesp(Sp*s){free(s->c);free(s->q);free(s->L);free(s->gl);free(s->gr);free(s->r0);free(s->g);}
static void kick(Sp*s,I N,const double*a,double dt,F*buf){I M=s->M;for(I i=0;i<N;i++){double u=a[i]*dt/s->dv,c[6];I q=(I)floor(u);coef(u-q,c);if(q>PAD-4){q=PAD-4;s->clip++;}if(q<-(PAD-4)){q=-(PAD-4);s->clip++;}
    memset(buf,0,PAD*4);memcpy(buf+PAD,s->f+i*M,M*4);memset(buf+PAD+M,0,PAD*4);const F*p=buf+PAD-q;F*restrict d=s->g+i*M;F c0=c[0],c1=c[1],c2=c[2],c3=c[3],c4=c[4],c5=c[5];
    for(I j=0;j<M;j++)d[j]=c0*p[j-3]+c1*p[j-2]+c2*p[j-1]+c3*p[j]+c4*p[j+1]+c5*p[j+2];}}
/* drift g -> f; fin: inflow at the wall (f value), 0 if none; returns number per area lost through the wall (outflow; inflow counted separately in *in) */
static double drift(Sp*s,I N,double dx,const F*fin,double*in,int mirl){I M=s->M;const F*g=s->g;
  for(I k=0;k<GR;k++)for(I j=0;j<M;j++){s->gr[k*M+j]=g[(N-1-k)*M+(M-1-j)];s->gl[k*M+j]=mirl?g[k*M+(M-1-j)]:j>=M/2?(fin?fin[j]:0):g[j];}
  #define ROW(m) ((m)<0?s->gl+(-1-(m))*M:(m)>=N?s->gr+((m)-N)*M:g+(m)*M)
  for(I i=0;i<N;i++){F*restrict d=s->f+i*M;for(I r=0;r<s->nr;r++){I a=s->r0[r],b=s->r0[r+1],q=s->q[a];const F*p0=ROW(i-3-q),*p1=ROW(i-2-q),*p2=ROW(i-1-q),*p3=ROW(i-q),*p4=ROW(i+1-q),*p5=ROW(i+2-q);const F*c=s->c;
      for(I j=a;j<b;j++)d[j]=c[j]*p0[j]+c[M+j]*p1[j]+c[2*M+j]*p2[j]+c[3*M+j]*p3[j]+c[4*M+j]*p4[j]+c[5*M+j]*p5[j];}}
  double lo=0,li=0;for(I m=-GR;m<GR;m++){const F*p=ROW(m);const double*L=s->L+(m+GR)*M;double x=0,y=0;for(I j=0;j<M/2;j++)x+=L[j]*p[j];for(I j=M/2;j<M;j++)y+=L[j]*p[j];lo+=x;li+=y;}
  *in=-li*s->dv*dx;return lo*s->dv*dx;}
static void dens(const Sp*s,I N,double*n){I M=s->M;for(I i=0;i<N;i++){double t=0;const F*p=s->f+i*M;for(I j=0;j<M;j+=64){F u=0;for(I k=j;k<j+64;k++)u+=p[k];t+=u;}n[i]=t*s->dv;}}
static void field(I N,double dx,double kq,const double*ni,const double*nh,const double*nc,const double*ex,double*phi,int per){double sg=0;for(I i=0;i<N;i++)sg+=nh[i]+nc[i]-ni[i]-ex[i];if(per)sg=0;
  double E=sg*dx*kq,p=0;phi[0]=0;for(I i=0;i<N;i++){double E1=E+kq*dx*(ni[i]+ex[i]-nh[i]-nc[i]);p-=.5*(E+E1)*dx;phi[i+1]=p;E=E1;}double m=0;for(I i=N/2+1;i<=N;i++)m+=phi[i];m/=N-N/2;for(I i=0;i<=N;i++)phi[i]-=m;}
/* P: parameters; see vp.py. st: in/out scalars. rec: per ion step sums. */
void run(F*fh,F*fc,F*fi,I N,const I*Ms,const double*P,I nion,I K,const F*Mh,const F*Me,const F*Mi,const double*ex,double*phi,double*phil,double*st,double*out,double*av){
  double dx=P[0],dt=P[1],kq=P[5],pe=P[6],gam=P[7],pi=P[8],pl=P[9],sml=P[10],eps=P[11],om=P[12],freeze=P[13],dti=dt*K;int per=P[14]>0;
  Sp h={.M=Ms[0],.vm=P[2],.qm=P[15],.f=fh},c={.M=Ms[1],.vm=P[3],.qm=P[15],.f=fc},s={.M=Ms[2],.vm=P[4],.qm=P[16],.f=fi};setsp(&h,N,dx,dt);setsp(&c,N,dx,dt);setsp(&s,N,dx,dti);
  I mx=h.M>c.M?h.M:c.M;if(s.M>mx)mx=s.M;F*buf=malloc((mx+2*PAD)*4),*fin=malloc(c.M*4);double*w=malloc(8*N*10),*nh=w,*nc=w+N,*n1=w+2*N,*n0=w+3*N,*ni=w+4*N,*a=w+5*N,*pm=malloc((N+1)*8),*hf=malloc(s.M*8);
  dens(&s,N,n1);for(I i=0;i<N;i++)n0[i]=av[4*(N+1)+i]>0?av[4*(N+1)+i]:n1[i];double nold[N];memcpy(nold,n0,8*N);double t=st[0],lost=st[1];dens(&h,N,nh);dens(&c,N,nc);
  for(I q=0;q<nion;q++){double sh=0,sc=0,se=0,mxc=0,mxe=0;memset(pm,0,(N+1)*8);double b=lost/K/(N*dx);
    for(I k=0;k<K;k++){double u=(double)k/K;for(I i=0;i<N;i++)ni[i]=n1[i]+(n1[i]-nold[i])*(u); /* ions extrapolated over their step */
      field(N,dx,kq,ni,nh,nc,ex,phi,per);for(I i=0;i<=N;i++){pm[i]+=phi[i];phil[i]+=sml*(phi[i]-phil[i]);}
      for(I i=0;i<N;i++)a[i]=h.qm*(phi[i+1]-phi[i])/dx;
      double in,lh,lc;kick(&h,N,a,dt,buf);lh=drift(&h,N,dx,0,&in,per);lh-=in;kick(&c,N,a,dt,buf);double em=gam*(1+eps*sin(om*t))*lh;for(I j=0;j<c.M;j++)fin[j]=em/dt*Me[j];lc=drift(&c,N,dx,per?0:fin,&in,per);sh+=lh;sc+=lc;se+=in;t+=dt;
      F g=1-pe;for(I i=0;i<N;i++){F*x=fh+i*h.M,*y=fc+i*c.M;double r=0;if(pe>0){double u1=0;for(I j=0;j<h.M;j+=64){F z=0;for(I m=j;m<j+64;m++)z+=x[m];u1+=z;}double u2=0;for(I j=0;j<c.M;j+=64){F z=0;for(I m=j;m<j+64;m++){z+=y[m];y[m]*=g;}u2+=z;}r=pe*(u1*h.dv+u2*c.dv);nc[i]=u2*c.dv*(1-pe);nh[i]=u1*h.dv*(1-pe)+r+b;F rr=r+b;for(I j=0;j<h.M;j++)x[j]=x[j]*g+rr*Mh[j];}
        if(nc[i]>mxc)mxc=nc[i];if(nc[i]+nh[i]>mxe)mxe=nc[i]+nh[i];}
      if(!(pe>0)){dens(&h,N,nh);dens(&c,N,nc);}
    }
    for(I i=0;i<=N;i++)pm[i]/=K; memcpy(nold,n1,8*N);
    double hit=0,leak=0;I d=0;{I j=1;while(j<N&&phil[j]<phil[0])j++;d=j>1&&j<N?j:0;}
    if(!freeze){for(I i=0;i<N;i++)a[i]=-s.qm*(pm[i+1]-pm[i])/dx;double in;kick(&s,N,a,dti,buf);hit=drift(&s,N,dx,0,&in,per);hit-=in;
      double bi=hit/(N*dx);for(I i=0;i<N;i++){F*x=fi+i*s.M;double n=0;for(I j=0;j<s.M;j++)n+=x[j];F r=pi*n*s.dv+bi,g=1-pi;for(I j=0;j<s.M;j++)x[j]=x[j]*g+r*Mi[j];}
      if(pl>0&&d){for(I i=0;i<d;i++){double y=phil[0]-.5*(phil[i]+phil[i+1]);if(y<=0)continue;double vs=sqrt(2*s.qm*y);F*x=fi+i*s.M;double l=0;for(I j=0;j<s.M;j++){double v=fabs(-s.vm+(j+.5)*s.dv),z=(vs-v)/s.dv+.5;if(z<=0)continue;if(z>1)z=1;double m=x[j]*z*pl;l+=m;x[j]-=m;}leak+=l*s.dv*dx;}
        F r=leak/((N-d)*dx);for(I i=d;i<N;i++){F*x=fi+i*s.M;for(I j=0;j<s.M;j++)x[j]+=r*Mi[j];}}
      dens(&s,N,n1);}
    lost=hit;double*o=out+10*q,top=-1e9;I jt=0;for(I i=0;i<=N;i++)if(i*dx>.5&&phil[i]>top){top=phil[i];jt=i;}o[0]=t;o[1]=pm[0];o[2]=hit/dti;o[3]=leak/dti;o[4]=d*dx;o[5]=sh/dti;o[6]=phil[0]-top;o[7]=mxc;o[8]=mxe;o[9]=jt*dx;
    st[2]+=sh;st[3]+=sc;st[4]+=se;st[5]+=hit;st[6]+=leak;
    for(I i=0;i<=N;i++)av[i]+=pm[i];for(I i=0;i<N;i++){av[(N+1)+i]+=nh[i];av[2*(N+1)+i]+=nc[i];av[3*(N+1)+i]+=n1[i];}}
  for(I i=0;i<N;i++)av[4*(N+1)+i]=nold[i];st[0]=t;st[1]=lost;st[7]+=h.clip+c.clip+s.clip;freesp(&h);freesp(&c);freesp(&s);free(buf);free(fin);free(w);free(pm);free(hf);}

/* test K6: ions alone in a fixed potential, no collisions; returns number lost at the wall */
double iontest(F*fi,I N,I M,double dx,double vm,double dt,double qm,const double*phi,I K){Sp s={.M=M,.vm=vm,.qm=qm,.f=fi};setsp(&s,N,dx,dt);F*buf=malloc((M+2*PAD)*4);double a[N],in,l=0;for(I i=0;i<N;i++)a[i]=-qm*(phi[i+1]-phi[i])/dx;for(I k=0;k<K;k++){kick(&s,N,a,dt,buf);l+=drift(&s,N,dx,0,&in,0)-in;}freesp(&s);free(buf);return l;}
