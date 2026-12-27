/* Steady BGK electrons in columns, 0 < x < N dx, reservoir A exp(phi/Te) at x = N dx. Physics as ecol2.c of sprint 013 (redraw source nsrc, wall emits Gem half-Maxwellian Tem). Numerics new:
 - every level where the orbit type changes (wall, reservoir, each local minimum of phi) is an edge of an energy cell: the base mesh stays put, the cell holding the level is cut in two;
 - the transit time of a space cell is averaged exactly over the energy cell for phi linear in x: t = 2dx/sqrt(2 e/m) * sqrt-difference form, so flat floors give no spikes;
 - orbits closed in the column and wholly below the redraw zone get nothing here (flood.c fills the 2D hump). */
#include <math.h>
#include <string.h>
#define QM 1.75882001e11
#define NM 2048
#define NC_ 256
static inline double ex(double t){return 1/(1+t*(1+t*(.5+t*(1./6+t*(1./24)))));}
static inline double GG(double k1,double k2){ if(k1<=0&&k2<=0)return 0; if(k1>0&&k2>0){double a=sqrt(k1),b=sqrt(k2);return (a*a+a*b+b*b)/(a+b);} double k=k1>k2?k1:k2; return k*sqrt(k)/fabs(k1-k2); }
void columns(int M,int N,double dx,const double*phi,const double*nu,const double*nsrc,const double*Gem,double A,double Te,double Tem,const int*nb,double*NH,double*NC,double*HIT,double*BACK,const double*TH){
  double vt=sqrt(QM*Te),C=QM/(sqrt(2*M_PI)*vt),c0=2*dx/sqrt(2*QM)*(2./3); static _Thread_local double ed[NM],E[NM],wE[NM],eT[NM],eM[NM],G[2][NC_],em[NC_],Z[NC_]; static _Thread_local double tau[NM][NC_]; memset(NH,0,8L*M*N); memset(NC,0,8L*M*N); (void)TH;
#pragma omp parallel for schedule(dynamic,1)
  for(int m=0;m<M;m++){ const double*p=phi+m*(N+1),*src=nsrc+m*N; double*nh=NH+m*N,*nc=NC+m*N,hit=0,back=0; memset(Z,0,sizeof Z);
    double hi=p[0],lo=p[0]; for(int j=0;j<=N;j++){if(p[j]>hi)hi=p[j];if(p[j]<lo)lo=p[j];}
    double b[6]={-hi-1e-4,-p[N],-p[0],-lo,-lo+6*Tem,-lo+6*Tem+7*Te}; if(b[1]<b[0])b[1]=b[0]; if(b[2]<b[1])b[2]=b[1]; if(b[3]<b[2])b[3]=b[2];
    int k=0; ed[k++]=b[0]; for(int s=0;s<5;s++)for(int i=1;i<=nb[s];i++){double f=(double)i/nb[s],l=b[s+1]-b[s]; ed[k++]=(s==1||s==2)?b[s+1]-l*(1-f)*(1-f):(s==0||s==3)?b[s]+l*f*f:b[4]+l*f*(1+2*f)/3;}
    for(int s=0;s<5;s++){int e=0;for(int q=0;q<=s;q++)e+=nb[q];ed[e]=b[s+1];}
    for(int j=1;j<N;j++)if(p[j]<=p[j-1]&&p[j]<=p[j+1]){double z=-p[j];int i=k;if(z<=ed[0]||z>=ed[k-1])continue;while(ed[i-1]>z){ed[i]=ed[i-1];i--;}ed[i]=z;k++;}
    int NE=k-1; for(k=0;k<NE;k++){double l=ed[k],h=ed[k+1];wE[k]=h-l;E[k]=.5*(l+h);eT[k]=exp(-E[k]/Te);eM[k]=0;if(l<-p[0])l=-p[0];if(h>l)eM[k]=(exp(-(l+p[0])/Tem)-exp(-(h+p[0])/Tem))/wE[k];}
    for(int c=0;c<N;c++){em[c]=exp(-.5*(p[c]+p[c+1])/Te);G[0][c]=GG(ed[0]+p[c],ed[0]+p[c+1]);}
    for(k=0;k<NE;k++){double*g0=G[k&1],*g1=G[(k+1)&1],e=ed[k+1],w=2*wE[k]*C*eT[k]; for(int c=0;c<N;c++){g1[c]=GG(e+p[c],e+p[c+1]);double T=wE[k]>1e-13?c0*(g1[c]-g0[c])/wE[k]:0;tau[k][c]=T>0?T:0;Z[c]+=w*em[c]*tau[k][c];}}
    for(int c=0;c<N;c++)Z[c]=Z[c]>0?nu[c]*src[c]/(Z[c]/dx)*em[c]*C:0;
    for(k=0;k<NE;k++){ double w=wE[k],*T=tau[k],e=ed[k+1]-1e-12,q[NC_],S[NC_],av[NC_],r1[NC_],r2[NC_]; if(w<=1e-13)continue; int nz=0; for(int c=0;c<N;c++){double t=T[c],nt=nu[c]*t;q[c]=ex(nt);av[c]=nt>1e-5?(1-q[c])/nt:1-.5*nt;S[c]=Z[c]*eT[k]*t;r1[c]=av[c]*t/dx;r2[c]=(nt>1e-3?(1-av[c])/nt:.5)*t/dx;} (void)nz;
      int c=0; while(c<N){ if(e+p[c]<=0&&e+p[c+1]<=0){c++;continue;} int a=c; while(c+1<N&&e+p[c+1]>0)c++; int b_=c;c++; int wall=a==0&&e+p[0]>0,open=b_==N-1&&e+p[N]>0; double Fin=open?A*C*eT[k]:0,F;
        if(!wall&&!open&&nu[b_]<1.)continue;
        if(wall)F=0; else if(open){F=Fin;for(int i=b_;i>=a;i--)F=F*q[i]+S[i]*av[i];} else {double al=1,be=0;for(int i=a;i<=b_;i++){be=be*q[i]+S[i]*av[i];al*=q[i];}for(int i=b_;i>=a;i--){be=be*q[i]+S[i]*av[i];al*=q[i];}F=al<1-1e-12?be/(1-al):0;}
        for(int i=a;i<=b_;i++){nh[i]+=w*(F*r1[i]+S[i]*r2[i]);F=F*q[i]+S[i]*av[i];}
        if(open)F=Fin;
        for(int i=b_;i>=a;i--){nh[i]+=w*(F*r1[i]+S[i]*r2[i]);F=F*q[i]+S[i]*av[i];}
        if(wall){hit+=w*F;double g=Gem[m]*eM[k];if(g>0){F=g;for(int i=a;i<=b_;i++){nc[i]+=w*F*r1[i];F*=q[i];}if(!open){for(int i=b_;i>=a;i--){nc[i]+=w*F*r1[i];F*=q[i];}back+=w*F;}}}
      } }
    HIT[m]=hit;BACK[m]=back; } }
