/* wions.c: weighted test ions in a given potential. Same equations of motion, redraw and return rules as ions.c (sprint 015), less noise.
 Weight levels: 0 far; 1 after first entering x < xs (FN copies); 2 after a redraw in the dip box x < xd, y < yd (FD copies, each with its own new velocity).
 lifew : steady tallies (free, held, wall hits, side exits of held ions) and weighted snapshots every Ts.
 pairw : ions of the steady ensemble in phiP and phiM with common random numbers; an ion ends at the wall (returns are added by convolution in Python).
         With S = NULL: unit injection (births x > xrep, start spread evenly over the first time bin) in phiP only. SI. */
#include <stdint.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
typedef struct{uint64_t s;}R;
static inline uint64_t mx(uint64_t z){z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
static inline uint64_t sm(R*r){return mx(r->s+=0x9e3779b97f4a7c15ULL);}
static inline double U(R*r){return ((sm(r)>>12)+.5)*0x1p-52;}
static inline double G(R*r){double a=U(r),b=U(r);return sqrt(-2*log(a))*cos(2*M_PI*b);}
static inline R mk(uint64_t a,uint64_t b){R r;r.s=mx(a*0xd1342543de82ef95ULL+0x1234567ULL)^mx(b*0x2545F4914F6CDD1DULL+0x9E6C63D0876A9A35ULL);sm(&r);return r;}
static inline R child(R*r,int c){return mk(r->s,(uint64_t)c+77);}
#define STK 4096
#define CELLP(x,y,phi) double X=(x)/hx,Y=(y)<yJ?(y)/h1:J0+((y)-yJ)/h2;int I=(int)X,J=(int)Y;if(I>=NX)I=NX-1;if(J>=NY)J=NY-1;double hy=J<J0?h1:h2,fx=X-I,fy=Y-J;const double*q=phi+(long)I*M+J;
#define PUSHP(x,y,u,v) u-=qm*((q[M]-q[0])*(1-fy)+(q[M+1]-q[1])*fy)/hx*dt; v-=qm*((q[1]-q[0])*(1-fx)+(q[M+1]-q[M])*fx)/hy*dt; x+=u*dt;y+=v*dt; if(y<0){y=-y;v=-v;} if(y>=Ly){y=2*Ly-y-1e-12;v=-v;} if(x>=Lx){x=2*Lx-x-1e-12;u=-u;}
static inline int row(double y,double yJ,double h1,double h2,int J0,int NY){int k=y<yJ?(int)(y/h1):J0+(int)((y-yJ)/h2);return k<NY?k:NY-1;}
typedef struct{double x,y,u,v,z,next,t,ts,wt;R r;int lev,held;}P1;
int64_t lifeg(int geo,uint64_t seed,int64_t n,int FN,int FD,double xs,double xd,double yd,const double*phi,int NX,int NY,double hx,double h1,double h2,int J0,double dt0,double qm,double vt,double nu,double xrep,double w,double xh,double tmax,double xf,double*fO,double*hO,double*tO,double*side,double Ts,float*S,int64_t cap,float*E,double*tot){
  int M=NY+1,NT=omp_get_max_threads(); long sz=(long)(NX+1)*M; double Lx=NX*hx,yJ=J0*h1,Ly=yJ+(NY-J0)*h2; int64_t part=cap/NT,cnt[64]={0}; double sd=0,cp=0,ot=0;
#pragma omp parallel num_threads(NT) reduction(+:sd,cp,ot)
  { int th=omp_get_thread_num(); double*fr=calloc(sz,8),*he=calloc(sz,8),*hit=calloc(NY,8); P1*st=malloc(STK*sizeof(P1)); float*Q=S?S+6*part*th:0; int64_t ns=0;
  for(int64_t i=th;i<n;i+=NT){ int k=0; P1 p; p.r=mk(seed,i); p.x=xrep+(Lx-xrep)*(i+U(&p.r))/n; p.y=fmod(i*.6180339887498949+.5*U(&p.r)/n,1.);p.y=Ly*(geo?sqrt(p.y):p.y);p.z=0; p.u=vt*G(&p.r);p.v=vt*G(&p.r);if(geo)p.z=vt*G(&p.r);p.next=-log(U(&p.r))/nu;p.t=0;p.ts=Ts>0?Ts*U(&p.r):1e9;p.wt=1;p.lev=0;p.held=0; st[k++]=p;
    while(k){ p=st[--k];
      while(1){
        if(p.lev==0&&p.x<xs){ if(E){float*o=E+7*i;o[0]=p.x;o[1]=p.y;o[2]=p.u;o[3]=p.v;o[4]=1;o[5]=1;o[6]=0;} p.lev=1; p.wt/=FN; for(int c=1;c<FN;c++){P1 q=p;q.r=child(&p.r,c);q.next=p.t-log(U(&q.r))/nu;if(Ts>0)q.ts=p.t+Ts*U(&q.r);st[k++]=q;} }
        if(p.t>=p.next){ if(p.lev==1&&p.x<xd&&p.y<yd){ p.lev=2; p.wt/=FD; for(int c=1;c<FD;c++){P1 q=p;q.r=child(&p.r,c+100);q.u=vt*G(&q.r);q.v=vt*G(&q.r);if(geo)q.z=vt*G(&q.r);q.next=p.t-log(U(&q.r))/nu;if(Ts>0)q.ts=p.t+Ts*U(&q.r);st[k++]=q;} }
          p.u=vt*G(&p.r);p.v=vt*G(&p.r);if(geo)p.z=vt*G(&p.r);p.next=p.t-log(U(&p.r))/nu; }
        if(p.t>=p.ts){ p.ts+=Ts; if(Q&&ns<part){float*o=Q+6*ns;o[0]=p.x;o[1]=p.y;o[2]=p.u;o[3]=p.v;o[4]=p.wt;o[5]=p.lev;ns++;} }
        double dt=p.x>xf?4*dt0:dt0; CELLP(p.x,p.y,phi) double a=(1-fx)*(1-fy),b=(1-fx)*fy,c=fx*(1-fy),d=fx*fy,f=q[0]*a+q[1]*b+q[M]*c+q[M+1]*d; int hd=p.x<xh&&p.y<w&&.5*(p.u*p.u+p.v*p.v+p.z*p.z)/qm+f<0; if(hd&&!p.held)cp+=p.wt; if(!hd&&p.held){if(p.y>=w)sd+=p.wt;else ot+=p.wt;} p.held=hd;
        double*D=(hd?he:fr)+(long)I*M+J,e=dt*p.wt; D[0]+=a*e;D[1]+=b*e;D[M]+=c*e;D[M+1]+=d*e;
        if(geo){ p.u-=qm*((q[M]-q[0])*(1-fy)+(q[M+1]-q[1])*fy)/hx*dt; double vr=p.v-qm*((q[1]-q[0])*(1-fx)+(q[M+1]-q[M])*fx)/hy*dt,a_=p.y+vr*dt,b_=p.z*dt,R_=sqrt(a_*a_+b_*b_)+1e-30; p.v=(vr*a_+p.z*b_)/R_; p.z=(p.z*a_-vr*b_)/R_; p.x+=p.u*dt; p.y=R_; if(p.y>=Ly){p.y=2*Ly-p.y-1e-12;p.v=-p.v;} if(p.x>=Lx){p.x=2*Lx-p.x-1e-12;p.u=-p.u;} }
        else { PUSHP(p.x,p.y,p.u,p.v) } p.t+=dt; if(p.x<=0){hit[row(p.y,yJ,h1,h2,J0,NY)]+=p.wt;break;} if(p.t>tmax)break; } } }
  cnt[th]=ns;
#pragma omp for ordered schedule(static,1)
  for(int q=0;q<NT;q++){
#pragma omp ordered
  { for(long c=0;c<sz;c++){fO[c]+=fr[c];hO[c]+=he[c];} for(int c=0;c<NY;c++)tO[c]+=hit[c]; } }
  free(fr);free(he);free(hit);free(st); }
  side[0]=sd;side[1]=cp;side[2]=ot;(void)tot; int64_t k=cnt[0]; if(S)for(int t=1;t<NT;t++){memmove(S+6*k,S+6*part*t,24*cnt[t]);k+=cnt[t];} return k; }
