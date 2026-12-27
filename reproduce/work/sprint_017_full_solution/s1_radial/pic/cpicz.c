// cpic.c  radial PIC (sphere d=2, cylinder d=1), own code for sprint 015 track 2.
// Units: length lambda_D(Nup,Te), time 1/w_pe(Nup), speed sqrt(Te/me), potential Te/e, density Nup.
// Mesh r_j = R + a j + b j^2. Linear (CIC) charge weighting, field = -dphi/dr constant in a cell (energy-conserving form).
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#define NM 4096
typedef struct {double *r,*v,*u,*w,*tb,*rb;int *c,*tag;int n,cap;} Sp;
static Sp em,ho,io,kid; static int d=2,N; static double R=7.766408045707236,S,ma,mb,dt=.01;
static double X[NM],D[NM],G[NM],V[NM],F[NM],E[NM],Qe[NM],Qh[NM],Qi[NM],Vol[NM],Ew;
static double A(double r){return d==0?1:d==1?r:r*r;}
static uint64_t rs[2];
static inline double U(void){uint64_t a=rs[0],b=rs[1];rs[0]=b;a^=a<<23;rs[1]=a^b^(a>>17)^(b>>26);return ((double)((rs[1]+b)>>11)+.5)/9007199254740992.;}
static void seed(uint64_t s){for(int i=0;i<2;i++){s+=0x9E3779B97F4A7C15ULL;uint64_t z=s;z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;rs[i]=z^(z>>31);}}
static double gau(void){return sqrt(-2*log(U()))*cos(2*M_PI*U());}
static double ray(double T){return sqrt(-2*T*log(U()));}
static double tang(double T){return d==0?0:d==1?sqrt(T)*gau():ray(T);}          // tangential speed of a Maxwellian
static inline int cell(double r){double q=r-R;int j=mb>0?(int)((sqrt(ma*ma+4*mb*q)-ma)/(2*mb)):(int)(q/ma);return j<0?0:j>=N?N-1:j;}
static void mesh(double a,double width,int n){ma=a;N=n;mb=(width-a*n)/((double)n*n);if(fabs(mb)<1e-12)mb=0;if(n>=NM||mb<0)exit(9);
  for(int j=0;j<=N;j++)X[j]=R+a*j+mb*j*(double)j;S=X[N];
  for(int j=0;j<N;j++){D[j]=X[j+1]-X[j];G[j]=d==0?1/D[j]:d==1?1/log(X[j+1]/X[j]):X[j]*X[j+1]/D[j];}
  for(int j=0;j<=N;j++)Vol[j]=A(X[j])*.5*((j?D[j-1]:0)+(j<N?D[j]:0));}
static void field(double Vw,const double*Q){ // phi(R)=Vw, phi(S)=0
  double c=0,s=0,g=0;for(int j=0;j<N;j++){c+=Q[j];F[j]=c;s+=c/G[j];g+=1/G[j];}
  double f0=(Vw-s)/g;V[N]=0;for(int j=N-1;j>=0;j--){F[j]+=f0;double z=F[j]/G[j];V[j]=V[j+1]+z;E[j]=z/D[j];}
  Ew=f0/A(R);}
static void add(Sp*s,double r,double v,double u,double w,int tag,double tb,double rb){
  if(s->n==s->cap){s->cap=s->cap?s->cap*2:4096;size_t m=s->cap;
   #define RA(p) s->p=realloc(s->p,m*sizeof*s->p)
   RA(r);RA(v);RA(u);RA(w);RA(c);RA(tag);RA(tb);RA(rb);}
  int i=s->n++;s->r[i]=r;s->v[i]=v;s->u[i]=u;s->w[i]=w;s->c[i]=cell(r);s->tag[i]=tag;s->tb[i]=tb;s->rb[i]=rb;}
static inline void del(Sp*s,int i){int k=--s->n;s->r[i]=s->r[k];s->v[i]=s->v[k];s->u[i]=s->u[k];s->w[i]=s->w[k];s->c[i]=s->c[k];s->tag[i]=s->tag[k];s->tb[i]=s->tb[k];s->rb[i]=s->rb[k];}
static inline void dep(double*Q,double r,int j,double w){double t=(r-X[j])/D[j];Q[j]+=w*(1-t);Q[j+1]+=w*t;}
// straight flight for time h; returns 0 inside, 1 wall, 2 outer
static inline int fly(double*r,double*v,double*u,double h){
  if(!d){*r+=h**v;return *r<=R?1:*r>=S?2:0;}
  double b=*r+h**v,c=h**u,rn=sqrt(b*b+c*c),i=1/rn;
  if(*r<R+3*ma&&*v<0){double p=*v**v+*u**u,q=*r**v,k=(*r-R)*(*r+R),D2=q*q-p*k;if(D2>=0&&k/(sqrt(D2)-q)<=h)return 1;}
  if(rn<=R)return 1; if(rn>=S)return 2;
  double nv=(b**v+c**u)*i;*u*=*r*i;*v=nv;*r=rn;return 0;}
static double maxC;static long nsub;
// place of a random held ion (potential minimum if there is none); mv: move ion i there
static double pick(Sp*s,int i,int jm,int mv){double r=X[jm];for(int q=0;q<20000;q++){int k=(int)(U()*s->n);if(k!=i&&s->tag[k]>0){r=s->r[k];break;}}if(r<=R)r=R*(1+1e-9);if(mv){s->r[i]=r;s->c[i]=cell(r);}return r;}
// one step of length h. acc = charge/mass. Particles that would cross more than one cell are sub-stepped (KDK, field frozen), so CFL<1 always.
static inline int step1(Sp*s,int i,double h,double acc){
  double r=s->r[i],v=s->v[i],u=s->u[i];int j=s->c[i];
  double v1=v+acc*h*E[j];
  if((v1*v1+u*u)*h*h<D[j]*D[j]*.98){int k=fly(&r,&v1,&u,h);if(k)return k;s->r[i]=r;s->v[i]=v1;s->u[i]=u;s->c[i]=cell(r);return 0;}
  v+=.5*acc*h*E[j];double rem=h;nsub++;int guard=0;
  while(rem>0){double sp=sqrt(v*v+u*u)+fabs(acc*E[j])*rem,tau=.9*D[j]/sp;if(j&&D[j-1]<D[j])tau*=D[j-1]/D[j];if(tau>rem)tau=rem;
    v+=.5*acc*tau*E[j];double c=sqrt(v*v+u*u)*tau/D[j];if(c>maxC)maxC=c;
    int k=fly(&r,&v,&u,tau);if(k)return k;j=cell(r);v+=.5*acc*tau*E[j];rem-=tau;if(rem<1e-14*h)rem=0;if(++guard>10000)exit(8);}
  s->r[i]=r;s->v[i]=v-.5*acc*h*E[j];s->u[i]=u;s->c[i]=j;return 0;}
// newborn: born f*h before the end of the step
static int born(Sp*s,double r,double v,double u,double w,int tag,double tb,double f,double h,double acc){
  int j=cell(r);double a=acc*E[j],vd=v+.5*a*f*h,rem=f*h;r=r<=R?R*(1+1e-15):r>=S?S*(1-1e-15):r;
  while(rem>0){double sp=sqrt(vd*vd+u*u)+1e-30,t=.9*D[j]/sp;if(j&&D[j-1]<D[j])t*=D[j-1]/D[j];if(t>rem)t=rem;int k;
    if(vd>0||r>R+1e-9){k=fly(&r,&vd,&u,t);}else return 1; if(k)return k;rem-=t;if(rem<1e-14*h)rem=0;j=cell(r);}
  add(s,r,vd+.5*a*(f*h-h),u,w,tag,tb,r);return 0;}
#include "tests.h"
typedef struct {double t;long k;uint64_t rs[2];double cum[16];double peakR,wpm,mC,bal,sup0;int N,d;double a,w;} Hd;
static Hd H;static double*EX=0;
static void ck(const char*fn,int save){FILE*f=fopen(fn,save?"wb":"rb");if(!f){perror(fn);exit(7);}
 #define IO(p,m) do{size_t nn_=(m);if(nn_&&(save?fwrite(p,sizeof*(p),nn_,f):fread(p,sizeof*(p),nn_,f))!=nn_)exit(6);}while(0)
 if(save){H.rs[0]=rs[0];H.rs[1]=rs[1];}
 IO(&H,1);if(!save){d=H.d;mesh(H.a,H.w,H.N);rs[0]=H.rs[0];rs[1]=H.rs[1];}
 IO(V,N+1);IO(E,N);IO(Qe,N+1);IO(Qh,N+1);IO(Qi,N+1);
 Sp*L[3]={&em,&ho,&io};for(int s=0;s<3;s++){Sp*q=L[s];int n=q->n;IO(&n,1);if(!save){q->n=0;q->cap=n+1024;size_t m=q->cap;
   #define MA(p) q->p=malloc(m*sizeof*q->p)
   MA(r);MA(v);MA(u);MA(w);MA(c);MA(tag);MA(tb);MA(rb);q->n=n;}
  IO(q->r,n);IO(q->v,n);IO(q->u,n);IO(q->w,n);IO(q->c,n);IO(q->tag,n);IO(q->tb,n);IO(q->rb,n);}
 if(EX){IO(EX,NM);}
 fclose(f);}
static double arg(int c,char**v,const char*k,double def){size_t n=strlen(k);for(int i=2;i<c;i++)if(!strncmp(v[i],k,n)&&v[i][n]=='=')return atof(v[i]+n+1);return def;}
static const char*sarg(int c,char**v,const char*k,const char*def){size_t n=strlen(k);for(int i=2;i<c;i++)if(!strncmp(v[i],k,n)&&v[i][n]=='=')return v[i]+n+1;return def;}
int main(int c,char**v){
 if(c<2)return 1; if(!strcmp(v[1],"test"))return tests();
 // run: cpic NAME key=value ...  files NAME.ck NAME.csv NAME.prof.csv NAME.birth.csv
 char fk[300],fc[300],fp[300],fb[300];snprintf(fk,300,"%s.ck",v[1]);snprintf(fc,300,"%s.csv",v[1]);snprintf(fp,300,"%s.prof.csv",v[1]);snprintf(fb,300,"%s.birth.csv",v[1]);
 R=arg(c,v,"R",R);double J=arg(c,v,"J",1),Ti=arg(c,v,"TiT",arg(c,v,"Ti",.08)/3),Tm=arg(c,v,"Tem",.2/3),mi=arg(c,v,"mi",459),nuf=arg(c,v,"cx",1),Vw=arg(c,v,"V",-20./3),tend=arg(c,v,"t",100),wall=arg(c,v,"wall",245),tw=arg(c,v,"tw",20),tprof=arg(c,v,"tprof",400);
 int nem=arg(c,v,"nem",8),nho=arg(c,v,"nho",48),kh=arg(c,v,"kh",4),ki=arg(c,v,"ki",10);double wi=arg(c,v,"wi",.5),rcl=arg(c,v,"cloud",0),wcl=arg(c,v,"wcl",.5);
 int spl=arg(c,v,"split",1),pdip=arg(c,v,"pdip",0);double ionv=arg(c,v,"ionv",1);double puf=arg(c,v,"puff",1),tpf=arg(c,v,"tpuff",0);double vti=sqrt(Ti/mi),lam=arg(c,v,"lam",5)*R,nu=4.2*vti/lam*nuf,il=nuf/lam;dt=arg(c,v,"dt",.01);int bc=arg(c,v,"bc",0),cap=arg(c,v,"cap",0);double M=arg(c,v,"M",1),hh=arg(c,v,"h",1),Nh=arg(c,v,"hold",0),th=arg(c,v,"thold",0),tr=arg(c,v,"tramp",1),nut=arg(c,v,"nut",1),nue=arg(c,v,"nue",0),wb=arg(c,v,"births",0),rise=arg(c,v,"rise",1);double Cw=arg(c,v,"flo",0),lamD=arg(c,v,"lamD",0),nuz=arg(c,v,"nuz",0),emx=arg(c,v,"emx",0),Vinit=arg(c,v,"Vw0",0);double nul=arg(c,v,"nul",0);int clo=arg(c,v,"clo",0);static double Vs[NM];double rdip=0,sred=0;int cxp=arg(c,v,"cxp",0),resv=arg(c,v,"resv",0),uni=arg(c,v,"uni",0);long nion=0;double nui=arg(c,v,"nui",0);int jmin=0;if(nul>0)EX=Vs;const char*from=sarg(c,v,"from","");
 FILE*t=fopen(fk,"rb");int fresh=!t;if(t)fclose(t);
 if(!fresh)ck(fk,0);
 else if(*from){double*ex=EX;if(!arg(c,v,"fnul",0))EX=0;ck(from,0);EX=ex;for(int j=0;j<=N;j++)Vs[j]=V[j];{double ud=H.cum[13];memset(H.cum,0,sizeof H.cum);H.cum[13]=ud;}H.wpm=H.mC=H.bal=0;H.t=0;H.k=0;seed(1760+1000003*(uint64_t)arg(c,v,"seed",1));
   for(int i=0;i<io.n;i++)if(io.tag[i]>0){io.tag[i]=1000;io.tb[i]=0;}
   for(int i=0;i<io.n;i++){io.v[i]*=ionv;io.u[i]*=ionv;}H.cum[13]*=ionv;
   if(rcl>1){ // filled cloud of the flat-cloud theory: n = n0 (rc/R)^d (R/r)^d , n0 = planar marginal flux / mean emitted speed; neutral pairs
     double n0=.65371/sqrt(2*Tm/M_PI),tot=n0*pow(rcl,d)*A(R)*(rcl-1)*R;long m=tot/wcl;
     for(long i=0;i<m;i++){double r=R+(rcl-1)*R*U();add(&io,r,gau()*vti,tang(Ti/mi),wcl,1000,0,r);add(&em,r,ray(Tm),tang(Tm),wcl,0,0,r);}}}
 else{ d=arg(c,v,"d",2);mesh(arg(c,v,"dr",.0129),(arg(c,v,"S",8)-1)*R,arg(c,v,"N",500));seed(1760+1000003*(uint64_t)arg(c,v,"seed",1));memset(&H,0,sizeof H);H.N=N;H.d=d;H.a=ma;H.w=S-R;
   double rsn=1.7*R,cs=sqrt(1/mi);double cum=0,fl=.6065*pow(rsn,d);
   if(uni){Vw=Vinit;for(int j=0;j<N;j++){double m=.5*(X[j]+X[j+1]);cum+=A(m)*D[j]/wi;while(cum>1){cum-=1;double r=X[j]+U()*D[j];add(&io,r,vti*gau(),tang(Ti/mi),wi,0,0,r);add(&ho,r,gau(),tang(1),wi,0,0,r);}}}
   else for(int j=0;j<N;j++)for(int q=0;q<4;q++){double r=X[j]+D[j]*(q+.5)/4,ph,vel;
     if(r>rsn){double lo=-.5,hi=0;for(int i=0;i<60;i++){double m=.5*(lo+hi);if(exp(m)*sqrt(-2*m)*A(r)>fl)lo=m;else hi=m;}ph=lo;vel=sqrt(-2*ph);}
     else{double x=(rsn-r)/(rsn-R);ph=-.5+(Vw+.5)*pow(x,1.33);vel=sqrt(-2*ph);}
     double n=fl/A(r)/vel;if(r>rsn)n=exp(ph);
     cum+=n*A(r)*D[j]/4/wi;while(cum>1){cum-=1;add(&io,r,-vel*cs+vti*gau(),tang(Ti/mi),wi,0,0,r);if(r>rsn)add(&ho,r,gau(),tang(1),wi,0,0,r);}}
   for(int i=0;i<io.n;i++)dep(Qi,io.r[i],io.c[i],io.w[i]);for(int i=0;i<ho.n;i++)dep(Qh,ho.r[i],ho.c[i],ho.w[i]);
   double Q[NM];for(int j=0;j<=N;j++)Q[j]=Qi[j]-Qh[j];field(Vw,Q);H.cum[13]=uni?0:fl*cs/A(S);}
 double wem=J*A(R)*dt/nem,who=A(S)*dt*kh*hh/sqrt(2*M_PI)/nho,Tb=.15;
 FILE*fo=fopen(fc,fresh?"w":"a"),*pf=fopen(fp,fresh?"w":"a"),*bf=fopen(fb,fresh?"w":"a");
 if(fresh){fprintf(fo,"t,Ew,phimin,rmin,G,ret,Jhot,Jion,Jiond,Ncl,ud,birth,lossw,losso,rfoot,rhalf,Eout,phirms,Gout,nem,nho,nio,drl,drlall,wpdt,cfl,sub,bal,feed%s\n",Cw>0?",Vw,phiR2,niz,nS":"");
   fprintf(pf,"t,r,phi,nem,nhot,nion,ncloud\n");fprintf(bf,"t0,rb,fate,life,resets\n");}
 for(int j=0;j<=N;j++)if(V[j]<V[jmin])jmin=j;
 if(Cw>0)Vw=V[0];if(fresh&&!*from&&!uni)H.peakR=0; // floating wall: capacitance Cw per area; V[0] in the checkpoint is the wall potential
 long nw=lround(tw/dt),np=lround(tprof/tw);clock_t c0=clock();struct timespec w0,w1;clock_gettime(CLOCK_MONOTONIC,&w0);
 static double P[5][NM],Pt,Mo[5][NM];char fm_[300];snprintf(fm_,300,"%s.mom.csv",v[1]);FILE*mf=fopen(fm_,H.k?"a":"w");if(!H.k)fprintf(mf,"t,r,n,G,nv2,nu2,nE\n");
 // cum: 0 emitted wt,1 returned,2 em out,3 hot in,4 hot wall,5 hot out,6 ion in,7 ion wall,8 ion out,9 births,10 loss wall tagged,11 loss outward tagged,12 ion wall cold(tagged)
 #define C H.cum
 double Qc[NM];static double VF[NM];double tfix=arg(c,v,"tfix",0);if(tfix>0){FILE*g=fopen(sarg(c,v,"vfix",""),"r");if(!g)exit(11);for(int j=0;j<=N;j++)if(fscanf(g,"%lf",VF+j)!=1)exit(12);fclose(g);for(int j=0;j<=N;j++)V[j]=VF[j];for(int j=0;j<N;j++)E[j]=-(V[j+1]-V[j])/D[j];Vw=VF[0];if(nul>0)for(int j=0;j<=N;j++)Vs[j]=VF[j];jmin=0;for(int j=0;j<=N;j++)if(V[j]<V[jmin])jmin=j;}
 if(H.k==0){double z=0;for(int i=0;i<em.n;i++)z-=em.w[i];for(int i=0;i<ho.n;i++)z-=ho.w[i];for(int i=0;i<io.n;i++)z+=io.w[i];H.sup0=z;}
 int j2=0;while(X[j2]<2*R)j2++;
 while(H.t<tend-1e-9){
  double c1[16];memcpy(c1,C,sizeof c1);double aE=0,aV=0,aV2=0,ar=0,aNc=0,aQc=0,af=0,ah=0,aO=0,aW=0,a2=0;long ns0=nsub;double mxd=0,mxa=0,mxw=0;
  for(long q=0;q<nw;q++,H.k++){
   double tn=H.k*dt;
   // emitted
   for(int i=0;i<em.n;){int k=step1(&em,i,dt,-1);if(k){C[k]+=em.w[i];del(&em,i);}else i++;}
   if(J>0)for(int i=0;i<nem;i++){double w=wem,vn;if(emx>0){double e=(i&1)?emx*U():-log(U());double p=exp(-e);w=wem*p/(.5*p+(e<emx?.5/emx:0));vn=sqrt(2*Tm*e);}else vn=ray(Tm);
      C[0]+=w;int k=born(&em,R,vn,tang(Tm),w,0,tn,(i+U())/nem,dt,-1);if(k)C[k]+=w;}
   if(nue>0){double x=em.n*nue*dt;int m=(int)x;if(U()<x-m)m++;for(int q=0;q<m;q++){int i=(int)(U()*em.n);if(V[em.c[i]]<Vw*.5){em.v[i]=sqrt(Tm)*gau();em.u[i]=tang(Tm);}}}
   memset(Qe,0,(N+1)*sizeof(double));for(int i=0;i<em.n;i++)dep(Qe,em.r[i],em.c[i],em.w[i]);
   if(H.k%kh==0){double h=dt*kh;
    for(int i=0;i<ho.n;){int k=step1(&ho,i,h,-1);if(k){C[3+k]+=ho.w[i];del(&ho,i);}else i++;}
    if(nuz>0){double pz=nuz*h,x=ho.n*pz;int m=(int)x;if(U()<x-m)m++;int n0=ho.n;for(int q=0;q<m;q++){int i=(int)(U()*n0);double r=ho.r[i],w=ho.w[i];add(&ho,r,gau(),tang(1),w,0,tn,r);add(&io,r,vti*gau(),tang(Ti/mi),w,V[ho.c[i]]<fmin(Vw,0)?1:0,tn,r);dep(Qi,r,cell(r),w);C[15]+=w;nion++;}}
    for(int i=0;i<nho;i++){double u=tang(U()<.5?Tb:1),f1=exp(-.5*u*u),f2=exp(-.5*u*u/Tb)/(d==1?sqrt(Tb):Tb),w=d?who*f1/(.5*f1+.5*f2):who;C[3]+=w;int k=born(&ho,S,-ray(1),u,w,0,tn,(i+U())/nho,h,-1);if(k)C[3+k]+=w;}
    memset(Qh,0,(N+1)*sizeof(double));for(int i=0;i<ho.n;i++)dep(Qh,ho.r[i],ho.c[i],ho.w[i]);}
   if(H.k%ki==0){double h=dt*ki,vcut=cxp?-1e9:Cw>0&&Vw>-.05?-1e9:Vw*.5;
    if(nul>0){int j=1;while(j<N&&Vs[j]<Vs[0])j++;rdip=j>1?X[j]:0;if(clo==2&&rdip>S-3)rdip=0;sred+=rdip;}
    for(int i=0;i<io.n;){int k=step1(&io,i,h,1/mi);
     if(k==2&&clo){k=0;io.r[i]=S*(1-1e-12);io.v[i]=-fabs(io.v[i]);io.c[i]=N-1;}
     if(!k&&rdip>0&&io.r[i]<rdip&&U()<nul*h){double y=U();io.r[i]=d==0?rdip+y*(S-rdip):d==1?sqrt(rdip*rdip+y*(S*S-rdip*rdip)):cbrt(rdip*rdip*rdip+y*(S*S*S-rdip*rdip*rdip));if(io.r[i]>=S)io.r[i]=S*(1-1e-12);io.c[i]=cell(io.r[i]);io.v[i]=vti*gau();io.u[i]=tang(Ti/mi);io.tag[i]=0;C[14]+=0;}
     if(k==1&&clo==2){C[7]+=io.w[i];C[14]+=io.w[i];double q_=rdip>0?rdip:R;double y=U();io.r[i]=d==0?q_+y*(S-q_):d==1?sqrt(q_*q_+y*(S*S-q_*q_)):cbrt(q_*q_*q_+y*(S*S*S-q_*q_*q_));if(io.r[i]>=S)io.r[i]=S*(1-1e-12);io.c[i]=cell(io.r[i]);io.v[i]=vti*gau();io.u[i]=tang(Ti/mi);io.tag[i]=0;k=0;}
     if(k){C[6+k]+=io.w[i];if(io.tag[i]>0){C[9+k]+=io.w[i];if(wb&&io.tag[i]<1000)fprintf(bf,"%.6g,%.5g,%d,%.5g,%d\n",io.tb[i],io.rb[i]/R,k,tn-io.tb[i],io.tag[i]-1);}del(&io,i);continue;}
     if(cxp==2){if(U()<1-exp(-nui*h)){io.v[i]=vti*gau();io.u[i]=tang(Ti/mi);io.tag[i]=V[io.c[i]]<fmin(Vw,0);if(io.tag[i])C[9]+=io.w[i];}}
     else if(cxp){double vi=io.v[i],ui=io.u[i],gm=sqrt(vi*vi+ui*ui)+6*vti;if(U()<1-exp(-gm*h/lamD)){double a=vti*gau(),b=vti*gau(),z=vti*M_SQRT2*gau();double b2=d==2?vti*gau():0,g=sqrt((vi-a)*(vi-a)+(ui-b)*(ui-b)+(d==2?b2*b2:z*z));if(U()*gm<g){io.v[i]=a;io.u[i]=d==2?sqrt(b*b+b2*b2):b;io.tag[i]=V[io.c[i]]<fmin(Vw,0);if(io.tag[i])C[9]+=io.w[i];}}}
     else if(nuf>0){double sp=sqrt(io.v[i]*io.v[i]+io.u[i]*io.u[i]),ra=sp*il;if(ra<nu)ra=nu;if(io.tag[i])ra*=nut;if(puf>1&&tn<tpf&&!io.tag[i]&&V[io.c[i]]<(pdip?Vw:vcut))ra*=puf;
      if(U()<1-exp(-ra*h)){io.v[i]=vti*gau();io.u[i]=tang(Ti/mi);
       if(V[io.c[i]]<vcut){if(!io.tag[i]){if(cap&&V[jmin]<Vw-.1*Ti)pick(&io,i,jmin,1);io.tag[i]=1;io.tb[i]=tn;io.rb[i]=io.r[i];C[9]+=io.w[i];
         if(spl>1&&io.w[i]>.9*wi){io.w[i]/=spl;for(int z=1;z<spl;z++){double rr=io.r[i];if(cap&&V[jmin]<Vw-.1*Ti)rr=pick(&io,i,jmin,0);add(&kid,rr,vti*gau(),tang(Ti/mi),io.w[i],1,tn,rr);}}}else if(io.tag[i]!=1000&&io.tag[i]<999)io.tag[i]++;}
       else if(io.tag[i]){C[11]+=io.w[i];if(wb&&io.tag[i]<1000)fprintf(bf,"%.6g,%.5g,3,%.5g,%d\n",io.tb[i],io.rb[i]/R,tn-io.tb[i],io.tag[i]-1);io.tag[i]=0;}}}
     i++;}
    for(int i=0;i<kid.n;i++)add(&io,kid.r[i],kid.v[i],kid.u[i],kid.w[i],kid.tag[i],kid.tb[i],kid.rb[i]);kid.n=0;
    // held content: add where electrons outnumber ions near the potential minimum, or take out at random
    if(Nh>0&&tn<th){double z=0,Nt=Nh*fmin(1,tn/tr)*A(R);for(int i=0;i<io.n;i++)if(io.tag[i])z+=io.w[i];
      if(z<Nt&&V[jmin]<Vw-.02*Tm){double cum[NM],tot=0;for(int j=0;j<=N;j++){double q=Qe[j]-Qi[j];if(j&&V[j]<V[jmin]+rise*Tm&&V[j]<Vw+Tm&&(j<=jmin+2||V[j]<=Vw+Tm)&&q>0)tot+=q;cum[j]=tot;}
        double x=fmin(Nt-z,tot*h/50)/wcl;int m=(int)x;if(U()<x-m)m++;for(int q=0;q<m;q++){double y=U()*tot;int j=0;while(j<N&&cum[j]<=y)j++;double rr=X[j]+(U()-.5)*(j<N?D[j]:D[N-1]);if(rr<=R)rr=R+1e-9;add(&io,rr,vti*gau(),tang(Ti/mi),wcl,1000,tn,rr);C[14]+=wcl;}}
      else if(z>Nt){double x=z-Nt;for(int q=0;q<100000&&x>0;q++){int i=(int)(U()*io.n);if(!io.tag[i])continue;if(io.w[i]>x&&U()>x/io.w[i])break;x-=io.w[i];C[14]-=io.w[i];del(&io,i);}}}
    // inflow: Maxwellian of density 1 moving inward with drift ud = measured ion current to the wall / S^d (smoothed over 500)
    double gi=(C[7]-C[12])/h;C[12]=C[7];if(resv){static double z0=-1;if(z0<0)z0=C[15];gi-=(C[15]-z0)/h;z0=C[15];double q=0,vv=0;for(int j=N-12;j<N;j++){q+=Qe[j];vv+=Vol[j];}H.peakR+=(q/vv-H.peakR)*h/200;}
    C[13]+=(gi/A(S)/(resv?1+H.peakR:1)-C[13])*h/500;double ud=C[13]/vti,Fi=vti*(exp(-.5*ud*ud)/sqrt(2*M_PI)+.5*ud*(1+erf(ud/sqrt(2))));
    if(bc)Fi=M/sqrt(mi);if(resv)Fi*=1+H.peakR;if(clo)Fi=0;double x=Fi*A(S)*h/wi;int m=(int)x;if(U()<x-m)m++;for(int i=0;i<m;i++){C[6]+=wi;double vn;do vn=ud+(8+ud)*0+gau();while(vn<=0);for(double top=ud+4.5;U()*top>vn;)do vn=ud+gau();while(vn<=0);
     int k=born(&io,S,bc?-M/sqrt(mi):-vti*vn,bc?0:tang(Ti/mi),wi,0,tn,U(),h,1/mi);if(k)C[6+k]+=wi;}
    memset(Qi,0,(N+1)*sizeof(double));memset(Qc,0,(N+1)*sizeof(double));for(int i=0;i<io.n;i++){dep(Qi,io.r[i],io.c[i],io.w[i]);if(io.tag[i])dep(Qc,io.r[i],io.c[i],io.w[i]);}}
   double Q[NM],tot=0;for(int j=0;j<=N;j++){Q[j]=Qi[j]-Qe[j]-Qh[j];tot+=Q[j];}
   if(Cw>0){static double q0,qi,qh;static int on;if(!on){q0=C[0]-C[1];qi=C[7];qh=C[4];on=1;}Vw+=((C[0]-C[1]-q0)+(C[7]-qi)-(C[4]-qh))/(Cw*A(R));q0=C[0]-C[1];qi=C[7];qh=C[4];aW+=Vw;}
   field(Vw,Q);if(tn<tfix){Vw=VF[0];for(int j=0;j<=N;j++)V[j]=VF[j];for(int j=0;j<N;j++)E[j]=-(V[j+1]-V[j])/D[j];}
   if(nul>0)for(int j=0;j<=N;j++)Vs[j]=H.k?Vs[j]+(V[j]-Vs[j])*dt/50:V[j];
   int jm=0;double xa=0,xw=0;for(int j=0;j<=N;j++){if(V[j]<V[jm])jm=j;double ne=Qe[j]/Vol[j],z=D[j<N?j:N-1]*D[j<N?j:N-1]*ne/Tm;if(z>xa)xa=z;double w=ne+Qh[j]/Vol[j];if(w>xw)xw=w;}
   jmin=jm;double z0=0;for(int j=0;j<8;j++){double z=D[0]*D[0]*(Qe[j]/Vol[j])/Tm;if(z>z0)z0=z;}
   if(sqrt(z0)>mxd)mxd=sqrt(z0);if(sqrt(xa)>mxa)mxa=sqrt(xa);if(dt*sqrt(xw)>mxw)mxw=dt*sqrt(xw);
   if(H.k%20==0){double e=fabs(tot-(H.sup0-(C[0]-C[1]-C[2])-(C[3]-C[4]-C[5])+(C[6]-C[7]-C[8])+C[14]))/(C[0]+C[3]+C[6]+1);if(e>H.bal)H.bal=e;}
   if(mxd>.5||mxw>.2||maxC>=1||H.bal>1e-8){fprintf(stderr,"%s GUARD t=%g dr/lam=%g wpdt=%g cfl=%g bal=%g\n",v[1],tn,mxd,mxw,maxC,H.bal);fflush(fo);return 2;}
   aE+=Ew;double pm=V[jm]-Vw;aV+=pm;aV2+=pm*pm;ar+=X[jm];aO+=E[N-1];if(Cw>0){a2+=V[j2];}
   if(q%20==0){int j=N;while(j>0&&V[j]>Vw+1./3)j--;af+=X[j];j=N;while(j>0&&V[j]>Vw*.5)j--;ah+=X[j];double a=0,b=0;for(int i=0;i<io.n;i++)if(io.tag[i])a+=io.w[i];aNc+=a;if(q%100==0)for(int i=0;i<io.n;i++){int k=io.c[i];double w=io.w[i],y=io.v[i];Mo[0][k]+=w;Mo[1][k]+=w*y;Mo[2][k]+=w*y*y;Mo[3][k]+=w*io.u[i]*io.u[i];Mo[4][k]+=w*E[k];}
     for(int k=0;k<=N;k++){P[0][k]+=V[k];P[1][k]+=Qe[k]/Vol[k];P[2][k]+=Qh[k]/Vol[k];P[3][k]+=Qi[k]/Vol[k];P[4][k]+=Qc[k]/Vol[k];}Pt++;}
  }
  H.t+=tw;double m=nw,m2=(nw+19)/20;
  if(maxC>H.mC)H.mC=maxC;double iA=1/(tw*A(R));
  fprintf(fo,"%.8g,%.5g,%.5g,%.5g,%.6g,%.6g,%.4g,%.4g,%.4g,%.6g,%.4g,%.4g,%.4g,%.4g,%.5g,%.5g,%.4g,%.4g,%.6g,%d,%d,%d,%.3g,%.3g,%.3g,%.3g,%ld,%.2g,%.5g",H.t,aE/m,aV/m,ar/m/R,(C[0]-c1[0]-C[1]+c1[1])*iA,(C[1]-c1[1])*iA,(C[4]-c1[4])*iA,(C[7]-c1[7])*iA,(C[10]-c1[10])*iA,aNc/m2/A(R),C[13]/vti,(C[9]-c1[9])*iA,(C[10]-c1[10])*iA,(C[11]-c1[11])*iA,af/m2/R,ah/m2/R,aO/m,sqrt(fmax(0,aV2/m-aV*aV/m/m)),(C[2]-c1[2])*iA,em.n,ho.n,io.n,mxd,mxa,mxw,maxC,nsub-ns0,H.bal,(C[14]-c1[14])*iA);if(Cw>0)fprintf(fo,",%.5g,%.5g,%.5g,%.5g",aW/m,a2/m,(C[15]-c1[15])*iA,sred/(tw/dt/ki));sred=0;fprintf(fo,"\n");
  if(lround(H.t/tw)%np==0){for(int k=0;k<=N;k++){fprintf(pf,"%.6g,%.6g",H.t,X[k]/R);for(int p=0;p<5;p++)fprintf(pf,",%.5g",P[p][k]/Pt);fprintf(pf,"\n");}for(int k=0;k<N;k++){double rm=X[k]+.5*D[k],vo=A(rm)*D[k]*Pt/5;fprintf(mf,"%.6g,%.6g",H.t,rm);for(int p=0;p<5;p++)fprintf(mf,",%.6g",Mo[p][k]/vo);fprintf(mf,"\n");}memset(Mo,0,sizeof Mo);memset(P,0,sizeof P);Pt=0;
    clock_gettime(CLOCK_MONOTONIC,&w1);if(w1.tv_sec-w0.tv_sec>wall)break;}
 }
 fclose(mf);fclose(fo);fclose(pf);fclose(bf);ck(fk,1);
 printf("%s t=%g cpu=%.1f em=%d ho=%d io=%d\n",v[1],H.t,(clock()-c0)/(double)CLOCKS_PER_SEC,em.n,ho.n,io.n);
 return H.t<tend-1e-9?3:0;}
