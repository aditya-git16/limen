#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include "random.h"
enum{M=500,I=80000};
static const double h=.06,dt=.008;
typedef struct{double r,v,b,z;} P;
static P a[3][4*I];
static int d,n[3],edge;
static double T,W,Q[3][M+1],F[M+1],V[M+1],B[M+1],area[M+1],vol[M+1],wt[M+1],inv[M],Z;
static double db,wp,wc,cf,err;
static long wall,out,k;
double A(double r){return d==1?r:r*r;}
double U(double r){return r*A(r)/(d+1);}
double radius(double v){return d==1?sqrt(2*v):cbrt(3*v);}
static double R,S;
double pos(int j){return R+h*j;}
void mesh(void){
 double total=0;
 for(int j=0;j<M;j++){
 double a=pos(j),b=pos(j+1);
 if(.5*(a+b)>=R+15){wt[j]=U(b)-U(a);total+=wt[j];}
 }
 assert(fabs(total-(U(S)-U(R+15)))<1e-8);
 for(int j=0;j<=M;j++){
 double r=pos(j),l=j?r-h/2:r,b=j<M?r+h/2:r;
 area[j]=A(r);vol[j]=U(b)-U(l);
 wt[j]/=total;
 if(j<M)Z+=inv[j]=h/A(r+h/2);
 }
}
void solve(double w){
 double f=0,drop=0,s=wall+out;
 for(int j=0;j<=M;j++){
 double e=Q[1][j]+Q[2][j],c=Q[2][j]*W/vol[j],q=Q[0][j]-e;
 s+=q;db=fmax(db,h*sqrt(c/T));wc=fmax(wc,dt*sqrt(c));wp=fmax(wp,dt*sqrt(e*W/vol[j]));
 F[j]=(j?.5:1)*q*W;f+=q*W;
 if(j<M)drop+=inv[j]*f;
 }
 err=fmax(err,fabs(s));assert(err<1e-5&&db<=.5&&wp<=.2&&wc<=.2);
 f=(w-drop)/Z;V[0]=w;
 for(int j=0;j<=M;j++){
 F[j]=(F[j]+f)/area[j];
 if(j<M){f+=W*(Q[0][j]-Q[1][j]-Q[2][j]);V[j+1]=V[j]-inv[j]*f;}
 }
 assert(fabs(V[M])<1e-8);
}
void speed(P p){
 double s=p.v*p.v+p.b*p.b+p.z*p.z;
 if(!(s<56.25)){printf("INVALID %ld speed2 %g\n",k,s);abort();}
 if(s>cf)cf=s;
}
void dep(int g,P p){
 double x=(p.r-R)/h;int i=x;assert(i>=0&&i<M);
 Q[g][i]+=1-(x-i);Q[g][i+1]+=x-i;
}
P thermal(double r,double t){
 double s=sqrt(t);P p={r,s*gauss(),s*gauss(),s*gauss()};
 if(d==2){p.b=hypot(p.b,p.z);p.z=0;}speed(p);return p;
}
P recycle(void){
 double l=U(pos(edge));return thermal(radius(l+u()*(U(S)-l)),.01/1836);
}
void move(int g,double loss){
 P *p=a[g];int count=n[g];
 if(!g)for(double b=I*.0027228*dt+log(u());b>0;b+=log(u())){
 int i=I*u();p[i]=thermal(p[i].r,.01/1836);
 }
 int born=g?(int)(u()+dt*(g==1?A(S)/sqrt(2*M_PI):A(R))/W):0;
 assert(count+born<4*I);
 if(g==1)out+=born;else wall+=born;
 for(int i=count;i<count+born;i++){
 double t=g==1?1:T;p[i]=thermal(g==1?S:R,t);
 p[i].v=(g==1?-1:1)*sqrt(-2*t*log(u()));
 }
 int live=0;double bound=pos(edge);
 for(int i=0;i<count+born;i++){
 P x=p[i];double t=dt;
 if(i<count){
 if(!g&&x.r<bound&&u()<loss){x=recycle();p[live++]=x;dep(g,x);continue;}
 double r=(x.r-R)/h;int j=r;
 x.v+=(g?-dt:dt/1836)*(F[j]+(r-j)*(F[j+1]-F[j]));
 }else t*=u();
 speed(x);
 double y=x.r+t*x.v,z=t*x.b,r=sqrt(y*y+z*z);
 x.v=(y*x.v+z*x.b)/r;x.b*=x.r/r;x.r=r;
 if(r<=R){
 if(g){wall--;continue;}wall++;out--;x=recycle();
 }else if(r>=S){
 if(g){out--;continue;}x.r=2*S-r;x.v=-x.v;x.b*=r/x.r;
 }
 p[live++]=x;dep(g,x);
 }
 n[g]=live;
}
typedef struct {long count,dips;double all[M+1],dip[M+1],sum,width,conditional;} Stats;
static Stats stats[3];
void save(int t,const char *seed){
 Stats *a=stats+t;assert(a->count==(t?375000:750000));
 char name[128];snprintf(name,sizeof name,"P%d_v2.%s%s.profile.csv",d+1,seed,t==0?"":t==1?".first":".second");
 FILE*f=fopen(name,"wx");assert(f);fprintf(f,"r,phi,phi_dip\n");
 for(int j=0;j<=M;j++)fprintf(f,"%.17g,%.17g,%.17g\n",pos(j),a->all[j]/a->count,a->dips?a->dip[j]/a->dips:NAN);
 assert(!ferror(f));assert(!fclose(f));
 printf("READ %d %ld %ld %.17g %.17g %.17g %.17g\n",t,a->count,a->dips,a->sum/a->count,a->width/a->count,a->dips?a->conditional/a->dips:NAN,a->dips?a->width/a->dips:NAN);
}
int main(int argc,char**v){
 setbuf(stdout,NULL);d=atoi(v[1]);state=atoi(v[2]);R=d==1?6:8;S=R+30;mesh();
 T=.20;W=(U(S)-U(R))/I;
 double rate=d==1?.001082:.001715,target=d==1?.0007003:.0009595;
 double pre=2*sqrt(M_PI/(2*T));assert(h*sqrt(pre/T)<=.5&&dt*sqrt(pre)<=.2&&6*dt<h);
 solve(-1);for(int j=0;j<=M;j++){double r=pos(j);
 double exact=d==1?log(r/S)/log(S/R):(1./S-1/r)/(1./R-1./S);
 assert(fabs(V[j]-exact)<1e-5);B[j]=V[j];}
 Q[0][100]=1;Q[1][400]=1;solve(-1);
 for(int j=1;j<M;j++){
 double check=.5*((V[j-1]-V[j])/inv[j-1]+(V[j]-V[j+1])/inv[j]);
 assert(fabs(check-F[j]*area[j])<1e-9);
 }
 memset(Q,0,sizeof Q);puts("charged field PASS");
 for(int i=0;i<I;i++){
 double r=radius(U(R)+W*(i+u()));
 for(int g=0;g<2;g++)dep(g,a[g][n[g]++]=thermal(r,g?1:.01/1836));
 }
 solve(-1);puts("step rate duration V width share dxLD omega cold CFL charge");
 for(int stage=0;;stage++){
 int len=(stage==0?6000:rate==target?8000:3000)*125;
 double sum=0,width=0,share=0;int l=0;
 for(int b=0;b<len;b++){
 k++;edge=0;
 for(int j=1;j<=M;j++)if(B[j]>=B[0]){if(j>1&&j<=M-50)edge=j;break;}
 double v=V[0];for(int j=0;j<M;j++)v-=wt[j]*.5*(V[j]+V[j+1]);
 if(rate==target&&b>=250000){
 for(int t=0;t<2;t++){
 Stats*a=stats+(t?(b<625000?1:2):0);
 a->count++;a->sum+=v;a->width+=(double)edge/M;
 if(edge){a->dips++;a->conditional+=v;}
 for(int j=0;j<=M;j++){a->all[j]+=V[j];if(edge)a->dip[j]+=V[j];}
 }
 }
 sum+=v;width+=(double)edge/M;share+=!!edge;l++;
 memset(Q,0,sizeof Q);
 for(int g=0;g<3;g++)move(g,-expm1(-dt*rate));
 assert(n[0]==I&&I-n[1]-n[2]+wall+out==0);
 solve(-1+wall*W/(5*A(R)));
 for(int j=0;j<=M;j++)B[j]+=-expm1(-dt/50)*(V[j]-B[j]);
 if(l==125*1000){
 printf("%ld %.10g %g %.10g %.10g %.10g %.9g %.9g %.9g %.9g %.9g\n",k,rate,l*dt,sum/l,width/l,share/l,db,wp,wc,sqrt(cf)*dt/h,err);
 sum=width=share=l=0;
 }
 }
 if(rate==target)break;
 rate=stage+1==(d==1?6:8)?target:.93*rate;
 }
 for(int t=0;t<3;t++)save(t,v[2]);
 puts("DONE");
}
