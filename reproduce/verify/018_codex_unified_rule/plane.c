#include <stdio.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <time.h>
#define M 601
#define CAP 500000
typedef struct {double x,v;} P;
static P ions[192000],el[CAP];
static unsigned char cold[CAP];
static double R[M],N[M],C[M],F[M],V[M],B[M],A[M],hist[3000][M];
static int m,p,n,h,k,wall,w;
static double dx,dt,t,vt,cs,vi,tem,g,q,beta,nu,red,cf,db,om,oc,err;
static uint64_t state;
static inline double u(void){
 uint64_t a=(state+=0x9e3779b97f4a7c15ULL);
 a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
 a=(a^(a>>27))*0x94d049bb133111ebULL;
 return ((a^(a>>31))>>12)*0x1p-52+0x1p-53;
}
static void stop(char*s,double v){printf("INVALID step=%d %s %.15g\n",k,s,v);exit(2);}
static inline double check(double v){
 if(!(fabs(v)<1))stop("CFL",v);
 if(fabs(v)>cf)cf=fabs(v);
 return v;
}
static double normal(double s){return check(s*sqrt(-2*log(u()))*cos(6.283185307179586*u()));}
static inline void dep(double*d,double x){
 int j=x; double r=x-j;d[j]+=1-r;d[j+1]+=r;
}
static inline double at(double*d,double x){int j=x;return d[j]+(x-j)*(d[j+1]-d[j]);}
static void add(double x,double v,int c){
 if(h>=CAP)stop("capacity",h);
 cold[h]=c;el[h++]=(P){x,v}; dep(N,x);if(c)dep(C,x);
}
static void solve(void){
 double a=0; V[m]=0;
 for(int j=m;j>=0;j--){
 double r=(R[j]-N[j])*beta;
 F[j]=-a-0.5*r;
 if(j==m)F[j]=0;
 if(j==0)F[j]=-a-r;
 a+=r;
 if(j<m)V[j]=V[j+1]+.5*(F[j]+F[j+1]);
 }
}
static void audit(void){
 if(n-h+wall)stop("charge",n-h+wall);
 double s=wall,c=0,e=0;
 for(int j=0;j<=m;j++){
 s+=R[j]-N[j];int f=(j==0||j==m)?2:1;
 if(C[j]*f>c)c=C[j]*f;
 if(N[j]*f>e)e=N[j]*f;
 }
 if(!(fabs(s)<=1e-6))stop("CIC charge",s);
 err=fmax(err,fabs(s));
 db=fmax(db,sqrt(c*beta/tem));
 om=fmax(om,vt*sqrt(e*beta/20));
 oc=fmax(oc,vt*sqrt(c*beta/20));
 if(db>.5)stop("dx/lambda_em",db);
 if(om>.2||oc>.2)stop("omega dt",om);
}
static int mean(void){
 double *old=hist[k%w];int l=k+1<w?k+1:w;
 for(int j=0;j<=m;j++){
 B[j]+=V[j]-old[j];old[j]=V[j];A[j]=B[j]/l;
 }
 for(int j=1;j<=m;j++)if(A[j]>=A[0])return j==1?0:j;
 return 0;
}
static double volts(double*d){
 double a=.5*(d[m/2]+d[m]);for(int j=m/2+1;j<m;j++)a+=d[j];
 return d[0]-2*a/m;
}
static void redraw(P*a,int count,double rate,double sigma){
 for(double b=count*rate+log(u());b>0;b+=log(u())){
 int j=u()*count;a[j].v=normal(sigma);if(a==el)cold[j]=0;
 }
}
static int step(int edge,int prep){
 memset(N,0,sizeof N);memset(C,0,sizeof C);memset(R,0,sizeof R);
 redraw(el,h,red,vt);redraw(ions,n,nu,vi);
 int lost=0,end=h;
 for(int i=0;i<end;){
 double x=el[i].x,v=check(el[i].v-at(F,x)*vt*vt/20);
 x+=v;
 if(x<=0){
 int yield=cold[i]?0:(int)(g+u());wall+=yield-1;
 --end;el[i]=el[end];cold[i]=cold[end];
 --h;el[end]=el[h];cold[end]=cold[h];
 while(yield--){double speed=check(vt*sqrt(-.1*tem*log(u())));add(speed*u(),speed,1);}
 continue;
 }
 if(x>=m){x=2*m-x;v=-v;}
 if(x==m)x=nextafter(x,0);
 el[i]=(P){x,v};dep(N,x);if(cold[i])dep(C,x);i++;
 }
 int lim=prep==1?m/2:edge;
 double prob=-expm1(-nu*(prep==1?.8:prep?0:q));
 for(int i=0;i<n;i++){
 double x=ions[i].x,v=ions[i].v;
 if(x<lim&&prob>0&&u()<prob&&(prep==1||10*v*v/(cs*cs)+at(A,x)<A[0])){
 if(lim==m)stop("empty reinjection",lim);
 x=lim+(m-lim)*u();v=normal(vi);lost++;
 }else{
 v=check(v+at(F,x)*cs*cs/20);x+=v;
 if(x<=0){wall++;x=m*u();v=normal(vi);add(x,normal(vt),0);}
 else if(x>=m){x=2*m-x;v=-v;}
 }
 if(x==m)x=nextafter(x,0);
 ions[i]=(P){x,v};dep(R,x);
 }
 return lost;
}
typedef struct {int count,open,lost;double v,edge;} Stats;
static void show(Stats a){
 double f=(double)a.open/a.count;
 printf("V %.9g open %.9g label %s edge_mm %.9g conditional_mm %.9g flux %.9g\n",a.v/a.count,f,f<.5?"inverse":f==.5||!a.v?"tie":a.v<0?"SCL":"mixed",a.edge/a.count,a.open?a.edge/a.open:0,a.lost/(p*cs*a.count));
}
int main(int argc,char**argv){
 setbuf(stdout,NULL);
 if(argc==1){
 m=4;beta=1;solve();if(volts(V)!=0)stop("vacuum",0);
 for(int j=0;j<=4;j++)R[j]=(j==0||j==4)?.5:1;
 wall=-4;n=4;tem=5;audit();solve();
 for(int j=0;j<=4;j++)if(fabs(F[j]-j+4)>1e-10||fabs(V[j]+.5*(4-j)*(4-j))>1e-10)stop("field",j);
 for(int j=0;j<=4;j++)V[j]=0; w=2; V[0]=4; if(mean()!=0)stop("edge",0);
 k++;V[0]=2;mean();k++;V[2]=6;if(mean()!=2||A[0]!=2||A[2]!=3)stop("window",0);
 puts("unit PASS");return 0;
 }
 if(argc!=9)return 3;
 int fine=*argv[1]=='5';m=fine?600:400;p=fine?320:240;n=m*p;
 dx=.05/m;dt=fine?6.7e-12:1e-11;t=dt*1e6;w=lround(.02/t);
 tem=atof(argv[2]);g=atof(argv[3]);q=atof(argv[4]);state=atoi(argv[7]);
 int dip=*argv[5]=='D',pre=lround(atoi(argv[8])/t),len=lround(atof(argv[6])/t);
 double e=1.602176634e-19;
 vt=sqrt(20*e/9.1093837139e-31)*dt/dx;cs=sqrt(20*e/1.66053906892e-27)*dt/dx;
 vi=cs*sqrt(.005);nu=3*cs*dx/.1;red=8*vt*dx/.1;
 beta=e*3.5e14*dx*dx/(8.8541878188e-12*p);
 if(vt*sqrt(beta*p/20)>.2||sqrt(beta*p/tem)>.5)stop("nominal resolution",beta);
 for(int i=0;i<n;i++){double x=m*u();ions[i]=(P){x,normal(vi)};dep(R,x);add(x,normal(vt),0);}
 Stats a[2]={0};double low=1e30,first=-1,cross=-1;
 int stride=lround(.1/t);
 for(k=0;k<=pre+len;k++){
 audit();solve();int edge=mean(),r=k-pre;
 double v=volts(V),d=1e30;
 for(int j=m/100+1;j<=m;j++)if(A[0]-A[j]<d)d=A[0]-A[j];
 if(k%stride==0||!r||r==len)printf("%d %.9g %.9g %.9g %.9g %.9g %d %.6f %.6f %.6f %.6f %.4g %.2f\n",k,r*t,v,volts(A),d,edge*dx*1000,wall,db,om,oc,cf,err,(double)clock()/CLOCKS_PER_SEC);
 if(!r&&dip&&!edge){puts("NO_DIP");return 4;}
 if(r>=0){
 if(d<low)low=d;
 if(first<0&&edge)first=r*t;
 if(cross<0&&d<=0)cross=r*t;
 }
 if(r==len)break;
 int lost=step(edge,r<0?(dip?1:2):0);
 if(r>=0){Stats*b=&a[r>=len/2];b->count++;b->open+=!!edge;b->lost+=lost;b->v+=v;b->edge+=edge*dx*1000;}
 }
 show(a[0]);show(a[1]);printf("DONE minD %.9g open_us %.9g Dcross_us %.9g\n",low,first,cross);
}
