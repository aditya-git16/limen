#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
typedef struct {double r,v,u,w,b;} Particle; // b = q/m, w unsigned
static Particle p[13000];
static int d,N,n;
static double R,H,dt,Q[2049],E[2049],V[2049],ion[2049],em[2049],el[2049];
static double A(double r){return d==1?r:r*r;}
static double node(double j){return R+j*H;}
static void field(double wall,int fixed){
 double f=wall,z=0;
 for(int j=0;j<N;j++){
   f+=Q[j]; double a=A(node(j+.5));
   E[j]=f/a; z+=H/a;
 }
 V[N]=0;
 for(int j=N-1;j>=0;j--)V[j]=V[j+1]+H*E[j];
 if(fixed){
   double c=(-20./3-V[0])/z;
   for(int j=N-1;j>=0;j--){
     E[j]+=c/A(node(j+.5));V[j]=V[j+1]+H*E[j];
   }
 }
}
static int cell(double r){int j=(r-R)/H;assert(j>=0&&j<N);return j;}
static void add(double *a,double r,double w){
 int j=cell(r);double t=(r-node(j))/H;
 a[j]+=w*(1-t);a[j+1]+=w*t;
}
static void kick(Particle *x){x->v+=.5*dt*x->b*E[cell(x->r)];}
static double cfl;
static void drift(Particle *x){
 double a=x->r+dt*x->v,b=dt*x->u,r=hypot(a,b);
 cfl=fmax(cfl,dt*hypot(x->v,x->u)/H);assert(cfl<1);
 x->v=(a*x->v+b*x->u)/r;x->u*=x->r/r;x->r=r;
}
static double energy(Particle x){
 return .5*(x.v*x.v+x.u*x.u)+(d==1?log(x.r):-1/x.r);
}
static void vacuum(void){
 double last=0;
 for(N=32;N<=256;N*=2){
 H=4./N;field(1,0);double e=0;
 for(int j=0;j<=N;j++){
 double r=node(j);e=fmax(e,fabs(V[j]-(d==1?log(6/r):1/r-1./6)));
 }
 double order=last?log2(last/e):0;
 printf("vacuum,%d,%d,%.12g,%.12g\n",d,N,e,order);
 assert(!last||(order>=1.95&&order<=2.05));last=e;
 }
}
static void core(void){
 N=128;H=4./N;dt=.01;cfl=0;
 Particle x={4,.03,sqrt(4/A(4)),1,1};
 double l=x.r*x.u,k=.5*(x.u*x.u+x.v*x.v),e=energy(x),dl=0,de=0;
 for(int i=0;i<20000;i++){
 x.v-=dt*.5/A(x.r);drift(&x);x.v-=dt*.5/A(x.r);
 dl=fmax(dl,fabs(x.r*x.u/l-1));de=fmax(de,fabs(energy(x)-e)/k);
 }
 printf("orbit,%d,20000,%.12g,%.12g,%.12g\n",d,dl,de,cfl);
 assert(dl<5e-13&&de<1e-5);
 n=N*16;dt=.02;cfl=0;de=0;
 double shape[2048],prev=0,first=0,last=0;int count=0;
 for(int i=0;i<n;i++){
 double r=R+4.*(i+.5)/n,w=A(r)*4/n;
 shape[i]=sin(M_PI*(r-R)/4);add(ion,r,w);
 p[i]=(Particle){r+.002*shape[i],0,0,w,-1};
 }
 for(int t=0;t<=10000;t++){
 memcpy(Q,ion,sizeof Q);memset(el,0,sizeof el);
 for(int i=0;i<n;i++){add(Q,p[i].r,-p[i].w);add(el,p[i].r,p[i].w);}
 field(0,0);double u=0,a=0;
 for(int j=0;j<=N;j++){
 assert(dt*sqrt(el[j]/(H*A(node(j))*(j==0||j==N?.5:1)))<=.2);
 if(j<N)u+=.5*H*A(node(j+.5))*E[j]*E[j];
 }
 for(int i=0;i<n;i++){
 Particle *y=p+i;if(t)kick(y);
 u+=.5*y->w*y->v*y->v;
 a+=y->w*shape[i]*(y->r-R-4.*(i+.5)/n);
 if(t<10000){kick(y);drift(y);}
 }
 if(!t)e=u;
 de=fmax(de,fabs(u/e-1));
 if(prev>0&&a<=0){last=dt*(t-1+prev/(prev-a));if(!count++)first=last;}
 prev=a;
 }
 double om=2*M_PI*(count-1)/(last-first);
 printf("plasma,%d,%d,%.12g,%.12g,%.12g\n",d,count,om,de,cfl);
 assert(count>=30&&fabs(om-1)<.002&&de<.002);
}
int main(int argc,char**argv){d=atoi(argv[1]);R=2;if(argc==2)vacuum();else core();}
