#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <stdint.h>
#include <string.h>
#include <dispatch/dispatch.h>
#include "random.h"
#include "field.h"

enum {ALL=X*Y*PP,N=ALL/NT,CAP=3*N,US=160000};
_Static_assert(N*NT==ALL,"uneven ion chunks");
typedef struct {double x,y,v,b,z;int tag;} P;
typedef struct {
 P ion[N],el[CAP]; int n,wall,held,flux,hot;
 Grid ions,electrons,em;
 double cf;uint64_t rng;
} Chunk;
static Chunk chunks[NT];
static double vt,cs,vi,rateI,rateE,beta,db,wp,wc,cf,err;
static int k,mirror;
static double rim[Y],end[Y],depth[Y];
static void speed(Chunk*c,P p){
 double v=p.v*p.v+p.b*p.b+p.z*p.z;
 if(!(v<1)){fprintf(stderr,"INVALID CFL step %d squared %.15g\n",k,v);abort();}
 if(v>c->cf)c->cf=v;
}
static P draw(Chunk*c,double x,double y,double s,int tag){
 P p={x,y,s*gauss(),s*gauss(),s*gauss(),tag};
 if(tag)p.v=s*sqrt(-2*log(u()));
 speed(c,p);return p;
}
static void dep(Grid q,P p){
 int i=p.x,j=floor(p.y-.5);
 double a=p.x-i,b=p.y-.5-j;
 int l=j<0?0:j,r=j==Y-1?j:j+1;
 q[l][i]+=(1-a)*(1-b);q[l][i+1]+=a*(1-b);
 q[r][i]+=(1-a)*b;q[r][i+1]+=a*b;
}
static void add(Chunk*c,P p){
 assert(c->n<CAP);c->el[c->n++]=p;
 dep(c->electrons,p);if(p.tag)dep(c->em,p);
}
static double sample(double*q,int i,double a){return q[i]+a*(q[i+1]-q[i]);}
static void push(Chunk*c,P*p,double coef){
 int i=p->x,j=floor(p->y-.5);
 double a=p->x-i,b=p->y-.5-j;
 int l=j<0?0:j,r=j==Y-1?j:j+1;
 p->v+=coef*((1-b)*sample(fx[l],i,a)+b*sample(fx[r],i,a));
 p->b+=coef*((j<0?b-1:1-b)*sample(fy[l],i,a)+(j==Y-1?-b:b)*sample(fy[r],i,a));
 speed(c,*p);
}
static void transverse(P*p,double t){
 double y=p->y+t*p->b;
 if(DISC){
 double z=t*p->z,r=sqrt(y*y+z*z);
 p->b=(y*p->b+z*p->z)/r;p->z*=p->y/r;y=r;
 }else if(y<0){y=-y;p->b=-p->b;}
 if(y>=Y){if(DISC)p->z*=y/(2*Y-y);y=2*Y-y;p->b=-p->b;}
 p->y=fmin(y,nextafter((double)Y,0));
}
static double lateral(void){double y=u();return Y*(DISC?sqrt(y):y);}
static int held(int j,double x,double v){
 return x>=0&&x<end[j]&&10*v*v/(cs*cs)+sample(mean[j],(int)x,x-floor(x))<rim[j];
}
static void advance(void*unused,size_t id){
 Chunk*c=chunks+id;state=c->rng;
 memset(c->ions,0,sizeof c->ions);memset(c->electrons,0,sizeof c->electrons);memset(c->em,0,sizeof c->em);
 c->flux=c->held=c->hot=0;
 if(!k){
 for(int i=0;i<N;i++){
 double x=X*u(),y=lateral();
 c->ion[i]=draw(c,x,y,vi,0);dep(c->ions,c->ion[i]);add(c,draw(c,x,y,vt,0));
 }
 }else{
 for(double b=c->n*rateE+log(u());b>0;b+=log(u())){
 P*p=&c->el[(int)(u()*c->n)];if(p->x>125)*p=draw(c,p->x,p->y,vt,0);
 }
 for(double b=N*rateI+log(u());b>0;b+=log(u())){
 P*p=&c->ion[(int)(u()*N)];*p=draw(c,p->x,p->y,vi,0);
 }
 int old=c->n;
 for(int i=0;i<old;){
 P p=c->el[i];push(c,&p,-vt*vt/20);
 if(p.x+p.v<=0){
 double t=-p.x/p.v;transverse(&p,t);c->wall--;
 c->el[i]=c->el[--old];c->el[old]=c->el[--c->n];
 if(!p.tag&&p.y<D){
 c->hot++;
 for(int m=0;m<2;m++){
 P e=draw(c,0,p.y,vt*sqrt(.125),1);e.x=e.v*(1-t);transverse(&e,1-t);
 speed(c,e);add(c,e);c->wall++;
 }
 }
 continue;
 }
 p.x+=p.v;if(p.x>=X){p.x=fmin(2*X-p.x,nextafter((double)X,0));p.v=-p.v;}
 transverse(&p,1);if(DISC)speed(c,p);
 c->el[i++]=p;dep(c->electrons,p);if(p.tag)dep(c->em,p);
 }
 for(int i=0;i<N;i++){
 P p=c->ion[i];push(c,&p,cs*cs/20);
 double y=p.y,x=p.x;
 if(y<D)c->held+=held((int)y,x,p.v);
 transverse(&p,1);
 if((y<D)!=(p.y<D)){
 double at=x+p.v*(D-y)/(p.y-y);
 if(at>=0){
 if(mirror&&at<125){p.y=2*D-p.y;p.b=-p.b;}
 else if(held(D-1,at,p.v))c->flux+=y<D?1:-1;
 }
 }
 p.x+=p.v;
 if(p.x<=0){
 double q=125+375*u(),r=lateral();p=draw(c,q,r,vi,0);
 c->wall++;add(c,draw(c,q,r,vt,0));
 }else if(p.x>=X){p.x=fmin(2*X-p.x,nextafter((double)X,0));p.v=-p.v;}
 if(DISC)speed(c,p);
 c->ion[i]=p;dep(c->ions,p);
 }
 }
 assert(N-c->n+c->wall==0);c->rng=state;
}
static Grid ne;
static void combine(void){
 memset(src,0,sizeof src);memset(cold,0,sizeof cold);memset(ne,0,sizeof ne);
 double charge=0;
 for(int t=0;t<NT;t++){
 Chunk*c=&chunks[t];cf=fmax(cf,sqrt(c->cf));charge+=c->wall;
 for(int j=0;j<Y;j++)for(int i=0;i<L;i++){
 src[j][i]+=c->ions[j][i]-c->electrons[j][i];
 ne[j][i]+=c->electrons[j][i];cold[j][i]+=c->em[j][i];
 }
 }
 for(int j=0;j<Y;j++)for(int i=0;i<L;i++){
 double a=volume/(Y*PP*area[j])*(i==0||i==X?2:1);
 src[j][i]*=a;ne[j][i]*=a;cold[j][i]*=a;
 }
 smooth(src,0);smooth(ne,0);smooth(cold,0);
 for(int j=0;j<Y;j++)for(int i=0;i<L;i++){
 charge+=src[j][i]*(Y*PP*area[j]/volume)*(i==0||i==X?.5:1);
 src[j][i]*=beta;
 db=fmax(db,sqrt(cold[j][i]*beta/2.5));
 wp=fmax(wp,vt*sqrt(ne[j][i]*beta/20));wc=fmax(wc,vt*sqrt(cold[j][i]*beta/20));
 }
 err=fmax(err,fabs(charge));
 if(!(err<1e-5&&db<=.5&&wp<=.2&&wc<=.2&&cf<1)){
 for(int j=0;j<Y;j++)for(int i=0;i<L;i++)if(cold[j][i]*beta/2.5>.25)printf("peak i=%d j=%d cold=%g\n",i,j,cold[j][i]);
 printf("INVALID %d %.12g %.12g %.12g %.12g %.12g\n",k,err,db,wp,wc,cf);abort();}
 solve(0);smooth(fx,0);smooth(fy,1);
}
static double diagnose(void){
 double voltage=0;
 for(int j=0;j<Y;j++){
 double*q=mean[j];int m=0;
 for(int i=0;i<L;i++){
 q[i]+=(!k?1:-expm1(-1./3200))*(phi[j][i]-q[i]);
 if(q[i]<q[m])m=i;
 if(i>=X/2)voltage-=area[j]*phi[j][i]*(i==X/2||i==X?.5:1);
 }
 double top=q[m];for(int i=m;i<L;i++)top=fmax(top,q[i]);
 rim[j]=fmin(q[0],top);depth[j]=rim[j]-q[m];end[j]=0;
 if(m&&depth[j]>0)for(int i=m+1;i<L;i++)if(q[i]>=rim[j]){
 end[j]=i;break;
 }
 }
 return voltage*2/(volume*X);
}
typedef struct{long n,held,flux,dip,any;double v,depth;} Stats;
static void show(char*tag,Stats s){
 printf("emitterDip %d %.10g\n",k,(double)s.any/s.n);
 printf("%s %d %ld %.10g %.10g %.10g %.10g %ld %.10g %.9g %.9g %.9g %.9g %.5g %.5g %d\n",tag,k,s.n,s.v/s.n,s.depth/s.n,(double)s.dip/s.n,(double)s.held/s.n,s.flux,s.held?s.flux/(rateI*s.held):NAN,db,wp,wc,cf,err,peakres,!!end[0]);
}
int main(int argc,char**argv){
 setbuf(stdout,NULL);assert(argc==3);
 const double dt=6.25e-12,h=.0001,e=1.602176634e-19;
 vt=sqrt(20*e/9.1093837139e-31)*dt/h;cs=sqrt(20*e/1.66053906892e-27)*dt/h;
 vi=cs*sqrt(.005);rateI=12*cs*h/.1;rateE=8*vt*h/.1;
 beta=e*3.5e14*h*h/8.8541878188e-12;
 double pre=4/sqrt(2*M_PI)*sqrt(M_PI/.25);
 assert(sqrt(pre*beta/2.5)<=.5&&vt*sqrt(pre*beta/20)<=.2&&vt*6<1);
 testfield();mirror=atoi(argv[2]);
 for(int t=0;t<NT;t++)chunks[t].rng=atoi(argv[1])+1000003ULL*t;
 int prep=DISC?US/10:0,len=prep+US*(DISC?4:mirror?6:5),read=US*(DISC?2:1);
 Stats block={0},score={0},half={0};
 puts("type step n V depth dip held flux rate dxLD omega cold CFL charge residual finalDip");
 for(k=0;k<=len;k++){
 dispatch_apply_f(NT,DISPATCH_APPLY_AUTO,NULL,advance);
 combine();double v=diagnose();
 if(!k){printf("initial %.9g %.9g %.9g %.9g\n",v,cf,wp,err);continue;}
 if(DISC&&k==prep){printf("prep depth %.10g\n",depth[0]);assert(end[0]);}
 int heldsum=0,flux=0;
 for(int t=0;t<NT;t++){heldsum+=chunks[t].held;flux+=chunks[t].flux;}
 int any=0;for(int j=0;j<D;j++)any|=!!end[j];
 Stats*stats[]={&block,&score,&half};
 for(int j=0;j<(k>len-read?3:1);j++){
 Stats*s=stats[j];s->any+=any;s->n++;s->held+=heldsum;s->flux+=flux;s->v+=v;s->dip+=!!end[0];s->depth+=depth[0];
 }
 if(k%(US/10)==0){show("block",block);block=(Stats){0};}
 if(half.n==read/2){show("half",half);half=(Stats){0};}
 }
 k--;show("score",score);puts("DONE");
}
