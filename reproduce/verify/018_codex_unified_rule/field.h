#ifndef DISC_PP
#define DISC_PP 32
#endif
#include <Accelerate/Accelerate.h>
enum {X=500,L=501,Y=DISC?55:65,D=DISC?40:50,PP=DISC?DISC_PP:24,NT=THREADS};
typedef double Grid[Y][L];
static Grid phi,mean,fx,fy,src,cold,mode,rhs,inv;
static double mat[Y][Y],val[Y],area[Y],scale[Y],bias[Y],volume,peakres;
static void mesh(void){
 for(int j=0;j<Y;j++){
 area[j]=DISC?j+.5:1;volume+=area[j];scale[j]=sqrt(area[j]);
 bias[j]=-(DISC?55:40)*fmin(1,fmax(0,(j+.5-D)/10));
 }
 for(int j=1;j<Y;j++){
 double a=DISC?j:1;
 mat[j][j]+=a/area[j];mat[j-1][j-1]+=a/area[j-1];
 mat[j][j-1]=mat[j-1][j]=-a/(scale[j]*scale[j-1]);
 }
 char job='V',tri='U';int n=Y,lw=8*Y,info;double work[8*Y];
 dsyev_(&job,&tri,&n,&mat[0][0],&n,val,work,&lw,&info);assert(!info);
 for(int j=0;j<Y;j++)for(int i=1;i<=X;i++)
 inv[j][i]=1/(2+val[j]-(i==X?2:1)*inv[j][i-1]);
}
// Each transverse row is contiguous in x. Symmetrize by sqrt(area).
static void solve(int test){
 for(int j=0;j<Y;j++)for(int i=0;i<=X;i++)
 rhs[j][i]=scale[j]*(i?src[j][i]:test?0:bias[j]);
 cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,Y,L,Y,1,*mat,Y,*rhs,L,0,*mode,L);
 for(int j=0;j<Y;j++){
 for(int i=1;i<=X;i++)mode[j][i]=(mode[j][i]+(i==X?2:1)*mode[j][i-1])*inv[j][i];
 for(int i=X-1;i>0;i--)mode[j][i]+=mode[j][i+1]*inv[j][i];
 }
 cblas_dgemm(CblasRowMajor,CblasTrans,CblasNoTrans,Y,L,Y,1,*mat,Y,*mode,L,0,*phi,L);
 for(int j=0;j<Y;j++)for(int i=0;i<=X;i++)phi[j][i]/=scale[j];
 double net=0;
 for(int j=0;j<Y;j++){
 double a=DISC?j:1,b=DISC?j+1:1;
 assert(fabs(phi[j][0]-(test?0:bias[j]))<1e-7);
 net+=area[j]*(phi[j][1]-phi[j][0]);
 for(int i=0;i<=X;i++){
 double v=phi[j][i],left=j?phi[j-1][i]:v,right=j+1<Y?phi[j+1][i]:v;
 double f=i<X?phi[j][i+1]:phi[j][i-1],p=i?phi[j][i-1]:v;
 fx[j][i]=i?.5*(p-f):v-f-.5*src[j][i];
 fy[j][i]=.5*(left-right);
 if(i){
 double res=2*v-p-f+(a*(v-left)+b*(v-right))/area[j]-src[j][i];
 assert(fabs(res)<1e-7);peakres=fmax(peakres,fabs(res));
 net-=area[j]*src[j][i]*(i==X?.5:1);
 }
 }
 }
 assert(fabs(net)<1e-5);
}
static void smooth(Grid q,int odd){
 if(!DISC)return;
 for(int l=0;l<8;l++){
 double prior[L]={0};
 for(int j=0;j<15;j++){
 double a=.22*(j+1)*fmin(1,(15-j)/5.);
 for(int i=0;i<L;i++){
 double f=a*(q[j+1][i]-q[j][i]);
 q[j][i]+=(f-prior[i])/area[j];prior[i]=f;
 }
 }
 for(int i=0;i<L;i++){
 q[15][i]-=prior[i]/area[15];
 if(odd)q[0][i]=q[1][i]/3;
 }
 }
}
static void testfield(void){
 mesh();
 for(int j=0;j<Y;j++)for(int i=0;i<L;i++)src[j][i]=1e-4;
 solve(1);
 double e=0;for(int j=0;j<Y;j++)for(int i=0;i<L;i++)
 e=fmax(e,fabs(phi[j][i]-1e-4*i*(X-.5*i)));
 printf("quadratic %.12g residual %.12g\n",e,peakres);assert(e<1e-7);
}
