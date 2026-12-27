/* Lowest escape level of U = -phi for every node with x <= I0 dx (minimax path to an exit: wall nodes i = 0, zone edge i = I0). Priority flood, 4 neighbours, sides y reflect.
 lev = level, ex = exit node index (i*M+j) of that path, so ex < M means a rim towards the wall. */
#include <stdint.h>
#include <string.h>
#define NM 20000
typedef struct{double u;int n;}H; static H h[4*NM]; static int nh;
static void push(double u,int n){int i=nh++;while(i&&h[(i-1)/2].u>u){h[i]=h[(i-1)/2];i=(i-1)/2;}h[i].u=u;h[i].n=n;}
static H pop(void){H r=h[0],x=h[--nh];int i=0;for(;;){int c=2*i+1;if(c>=nh)break;if(c+1<nh&&h[c+1].u<h[c].u)c++;if(h[c].u>=x.u)break;h[i]=h[c];i=c;}h[i]=x;return r;}
void flood(const double*phi,int I0,int M,double*lev,int*ex,int*sad){ static char done[NM]; int N=(I0+1)*M; memset(done,0,N); nh=0;
  for(int n=0;n<N;n++)lev[n]=1e9; for(int j=0;j<M;j++){int a=j,b=I0*M+j;lev[a]=-phi[a];ex[a]=sad[a]=a;push(lev[a],a);lev[b]=-phi[b];ex[b]=sad[b]=b;push(lev[b],b);}
  while(nh){H q=pop();int n=q.n;if(done[n])continue;done[n]=1;int i=n/M,j=n%M,nb[4]={i>0?n-M:-1,i<I0?n+M:-1,j>0?n-1:-1,j<M-1?n+1:-1};
    for(int k=0;k<4;k++){int m=nb[k];if(m<0||done[m])continue;double u=-phi[m],l=u>q.u?u:q.u;if(l<lev[m]){lev[m]=l;ex[m]=ex[n];sad[m]=u>q.u?m:sad[n];push(l,m);}} } }
