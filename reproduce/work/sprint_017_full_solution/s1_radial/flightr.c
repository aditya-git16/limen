/* Ion flights in a radial cell mesh, d = 0,1,2. Own extension of flightn.c (sprint 016 track 2): adds angular momentum.
   Effective potential per mass W = phi/mi + l2/(2 r^2) is linear inside a cell, so each cell is crossed exactly at constant acceleration.
   g1[c] = -(phi[c+1]-phi[c])/(mi dx),  g2[c] = -(1/r^2 at c+1 - 1/r^2 at c)/(2 dx),  a = g1 + l2*g2.
   Weight decays at nu[c]. R[c*N+J] += residence time. hit[J] += weight that reaches the wall. Mirror at the outer edge. */
#include <math.h>
#include <stdint.h>
void flight(int64_t n,const double*x0,const double*v0,const double*l2,const double*w0,const int64_t*col,int64_t N,const double*X,const double*g1,const double*g2,const double*nu,double cut,int64_t maxhop,double*R,double*hit,int64_t*nleft){
  for(int64_t i=0;i<n;i++){double w=w0[i],wc=cut*w,v=v0[i];int64_t J=col[i],c=J;double s=x0[i]-X[c];int64_t k;
    for(k=0;k<maxhop;k++){double A=g1[c]+l2[i]*g2[c],t=1e30,dx=X[c+1]-X[c];int side=0;
      {double g=dx-s,q=v*v+2*A*g;if(q>=0){double r=sqrt(q);if(g<=0&&v<0){if(A>0){double u=-2*v/A;if(u<t){t=u;side=1;}}}else if(v+r>0){double u=2*g/(v+r);if(u<t){t=u;side=1;}}}}
      {double q=v*v-2*A*s;if(q>=0){double r=sqrt(q);if(s<=0&&v>0){if(A<0){double u=-2*v/A;if(u<t){t=u;side=-1;}}}else if(r-v>0){double u=2*s/(r-v);if(u<t){t=u;side=-1;}}}}
      if(t>=1e29){R[c*N+J]+=w/nu[c];w=0;break;}
      double e=nu[c]*t,g=exp(-e);R[c*N+J]+=w*(e>1e-9?(1-g)/nu[c]:t);w*=g;v+=A*t;
      if(side>0){if(v<0)v=0;if(c==N-1){v=-v;s=dx;}else{c++;s=0;}}else{if(v>0)v=0;if(c==0){hit[J]+=w;w=0;break;}c--;s=X[c+1]-X[c];}
      if(w<wc)break;}
    if(w>0){R[c*N+J]+=w/nu[c];if(k==maxhop)nleft[0]++;}   /* rest is put where it stands, number kept exactly */
  }
}
