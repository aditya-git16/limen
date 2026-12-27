// Layer 1 and 2 tests, called by "cpic test". Same field(), step1(), dep() as the runs.
static double phiM(double x){return -6.6*(1-x)*(1-x)+.8*sin(M_PI*x);}           // manufactured, x=(r-R)/(S-R)
static int tests(void){int bad=0;
 for(d=1;d<=2;d++){double last=0;for(int n=125;n<=1000;n*=2){mesh(6.45/n*.98,7*R,n); // both mesh terms halve together
   double Q[NM]={0},w=S-R;for(int j=0;j<N;j++)for(int q=0;q<64;q++){double h=D[j]/64,r=X[j]+h*(q+.5),e=1e-4,x=(r-R)/w,p=(phiM(x+e)-phiM(x-e))/(2*e)/w,pp=(phiM(x+e)-2*phiM(x)+phiM(x-e))/(e*e)/w/w;dep(Q,r,j,-(pp+d*p/r)*A(r)*h);}
   field(phiM(0),Q);double er=0;for(int j=0;j<=N;j++)er=fmax(er,fabs(V[j]-phiM((X[j]-R)/w)));double ew=fabs(Ew+(phiM(1e-6)-phiM(0))/1e-6/w),o=last?log2(last/er):0;
   printf("L1,d=%d,N=%d,dr0=%.4g,maxerr=%.4g,order=%.3f,wall_field_err=%.3g\n",d,N,D[0],er,o,ew);if(last&&(o<1.9||o>2.1))bad++;last=er;}
  mesh(.0129,7*R,500);double Q[NM]={0};field(1,Q);double er=0;for(int j=0;j<=N;j++)er=fmax(er,fabs(V[j]-(d==1?log(S/X[j])/log(S/R):(1/X[j]-1/S)/(1/R-1/S))));printf("L1 vacuum d=%d maxerr=%.3g\n",d,er);if(er>1e-11)bad++;
  // orbit in the vacuum field: angular momentum and energy
  em.n=0;field(3,Q);dt=.01;add(&em,3*R,-.35,.9,1,0,0,0);em.v[0]+=.5*dt*E[em.c[0]];double L=em.r[0]*em.u[0],e0=.5*(.35*.35+.81)-(V[em.c[0]]+(em.r[0]-X[em.c[0]])*(-E[em.c[0]])),dl=0,de=0;long ns=0;
  for(int i=0;i<200000;i++){if(step1(&em,0,dt,-1)){ns=i;break;}double vv=em.v[0]-.5*dt*E[em.c[0]],pe=-(V[em.c[0]]-(em.r[0]-X[em.c[0]])*E[em.c[0]]);dl=fmax(dl,fabs(em.r[0]*em.u[0]/L-1));de=fmax(de,fabs(.5*(vv*vv+em.u[0]*em.u[0])+pe-e0));}
  printf("L2 orbit d=%d steps to exit %ld (0=never) dL/L=%.2g dE=%.3g Te\n",d,ns,dl,de);if(dl>1e-11||de>5e-3)bad++;
  // plasma oscillation in a shell, both ends grounded-field, uniform density 1, displacement
  for(int nm=0;nm<2;nm++){if(nm)mesh(.0129,4*R,300);else mesh(4*R/300,4*R,300);
   int n=N*40;em.n=0;double Qb[NM]={0};static double r0[200000];dt=.02;
   for(int i=0;i<n;i++){double x=(i+.5)/n,r=X[0]+(S-R)*x,w=A(r)*(S-R)/n;dep(Qb,r,cell(r),w);r0[i]=r;add(&em,r+.02*sin(M_PI*x),0,0,w,0,0,0);}
   double prev=0,first=0,lastt=0,E0=0,de2=0,te=0;int cnt=0;
   for(int k=0;k<=10000;k++){double Q2[NM];memcpy(Q2,Qb,sizeof Q2);for(int i=0;i<n;i++)dep(Q2,em.r[i],em.c[i],-em.w[i]);
     double s=0,g=0,f0;field(0,Q2);f0=Ew;for(int j=0;j<N;j++){F[j]-=f0*A(R);E[j]=F[j]/G[j]/D[j];} // free (field-free) wall
     double fe=0,ke=0,am=0;for(int j=0;j<N;j++)fe+=.5*F[j]*F[j]/G[j];
     for(int i=0;i<n;i++){double vv=em.v[i]-(k?.5:-.5*0)*dt*E[em.c[i]];ke+=.5*em.w[i]*(vv*vv+em.u[i]*em.u[i]);am+=em.w[i]*(em.r[i]-r0[i])*sin(M_PI*(r0[i]-R)/(S-R));}
     if(!k){E0=fe+ke;for(int i=0;i<n;i++)em.v[i]=.5*dt*E[em.c[i]];} // back-shift by half a step
     de2=fmax(de2,fabs((fe+ke)/E0-1));te=(fe+ke)/E0-1;
     if(prev>0&&am<=0){lastt=dt*(k-1+prev/(prev-am));if(!cnt++)first=lastt;}prev=am;
     for(int i=0;i<n;i++)if(step1(&em,i,dt,-1))bad+=1000;}
   double om=2*M_PI*(cnt-1)/(lastt-first);printf("L2 plasma d=%d mesh=%s periods=%d omega/wpe=%.6f max|dE/E|=%.3g end %.3g\n",d,nm?"quadratic":"uniform",cnt,om,de2,te);if(fabs(om-1)>.005||de2>.005)bad++;}
  em.n=0;}
 // straight-flight contact tests
 d=2;mesh(.0129,7*R,500);double r=R+.01,v=-1,u=0;if(fly(&r,&v,&u,.011)!=1)bad++;r=R+.01;v=-1;u=0;if(fly(&r,&v,&u,.009)!=0)bad++;r=sqrt(R*R*1.0001);v=-.0099;u=1;{double b=r*v,p=v*v+u*u,k=r*r-R*R;int hit=b*b-p*k>=0;int g=fly(&r,&v,&u,1.);if((g==1)!=hit)bad++;}
 seed(5);double s1=0,s2=0,s4=0;for(int i=0;i<1000000;i++){double g=gau();s1+=g;s2+=g*g;s4+=g*g*g*g;}printf("gauss moments %.4f %.4f %.4f\n",s1/1e6,s2/1e6,s4/1e6);
 printf("TESTS %s bad=%d\n",bad?"FAIL":"PASS",bad);return bad?1:0;}
