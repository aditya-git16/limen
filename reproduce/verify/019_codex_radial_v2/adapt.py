from pathlib import Path
p=Path('radial.c')
s=p.read_text().replace('I=40000','I=80000')
s=s.replace('return 7+h*j','return R+h*j').replace('double pos(int','static double R,S;\ndouble pos(int')
s=s.replace(' double mid=radius(.5*(U(37)+U(7)));',''' double total=0;
 for(int j=0;j<M;j++){
 double a=pos(j),b=pos(j+1);
 if(.5*(a+b)>=R+15){wt[j]=U(b)-U(a);total+=wt[j];}
 }
 assert(fabs(total-(U(S)-U(R+15)))<1e-8);''')
s=s.replace(' wt[j]=fmax(0,U(b)-U(fmax(l,mid)))*2/(U(37)-U(7));',' wt[j]/=total;')
s=s.replace('state=atoi(v[2]);mesh();','state=atoi(v[2]);R=d==1?6:8;S=R+30;mesh();')
s=s.replace('T=d==1?.15:.25','T=.20').replace('.0008268:.002148,target=d==1?.0002994:.0008991','.001082:.001715,target=d==1?.0007003:.0009595')
s=s.replace('37./7','S/R').replace('1./7-','1./R-').replace('37','S').replace('S:7,t','S:R,t').replace('74-r','2*S-r').replace('r-7','r-R').replace('r<=7','r<=R').replace('(7)','(R)')
s=s.replace('target?5000','target?8000').replace('125*(rate==target?1250:1000)','125*1000').replace('rate=fmax(target,.93*rate);','rate=stage+1==(d==1?6:8)?target:.93*rate;')
s=s.replace('int main(','''typedef struct {long count,dips;double all[M+1],dip[M+1],sum,width,conditional;} Stats;
static Stats stats[3];
void save(int t,const char *seed){
 Stats *a=stats+t;assert(a->count==(t?375000:750000));
 char name[128];snprintf(name,sizeof name,"P%d_v2.%s%s.profile.csv",d+1,seed,t==0?"":t==1?".first":".second");
 FILE*f=fopen(name,"wx");assert(f);fprintf(f,"r,phi,phi_dip\\n");
 for(int j=0;j<=M;j++)fprintf(f,"%.17g,%.17g,%.17g\\n",pos(j),a->all[j]/a->count,a->dips?a->dip[j]/a->dips:NAN);
 assert(!ferror(f));assert(!fclose(f));
 printf("READ %d %ld %ld %.17g %.17g %.17g %.17g\\n",t,a->count,a->dips,a->sum/a->count,a->width/a->count,a->dips?a->conditional/a->dips:NAN,a->dips?a->width/a->dips:NAN);
}
int main(''')
s=s.replace('for(int j=0;j<=M;j++)v-=wt[j]*V[j];','''for(int j=0;j<M;j++)v-=wt[j]*.5*(V[j]+V[j+1]);
 if(rate==target&&b>=250000){
 for(int t=0;t<2;t++){
 Stats*a=stats+(t?(b<625000?1:2):0);
 a->count++;a->sum+=v;a->width+=(double)edge/M;
 if(edge){a->dips++;a->conditional+=v;}
 for(int j=0;j<=M;j++){a->all[j]+=V[j];if(edge)a->dip[j]+=V[j];}
 }
 }''')
s=s.replace(' puts("DONE");',' for(int t=0;t<3;t++)save(t,v[2]);\n puts("DONE");')
p.write_text(s)
