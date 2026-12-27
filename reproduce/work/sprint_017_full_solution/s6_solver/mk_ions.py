"""Builds gions.c from sprint 016 wions.c (lifew only) by exact-once replacements: a third velocity w, and geo = 1 (disc): y is a radius, births even per area, motion in the plane around the axis."""
s=open('/path/to/limen/work/sprint_016_complete_solution/track12_strip_delay/wions.c').read();s=s[:s.index('typedef struct{double x[2]')]
def r(a,b,n=1):
    global s;assert s.count(a)==n,(s.count(a),a);s=s.replace(a,b)
r('typedef struct{double x,y,u,v,next','typedef struct{double x,y,u,v,z,next')
r('int64_t lifew(uint64_t seed','int64_t lifeg(int geo,uint64_t seed')
r('p.y=Ly*fmod(i*.6180339887498949+.5*U(&p.r)/n,1.);','p.y=fmod(i*.6180339887498949+.5*U(&p.r)/n,1.);p.y=Ly*(geo?sqrt(p.y):p.y);p.z=0;')
r('p.v=vt*G(&p.r);p.next=-log','p.v=vt*G(&p.r);if(geo)p.z=vt*G(&p.r);p.next=-log')
r('q.v=vt*G(&q.r);q.next','q.v=vt*G(&q.r);if(geo)q.z=vt*G(&q.r);q.next')
r('p.v=vt*G(&p.r);p.next=p.t','p.v=vt*G(&p.r);if(geo)p.z=vt*G(&p.r);p.next=p.t')
r('.5*(p.u*p.u+p.v*p.v)/qm+f<0','.5*(p.u*p.u+p.v*p.v+p.z*p.z)/qm+f<0')
r('PUSHP(p.x,p.y,p.u,p.v) p.t+=dt;','''if(geo){ p.u-=qm*((q[M]-q[0])*(1-fy)+(q[M+1]-q[1])*fy)/hx*dt; double vr=p.v-qm*((q[1]-q[0])*(1-fx)+(q[M+1]-q[M])*fx)/hy*dt,a_=p.y+vr*dt,b_=p.z*dt,R_=sqrt(a_*a_+b_*b_)+1e-30; p.v=(vr*a_+p.z*b_)/R_; p.z=(p.z*a_-vr*b_)/R_; p.x+=p.u*dt; p.y=R_; if(p.y>=Ly){p.y=2*Ly-p.y-1e-12;p.v=-p.v;} if(p.x>=Lx){p.x=2*Lx-p.x-1e-12;p.u=-p.u;} }
        else { PUSHP(p.x,p.y,p.u,p.v) } p.t+=dt;''')
open('gions.c','w').write(s)
