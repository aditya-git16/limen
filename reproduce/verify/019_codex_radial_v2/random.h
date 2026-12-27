static _Thread_local uint64_t state;
static inline double u(void){
 uint64_t a=(state+=0x9e3779b97f4a7c15ULL);
 a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
 a=(a^(a>>27))*0x94d049bb133111ebULL;
 return ((a^(a>>31))>>12)*0x1p-52+0x1p-53;
}
static double gauss(void){return sqrt(-2*log(u()))*cos(2*M_PI*u());}
