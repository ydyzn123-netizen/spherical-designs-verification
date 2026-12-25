/* Double-double evaluation of normalized order-m radial samples.
 * Operands are finite. Use binary64, no reassociation or implicit contraction. */
#include <stdlib.h>
#include <math.h>
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif
typedef struct {double h,l;} dd;
static inline dd D(double x){return (dd){x,0.};}
static inline dd sum0(double a,double b){
    double s=a+b,r=s-a;
    return (dd){s,(a-(s-r))+(b-r)};
}
static inline dd add(dd x, dd y){
    dd s=sum0(x.h,y.h);
    return sum0(s.h,(x.l+y.l)+s.l);
}
static inline dd sub(dd a,dd b){return add(a,(dd){-b.h,-b.l});}
static inline dd mul(dd x, dd y){
    double z=x.h*y.h;
    return sum0(z,fma(x.h,y.h,-z)+(x.h*y.l+x.l*y.h));
}
static inline dd quot(dd x,dd y){
    double z=x.h/y.h;
    dd s=sub(x,mul(y,D(z)));
    return sum0(z,s.h/y.h);
}
static inline dd root(double u,double v){
    double z=sqrt(u/v);
    dd r=mul(D(z),D(z));
    dd d=sub(D(u),mul(D(v),r));
    return sum0(z,d.h/(2*v*z));
}
static inline dd shift(dd v,double z){return (dd){v.h*z,v.l*z};}
static inline double rescale(double x,int p){
    return p?scalbn(x,-p):x;
}
typedef struct { dd a,b,d,f; } row;
EXPORT int waves(int L,int m,int N,const double *xy,double *out){
    if(L<2||L>10000||m<0||m>=L||N<1)return 0;
    row *X=calloc((size_t)L,sizeof(row));
    if(!X)return 0;
    dd norm=D(1.);
    for(int j=1;j<=m;++j)norm=mul(norm,root(2*j+1,2*j));
    for(int i=m;i<L;++i){
        double j=i;
        if(i>m) {
            X[i].a=root(4*j*j-1,j*j-m*m);
            if(i>m+1)X[i].b=root(((j-1)*(j-1)-m*m)*(4*j*j-1),(4*(j-1)*(j-1)-1)*(j*j-m*m));
            X[i].f=root((j*j-m*m)*(2*j+1),2*j-1);
        }
        if(i>0)X[i].d=root(1,j*(j+1));
    }
    size_t n=L-(m?m:1);
    for(int a=0;a<N;++a){
        dd sn={xy[4*a],xy[4*a+1]},cs={xy[4*a+2],xy[4*a+3]};
        dd v=norm,prev=D(0.);
        int p=0;
        for(int j=1;j<=m;++j){
            v=mul(v,sn);
            if(v.h<0x1p-240){v=shift(v,0x1p512);p+=512;}
        }
        double *r=out+3*n*a;
        for(int i=m;i<L;++i){
            row t=X[i];
            if(i>m){
                dd u=sub(mul(mul(t.a,cs),v),mul(t.b,prev));
                prev=v; v=u;
            }
            if(p && (fabs(v.h)>0x1p270 || fabs(prev.h)>0x1p270)){
                v=shift(v,0x1p-512);prev=shift(prev,0x1p-512);p-=512;
            }
            if(!i)continue;
            dd y=mul(v,t.d);
            dd w=sub(mul(mul(D(i),cs),v),mul(t.f,prev));
            dd b=quot(mul(w,t.d),sn);
            dd h=quot(mul(D(m),y),sn);
            size_t j=i-(m?m:1);
            r[j]=rescale(y.h,p);
            r[j+n]=rescale(b.h,p);
            r[j+2*n]=rescale(h.h,p);
        }
    }
    free(X);
    return 1;
}
