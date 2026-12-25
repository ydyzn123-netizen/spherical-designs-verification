#include <stdint.h>
#include <stdlib.h>
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif
/* Entries have scale 2^21. Return 1 iff every row of the difference
   of the two integer Gram matrices, after subtracting 2^37 I,
   has absolute row sum strictly less than 2^36. */
EXPORT int check_gram(int d, int p, const int32_t *a, const int32_t *b)
{
    if(d<1 || p<1 || d>5000 || p>11000 || d+p>16384) return 0;
    for(int k=0;k<d*p;k++) if(a[k]<-16777216 || a[k]>16777216) return 0;
    for(int k=0;k<d*d;k++) if(b[k]<-16777216 || b[k]>16777216) return 0;
    int64_t *rows=calloc((size_t)d,sizeof(int64_t));
    if(!rows) return 0;
    int result=1;
    for(int i=0;i<d && result;i++){
        for(int j=0;j<=i;j++){
            int64_t v=0;
            for(int k=0;k<p;k++) v+=(int64_t)a[i*p+k]*a[j*p+k];
            for(int k=0;k<d;k++) v-=(int64_t)b[i*d+k]*b[j*d+k];
            if(i==j) v-=INT64_C(1)<<37;
            if(v<0) v=-v;
            rows[i]+=v;
            if(i!=j) rows[j]+=v;
            if(rows[i]>=(INT64_C(1)<<36) || rows[j]>=(INT64_C(1)<<36)) {
                result=0;
                break;
            }
        }
    }
    free(rows);
    return result;
}
