#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>

enum { WORKERS=4, TENORS=30, BLOCK=64 };
typedef struct { const double *x; double *y; size_t m; int scores; } Job;

static void evaluate(const double *restrict x, double *restrict y, size_t m) {
    size_t n = m*TENORS;
    for (size_t start=0; start<m; start+=BLOCK) {
        size_t len = m-start < BLOCK ? m-start : BLOCK;
        double a[BLOCK]={0}, b[BLOCK]={0}, c[BLOCK]={0};
        for (size_t i=0; i<TENORS; ++i) {
            double t = i+1;
            for (size_t j=0; j<len; ++j) {
                size_t k=i*m+start+j;
                double d=x[k], td=t*d, ttd=t*td;
                a[j]+=d; b[j]+=td; c[j]+=ttd;
                double rate=(1.-d)/a[j];
                y[k]=rate;
                y[k+n]=fma(rate,b[j],td);
                y[k+2*n]=fma(rate,c[j],ttd);
            }
        }
    }
}
static void scores(const double *restrict x, double *restrict z, size_t m) {
    enum { TILE=64 };
    const double *fit=x+m*TENORS, *w=fit+m*TENORS;
    for (size_t start=0; start<m; start+=TILE) {
        size_t len=m-start<TILE ? m-start : TILE;
        double mean[TILE]={0}, var[TILE]={0}, sum[TILE]={0}, origin[TILE];
        for (size_t j=0; j<len; ++j) origin[j]=x[start+j]-fit[start+j];
        for (size_t i=0; i<TENORS; ++i)
            for (size_t j=0; j<len; ++j) {
                size_t k=i*m+start+j;
                z[k]=(x[k]-fit[k])-origin[j];
                double wz=w[k]*z[k];
                var[j]=fma(wz,z[k],var[j]);
                mean[j]+=wz;
                sum[j]+=w[k];
            }
        int valid=1;
        for (size_t j=0; j<len; ++j) {
            double inv=1./sum[j];
            mean[j]*=inv;
            var[j]=1./sqrt(fma(-mean[j],mean[j],var[j]*inv));
            valid &= isfinite(var[j]) && var[j]>0;
        }
        if (!valid) abort();
        for (size_t i=0; i<TENORS; ++i)
            for (size_t j=0; j<len; ++j) z[i*m+start+j]=(z[i*m+start+j]-mean[j])*var[j];
    }
}
static void *worker(void *arg) {
    Job job=*(Job*)arg;
    for (int iter=0; iter<256; ++iter) {
        __asm__ volatile("" ::: "memory");
        if (job.scores) scores(job.x,job.y,job.m);
        else evaluate(job.x,job.y,job.m);
    }
    return NULL;
}
static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9*t.tv_nsec;
}
int main(int argc, char **argv) {
    int mode=argc>1 && !strcmp(argv[1],"scores");
    FILE *in=fopen(mode ? "target/quotes.bin" : "target/discounts.bin","rb");
    if (!in || fseek(in,0,SEEK_END)) return 1;
    long bytes=ftell(in);
    if (bytes<=0 || bytes%(sizeof(double)*WORKERS*TENORS*(mode?3:1))) return 1;
    rewind(in);
    size_t n=bytes/sizeof(double);
    size_t output=mode?n/3:3*n;
    double *x=malloc(bytes), *y=malloc(output*sizeof(double));
    if (!x || !y || fread(x,sizeof(double),n,in)!=n) return 1;
    fclose(in);
    for (size_t j=0; j<n; ++j) if (!isfinite(x[j]) || ((!mode || j%(n/WORKERS)>=2*output/WORKERS) && x[j]<=0)) return 1;
    Job jobs[WORKERS];
    pthread_t threads[WORKERS];
    for (int j=0; j<WORKERS; ++j)
        jobs[j]=(Job){x+j*(n/WORKERS),y+j*(output/WORKERS),n/WORKERS/TENORS/(mode?3:1),mode};
    for (int run=0; run<11; ++run) {
        double start=now();
        for (int j=0; j<WORKERS; ++j)
            if (pthread_create(&threads[j],NULL,worker,&jobs[j])) return 1;
        for (int j=0; j<WORKERS; ++j)
            if (pthread_join(threads[j],NULL)) return 1;
        double elapsed=now()-start;
        if (run>=2) printf("%.12f\n",elapsed);
    }
    FILE *out=fopen("target/clang.bin","wb");
    if (!out || fwrite(y,sizeof(double),output,out)!=output || fclose(out)) return 1;
    free(x); free(y);
}
