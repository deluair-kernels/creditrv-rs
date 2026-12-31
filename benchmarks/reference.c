#include <math.h>
#include <stdio.h>
#include <time.h>

static double offsets[8192], out[8192], p[16][4], breaks[17];

static int grid(const double *restrict x, double *restrict y,
                const double coeff[][4], const double *knots) {
    for (int i = 0; i < 16; ++i) {
        const double *q = coeff[i];
        double h = knots[i+1] - knots[i];
        for (int j = 512*i; j < 512*(i+1); ++j) {
            double u = x[j];
            y[j] = u >= 0 && u <= h ?
                q[0] + u*(q[1] + u*(q[2] + u*q[3])) : NAN;
        }
    }
    int ok = 1;
    for (int j = 0; j < 8192; ++j) ok &= isfinite(y[j]);
    return ok;
}

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9*t.tv_nsec;
}

int main(void) {
    for (int i = 0; i <= 16; ++i) breaks[i] = i;
    for (int i = 0; i < 8192; ++i) offsets[i] = (i%512)/512.;
    for (int i = 0; i < 16; ++i)
        for (int j = 0; j <= i; ++j) {
            p[i][0] += j*j*j;
            p[i][1] += 3*j*j;
            p[i][2] += 3*j;
            p[i][3]++;
        }
    for (int run = 0; run < 11; ++run) {
        double start = now();
        for (int iter = 0; iter < 8192; ++iter) {
            __asm__ volatile("" ::: "memory");
            if (!grid(offsets, out, p, breaks)) return 1;
        }
        double elapsed = now()-start, sum = 0;
        for (int i = 0; i < 8192; ++i) sum += out[i];
        if (run >= 2) printf("%.12f %.17g\n", elapsed, sum);
    }
}
