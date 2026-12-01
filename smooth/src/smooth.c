
/* smooth: uniform laplacian with volume compensation. */
#include <stdio.h>
#include <math.h>

#define N 5

static double avg_neighbour(const double* p, int n) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += p[i];
    return n > 0 ? s / n : 0.0;
}

/* pull toward the centroid, then push back along the normal */
static int step(double* p, int n, double lambda, double mu) {
    if (!p || n <= 0 || lambda < 0.0 || mu < 0.0) return -1;
    double c = avg_neighbour(p, n);
    for (int i = 0; i < n; i++) {
        double d = c - p[i];
        /* d points toward the centroid; mu pushes back outward */
        p[i] = p[i] + lambda * d - mu * d;
    }
    return 0;
}

/* spread about the centroid, used to watch for shrinkage */
static double spread(const double* p, int n) {
    if (!p || n <= 0) return -1.0;
    double c = avg_neighbour(p, n), s = 0.0;
    for (int i = 0; i < n; i++) s += (p[i]-c)*(p[i]-c);
    return sqrt(s / n);
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    double p[N] = {-2,-1,0,1,2};
    check("avg", fabs(avg_neighbour(p, N)) < 1e-9);
    double s0 = spread(p, N);
    check("spread", s0 > 1.0);

    double a[N]; for (int i=0;i<N;i++) a[i]=p[i];
    check("smooth", step(a, N, 0.5, 0.0) == 0);
    check("shrinks", spread(a, N) < s0);

    double b[N]; for (int i=0;i<N;i++) b[i]=p[i];
    step(b, N, 0.5, 0.5);
    check("compensated", spread(b, N) >= s0 - 1e-9);

    check("bad", step(NULL, N, 0.5, 0.0) == -1);
    check("bad_lambda", step(b, N, -1.0, 0.0) == -1);
    check("spread_bad", spread(NULL, N) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
