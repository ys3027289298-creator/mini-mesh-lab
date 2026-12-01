
/* uv: overlap and stretch metrics for an unwrap. */
#include <stdio.h>
#include <math.h>

/* area distortion of one triangle */
static double stretch(double uv_area, double mesh_area) {
    if (mesh_area <= 0.0 || uv_area < 0.0) return -1.0;
    return uv_area / mesh_area;
}

/* chart overlap ratio */
static double overlap(int shared, int total) {
    if (total <= 0 || shared < 0) return -1.0;
    return (double)shared / total;
}

/* both metrics must pass their budgets */
static int acceptable(double ov, double ov_max, double st_var, double st_max) {
    if (ov < 0.0 || st_var < 0.0 || ov_max <= 0.0 || st_max <= 0.0) return -1;
    return (ov <= ov_max && st_var <= st_max) ? 1 : 0;
}

/* seams trade overlap for stretch; report the net */
static double net(double ov, double st, double w_ov, double w_st) {
    if (w_ov < 0.0 || w_st < 0.0) return -1.0;
    return w_ov * ov + w_st * st;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("stretch", fabs(stretch(2.0, 1.0) - 2.0) < 1e-9);
    check("stretch_zero", stretch(0.0, 1.0) == 0.0);
    check("stretch_bad", stretch(1.0, 0.0) < 0.0);

    check("overlap", fabs(overlap(1, 4) - 0.25) < 1e-9);
    check("overlap_bad", overlap(1, 0) < 0.0);

    check("ok", acceptable(0.01, 0.05, 0.2, 0.5) == 1);
    check("over_overlap", acceptable(0.9, 0.05, 0.2, 0.5) == 0);
    check("over_stretch", acceptable(0.01, 0.05, 0.9, 0.5) == 0);
    check("acc_bad", acceptable(-1, 0.05, 0.2, 0.5) == -1);

    check("net", fabs(net(0.1, 0.2, 2.0, 1.0) - 0.4) < 1e-9);
    check("net_bad", net(0.1, 0.2, -1, 1) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
