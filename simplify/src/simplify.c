
/* simplify: quadric error metric for edge collapse. */
#include <stdio.h>
#include <math.h>

/* cost of collapsing an edge, from the squared distance to the two planes */
static double edge_cost(double d1, double d2) {
    if (d1 < 0.0 || d2 < 0.0) return -1.0;
    return d1*d1 + d2*d2;
}

/* the collapse is allowed only while the error stays under budget */
static int may_collapse(double cost, double budget) {
    if (budget < 0.0) return -1;
    return cost <= budget ? 1 : 0;
}

/* faces removed after k collapses, given the average valence v */
static int faces_left(int faces, int k, double v) {
    if (faces < 0 || k < 0 || v <= 0.0) return -1;
    int gone = (int)(k * v);
    return faces - gone < 0 ? 0 : faces - gone;
}

/* reduction ratio achieved */
static double ratio(int before, int after) {
    if (before <= 0 || after < 0) return -1.0;
    return 1.0 - (double)after / before;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("cost", fabs(edge_cost(3.0, 4.0) - 25.0) < 1e-9);
    check("cost_zero", edge_cost(0.0, 0.0) == 0.0);
    check("cost_bad", edge_cost(-1.0, 0.0) < 0.0);

    check("allow", may_collapse(1.0, 2.0) == 1);
    check("deny", may_collapse(3.0, 2.0) == 0);
    check("exact", may_collapse(2.0, 2.0) == 1);
    check("budget_bad", may_collapse(1.0, -1.0) == -1);

    check("faces", faces_left(100, 2, 2.5) == 95);
    check("faces_clamp", faces_left(4, 100, 2.5) == 0);
    check("faces_bad", faces_left(-1, 1, 1.0) == -1);

    check("ratio", fabs(ratio(100, 50) - 0.5) < 1e-9);
    check("ratio_bad", ratio(0, 0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
