
/* degenerate: detect zero-area and duplicate triangles before export. */
#include <stdio.h>
#include <math.h>

static double area2(double ax, double ay, double bx, double by, double cx, double cy) {
    return fabs((bx-ax)*(cy-ay) - (by-ay)*(cx-ax)) * 0.5;
}

static int is_degenerate(double area, double eps) {
    if (eps < 0.0) return -1;
    return area <= eps ? 1 : 0;
}

/* identical vertex triples are duplicates regardless of order */
static int same_tri(int a0,int a1,int a2, int b0,int b1,int b2) {
    int m[3] = {a0,a1,a2}, n[3] = {b0,b1,b2};
    for (int i = 0; i < 3; i++) {
        int found = 0;
        for (int j = 0; j < 3; j++) if (m[i] == n[j]) { found = 1; n[j] = -999; break; }
        if (!found) return 0;
    }
    return 1;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("area", fabs(area2(0,0, 1,0, 0,1) - 0.5) < 1e-9);
    check("collinear", area2(0,0, 1,1, 2,2) == 0.0);
    check("degenerate", is_degenerate(0.0, 1e-6) == 1);
    check("fine", is_degenerate(0.5, 1e-6) == 0);
    check("bad_eps", is_degenerate(0.5, -1.0) == -1);

    check("dup", same_tri(0,1,2, 2,0,1) == 1);
    check("not_dup", same_tri(0,1,2, 0,1,3) == 0);
    check("dup_rev", same_tri(0,1,2, 2,1,0) == 1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
