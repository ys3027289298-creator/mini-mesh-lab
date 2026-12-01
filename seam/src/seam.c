
/* seam: split vertices along a seam and keep the two sides consistent. */
#include <stdio.h>

/* a vertex must be duplicated when its sides disagree */
static int needs_split(double normal_a, double normal_b, double thresh) {
    if (thresh < 0.0) return -1;
    return fabs(normal_a - normal_b) > thresh;
}

/* after splitting, each side keeps its own value */
static int split_value(double* out_a, double* out_b, double va, double vb) {
    if (!out_a || !out_b) return -1;
    *out_a = va; *out_b = vb;
    return 0;
}

/* splitting costs vertices; count the final total */
static int vertex_count(int base, int splits) {
    if (base <= 0 || splits < 0) return -1;
    return base + splits;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("split", needs_split(0.0, 1.0, 0.5) == 1);
    check("no_split", needs_split(0.0, 0.1, 0.5) == 0);
    check("exact", needs_split(0.0, 0.5, 0.5) == 0);
    check("bad", needs_split(0.0, 1.0, -1.0) == -1);

    double a = 0.0, b = 0.0;
    check("vals", split_value(&a, &b, 0.25, 0.75) == 0);
    check("kept", a == 0.25 && b == 0.75);
    check("vals_bad", split_value(NULL, &b, 0, 0) == -1);

    check("count", vertex_count(100, 20) == 120);
    check("count_bad", vertex_count(0, 1) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
