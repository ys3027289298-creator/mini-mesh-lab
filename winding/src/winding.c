
/* winding: consistent triangle orientation from shared edges. */
#include <stdio.h>

typedef struct { int a, b, c; } Tri;

/* two triangles agree when the shared edge is traversed in opposite order */
static int consistent(Tri t, Tri u) {
    if (t.a == u.a && t.b == u.b) return 0;
    if (t.a == u.b && t.b == u.a) return 1;
    if (t.b == u.b && t.c == u.c) return 0;
    if (t.b == u.c && t.c == u.b) return 1;
    if (t.c == u.c && t.a == u.a) return 0;
    if (t.c == u.a && t.a == u.c) return 1;
    return -1;   /* no shared edge */
}

/* flipping a triangle reverses its winding */
static Tri flip(Tri t) { Tri r = { t.a, t.c, t.b }; return r; }

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    Tri t = {0,1,2};
    Tri same = {0,1,3};
    Tri opp  = {1,0,3};
    check("same", consistent(t, same) == 0);
    check("opposite", consistent(t, opp) == 1);
    check("disjoint", consistent(t, (Tri){7,8,9}) == -1);

    Tri f = flip(t);
    check("flip", f.b == 2 && f.c == 1);
    Tri g = flip(f);
    check("flip_twice", g.a == t.a && g.b == t.b && g.c == t.c);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
