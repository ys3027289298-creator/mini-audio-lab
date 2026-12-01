
/* distance: attenuation curves and their crossover. */
#include <stdio.h>
#include <math.h>

/* inverse distance, clamped inside a near radius to avoid blowup */
static int atten_inverse(double d, double r_near, double* out) {
    if (!out || d < 0.0 || r_near <= 0.0) return -1;
    double e = d < r_near ? r_near : d;
    *out = r_near / e;
    return 0;
}

/* linear rolloff to zero at max distance */
static int atten_linear(double d, double r_max, double* out) {
    if (!out || d < 0.0 || r_max <= 0.0) return -1;
    if (d >= r_max) { *out = 0.0; return 0; }
    *out = 1.0 - d / r_max;
    return 0;
}

/* distance where the two curves are equal, or -1 when they never meet */
static double crossover(double r_near, double r_max) {
    if (r_near <= 0.0 || r_max <= r_near) return -1.0;
    /* r_near/d == 1 - d/r_max  ->  d^2 - r_max d + r_near r_max = 0 */
    double disc = r_max * r_max - 4.0 * r_near * r_max;
    if (disc < 0.0) return -1.0;
    double r1 = (r_max - sqrt(disc)) / 2.0;
    double r2 = (r_max + sqrt(disc)) / 2.0;
    if (r1 > r_near && r1 < r_max) return r1;
    if (r2 > r_near && r2 < r_max) return r2;
    return -1.0;
}

static int failures = 0;
static void check(const char* n, int ok) { printf("%s=%d\n", n, ok?1:0); if(!ok) failures++; }

int main(void) {
    double a = 0.0;
    check("inv_near", atten_inverse(0.0, 1.0, &a) == 0 && fabs(a - 1.0) < 1e-9);
    check("inv_far", atten_inverse(10.0, 1.0, &a) == 0 && fabs(a - 0.1) < 1e-9);
    check("inv_clamped", atten_inverse(0.5, 1.0, &a) == 0 && fabs(a - 1.0) < 1e-9);
    check("inv_never_zero", atten_inverse(1e6, 1.0, &a) == 0 && a > 0.0);

    check("lin_full", atten_linear(0.0, 10.0, &a) == 0 && fabs(a - 1.0) < 1e-9);
    check("lin_half", atten_linear(5.0, 10.0, &a) == 0 && fabs(a - 0.5) < 1e-9);
    check("lin_zero", atten_linear(10.0, 10.0, &a) == 0 && fabs(a) < 1e-9);
    check("lin_beyond", atten_linear(20.0, 10.0, &a) == 0 && fabs(a) < 1e-9);

    double x = crossover(1.0, 10.0);
    check("crossover_exists", x > 0.0);
    double l = 0.0, r = 0.0;
    atten_inverse(x, 1.0, &l);
    atten_linear(x, 10.0, &r);
    check("crossover_equal", fabs(l - r) < 1e-6);
    check("no_crossover", crossover(5.0, 5.0) < 0.0);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
