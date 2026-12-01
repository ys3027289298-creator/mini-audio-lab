
/* conv: direct convolution reverb over a short impulse response. */
#include <stdio.h>
#include <math.h>

#define IRMAX 64

typedef struct { double h[IRMAX]; int n; } Ir;

static int ir_set(Ir* ir, const double* taps, int n) {
    if (!ir || !taps || n <= 0 || n > IRMAX) return -1;
    for (int i = 0; i < n; i++) ir->h[i] = taps[i];
    ir->n = n;
    return 0;
}

static double ir_energy(const Ir* ir) {
    double e = 0.0;
    for (int i = 0; i < ir->n; i++) e += ir->h[i] * ir->h[i];
    return e;
}

/* a decaying exponential response with the given rt60 */
static int ir_make(Ir* ir, int n, double rt60, double dt) {
    if (!ir || n <= 0 || n > IRMAX || rt60 <= 0.0 || dt <= 0.0) return -1;
    for (int i = 0; i < n; i++) {
        double t = i * dt;
        ir->h[i] = exp(-6.9078 * t / rt60);   /* ln(1000) */
    }
    ir->n = n;
    return 0;
}

static double convolve(const Ir* ir, const double* x, int n, int at) {
    double y = 0.0;
    for (int k = 0; k < ir->n && k <= at; k++)
        if (at - k < n) y += ir->h[k] * x[at - k];
    return y;
}

static int failures = 0;
static void check(const char* n, int ok) { printf("%s=%d\n", n, ok?1:0); if(!ok) failures++; }

int main(void) {
    Ir ir;
    check("make", ir_make(&ir, 32, 0.5, 1.0/48000.0) == 0);
    check("peak_first", ir.h[0] > ir.h[1]);
    check("decays", ir.h[31] < ir.h[0]);
    check("energy_positive", ir_energy(&ir) > 0.0);

    Ir shortr, longr;
    ir_make(&shortr, 32, 0.2, 1.0/48000.0);
    ir_make(&longr, 32, 2.0, 1.0/48000.0);
    check("longer_rt_more_energy", ir_energy(&longr) > ir_energy(&shortr));

    double x[8] = {1,0,0,0,0,0,0,0};
    check("impulse_echo", fabs(convolve(&ir, x, 8, 0) - 1.0) < 1e-9);
    check("tail_nonzero", convolve(&ir, x, 8, 3) > 0.0);
    check("tail_short_ir_zero", fabs(convolve(&ir, x, 8, 40)) < 1e-12);

    int small = ir_make(&ir, 0, 0.5, 1.0/48000.0);
    check("bad_n", small == -1);
    check("bad_rt", ir_make(&ir, 8, 0.0, 1.0/48000.0) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
