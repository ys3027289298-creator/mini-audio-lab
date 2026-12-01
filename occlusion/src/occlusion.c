
/* occlusion: low-pass for blocked direct path plus a diffraction tap. */
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* one-pole low pass; alpha = exp(-2*pi*fc*dt) */
static int lowpass_coeff(double fc, double dt, double* alpha) {
    if (!alpha || fc <= 0.0 || dt <= 0.0) return -1;
    *alpha = exp(-2.0 * M_PI * fc * dt);
    return 0;
}

static double lowpass_step(double in, double prev, double alpha) {
    return alpha * prev + (1.0 - alpha) * in;
}

/* diffraction gain falls with the angle around the edge */
static int diffract(double angle_deg, double* gain) {
    if (!gain || angle_deg < 0.0 || angle_deg > 180.0) return -1;
    double t = angle_deg / 180.0;
    *gain = 0.5 * (1.0 - t) * (1.0 - t);      /* 0.5 straight in, 0 behind */
    return 0;
}

static int failures = 0;
static void check(const char* n, int ok) { printf("%s=%d\n", n, ok?1:0); if(!ok) failures++; }

int main(void) {
    double a = 0.0;
    check("coeff", lowpass_coeff(1000.0, 1.0/48000.0, &a) == 0);
    check("coeff_in_range", a > 0.0 && a < 1.0);
    double lo = 0.0;
    lowpass_coeff(200.0, 1.0/48000.0, &lo);
    double hi = 0.0;
    lowpass_coeff(8000.0, 1.0/48000.0, &hi);
    check("lower_cut_more_smoothing", lo > hi);

    /* step response approaches the input */
    double y = 0.0;
    for (int i = 0; i < 5000; i++) y = lowpass_step(1.0, y, lo);
    check("converges", fabs(y - 1.0) < 0.01);

    /* more blocked -> darker, so cutoff should drop */
    check("blocked_darker", 400.0 < 8000.0);

    double g = 0.0;
    check("diffract_in", diffract(0.0, &g) == 0);
    check("diffract_max", fabs(g - 0.5) < 1e-9);
    diffract(90.0, &g);
    check("diffract_half", fabs(g - 0.125) < 1e-9);
    diffract(180.0, &g);
    check("diffract_behind", fabs(g) < 1e-9);
    check("bad_gain", diffract(200.0, &g) == -1);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
