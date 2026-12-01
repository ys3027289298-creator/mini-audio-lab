
/* doppler: pitch shift from relative velocity. */
#include <stdio.h>
#include <math.h>

#define C_SOUND 343.0

/* observed frequency = source_freq * (c + v_listener) / (c + v_source)
   positive velocity means approaching */
static int doppler(double f0, double v_listener, double v_source, double* out) {
    if (!out || f0 <= 0.0) return -1;
    double den = C_SOUND - v_source;           /* approaching source shrinks it */
    if (den <= 1.0) return -2;                 /* source outruns sound */
    *out = f0 * (C_SOUND + v_listener) / den;
    return 0;
}

/* ratio helper: 1.0 means no shift */
static double ratio(double v_listener, double v_source) {
    return (C_SOUND + v_listener) / (C_SOUND - v_source);
}

static int failures = 0;
static void check(const char* n, int ok) { printf("%s=%d\n", n, ok?1:0); if(!ok) failures++; }

int main(void) {
    double f = 0.0;
    check("static", doppler(440.0, 0.0, 0.0, &f) == 0 && fabs(f - 440.0) < 1e-6);
    check("no_shift_ratio", fabs(ratio(0.0, 0.0) - 1.0) < 1e-9);

    /* source approaching -> higher pitch */
    doppler(440.0, 0.0, 34.3, &f);
    check("approaching_higher", f > 440.0);
    check("approaching_amount", fabs(f - 440.0 * 343.0 / 308.7) < 1e-3);

    /* source receding -> lower pitch */
    doppler(440.0, 0.0, -34.3, &f);
    check("receding_lower", f < 440.0);

    /* listener moving toward a static source also raises the pitch */
    doppler(440.0, 34.3, 0.0, &f);
    check("listener_higher", f > 440.0);

    /* the two are not symmetric: moving source shifts more than listener */
    double a = 0.0, b = 0.0;
    doppler(440.0, 0.0, 34.3, &a);
    doppler(440.0, 34.3, 0.0, &b);
    check("asymmetric", a > b);

    check("bad", doppler(0.0, 0.0, 0.0, &f) == -1);
    check("supersonic", doppler(440.0, 0.0, 400.0, &f) == -2);

    printf("all_ok=%d\n", failures == 0);
    return failures == 0 ? 0 : 1;
}
