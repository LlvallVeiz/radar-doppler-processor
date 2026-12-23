#ifndef RDP_COMPLEX_H
#define RDP_COMPLEX_H

#include <math.h>

#define RDP_PI 3.14159265358979323846

/** Minimal double-precision complex number used across the processor. */
typedef struct {
    double re;
    double im;
} cplx;

static inline cplx cplx_make(double re, double im) {
    cplx z = {re, im};
    return z;
}

static inline cplx cplx_add(cplx a, cplx b) {
    return cplx_make(a.re + b.re, a.im + b.im);
}

static inline cplx cplx_sub(cplx a, cplx b) {
    return cplx_make(a.re - b.re, a.im - b.im);
}

static inline cplx cplx_mul(cplx a, cplx b) {
    return cplx_make(a.re * b.re - a.im * b.im,
                     a.re * b.im + a.im * b.re);
}

static inline cplx cplx_scale(cplx a, double s) {
    return cplx_make(a.re * s, a.im * s);
}

static inline cplx cplx_conj(cplx a) {
    return cplx_make(a.re, -a.im);
}

static inline cplx cplx_from_polar(double amplitude, double phase_rad) {
    return cplx_make(amplitude * cos(phase_rad), amplitude * sin(phase_rad));
}

static inline double cplx_abs2(cplx a) {
    return a.re * a.re + a.im * a.im;
}

static inline double cplx_abs(cplx a) {
    return hypot(a.re, a.im);
}

#endif /* RDP_COMPLEX_H */
