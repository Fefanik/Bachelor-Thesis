#include <fftw3.h>

void __ogg_fdrffti(int n, double *wsave) { (void)n; (void)wsave; }
void __ogg_fdrfftf(int n, double *x, double *wsave) {
    (void)wsave;
    fftw_plan p = fftw_plan_r2r_1d(n, x, x, FFTW_R2HC, FFTW_ESTIMATE);
    fftw_execute(p);
    fftw_destroy_plan(p);
}
