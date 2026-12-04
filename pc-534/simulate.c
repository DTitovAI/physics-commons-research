/* Floating time integrator for calibration candidates only. */
#include <math.h>
#include <stddef.h>

int simulate(double pressure, int w1, int w2, int tick, const double *act, double *rates) {
    const double gamma0=3213.0/32000.0, dt=1e-6*tick;
    double g=0.0, f=0.0;
    for (int frame=1; frame<=6000; ++frame) {
        for (int step=0; step<4096/tick; ++step) {
            const double j=0.546-0.089*f, gap=j-0.470;
            if (gap<=0) return 0;
            const double eta=0.006*(j/gap)*(j/gap);
            g=(g+dt*pressure/0.2625)/(1+dt*eta/0.2625);
            const double sample=g*eta;
            if (!(sample>=0 && sample<256)) return 0;
            const double index=80*sample;
            const int cell=(int)index;
            const double eq=act[cell]+(index-cell)*(act[cell+1]-act[cell]);
            const double p=f*89./76.;
            const double q=1+3*p*(1-p)*((w1/1000.-1)*(1-p)+(w2/1000.-1)*p);
            const double rate=(g+0.425*q)/gamma0;
            f=(f+dt*rate*eq)/(1+dt*rate);
        }
        if (frame>=2000) rates[frame-2000]=g;
    }
    return 1;
}
