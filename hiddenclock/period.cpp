// Exhaustive folded-window search on sparse events. Called by clock_search.py.
#include <algorithm>
#include <cmath>
#include <vector>

extern "C" void scan(const double *times, int n, const double *periods, int length,
                     double width, double *out) {
    std::vector<double> phase(n*2);
    double best = -1.;
    for (int k = 0; k < length; ++k) {
        double period = periods[k];
        double inverse = 1. / period;
        for (int i = 0; i < n; ++i) {
            double u = (times[i]-100.)*inverse;
            phase[i] = (u-std::floor(u))*period;
        }
        std::sort(phase.begin(),phase.begin()+n);
        for (int i = 0; i < n; ++i) phase[n+i] = phase[i]+period;
        int m = 0, j = 0;
        double middle = 0.;
        for (int i = 0; i < n; ++i) {
            while (j < i+n && phase[j]-phase[i] <= width) ++j;
            if (j-i>m) {
                m = j-i;
                middle = .5*(phase[i]+phase[j-1]);
            }
        }
        double p = width*inverse;
        double gain = 0;
        if (m>n*p) {
            gain = m*std::log(m/(n*p));
            if (m<n) gain += (n-m)*std::log((n-m)/(n*(1.-p)));
        }
        if (gain>best) {
            best = gain;
            out[0] = period;
            out[1] = middle >= period ? middle-period : middle;
            out[2] = m;
            out[3] = gain;
            out[4] = k;
        }
    }
}
