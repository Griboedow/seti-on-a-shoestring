__kernel void advance_variable(__global double4 *state, __global const double2 *wave,
                               __global const double2 *phasor,
                               double4 stiff, double4 decay_x, double4 decay_y,
                               int n, double h, double4 pars) {
    int k = get_global_id(0);
    double4 z = state[k];
    double2 f = phasor[k];
    z.xy = linear(z.xy,stiff);
    z.zw = linear(z.zw,decay_y);
    for (int j=0; j<n; ++j) {
        double4 a = couple(z, pars);
        double4 b = couple(z + .5*h*a, pars);
        double4 c = couple(z + .5*h*b, pars);
        double4 d = couple(z + h*c, pars);
        z += (h/6.)*(a+2.*b+2.*c+d);
    }
    z.xy = linear(z.xy,decay_x);
    for (int j=0; j<n; ++j) {
        double p = dot(wave[2*j],f);
        double q = dot(wave[2*j+1],f);
        double r = dot(wave[2*j+2],f);
        double4 a = pump(z,p,pars);
        double4 b = pump(z + .5*h*a,q,pars);
        double4 c = pump(z + .5*h*b,q,pars);
        double4 d = pump(z + h*c,r,pars);
        z += (h/6.)*(a+2.*b+2.*c+d);
    }
    state[k]=z;
}
