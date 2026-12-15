#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#define W 6.283185307179586476925286766559
#define V (2.0*W)

// Parameters are kappa, beta and epsilon after duration and strength scaling.
inline double4 pump(double4 z, double p, double4 pars) {
    return (double4)(W*z.y,
                     -W*z.x + (pars.x/W)*z.z*p - (pars.y*W*W)*z.y*z.y*z.y,
                     V*z.w,
                     -V*z.z + (pars.x/V)*z.x*p - (pars.y*V*V)*z.w*z.w*z.w);
}

inline double4 couple(double4 z, double4 pars) {
    return (double4)(W*z.y, -W*z.x + (2*pars.z/W)*z.x*z.z,
                     V*z.w, -V*z.z + (pars.z/V)*z.x*z.x);
}

inline double2 linear(double2 q, double4 m) {
    return (double2)(dot(m.xy, q), dot(m.zw, q));
}

__kernel void advance(__global double4 *state, __global const double *table,
                      double4 stiff, double4 decay_x, double4 decay_y,
                      int n, double h, double4 pars) {
    int k = get_global_id(0);
    double4 z = state[k];
    z.xy = linear(z.xy, stiff);
    z.zw = linear(z.zw, decay_y);
    for (int j=0; j<n; ++j) {
        double4 a = couple(z, pars);
        double4 b = couple(z + .5*h*a, pars);
        double4 c = couple(z + .5*h*b, pars);
        double4 d = couple(z + h*c, pars);
        z += (h/6.0)*(a+2.0*b+2.0*c+d);
    }
    z.xy = linear(z.xy, decay_x);
    for (int j=0; j<n; ++j) {
        double mid = table[2*j+1];
        double4 a = pump(z, table[2*j], pars);
        double4 b = pump(z + .5*h*a, mid, pars);
        double4 c = pump(z + .5*h*b, mid, pars);
        double4 d = pump(z + h*c, table[2*j+2], pars);
        z += (h/6.0)*(a+2.0*b+2.0*c+d);
    }
    state[k] = z;
}
