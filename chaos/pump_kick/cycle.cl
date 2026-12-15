#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#define W 6.283185307179586476925286766559
#define V (2.0*W)

// z = (x, xdot / W, y, ydot / V)
inline double4 pump(double4 z, double p) {
    return (double4)(W*z.y,
                     -W*z.x + (25.0/W)*z.z*p - (.02*W*W)*z.y*z.y*z.y,
                     V*z.w,
                     -V*z.z + (25.0/V)*z.x*p - (.02*V*V)*z.w*z.w*z.w);
}

inline double4 couple(double4 z) {
    return (double4)(W*z.y, -W*z.x + (4.4/W)*z.x*z.z,
                     V*z.w, -V*z.z + (2.2/V)*z.x*z.x);
}

inline double2 linear(double2 q, double4 m) {
    return (double2)(dot(m.xy, q), dot(m.zw, q));
}

__kernel void advance(__global double4 *state, __global const double *table,
                      double4 stiff, double4 decay_x, double4 decay_y,
                      int n, double h) {
    int k = get_global_id(0);
    double4 z = state[k];
    // II: stiffness detuning only when commanded, other oscillator damped.
    z.xy = linear(z.xy, stiff);
    z.zw = linear(z.zw, decay_y);
    // III: nonlinear conservative coupling.
    for (int j=0; j<n; ++j) {
        double4 a = couple(z);
        double4 b = couple(z + .5*h*a);
        double4 c = couple(z + .5*h*b);
        double4 d = couple(z + h*c);
        z += (h/6.0)*(a+2.0*b+2.0*c+d);
    }
    // IV: oscillator Y advances exactly eight cycles.
    z.xy = linear(z.xy, decay_x);
    // I: pump, sampled at the beginning, midpoint and end of each substep.
    for (int j=0; j<n; ++j) {
        double mid = table[2*j+1];
        double4 a = pump(z, table[2*j]);
        double4 b = pump(z + .5*h*a, mid);
        double4 c = pump(z + .5*h*b, mid);
        double4 d = pump(z + h*c, table[2*j+2]);
        z += (h/6.0)*(a+2.0*b+2.0*c+d);
    }
    state[k] = z;
}
