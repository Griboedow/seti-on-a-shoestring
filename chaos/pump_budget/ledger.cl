inline double energy(double4 a) {
    return dot(a.xy,a.xy)+4*dot(a.zw,a.zw);
}

inline double4 rates(double4 a, double c, double4 pars) {
    double supplied = -6*pars.x*a.x*a.z*c/W;
    double u = a.y*a.y, v = 4*a.w*a.w;
    return (double4)(supplied, fmax(0.,supplied), 2*pars.y*W*W*(u*u+v*v), 0.);
}

// Work and dissipation use omega^2/2 as the unit of energy.
__kernel void budget(__global double4 *state, __global const double2 *t,
                     double4 stiff, double4 decay_x, double4 decay_y,
                     int n, double h, double4 pars, __global double16 *records) {
    int k = get_global_id(0);
    double4 z = state[k];
    double initial = energy(z);
    double into = pars.w*z.x*z.x;
    double diss_y = 4*dot(z.zw,z.zw);
    z.xy = linear(z.xy,stiff);
    z.zw = linear(z.zw,decay_y);
    double back = -pars.w*z.x*z.x;
    diss_y -= 4*dot(z.zw,z.zw);
    double link = -2*pars.z*z.x*z.x*z.z/(W*W);
    double start = energy(z);
    for (int j=0; j<n; ++j) {
        double4 a = couple(z,pars);
        double4 b = couple(z+.5*h*a,pars);
        double4 c = couple(z+.5*h*b,pars);
        double4 d = couple(z+h*c,pars);
        z += (h/6.)*(a+2.*b+2.*c+d);
    }
    double unlink = 2*pars.z*z.x*z.x*z.z/(W*W);
    double internal = energy(z)-start-link-unlink;
    double diss_x = dot(z.xy,z.xy);
    z.xy = linear(z.xy,decay_x);
    diss_x -= dot(z.xy,z.xy);
    double4 costs = (double4)(0.);
    for (int j=0; j<n; ++j) {
        double2 pre = t[2*j], mid = t[2*j+1], post = t[2*j+2];
        double4 a = pump(z,pre.x,pars);
        double4 zb = z+.5*h*a;
        double4 b = pump(zb,mid.x,pars);
        double4 zc = z+.5*h*b;
        double4 c = pump(zc,mid.x,pars);
        double4 zd = z+h*c;
        double4 d = pump(zd,post.x,pars);
        costs += (h/6.)*(rates(z,pre.y,pars)+2.*rates(zb,mid.y,pars)
                         +2.*rates(zc,mid.y,pars)+rates(zd,post.y,pars));
        z += (h/6.)*(a+2.*b+2.*c+d);
    }
    double net = costs.x+link+unlink+into+back;
    double plus_cmd = fmax(into,0.)+fmax(back,0.);
    double plus_link = fmax(link,0.)+fmax(unlink,0.);
    double plus = costs.y+plus_cmd+plus_link;
    double loss = costs.z+diss_x+diss_y;
    double delta = energy(z)-initial;
    records[k] = (double16)(net, plus, into+back, plus_cmd, link+unlink, plus_link,
                            costs.x,costs.y,costs.z,diss_x,diss_y,delta,initial,
                            net-loss-delta, internal, energy(z));
    state[k]=z;
}
