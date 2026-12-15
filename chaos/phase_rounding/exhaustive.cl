#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#pragma OPENCL FP_CONTRACT OFF

// One workgroup handles a pulse. One lane enumerates one choice per frequency
// for hand A and then checks it against all 256 possible sums for hand B.
__kernel void endpoints(__global const double2 *left,
                        __global const double2 *right,
                        __global double2 *bounds) {
    const uint row = get_group_id(0);
    const uint k = get_local_id(0);
    const uint offset = row*16;
    __local double2 points[256];
    __local double2 limits[256];
    double2 a = (double2)(0.,0.);
    double2 b = (double2)(0.,0.);
    for (uint j=0; j<8; ++j) {
        const uint p = offset+j;
        const int use_upper = k & (1u<<j);
        a += use_upper ? right[p] : left[p];
        b += use_upper ? right[p+8] : left[p+8];
    }
    points[k] = b;
    barrier(CLK_LOCAL_MEM_FENCE);
    double lo = 2., hi = -2.;
    for (uint i=0; i<256; ++i) {
        const double2 q = points[i];
        const double z = a.x*q.x + a.y*q.y;
        lo = fmin(lo,z);
        hi = fmax(hi,z);
    }
    limits[k] = (double2)(lo,hi);
    barrier(CLK_LOCAL_MEM_FENCE);
    for (uint d=128; d; d>>=1) {
        if (k<d) {
            limits[k] = (double2)(fmin(limits[k].x,limits[k+d].x),
                                  fmax(limits[k].y,limits[k+d].y));
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    if (k==0)
        bounds[row] = limits[0];
}
