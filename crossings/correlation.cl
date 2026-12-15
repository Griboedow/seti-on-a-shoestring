// One work group per displaced comparison and photometric reduction.
#pragma OPENCL EXTENSION cl_khr_fp64 : enable
#define N 66
#define W 128
inline double4 total(double4 x, __local double4 *buf, int i) {
    buf[i]=x;
    barrier(CLK_LOCAL_MEM_FENCE);
    for (int j=W/2;j>0;j>>=1) {
        if(i<j) buf[i]+=buf[i+j];
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    double4 z=buf[0];
    barrier(CLK_LOCAL_MEM_FENCE);
    return z;
}
__kernel void correlate(__global const double *first, __global const double *second,
                        __global double *output, const int size) {
    const int row=get_group_id(0),i=get_local_id(0);
    __local double4 tmp[W];
    __local double2 x[W];
    __local int mask[W];
    double2 f=i<N ? (double2)(first[(row/size)*N+i],second[row*N+i]) : 0.;
    const int good=i<N && isfinite(f.x) && isfinite(f.y);
    mask[i]=good;
    x[i]=good ? f : 0.;
    barrier(CLK_LOCAL_MEM_FENCE);
    double2 z=0.;
    if (good) {
        double2 sum=0.;
        int count=0;
        for(int j=max(i-5,0);j<=min(i+5,N-1);j++) {
            sum+=x[j];
            count+=mask[j];
        }
        z=f-sum/(double)count;
    }
    const double4 scale=total((double4)(fabs(z),(double)good,0.),tmp,i);
    if(scale.z<58.) {
        if(i==0) output[row]=NAN;
        return;
    }
    const double2 cap=4.*scale.xy/scale.z;
    z=clamp(z,-cap,cap);
    const double2 mean=total((double4)(z,0.,0.),tmp,i).xy/scale.z;
    z=good ? z-mean : 0.;
    const double4 dots=total((double4)(z*z,z.x*z.y,0.),tmp,i);
    if(i==0) output[row]=dots.z/sqrt(dots.x*dots.y);
}
