// Sum four unsigned two-bit powers per byte. Alternate frequency bundles.
__kernel void align(__global const uchar *src, __constant int *delay,
                    __global ushort *dst) {
    const int t = get_global_id(0);
    uint a=0, b=0;
    for (int j=0; j<114; ++j) {
        const uchar v = src[(t+delay[j])*128+7+j];
        const uint q = (v&3)+((v>>2)&3)+((v>>4)&3)+(v>>6);
        if (j&1) b+=q;
        else a+=q;
    }
    dst[2*t] = (ushort)a;
    dst[2*t+1] = (ushort)b;
}
