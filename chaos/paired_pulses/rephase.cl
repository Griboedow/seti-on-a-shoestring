// High 16 bits hold the distance, low 16 bits hold every minimizing word.
__kernel void rephase(__global const uchar *ref, __global const uchar *words,
                      __global uint *out) {
    const int j = get_global_id(0);
    const int r = get_global_id(1);
    __global const uchar *x = words + r * 1292 + j;
    int best = 16, mask = 0;
    for (int gap=0; gap<16; ++gap) {
        int count = 0;
        for (int i=0; i<16; ++i) {
            if (i!=gap)
                count += ref[i]!=x[8*i-(i>gap)];
        }
        if (count < best) {
            best = count;
            mask = 0;
        }
        if (count == best)
            mask |= 1<<gap;
    }
    out[r * 1173 + j] = ((uint)best<<16) | mask;
}
