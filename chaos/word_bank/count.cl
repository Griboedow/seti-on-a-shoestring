// Row order is [scene, endpoint, message, better-or-tied] in uint pairs.
// Each work item evaluates one complete Boolean rule for the hidden sign.
__kernel void sum_credit(__global const uint2 *comparisons,
                         __constant const uint *credit,
                         const uint scenes, __global uint *answers) {
    const uint rule = get_global_id(0);
    const uint chosen = rule | ((rule ^ 65535u) << 16);
    uint total = 0;
    for (uint s=0; s<scenes; ++s) {
        for (uint j=0; j<16; ++j) {
            const uint actual = j + (1u-((rule >> j) & 1u))*16u;
            const uint2 masks = comparisons[32u*s + actual];
            if (!(masks.x & chosen)) {
                total += credit[popcount(masks.y & chosen)];
            }
        }
    }
    answers[rule] = total;
}
