// Exhaustive full-turn search. Inner loops are also used in every injected catalog.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <tuple>

namespace {
constexpr int min_period = 8, max_period = 64;
constexpr double rms_limit = .18, closure_limit = .40;
constexpr double inf = std::numeric_limits<double>::infinity();
struct Vector {
    double x, y, z;
    Vector operator+(Vector b) const { return {x + b.x, y + b.y, z + b.z}; }
    Vector operator-(Vector b) const { return {x - b.x, y - b.y, z - b.z}; }
    Vector operator*(double s) const { return {x * s, y * s, z * s}; }
    double dot(Vector b) const { return x * b.x + y * b.y + z * b.z; }
    double square() const { return dot(*this); }
    Vector cross(Vector b) const {
        return {y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x};
    }
};
static_assert(sizeof(Vector) == 3 * sizeof(double));
struct Basis {
    double c[max_period + 1][max_period + 1], s[max_period + 1][max_period + 1];
    Basis() {
        for (int p = min_period; p <= max_period; ++p) {
            for (int i = 0; i <= p; ++i) {
                double theta = 2 * std::acos(-1.) * i / p;
                c[p][i] = std::cos(theta);
                s[p][i] = std::sin(theta);
            }
        }
    }
};
const Basis basis;

struct Model {
    double h, r, axis_v;
    Vector u[max_period + 1];

    // Polar factor of the 3 x 2 matrix [b c], via its 2 x 2 Gram matrix.
    bool fit(const Vector *data, Vector sum, int p) {
        Vector b = {}, c = {};
        for (int k = 0; k < p; ++k) {
            b = b + data[k] * basis.c[p][k];
            c = c + data[k] * basis.s[p][k];
        }
        Vector a = b.cross(c);
        double det = std::sqrt(a.square());
        if (det < 1.e-10) return false;
        a = a * (1. / det);
        axis_v = a.z;
        if (std::abs(axis_v) > .90) return false;
        double trace = std::sqrt(b.square() + c.square() + 2 * det);
        h = sum.dot(a);
        r = trace; // The scale 1/p cancels when (h,r) are normalized.
        double scale = std::hypot(h, r);
        h /= scale;
        r /= scale;
        if (r < .60 || 2 * r * std::sqrt(1. - a.z * a.z) < .80) return false;
        // The orthogonal pair in the plane has c_hat = a x b_hat.
        Vector bh = (b + c.cross(a)) * (1. / trace);
        Vector ch = a.cross(bh);
        for (int k = 0; k <= p; ++k) {
            u[k] = a * h + bh * (r * basis.c[p][k]) + ch * (r * basis.s[p][k]);
        }
        return true;
    }

    double error(const Vector *v, int p, bool rotate) const {
        double closure = std::sqrt((v[0] - v[p]).square()) / closure_limit;
        if (closure > 1.) return inf;
        double rss = 0;
        if (rotate) {
            double dot = 0, cross = 0, vert = 0;
            for (int k = 0; k <= p; ++k) {
                dot += v[k].x * u[k].x + v[k].y * u[k].y;
                cross += v[k].x * u[k].y - v[k].y * u[k].x;
                vert += v[k].z * u[k].z;
            }
            rss = 2 * (p + 1 - std::hypot(dot, cross) - vert);
        } else {
            for (int k = 0; k <= p; ++k) rss += (u[k] - v[k]).square();
        }
        return std::max(closure, std::sqrt(std::max(0., rss) / (p + 1)) / rms_limit);
    }
};
} // namespace

// Output layout is declared in search.py. Windows can wrap at the rotation edge.
extern "C" void scan(int channels, int n, const Vector *u, const bool *valid, double *out) {
    std::fill(out, out + 20, 0.);
    double best = inf;
    int start = -1, period = -1, band = -1;
    Model winner = {};
    int exposure_p = -1, exposure_j = -1;
    for (int j = 0; j < n; ++j) {
        int lengths[8] = {};
        int first[2] = {}, second[2] = {};
        for (int c = 0; c < channels; ++c) {
            auto mask = valid + c * n;
            if (!mask[j]) continue;
            int k = 1;
            while (k <= max_period && mask[(j + k) % n]) ++k;
            lengths[c] = k - 1;
            int part = c % 2;
            if (lengths[c] > first[part]) {
                second[part] = first[part];
                first[part] = lengths[c];
            } else {
                second[part] = std::max(second[part], lengths[c]);
            }
        }
        int common = std::min(second[0], second[1]);
        out[0] += std::max(0, second[0] - min_period + 1);
        out[1] += std::max(0, second[1] - min_period + 1);
        out[2] += std::max(0, common - min_period + 1);
        if (common >= min_period && std::min(32, common) > exposure_p) {
            exposure_p = std::min(32, common);
            exposure_j = j;
        }
        for (int c = 0; c < channels; c += 2) {
            if (lengths[c] < min_period) continue;
            Vector window[max_period + 1], sum = {};
            for (int k = 0; k <= lengths[c]; ++k) window[k] = u[c * n + (j + k) % n];
            for (int p = 1; p <= lengths[c]; ++p) {
                sum = sum + window[p - 1];
                if (p < min_period) continue;
                ++out[3];
                if ((window[0] - window[p]).square() > closure_limit * closure_limit) continue;
                ++out[4];
                // Centering is a contraction. Any match must retain enough dispersion
                // about the mean over the first p samples to fit a radius >= 0.60.
                double lower = .60 - rms_limit * std::sqrt(1. + 1. / p);
                if (p * p - sum.square() < p * p * lower * lower) continue;
                ++out[5];
                Model model;
                if (!model.fit(window, sum, p)) continue;
                ++out[6];
                double anchor = model.error(window, p, false);
                if (anchor > 1.) continue;
                ++out[7];
                double other = inf;
                for (int d = 0; d < channels; d += 2) {
                    if (d == c || lengths[d] < p) continue;
                    Vector v[max_period + 1];
                    for (int k = 0; k <= p; ++k) v[k] = u[d * n + (j + k) % n];
                    other = std::min(other, model.error(v, p, true));
                }
                if (other > 1.) continue;
                ++out[8];
                double err = std::max(anchor, other);
                if (std::tie(err, j, p, c) < std::tie(best, start, period, band)) {
                    best = err;
                    start = j;
                    period = p;
                    band = c;
                    winner = model;
                }
            }
        }
    }
    out[9] = exposure_j;
    out[10] = exposure_p;
    out[11] = start;
    out[12] = period;
    out[13] = band;
    if (start < 0) return;
    out[14] = best;
    out[15] = winner.r;
    out[16] = winner.axis_v;
    out[17] = winner.h;
    for (int d = 1; d < channels; d += 2) {
        Vector v[max_period + 1];
        bool ok = true;
        for (int k = 0; k <= period; ++k) {
            int idx = d * n + (start + k) % n;
            v[k] = u[idx];
            ok &= valid[idx];
        }
        if (!ok) continue;
        ++out[18];
        if (winner.error(v, period, true) <= 1.) ++out[19];
    }
}
