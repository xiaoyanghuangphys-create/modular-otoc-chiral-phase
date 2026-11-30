// Independent W=2 real block Toeplitz solver. Requires GCC with libquadmath.
// Compile and run through precision.py. All integral nodes are independent.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <quadmath.h>
#include <stdexcept>
#include <vector>

using Quad = __float128;
constexpr int dim = 4;
constexpr int parity[dim] = {1, -1, -1, 1};
template <class T> struct Matrix {
    T a[dim][dim]{};
};

// Two-component, unevaluated sum. Addition uses an error-free TwoSum on
// the leading terms and multiplication takes their exact residual with FMA.
struct DoubleDouble {
    double hi = 0, lo = 0;
    DoubleDouble() = default;
    DoubleDouble(double x) : hi(x) {}
    static DoubleDouble from_quad(Quad x) {
        DoubleDouble r(static_cast<double>(x));
        r.lo = static_cast<double>(x - static_cast<Quad>(r.hi));
        return r;
    }
    explicit operator Quad() const {
        return static_cast<Quad>(hi) + static_cast<Quad>(lo);
    }
};
DoubleDouble normalize(double x, double y) {
    DoubleDouble r(x + y);
    r.lo = y - (r.hi - x);
    return r;
}
DoubleDouble operator+(DoubleDouble a, DoubleDouble b) {
    double s = a.hi + b.hi, v = s - a.hi;
    double res = (a.hi - (s - v)) + (b.hi - v);
    return normalize(s, res + (a.lo + b.lo));
}
DoubleDouble operator-(DoubleDouble a) {
    a.hi = -a.hi;
    a.lo = -a.lo;
    return a;
}
DoubleDouble operator-(DoubleDouble a, DoubleDouble b) {
    return a + (-b);
}
DoubleDouble operator*(DoubleDouble a, DoubleDouble b) {
    double p = a.hi * b.hi;
    double res = std::fma(a.hi, b.hi, -p);
    return normalize(p, res + std::fma(a.hi, b.lo, a.lo * b.hi));
}
template <class T> T from_quad(Quad x) {
    return x;
}
template <> DoubleDouble from_quad<DoubleDouble>(Quad x) {
    return DoubleDouble::from_quad(x);
}

template <class T> void add_product(Matrix<T> &out, const Matrix<T> &a, const Matrix<T> &b) {
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            T v = a.a[i][0] * b.a[0][j];
            for (int l = 1; l < dim; l++)
                v = v + a.a[i][l] * b.a[l][j];
            out.a[i][j] = out.a[i][j] + v;
        }
}
template <class T> Matrix<T> right_parity(const Matrix<T> &a) {
    Matrix<T> b = a;
    for (int j = 0; j < dim; j++)
        if (parity[j] < 0)
            for (int i = 0; i < dim; i++)
                b.a[i][j] = -b.a[i][j];
    return b;
}
template <class T, class U> Matrix<T> convert(const Matrix<U> &a) {
    Matrix<T> b;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            b.a[i][j] = from_quad<T>(static_cast<Quad>(a.a[i][j]));
    return b;
}
template <class T> Matrix<T> transpose(const Matrix<T> &a) {
    Matrix<T> b;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            b.a[i][j] = a.a[j][i];
    return b;
}

// Even and i times odd transverse parity orbitals. On this basis each
// real-space lag is real. D R(r) D = R(-r), D=diag(1,-1,-1,1).
std::vector<Matrix<Quad>> kernel(Quad mass, int nx, int ny, int nlag) {
    Quad pi = acosq(-1);
    std::vector<Quad> cx(nx / 2 + 1), sx(nx / 2 + 1);
    for (int ix = 0; ix <= nx / 2; ix++)
        sincosq(2 * pi * ix / nx, &sx[ix], &cx[ix]);
    std::vector<Matrix<Quad>> blocks(nlag + 1);
    for (int iy = 0; iy <= ny / 2; iy++) {
        Quad sy, cy;
        sincosq(2 * pi * iy / ny, &sy, &cy);
        Quad jx = 0, z[2] = {}, f[2] = {};
        for (int ix = 0; ix <= nx / 2; ix++) {
            Quad x = cx[ix], zval = mass + x + cy;
            Quad w = (ix == 0 || ix == nx / 2 ? 1 : 2) /
                     (nx * sqrtq(sx[ix] * sx[ix] + sy * sy + zval * zval));
            jx += w * sx[ix] * sx[ix];
            for (int h = 0; h < 2; h++) {
                Quad form = w * (1 + (h == 0 ? x : -x));
                f[h] += form;
                z[h] += form * zval;
            }
        }
        Quad weight = static_cast<Quad>(iy == 0 || iy == ny / 2 ? 1 : 2) / (2 * ny), c = 1, s = 0;
        for (int r = 0; r <= nlag; r++) {
            auto &a = blocks[r].a;
            for (int h = 0; h < 2; h++) {
                int u = 2 * h, v = u + 1;
                a[u][u] -= weight * c * z[h];
                a[v][v] += weight * c * z[h];
                a[u][v] -= weight * s * sy * f[h];
                a[v][u] += weight * s * sy * f[h];
            }
            a[0][3] += weight * c * jx;
            a[3][0] += weight * c * jx;
            a[1][2] += weight * c * jx;
            a[2][1] += weight * c * jx;
            Quad next_c = cy * c - sy * s;
            s = sy * c + cy * s;
            c = next_c;
        }
    }
    for (int i = 0; i < dim; i++)
        blocks[0].a[i][i] += static_cast<Quad>(0.5);
    return blocks;
}

Matrix<Quad> cholesky(const Matrix<Quad> &a) {
    Matrix<Quad> l;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j <= i; j++) {
            Quad x = (a.a[i][j] + a.a[j][i]) / 2;
            for (int k = 0; k < j; k++)
                x -= l.a[i][k] * l.a[j][k];
            if (i == j && !(x > 0))
                throw std::runtime_error("nonpositive prediction covariance");
            l.a[i][j] = (i == j ? sqrtq(x) : x / l.a[j][j]);
        }
    return l;
}
Matrix<Quad> inverse_lower(const Matrix<Quad> &lower) {
    Matrix<Quad> inv;
    for (int j = 0; j < dim; j++)
        for (int i = j; i < dim; i++) {
            Quad x = (i == j);
            for (int k = j; k < i; k++)
                x -= lower.a[i][k] * inv.a[k][j];
            inv.a[i][j] = x / lower.a[i][i];
        }
    return inv;
}
Quad log_update(const Matrix<Quad> &whitened, bool plus = false) {
    Matrix<Quad> residual;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            for (int k = 0; k < dim; k++)
                residual.a[i][j] -= whitened.a[i][k] * whitened.a[j][k];
    if (plus)
        for (auto &row : residual.a)
            for (auto &x : row)
                x = -x;
    Quad info = 0;
    for (int i = 0; i < dim; i++) {
        Quad d = residual.a[i][i];
        if (!(d > -1))
            throw std::runtime_error("invalid reflection coefficient");
        info -= log1pq(d);
        for (int j = i + 1; j < dim; j++)
            for (int k = i + 1; k < dim; k++)
                residual.a[j][k] -= residual.a[j][i] * residual.a[k][i] / (1 + d);
    }
    return plus ? -info : info;
}

template <class T> std::vector<double> curve(const std::vector<Matrix<Quad>> &blocks, Quad t) {
    int nlag = blocks.size() - 1;
    std::vector<Matrix<T>> r(nlag + 1), a(nlag + 1), next(nlag + 1);
    for (int i = 0; i <= nlag; i++)
        r[i] = convert<T>(blocks[i]);
    // R0 enters only through the forward prediction error. Preserve t
    // and use binary128 for the small linear solves at all orders.
    auto error = blocks[0];
    for (int i = 0; i < dim; i++)
        error.a[i][i] += t;
    std::vector<double> values(nlag);
    for (int lag = 1; lag <= nlag; lag++) {
        Matrix<T> delta = r[lag];
        for (int j = 1; j < lag; j++)
            add_product(delta, a[j], r[lag - j]);
        auto h = right_parity(convert<Quad>(delta));
        auto inv = inverse_lower(cholesky(error));
        Matrix<Quad> wtmp, w, gain, subtract;
        add_product(wtmp, h, transpose(inv));
        add_product(w, inv, wtmp);
        // g=Delta D F^{-1}, G F G^T=wtmp wtmp^T
        add_product(gain, wtmp, inv);
        add_product(subtract, wtmp, transpose(wtmp));
        values[lag - 1] = static_cast<double>(2 * log_update(w)); // particle-hole
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++)
                error.a[i][j] -= subtract.a[i][j];
        Matrix<T> minus_gain = convert<T>(gain);
        for (auto &row : minus_gain.a)
            for (auto &x : row)
                x = -x;
        for (int j = 1; j < lag; j++) {
            Matrix<T> correction;
            add_product(correction, minus_gain, a[lag - j]);
            correction = right_parity(correction);
            for (int u = 0; u < dim; u++)
                for (int v = 0; v < dim; v++)
                    next[j].a[u][v] = a[j].a[u][v] + correction.a[u][v];
        }
        next[lag] = right_parity(minus_gain);
        a.swap(next);
    }
    return values;
}

// Factor successive leading blocks of the banded Toeplitz covariance once.
// Its first inverse-Cholesky column g gives log det(F_{n-1}/F_n)
// = log det(I+g_n (D F_{n-1} D) g_n^T) with no subtraction of determinants.
template <class T> void subtract_cross(Matrix<T> &out, const Matrix<T> &a, const Matrix<T> &b) {
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            T v = a.a[i][0] * b.a[j][0];
            for (int k = 1; k < dim; k++)
                v = v + a.a[i][k] * b.a[j][k];
            out.a[i][j] = out.a[i][j] - v;
        }
}
template <class T>
std::vector<double> band_curve(const std::vector<Matrix<Quad>> &blocks, Quad t, int band) {
    int n = blocks.size() - 1;
    std::vector<Matrix<T>> lower((n + 1) * (band + 1)), invt(n + 1), g(n + 1), r(band + 1);
    std::vector<double> d(n);
    for (int j = 0; j <= band; j++)
        r[j] = convert<T>(blocks[j]);
    auto at = [&](int i, int j) -> Matrix<T> & { return lower[i * (band + 1) + i - j]; };
    auto r0 = blocks[0];
    for (int k = 0; k < dim; k++)
        r0.a[k][k] += t;
    r[0] = convert<T>(r0);
    for (int i = 0; i <= n; i++) {
        int start = std::max(0, i - band);
        for (int j = start; j <= i; j++) {
            Matrix<T> v = r[i - j];
            for (int k = start; k < j; k++)
                subtract_cross(v, at(i, k), at(j, k));
            if (i == j) {
                auto diag = cholesky(convert<Quad>(v));
                at(i, i) = convert<T>(diag);
                invt[i] = convert<T>(transpose(inverse_lower(diag)));
            } else {
                add_product(at(i, j), v, invt[j]);
            }
        }
        if (i == 0) {
            g[i] = transpose(invt[0]);
            continue;
        }
        Matrix<T> tmp, z;
        for (int j = start; j < i; j++)
            add_product(tmp, at(i, j), g[j]);
        for (auto &row : tmp.a)
            for (auto &x : row)
                x = -x;
        add_product(g[i], transpose(invt[i]), tmp);
        add_product(z, right_parity(g[i]), at(i - 1, i - 1));
        d[i - 1] = static_cast<double>(2 * log_update(convert<Quad>(z), true));
    }
    return d;
}

int main(int argc, char **argv) {
    if (argc != 6 && argc != 7) {
        std::fprintf(stderr, "Usage: precision mass nx ny nlag dd|quad [band] < nodes\n");
        return 2;
    }
    Quad mass = strtoflt128(argv[1], nullptr);
    int nx = std::atoi(argv[2]), ny = std::atoi(argv[3]), nlag = std::atoi(argv[4]);
    if (nx % 2 || ny % 2 || nlag >= ny / 2 || nx < 4 || nlag < 1)
        return 2;
    auto blocks = kernel(mass, nx, ny, nlag);
    int id;
    double td;
    char mode = argv[5][0];
    while (std::scanf("%d %lf", &id, &td) == 2) {
        std::vector<double> d;
        if (argc == 7) {
            int band = std::min(nlag, std::atoi(argv[6]));
            if (band < 1)
                return 2;
            d = (mode == 'q' ? band_curve<Quad>(blocks, td, band)
                             : band_curve<DoubleDouble>(blocks, td, band));
        } else {
            d = (mode == 'q' ? curve<Quad>(blocks, td) : curve<DoubleDouble>(blocks, td));
        }
        std::printf("%d", id);
        for (double x : d)
            std::printf(",%.16e", x);
        std::puts("");
        std::fflush(stdout);
    }
}
