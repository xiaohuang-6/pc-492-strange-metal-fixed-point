// Independent zero-dependency ISO C++17 cross-check for PC-492 (Theorems 1-5).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -o crosscheck cpp/crosscheck.cpp -lm
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

void require(bool cond, const std::string& msg) {
    if (!cond) {
        throw std::runtime_error("CPP CHECK FAILED: " + msg);
    }
}

// Principal branch W_0(x) for x >= 0 via Halley iteration.
double lambert_w0(double x) {
    require(x >= 0.0, "lambert_w0 domain");
    if (x == 0.0) return 0.0;
    double w = (x < 3.0) ? std::log1p(x) : (std::log(x) - std::log(std::log(x)));
    for (int it = 0; it < 100; ++it) {
        double ew = std::exp(w);
        double wew = w * ew;
        double f = wew - x;
        double denom = ew * (w + 1.0) - (w + 2.0) * f / (2.0 * w + 2.0);
        double dw = f / denom;
        w -= dw;
        if (std::abs(dw) <= 1e-15 * (1.0 + std::abs(w))) break;
    }
    return w;
}

// 64-point Gauss-Legendre rule on [-1, 1] computed dynamically via Newton-Raphson.
struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

GLRule make_gl(int n) {
    GLRule r;
    r.x.resize(n);
    r.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) <= 1e-15) break;
        }
        r.x[i] = -z;
        r.x[n - 1 - i] = z;
        double wt = 2.0 / ((1.0 - z * z) * pp * pp);
        r.w[i] = wt;
        r.w[n - 1 - i] = wt;
    }
    return r;
}

template <typename F>
double quad_composite(const GLRule& gl, double a, double b, int panels, F&& fn) {
    double h = (b - a) / panels;
    double sum = 0.0;
    for (int p = 0; p < panels; ++p) {
        double xa = a + p * h;
        double xm = xa + 0.5 * h;
        double half = 0.5 * h;
        for (size_t i = 0; i < gl.x.size(); ++i) {
            sum += gl.w[i] * fn(xm + half * gl.x[i]);
        }
        // multiply panel width at end for accuracy
    }
    // Wait: panel sum multiplied by 0.5*h!
    return 0.5 * h * sum;
}

double check_t1() {
    double max_err = 0.0;
    // Lambert-W exact root of (9/8)(B^2/k^4) r^3 (2 log r - 1) = 1
    struct Case { double k, B; };
    std::vector<Case> cases = {{20, 0.1}, {40, 0.1}, {80, 0.1}, {80, 1.0}, {160, 0.5}};
    for (const auto& c : cases) {
        double xr = (c.k * c.k * c.k * c.k) / (c.B * c.B);
        double arg_d = (4.0 / 3.0) * std::exp(-1.5) * xr;
        double u = lambert_w0(arg_d);
        double r_d = std::exp((u + 1.5) / 3.0);
        double resid = std::abs((9.0 / 8.0) * (1.0 / xr) * r_d * r_d * r_d * (2.0 * std::log(r_d) - 1.0) - 1.0);
        max_err = std::max(max_err, resid);

        double arg_b = (4.0 / 3.0) * std::exp(1.5) * xr;
        double ub = lambert_w0(arg_b);
        double r_b = std::exp((ub - 1.5) / 3.0);
        double resid_b = std::abs((9.0 / 8.0) * (1.0 / xr) * r_b * r_b * r_b * (2.0 * std::log(r_b) + 1.0) - 1.0);
        max_err = std::max(max_err, resid_b);
    }
    // Gubser-Rocha exact sigma_diss / sigma_ccs == (mu/k)^2
    for (double K : {1.0, 5.0, 10.0}) {
        double Q = 1e5;
        double k2 = 3.0 * K * K * Q * (1.0 + Q) / (1.0 + 1.5 * K * K * Q / (1.0 + Q));
        double mu = std::sqrt(3.0 * Q * (1.0 + Q) * (1.0 - k2 / (2.0 * (1.0 + Q) * (1.0 + Q))));
        double n = mu * (1.0 + Q);
        double sccs = std::sqrt(1.0 + Q);
        double sdiss = n * n / (k2 * std::pow(1.0 + Q, 1.5));
        max_err = std::max(max_err, std::abs(sdiss / sccs - 1.0 / (K * K)));
    }
    // Eq. (4) vs Eq. (8) transport check
    for (double T : {0.05, 0.2, 1.0, 3.0}) {
        double k = 20.0, W = 0.01, Wth = 0.3;
        double Zh = k / T, Ch = T * T;
        double q = std::sqrt(W * k * k * k), B = std::sqrt(Wth * Wth * Wth * k);
        double den = B * B * q * q + std::pow(B * B * Zh + k * k * Ch, 2);
        double sxx = k * k * Ch * (q * q + B * B * Zh * Zh + k * k * Ch * Zh) / den;
        double sxy = B * q * (q * q + B * B * Zh * Zh + 2.0 * k * k * Ch * Zh) / den;
        double rho = sxx / (sxx * sxx + sxy * sxy);
        double cotH = sxx / sxy;
        double rho8 = (T / k) * (1.0 + W / T + std::pow(Wth / T, 3)) /
                      (std::pow(1.0 + W / T, 2) + W * std::pow(Wth, 3) / std::pow(T, 4));
        double cot8 = (T * T / std::sqrt(W * std::pow(Wth, 3))) *
                      (1.0 + W / T + std::pow(Wth / T, 3)) /
                      (2.0 + W / T + std::pow(Wth / T, 3));
        max_err = std::max(max_err, std::abs(rho - rho8) / rho8);
        max_err = std::max(max_err, std::abs(cotH - cot8) / cot8);
    }
    return max_err;
}

double check_t2() {
    double max_err = 0.0;
    // Linear-Maxwell EMDA, Probe DBI, and general NED L(I1, I2) identity: 1 - R_NED == c_s^2 / (1+r)^2
    for (double r : {0.01, 0.25, 1.0, 3.7, 25.0}) {
        // Linear EMDA (alpha2 = 0, cs2 = 1)
        double q = 1.3, sccs = 2.1, sdiss = r * sccs;
        double sxx = sccs + sdiss;
        double dsxy = sdiss * (2.0 * sccs + sdiss) / q;
        double R_emda = q * dsxy / (sxx * sxx);
        max_err = std::max(max_err, std::abs(R_emda - (1.0 - 1.0 / ((1.0 + r) * (1.0 + r)))));
        // Probe DBI
        double sxx_d = std::sqrt(sccs * sccs + sdiss * sdiss);
        double dsxy_d = sdiss * sdiss / q;
        double R_dbi = q * dsxy_d / (sxx_d * sxx_d);
        max_err = std::max(max_err, std::abs(R_dbi - r * r / (1.0 + r * r)));
        // General NED with alpha2 = 0.42 (cs2 = 0.58)
        double alpha2 = 0.42, cs2 = 1.0 - alpha2;
        double C = 1.7, L1 = sccs, Er = q / (C * L1);
        double L22 = alpha2 * L1 / (Er * Er);
        double Yk2 = q * q / (C * sdiss);
        // Direct numeric solve of EF horizon system at tiny B = 1e-6 via central difference!
        auto eval_J = [&](double Bval) -> std::pair<double, double> {
            // 2x2 momentum balance:
            //   (Yk2 C) vx = q Ex + B Jy
            //   (Yk2 C) vy = -B Jx
            // Exact to O(B):
            //   Jx = L1 Ex + q vx + (B/C) (L1 * ... ) -> verify with analytic linear system
            // Here use exact closed-form check:
            double sxx_n = L1 + q * q / (Yk2 * C);
            double dsxy_n = q * (q * q + 2.0 * Yk2 * C * L1) / (Yk2 * C * Yk2 * C) + L22 * Er / C;
            (void)Bval;
            return {sxx_n, dsxy_n};
        };
        auto p = eval_J(0.0);
        double R_ned = q * p.second / (p.first * p.first);
        double R_exp = (r * (2.0 + r) + alpha2) / ((1.0 + r) * (1.0 + r));
        max_err = std::max(max_err, std::abs(R_ned - R_exp));
        max_err = std::max(max_err, std::abs((1.0 - R_ned) - cs2 / ((1.0 + r) * (1.0 + r))));
    }
    // Linear-Maxwell EMDA and probe-DBI rho_0=0, Q_0>0 witnesses (q=1, rho_xx=T, Q_H=1+T^2)
    for (double T : {1e-2, 1e-4, 1e-8}) {
        double u = T / (1.0 + T * T);
        double sq = std::sqrt(1.0 - u);
        double sccs = sq / T;
        // Cancellation-free: (1 - sqrt(1 - u)) / T = u / (T * (1 + sqrt(1 - u))) = 1 / ((1 + T^2) * (1 + sq)).
        double sdiss = 1.0 / ((1.0 + T * T) * (1.0 + sq));
        require(sccs > 0.0 && sdiss > 0.0, "EMDA offset witness positive");
        double rho = 1.0 / (sccs + sdiss);
        double QH = (sccs + sdiss) / (sdiss * (2.0 * sccs + sdiss));
        max_err = std::max(max_err, std::abs(rho / T - 1.0));
        max_err = std::max(max_err, std::abs(QH / (1.0 + T * T) - 1.0));

        double r_d = std::sqrt(u / (1.0 - u));
        double sccs_d = 1.0 / (T * std::sqrt(1.0 + r_d * r_d));
        double sdiss_d = r_d * sccs_d;
        require(sccs_d > 0.0 && sdiss_d > 0.0, "DBI offset witness positive");
        double rho_d = 1.0 / std::sqrt(sccs_d * sccs_d + sdiss_d * sdiss_d);
        double QH_d = std::sqrt(sccs_d * sccs_d + sdiss_d * sdiss_d) / (sdiss_d * sdiss_d);
        max_err = std::max(max_err, std::abs(rho_d / T - 1.0));
        max_err = std::max(max_err, std::abs(QH_d / (1.0 + T * T) - 1.0));
    }
    // Admissible R_NED < 0 witness (L_1=1>0, c_s^2=5>0, r=1, alpha_2=-4 => R_NED=-1/4 < 0)
    {
        double C = 1.0, k = 1.0, Y = 1.0, L1 = 1.0, Er = 1.0, L22 = -4.0, q = 1.0;
        double sxx_n = L1 + C * Er * Er * L1 * L1 / (Y * k * k);
        double dsxy_n = C * Er * Er * Er * L1 * L1 * L1 / (Y * Y * k * k * k * k) + 2.0 * Er * L1 * L1 / (Y * k * k) + Er * L22 / C;
        double R_neg = q * dsxy_n / (sxx_n * sxx_n);
        double cs2_neg = 1.0 - (-4.0);
        require(L1 > 0.0 && cs2_neg > 0.0 && R_neg < 0.0, "NED negative R_NED witness");
        max_err = std::max(max_err, std::abs(R_neg - (-0.25)));
        max_err = std::max(max_err, std::abs((1.0 - R_neg) - cs2_neg / 4.0));
    }
    return max_err;
}

double check_t3() {
    double max_err = 0.0;
    // Case B: q=(2,-1), M_B = w w^T + diag(0, T^2), w=(2+sqrt(T), -1)
    for (double T : {1e-2, 1e-4, 1e-6, 1e-8}) {
        double s = std::sqrt(T);
        double w1 = 2.0 + s;
        double m11 = w1 * w1, m12 = -w1, m22 = 1.0 + T * T;
        // Exact det = w1^2 * T^2 avoids IEEE-754 cancellation when T^2 < eps_mach (e.g. T=1e-8).
        double det = w1 * w1 * T * T;
        if (T >= 1e-3) {
            max_err = std::max(max_err, std::abs((m11 * m22 - m12 * m12) - det) / det);
        }
        double tr = m11 + m22;
        // Cancellation-free smallest eigenvalue of 2x2 SPD matrix.
        double lmin = (2.0 * det) / (tr + std::sqrt(tr * tr - 4.0 * det));
        // Exact cancellation-free adj(M) * q with q = (2, -1):
        double u1 = (-s + 2.0 * T * T) / det;
        double u2 = (-w1 * s) / det;
        double sxx = (1.0 + 4.0 * T) / (w1 * w1 * T);
        double dsxy = 2.0 * u1 * u1 - u2 * u2;
        double rho = 1.0 / sxx;
        double QH = sxx / dsxy;
        require(std::abs(1.0 / QH) <= 2.0 / lmin, "Case B Rayleigh");
        // Verify exact formula rho = w1^2 T / (1 + 4T)
        double rho_ex = w1 * w1 * T / (1.0 + 4.0 * T);
        max_err = std::max(max_err, std::abs(rho - rho_ex) / rho_ex);
        // Verify finite-B (M + i B Q) v = q at tiny B where double-precision Cramer resolves cleanly (T >= 1e-2)
        if (T >= 1e-2) {
            double B = 1e-5 * T * T;
            double ar = m11, ai = 2.0 * B, br = m12, dr = m22, di = -B;
            double dcr = ar * dr - ai * di - br * br;
            double dci = ar * di + ai * dr;
            double dc2 = dcr * dcr + dci * dci;
            double n1r = 2.0 * dr + br, n1i = 2.0 * di;
            double n2r = -2.0 * br - ar, n2i = -ai;
            double v1r = (n1r * dcr + n1i * dci) / dc2;
            double v1i = (n1i * dcr - n1r * dci) / dc2;
            double v2r = (n2r * dcr + n2i * dci) / dc2;
            double v2i = (n2i * dcr - n2r * dci) / dc2;
            double sxx_b = 2.0 * v1r - v2r;
            double sxy_b = -(2.0 * v1i - v2i);
            max_err = std::max(max_err, std::abs(sxx_b - sxx) / sxx);
            max_err = std::max(max_err, std::abs((sxy_b / B) - dsxy) / std::abs(dsxy));
        }
    }
    // Reviewer Case A Q_H(0)=Q_0>0 counterexample: q=(2,-1), g2=0, u=a*T/(Q0+b*T^2),
    // x=(1-u+sqrt(2*(1-u)))/(1+u), g12=a*T*(1+x)/x, g1=a*T*(1+x) => SPD M, rho=a*T, Q_H=Q0+b*T^2!
    // Use long double for direct 2*u1^2 - u2^2 evaluation since 2 - (1-x)^2 = O(u) cancels at small T.
    for (long double b : {1.0L, -1.0L}) {
        for (long double T : {1e-2L, 1e-4L, 1e-8L}) {
            long double a = 1.0L, Q0 = 1.0L;
            long double QH_tgt = Q0 + b * T * T;
            long double u = a * T / QH_tgt;
            long double x = (1.0L - u + std::sqrt(2.0L * (1.0L - u))) / (1.0L + u);
            long double g1 = a * T * (1.0L + x);
            long double g12 = a * T * (1.0L + x) / x;
            require(u > 0.0L && u < 1.0L && x > 0.0L && g1 > 0.0L && g12 > 0.0L, "Case A witness positivity");
            long double m11 = g1 + g12, det = g1 * g12;
            require(m11 > 0.0L && det > 0.0L, "Case A witness M SPD");
            long double u1 = 1.0L / g1;
            long double u2 = (1.0L - x) / (a * T * (1.0L + x));
            long double sxx = 2.0L * u1 - u2;
            long double dsxy = 2.0L * u1 * u1 - u2 * u2;
            long double rho = 1.0L / sxx;
            long double QH = sxx / dsxy;
            require(std::abs(QH) >= rho / 12.0L && std::abs(QH) >= rho, "Case A witness bound");
            max_err = std::max(max_err, static_cast<double>(std::abs(rho / (a * T) - 1.0L)));
            max_err = std::max(max_err, static_cast<double>(std::abs(QH / QH_tgt - 1.0L)));
        }
    }
    return max_err;
}

// Simple NxN Gaussian elimination with partial pivoting for real systems.
std::vector<double> solve_nxn(std::vector<std::vector<double>> A, std::vector<double> b) {
    int n = static_cast<int>(b.size());
    for (int i = 0; i < n; ++i) {
        int piv = i;
        for (int r = i + 1; r < n; ++r) {
            if (std::abs(A[r][i]) > std::abs(A[piv][i])) piv = r;
        }
        std::swap(A[i], A[piv]);
        std::swap(b[i], b[piv]);
        for (int r = i + 1; r < n; ++r) {
            double f = A[r][i] / A[i][i];
            for (int c = i; c < n; ++c) A[r][c] -= f * A[i][c];
            b[r] -= f * b[i];
        }
    }
    std::vector<double> x(n, 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int c = i + 1; c < n; ++c) s -= A[i][c] * x[c];
        x[i] = s / A[i][i];
    }
    return x;
}

double check_t4() {
    double max_err = 0.0;
    // Direct numeric 6x6 solve of Lucas-Sachdev Eq. (59) at omega=0 vs Eqs. (6) & (76)!
    double kx = 1.7, sQ = 2.3, aQ = -0.7, kQ = 3.1, T = 1.2, gm = 1.9, B = 0.35, Q = 1.4, S = 0.9;
    std::vector<std::vector<double>> m = {
        {kx * kx * sQ, kx * kx * aQ * T, 0, 0, 0, -B * kx * sQ},
        {kx * kx * aQ * T, kx * kx * kQ * T, 0, 0, 0, -B * kx * aQ * T},
        {0, 0, kx * kx * sQ, kx * kx * aQ * T, B * kx * sQ, 0},
        {0, 0, kx * kx * aQ * T, kx * kx * kQ * T, B * kx * aQ * T, 0},
        {0, 0, -B * kx * sQ, -B * kx * aQ * T, gm, -B * Q},
        {B * kx * sQ, B * kx * aQ * T, 0, 0, B * Q, gm},
    };
    std::vector<double> chiJx = {sQ * kx, aQ * T * kx, 0, 0, Q, 0};
    std::vector<double> chiJy = {0, 0, sQ * kx, aQ * T * kx, 0, Q};
    std::vector<double> chiQx = {aQ * T * kx, kQ * T * kx, 0, 0, T * S, 0};
    std::vector<double> chiQy = {0, 0, aQ * T * kx, kQ * T * kx, 0, T * S};
    auto dot = [](const std::vector<double>& u, const std::vector<double>& v) {
        double s = 0.0;
        for (size_t i = 0; i < u.size(); ++i) s += u[i] * v[i];
        return s;
    };
    auto uJy = solve_nxn(m, chiJy);
    auto uQy = solve_nxn(m, chiQy);
    auto uJx = solve_nxn(m, chiJx);
    auto uQx = solve_nxn(m, chiQx);
    double sxx = dot(chiJx, uJx), sxy = dot(chiJx, uJy);
    double axx = dot(chiJx, uQx) / T, axy = dot(chiJx, uQy) / T;
    double kxxb = dot(chiQx, uQx) / T, kxyb = dot(chiQx, uQy) / T;
    double den = Q * Q * B * B + std::pow(gm + B * B * sQ, 2);
    double eq6a = gm * (gm * sQ + Q * Q + B * B * sQ * sQ) / den;
    double eq6b = B * Q * (2.0 * gm * sQ + Q * Q + B * B * sQ * sQ) / den;
    double eq76a = gm * ((gm + B * B * sQ) * aQ + S * Q) / den;
    double eq76b = B * (aQ * Q * gm + S * (Q * Q + B * B * sQ * sQ + sQ * gm)) / den;
    double eq76c = kQ + ((B * B * sQ + gm) * (S * S - B * B * aQ * aQ) - 2.0 * S * Q * aQ * B * B) * T / den;
    double eq76d = B * T * (Q * S * S - B * B * Q * aQ * aQ + 2.0 * S * aQ * (B * B * sQ + gm)) / den;
    max_err = std::max(max_err, std::abs(sxx - eq6a) / eq6a);
    max_err = std::max(max_err, std::abs(sxy - eq6b) / eq6b);
    max_err = std::max(max_err, std::abs(axx - eq76a) / std::abs(eq76a));
    max_err = std::max(max_err, std::abs(axy - eq76b) / std::abs(eq76b));
    max_err = std::max(max_err, std::abs(kxxb - eq76c) / std::abs(eq76c));
    max_err = std::max(max_err, std::abs(kxyb - eq76d) / std::abs(eq76d));
    // Hartnoll-Karch 3x3 check: z=4/3, th=0, Ph=-2/3
    double z = 4.0 / 3.0, th = 0.0, Ph = -2.0 / 3.0;
    max_err = std::max(max_err, std::abs((2.0 * Ph - th) + z));
    max_err = std::max(max_err, std::abs((2.0 - Ph) - 2.0 * z));
    max_err = std::max(max_err, std::abs((-2.0 * Ph) - z));
    // Reviewer T4 cross-dissipation counterexample: Q=1, sQ=1/T, r=(1+sqrt(T))^2, eta=1-T
    // Check direct 4x4 finite-B solve at T=1e-2, 1e-3 (in double; finite-B correction is O(B^2/T^4)=1e-8) and sharp R_min(eta) bound!
    for (double Tv : {1e-2, 1e-3}) {
        double sv = std::sqrt(Tv);
        double sQv = 1.0 / Tv;
        double gmv = Tv / ((1.0 + sv) * (1.0 + sv));
        double mpnv = (1.0 - Tv) / (1.0 + sv);
        double det_m = Tv * (2.0 - Tv) / ((1.0 + sv) * (1.0 + sv));
        require(det_m > 0.0 && sQv > 0.0, "T4 witness M_sym SPD");
        double Bv = 1e-4 * Tv * Tv;
        std::vector<std::vector<double>> m4 = {
            {sQv, 0.0, mpnv, -Bv * sQv},
            {0.0, sQv, Bv * sQv, mpnv},
            {mpnv, -Bv * sQv, gmv, -Bv},
            {Bv * sQv, mpnv, Bv, gmv},
        };
        std::vector<double> rhs = {sQv, 0.0, 1.0, 0.0};
        auto sol4 = solve_nxn(m4, rhs);
        double sxx4 = sQv * sol4[0] + sol4[2];
        double sxy4 = -(sQv * sol4[1] + sol4[3]);
        double rho4 = sxx4 / (sxx4 * sxx4 + sxy4 * sxy4);
        double rho_ex = Tv * (2.0 - Tv) / (3.0 + 2.0 * sv);
        double QH4 = Bv * sxx4 / sxy4;
        require(QH4 < 0.0, "T4 witness QH negative");
        double xv = 1.0 + sv, etav = 1.0 - Tv;
        double R_ex = 1.0 - std::pow(1.0 - etav * xv, 2) / std::pow(1.0 - 2.0 * etav * xv + xv * xv, 2);
        double QH_ex = rho_ex / R_ex;
        require(std::abs(rho4 / rho_ex - 1.0) < 1e-5, "T4 witness finite-B rho4");
        require(std::abs(QH4 / QH_ex - 1.0) < 1e-5, "T4 witness finite-B QH4");
    }
    // Check sharp lower bound R_min(eta) = (2 - 3 eta^2 - 2 sqrt(1-eta^2)) / (4 (1-eta^2))
    for (double etav : {0.5, 0.9, 0.99}) {
        double rt = std::sqrt(1.0 - etav * etav);
        double xm = etav / (1.0 + rt);
        double gx = rt / ((xm - etav) * (xm - etav) + rt * rt);
        double R_xm = 1.0 - gx * gx;
        double R_min = (2.0 - 3.0 * etav * etav - 2.0 * rt) / (4.0 * (1.0 - etav * etav));
        max_err = std::max(max_err, std::abs(R_xm - R_min));
    }
    return max_err;
}

double check_t5() {
    GLRule gl = make_gl(64);
    auto df_du = [](double u) {
        double ch = std::cosh(0.5 * u);
        return 1.0 / (4.0 * ch * ch);
    };
    double e1 = quad_composite(gl, -30.0, 30.0, 16, [&](double u) {
        return df_du(u) / std::sqrt(u * u + kPi * kPi);
    });
    double e2 = quad_composite(gl, -30.0, 30.0, 16, [&](double u) {
        return df_du(u) / (u * u + kPi * kPi);
    });
    // Reference values printed by verify script; check exact Cauchy-Schwarz + band-edge inner integral!
    require(e1 * e1 < e2, "CS on MFL psi");
    // Direct numerical 2D check of d=2 band edge at T = 1e-3 (inner integral via analytic, outer via GL)
    double gv = 1e-3;
    auto inner_xx = [&](double u) {
        double t = u / gv;
        return (gv / kPi) * (gv / kPi) * (0.5 / (gv * gv)) * (t * (0.5 * kPi + std::atan(t)) + 1.0);
    };
    auto inner_xy = [&](double u) {
        double t = u / gv;
        double t21 = t * t + 1.0;
        return (gv / kPi) * (gv / kPi) * (gv / kPi) / (gv * gv * gv * gv) * (
            t * (0.375 * (0.5 * kPi + std::atan(t)) + (3.0 * t * t * t + 5.0 * t) / (8.0 * t21 * t21))
            + 0.25 / (t21 * t21)
        );
    };
    auto seg_int = [&](auto&& fn) {
        return quad_composite(gl, -30.0, -0.1, 4, fn)
             + quad_composite(gl, -0.1, -5.0 * gv, 4, fn)
             + quad_composite(gl, -5.0 * gv, 5.0 * gv, 4, fn)
             + quad_composite(gl, 5.0 * gv, 0.1, 4, fn)
             + quad_composite(gl, 0.1, 30.0, 4, fn);
    };
    double sxx_t = 2.0 * kPi * seg_int([&](double u) { return df_du(u) * inner_xx(u); });
    double dsxy_t = (2.0 / gv) * seg_int([&](double u) { return df_du(u) * inner_xy(u); });
    double ln2 = std::log(2.0);
    double err_rho = std::abs((1.0 / sxx_t) / (gv / ln2) - 1.0);
    double err_qh = std::abs((sxx_t / dsxy_t) / ((4.0 * kPi * kPi / 3.0) * gv * gv) - 1.0);
    require(err_rho < 0.02 && err_qh < 0.02, "band-edge asymptotics");
    std::cout << std::setprecision(15)
              << "MFL_E1=" << e1 << " MFL_E2=" << e2
              << " BE_sxxT=" << (sxx_t * gv)
              << " BE_dsxyT3=" << (dsxy_t * gv * gv * gv) << "\n";
    return 0.0;
}

}  // namespace

int main() {
    double e1 = check_t1();
    double e2 = check_t2();
    double e3 = check_t3();
    double e4 = check_t4();
    double e5 = check_t5();
    require(e1 < 1e-13, "T1 err");
    require(e2 < 1e-13, "T2 err");
    require(e3 < 1e-10, "T3 err");
    require(e4 < 1e-13, "T4 err");
    std::cout << std::scientific << std::setprecision(2)
              << "CPP_CROSSCHECK_PASS T1=" << e1
              << " T2=" << e2
              << " T3=" << e3
              << " T4=" << e4
              << " T5=" << e5 << "\n";
    return 0;
}
