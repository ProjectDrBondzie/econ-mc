#include "mc.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <random>
#include <utility>
#include <vector>

namespace {

constexpr double PI = 3.14159265358979323846;

inline double norm_pdf(double x) {
    return std::exp(-0.5 * x * x) / std::sqrt(2.0 * PI);
}
inline double norm_cdf(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

// Finite-sample two-sided 95% critical value for t(df), Cornish-Fisher approx
double t_crit_95(int df) {
    if (df <= 0) return 1.96;
    if (df == 1) return 12.706;
    if (df == 2) return 4.303;
    if (df == 3) return 3.182;
    if (df <= 5) {
        // Linear-ish fallback for tiny df
        double d = static_cast<double>(df);
        return 1.959964 + 2.37227 / d + 3.5 / (d * d);
    }
    double d = static_cast<double>(df);
    return 1.95996398454 + 2.37227 / d + 2.82 / (d * d);
}

void fill_histogram(const std::vector<double>& vals, MCResult& res) {
    res.hist_counts.assign(25, 0);
    if (vals.empty()) return;
    double mean = res.mean_b1;
    double sd = res.sd_b1 > 1e-9 ? res.sd_b1 : 1.0;
    res.hist_min = mean - 4.0 * sd;
    res.hist_max = mean + 4.0 * sd;
    double width = (res.hist_max - res.hist_min) / 25.0;
    for (double v : vals) {
        int idx = static_cast<int>((v - res.hist_min) / width);
        if (idx < 0) idx = 0;
        if (idx >= 25) idx = 24;
        res.hist_counts[idx]++;
    }
}

void summarize_vec(const std::vector<double>& vals, double true_b1,
                   double& mean_out, double& bias_out, double& sd_out, double& rmse_out) {
    if (vals.empty()) return;
    double s = 0.0;
    for (double v : vals) s += v;
    mean_out = s / static_cast<double>(vals.size());
    double ss = 0.0, mse = 0.0;
    for (double v : vals) {
        double d = v - mean_out;
        ss += d * d;
        double e = v - true_b1;
        mse += e * e;
    }
    sd_out = vals.size() > 1 ? std::sqrt(ss / static_cast<double>(vals.size() - 1)) : 0.0;
    rmse_out = std::sqrt(mse / static_cast<double>(vals.size()));
    bias_out = mean_out - true_b1;
}

bool solve3(double A[3][3], double b[3], double x[3]) {
    double M[3][4];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) M[i][j] = A[i][j];
        M[i][3] = b[i];
    }
    for (int col = 0; col < 3; ++col) {
        int piv = col;
        for (int r = col + 1; r < 3; ++r)
            if (std::abs(M[r][col]) > std::abs(M[piv][col])) piv = r;
        if (std::abs(M[piv][col]) < 1e-12) return false;
        if (piv != col)
            for (int j = col; j < 4; ++j) std::swap(M[col][j], M[piv][j]);
        double div = M[col][col];
        for (int j = col; j < 4; ++j) M[col][j] /= div;
        for (int r = 0; r < 3; ++r) {
            if (r == col) continue;
            double f = M[r][col];
            for (int j = col; j < 4; ++j) M[r][j] -= f * M[col][j];
        }
    }
    for (int i = 0; i < 3; ++i) x[i] = M[i][3];
    return true;
}

bool fit_binary_mle(const std::vector<double>& xs, const std::vector<double>& ys,
                    bool probit, double& b0, double& b1) {
    b0 = 0.0; b1 = 0.0;
    const double eps = 1e-10;
    for (int iter = 0; iter < 40; ++iter) {
        double g0 = 0.0, g1 = 0.0;
        double h00 = 0.0, h01 = 0.0, h11 = 0.0;
        for (size_t i = 0; i < xs.size(); ++i) {
            double x = xs[i], y = ys[i];
            double eta = std::clamp(b0 + b1 * x, -12.0, 12.0);
            double pc, score, info;
            if (probit) {
                double p = norm_cdf(eta);
                double f = norm_pdf(eta);
                pc = std::clamp(p, eps, 1.0 - eps);
                score = f * (y - pc) / (pc * (1.0 - pc));
                info = (f * f) / (pc * (1.0 - pc));
            } else {
                double p = 1.0 / (1.0 + std::exp(-eta));
                pc = std::clamp(p, eps, 1.0 - eps);
                score = y - pc;
                info = pc * (1.0 - pc);
            }
            g0 += score; g1 += score * x;
            h00 += info; h01 += info * x; h11 += info * x * x;
        }
        double det = h00 * h11 - h01 * h01;
        if (std::abs(det) < 1e-12) return false;
        double d0 = (h11 * g0 - h01 * g1) / det;
        double d1 = (-h01 * g0 + h00 * g1) / det;
        double step = std::abs(d0) + std::abs(d1);
        if (step > 5.0) { d0 *= 5.0 / step; d1 *= 5.0 / step; }
        b0 += d0; b1 += d1;
        if (std::abs(d0) + std::abs(d1) < 1e-6) return true;
    }
    return false;
}

double compute_true_ame(double b0, double b1, bool probit) {
    const int M = 200;
    double a = -6.0, b = 6.0;
    double h = (b - a) / M;
    double sum = 0.0, wsum = 0.0;
    for (int i = 0; i <= M; ++i) {
        double x = a + i * h;
        double w = norm_pdf(x);
        double eta = std::clamp(b0 + b1 * x, -12.0, 12.0);
        double slope;
        if (probit) slope = norm_pdf(eta);
        else { double p = 1.0 / (1.0 + std::exp(-eta)); slope = p * (1.0 - p); }
        sum += slope * b1 * w; wsum += w;
    }
    return wsum > 0 ? sum / wsum : 0.0;
}

double draw_error(std::mt19937_64& rng, std::normal_distribution<double>& norm,
                  std::uniform_real_distribution<double>& unif01, int dist) {
    if (dist == 1) {
        // Uniform with variance 1: [-sqrt(3), sqrt(3)]
        return (unif01(rng) * 2.0 - 1.0) * 1.7320508075688772;
    }
    if (dist == 2) {
        // Student t(5) rescaled to variance 1 (raw var = 5/3)
        double z = norm(rng);
        double chi2 = 0.0;
        for (int k = 0; k < 5; ++k) { double g = norm(rng); chi2 += g * g; }
        double t = z / std::sqrt(chi2 / 5.0);
        return t * std::sqrt(3.0 / 5.0);
    }
    if (dist == 3) {
        // Skewed chi-square(3) standardized: mean 0, var 1
        double chi2 = 0.0;
        for (int k = 0; k < 3; ++k) { double g = norm(rng); chi2 += g * g; }
        return (chi2 - 3.0) / std::sqrt(6.0);
    }
    return norm(rng);
}

} // namespace

MCResult run_ols_mc(const MCConfig& cfg) {
    MCConfig c = cfg;
    c.model_id = 0;
    return run_simulation(c);
}

MCResult run_simulation(const MCConfig& cfg) {
    MCConfig c = cfg;
    if (c.n < 2) c.n = 2;
    if (c.reps < 1) c.reps = 1;
    if (c.t_periods < 2) c.t_periods = 2;
    if (c.bootstrap_B < 0) c.bootstrap_B = 0;
    if (c.bootstrap_B > 300) c.bootstrap_B = 300;
    if (c.err_dist < 0 || c.err_dist > 3) c.err_dist = 0;

    std::mt19937_64 rng(c.seed);
    std::normal_distribution<double> norm(0.0, 1.0);
    std::uniform_real_distribution<double> unif01(0.0, 1.0);

    MCResult res;
    res.model_id = c.model_id;
    res.n = c.n;
    res.reps = c.reps;
    res.t_periods = c.t_periods;
    res.beta0_true = c.beta0;
    res.beta1_true = c.beta1;
    res.err_dist_used = c.err_dist;
    res.t_crit_used = t_crit_95(c.n - 2);

    // 0 = OLS, 1 = HET (with HC0, HC1, HC2, HC3, t_{df})
    if (c.model_id == 0 || c.model_id == 1) {
        double gamma = (c.model_id == 1) ? std::max(0.0, c.param1) : 0.0;
        int df = c.n - 2;
        double tcrit = t_crit_95(df);
        res.t_crit_used = tcrit;

        std::vector<double> b1s; b1s.reserve(c.reps);
        double sum_cls=0, cov_cls=0, rej_cls=0;
        double sum_hc0=0, cov_hc0=0, rej_hc0=0;
        double sum_hc1=0, cov_hc1=0, rej_hc1=0;
        double sum_hc2=0, cov_hc2=0, rej_hc2=0;
        double sum_hc3=0, cov_hc3=0, rej_hc3=0;
        double sum_boot=0, cov_boot=0, rej_boot=0;
        int valid=0, boot_valid=0;
        int B = (c.bootstrap_B > 0 && c.n >= 4) ? c.bootstrap_B : 0;
        std::mt19937_64 boot_rng(c.seed ^ 0x9E3779B97F4A7C15ULL);
        std::uniform_int_distribution<int> idx_dist_boot(0, c.n - 1);

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(c.n), ys(c.n);
            double sx = 0.0, sy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double x = norm(rng);
                double scale = (gamma > 0.0) ? std::sqrt(std::max(0.0, 1.0 + gamma * x * x)) : 1.0;
                double eps = scale * draw_error(rng, norm, unif01, c.err_dist);
                double y = c.beta0 + c.beta1 * x + eps;
                xs[i] = x; ys[i] = y; sx += x; sy += y;
            }
            double mx = sx / c.n, my = sy / c.n;
            double sxx = 0.0, sxy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double dx = xs[i] - mx;
                sxx += dx * dx; sxy += dx * (ys[i] - my);
            }
            if (sxx < 1e-12) continue;
            double b1 = sxy / sxx, b0 = my - b1 * mx;
            b1s.push_back(b1);

            double sse = 0.0, meat0 = 0.0, meat2 = 0.0, meat3 = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double ehat = ys[i] - b0 - b1 * xs[i];
                double dx = xs[i] - mx;
                double hii = 1.0 / c.n + (dx * dx) / sxx;
                double omh = std::max(1e-4, 1.0 - hii);
                sse += ehat * ehat;
                meat0 += dx * dx * ehat * ehat;
                meat2 += (dx * dx * ehat * ehat) / omh;
                meat3 += (dx * dx * ehat * ehat) / (omh * omh);
            }
            double s2 = sse / df;
            double se_cls = std::sqrt(s2 / sxx);
            double se_hc0 = std::sqrt(meat0 / (sxx * sxx));
            double se_hc1 = std::sqrt((static_cast<double>(c.n) / df) * meat0 / (sxx * sxx));
            double se_hc2 = std::sqrt(meat2 / (sxx * sxx));
            double se_hc3 = std::sqrt(meat3 / (sxx * sxx));

            sum_cls += se_cls; sum_hc0 += se_hc0; sum_hc1 += se_hc1; sum_hc2 += se_hc2; sum_hc3 += se_hc3;
            if (std::abs(b1 - c.beta1) <= tcrit * se_cls) cov_cls += 1.0;
            if (std::abs(b1) > tcrit * se_cls) rej_cls += 1.0;
            if (std::abs(b1 - c.beta1) <= tcrit * se_hc0) cov_hc0 += 1.0;
            if (std::abs(b1) > tcrit * se_hc0) rej_hc0 += 1.0;
            if (std::abs(b1 - c.beta1) <= tcrit * se_hc1) cov_hc1 += 1.0;
            if (std::abs(b1) > tcrit * se_hc1) rej_hc1 += 1.0;
            if (std::abs(b1 - c.beta1) <= tcrit * se_hc2) cov_hc2 += 1.0;
            if (std::abs(b1) > tcrit * se_hc2) rej_hc2 += 1.0;
            if (std::abs(b1 - c.beta1) <= tcrit * se_hc3) cov_hc3 += 1.0;
            if (std::abs(b1) > tcrit * se_hc3) rej_hc3 += 1.0;
            valid++;

            if (B > 0) {
                std::vector<double> boot_b1s; boot_b1s.reserve(B);
                for (int b = 0; b < B; ++b) {
                    double bsx=0, bsy=0;
                    for (int k=0;k<c.n;k++){ int idx=idx_dist_boot(boot_rng); bsx+=xs[idx]; bsy+=ys[idx]; }
                    double bmx=bsx/c.n, bmy=bsy/c.n;
                    double bsxx=0, bsxy=0;
                    for (int k=0;k<c.n;k++){ int idx=idx_dist_boot(boot_rng); double dx=xs[idx]-bmx; bsxx+=dx*dx; bsxy+=dx*(ys[idx]-bmy); }
                    if (bsxx>1e-12) boot_b1s.push_back(bsxy/bsxx);
                }
                if (boot_b1s.size() >= 2) {
                    double bm=0; for(double v:boot_b1s) bm+=v; bm/=boot_b1s.size();
                    double bss=0; for(double v:boot_b1s){ double d=v-bm; bss+=d*d; }
                    double se_boot=std::sqrt(bss/(boot_b1s.size()-1));
                    sum_boot += se_boot;
                    if (std::abs(b1 - c.beta1) <= tcrit * se_boot) cov_boot += 1.0;
                    if (std::abs(b1) > tcrit * se_boot) rej_boot += 1.0;
                    boot_valid++;
                }
            }
        }
        summarize_vec(b1s, c.beta1, res.mean_b1, res.bias_b1, res.sd_b1, res.rmse_b1);
        fill_histogram(b1s, res);
        if (valid > 0) {
            res.mean_se_classic = sum_cls / valid; res.coverage_classic = cov_cls / valid; res.rejection_classic = rej_cls / valid;
            res.mean_se_hc0 = sum_hc0 / valid; res.coverage_hc0 = cov_hc0 / valid; res.rejection_hc0 = rej_hc0 / valid;
            res.mean_se_robust = sum_hc1 / valid; res.coverage_robust = cov_hc1 / valid; res.rejection_robust = rej_hc1 / valid;
            res.mean_se_hc2 = sum_hc2 / valid; res.coverage_hc2 = cov_hc2 / valid; res.rejection_hc2 = rej_hc2 / valid;
            res.mean_se_hc3 = sum_hc3 / valid; res.coverage_hc3 = cov_hc3 / valid; res.rejection_hc3 = rej_hc3 / valid;
            res.coverage = res.coverage_classic; // OLS default; HET uses HC1 below in JS display
            res.rejection_rate = res.rejection_classic;
            res.mc_se_bias = res.sd_b1 / std::sqrt(static_cast<double>(valid));
        }
        if (boot_valid > 0) {
            res.mean_se_boot = sum_boot / boot_valid;
            res.coverage_boot = cov_boot / boot_valid;
            res.rejection_boot = rej_boot / boot_valid;
            res.bootstrap_B_used = B;
        }
        return res;
    }

    // 2 = IV / 2SLS
    if (c.model_id == 2) {
        double rho = std::clamp(c.param1, -0.95, 0.95);
        double pi1 = c.param2;
        double root = std::sqrt(std::max(0.0, 1.0 - rho * rho));
        double tcrit = t_crit_95(c.n - 2);
        res.t_crit_used = tcrit;
        std::vector<double> ols_vals, iv_vals;
        ols_vals.reserve(c.reps); iv_vals.reserve(c.reps);
        double iv_cov = 0.0, iv_rej = 0.0, sum_F = 0.0;
        int iv_valid = 0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(c.n), ys(c.n), zs(c.n);
            double sz = 0.0, sx = 0.0, sy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double z = norm(rng), v = draw_error(rng, norm, unif01, c.err_dist), w = draw_error(rng, norm, unif01, c.err_dist);
                double u = rho * v + root * w;
                double x = 0.5 + pi1 * z + v;
                double y = c.beta0 + c.beta1 * x + u;
                zs[i] = z; xs[i] = x; ys[i] = y;
                sz += z; sx += x; sy += y;
            }
            double mz = sz / c.n, mx = sx / c.n, my = sy / c.n;
            double szz = 0.0, szx = 0.0, szy = 0.0, sxx = 0.0, sxy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double dz = zs[i] - mz, dx = xs[i] - mx, dy = ys[i] - my;
                szz += dz * dz; szx += dz * dx; szy += dz * dy;
                sxx += dx * dx; sxy += dx * dy;
            }
            if (sxx > 1e-12) ols_vals.push_back(sxy / sxx);
            if (szz > 1e-12 && std::abs(szx) > 1e-9) {
                double b1_iv = szy / szx;
                double b0_iv = my - b1_iv * mx;
                double pi1_hat = szx / szz;
                double sse_v = 0.0, sse_u = 0.0;
                for (int i = 0; i < c.n; ++i) {
                    double dz = zs[i] - mz;
                    double vhat = (xs[i] - mx) - pi1_hat * dz;
                    double uhat = ys[i] - b0_iv - b1_iv * xs[i];
                    sse_v += vhat * vhat; sse_u += uhat * uhat;
                }
                double s2_v = sse_v / (c.n - 2.0);
                double s2_u = sse_u / (c.n - 2.0);
                double F = (s2_v > 1e-12) ? (pi1_hat * pi1_hat * szz / s2_v) : 0.0;
                double denom = (szx * szx) / szz;
                double se_iv = (denom > 1e-12) ? std::sqrt(s2_u / denom) : 1e9;
                iv_vals.push_back(b1_iv);
                sum_F += F;
                if (std::abs(b1_iv - c.beta1) <= tcrit * se_iv) iv_cov += 1.0;
                if (std::abs(b1_iv) > tcrit * se_iv) iv_rej += 1.0;
                iv_valid++;
            }
        }
        summarize_vec(ols_vals, c.beta1, res.ols_mean, res.ols_bias, res.sd_b1, res.ols_rmse);
        summarize_vec(iv_vals, c.beta1, res.iv_mean, res.iv_bias, res.iv_sd, res.iv_rmse);
        res.mean_b1 = res.iv_mean; res.bias_b1 = res.iv_bias; res.rmse_b1 = res.iv_rmse;
        res.iv_coverage = iv_valid > 0 ? iv_cov / iv_valid : 0.0;
        res.coverage = res.iv_coverage;
        res.rejection_rate = iv_valid > 0 ? iv_rej / iv_valid : 0.0;
        res.mean_first_stage_F = iv_valid > 0 ? sum_F / iv_valid : 0.0;
        res.mc_se_bias = iv_valid > 1 ? res.iv_sd / std::sqrt(static_cast<double>(iv_valid)) : 0.0;
        fill_histogram(iv_vals, res);
        return res;
    }

    // 3 = Panel: Pooled vs FE (Within) vs RE
    if (c.model_id == 3) {
        double rho_fe = std::clamp(c.param1, -0.95, 0.95);
        double root = std::sqrt(std::max(0.0, 1.0 - rho_fe * rho_fe));
        int N = c.n, T = c.t_periods, NT = N * T;
        double tcrit = t_crit_95(NT - N - 1);
        res.t_crit_used = tcrit;
        std::vector<double> pooled_vals, fe_vals, re_vals;
        pooled_vals.reserve(c.reps); fe_vals.reserve(c.reps); re_vals.reserve(c.reps);
        double fe_cov = 0.0, re_cov = 0.0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(NT), ys(NT), xbar_i(N), ybar_i(N);
            double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
            double within_xx = 0.0, within_xy = 0.0;

            for (int i = 0; i < N; ++i) {
                double mu = norm(rng), eta = draw_error(rng, norm, unif01, c.err_dist);
                double ci = rho_fe * mu + root * eta;
                double sx_i = 0.0, sy_i = 0.0;
                for (int t = 0; t < T; ++t) {
                    double x = mu + draw_error(rng, norm, unif01, c.err_dist);
                    double y = c.beta0 + c.beta1 * x + ci + draw_error(rng, norm, unif01, c.err_dist);
                    int idx = i * T + t;
                    xs[idx] = x; ys[idx] = y;
                    sx_i += x; sy_i += y;
                    sum_x += x; sum_y += y;
                    sum_xx += x * x; sum_xy += x * y;
                }
                xbar_i[i] = sx_i / T; ybar_i[i] = sy_i / T;
                for (int t = 0; t < T; ++t) {
                    double dx = xs[i * T + t] - xbar_i[i];
                    double dy = ys[i * T + t] - ybar_i[i];
                    within_xx += dx * dx; within_xy += dx * dy;
                }
            }
            double mx = sum_x / NT, my = sum_y / NT;
            double cov_xx = sum_xx - NT * mx * mx;
            double cov_xy = sum_xy - NT * mx * my;
            if (cov_xx > 1e-12) pooled_vals.push_back(cov_xy / cov_xx);

            double b_fe = 0.0, sse_fe = 0.0;
            if (within_xx > 1e-12) {
                b_fe = within_xy / within_xx;
                fe_vals.push_back(b_fe);
                for (int i = 0; i < N; ++i) {
                    for (int t = 0; t < T; ++t) {
                        int idx = i * T + t;
                        double xt = xs[idx] - xbar_i[i];
                        double yt = ys[idx] - ybar_i[i];
                        double e = yt - b_fe * xt;
                        sse_fe += e * e;
                    }
                }
                int dof = NT - N - 1;
                double se_fe = (dof > 0) ? std::sqrt((sse_fe / dof) / within_xx) : 1e9;
                if (std::abs(b_fe - c.beta1) <= tcrit * se_fe) fe_cov += 1.0;
            }

            int dof_fe = NT - N - 1;
            if (within_xx > 1e-12 && dof_fe > 0) {
                double sigma2_u = sse_fe / dof_fe;
                double mean_xb = 0.0, mean_yb = 0.0;
                for (int i = 0; i < N; ++i) { mean_xb += xbar_i[i]; mean_yb += ybar_i[i]; }
                mean_xb /= N; mean_yb /= N;
                double bxx = 0.0, bxy = 0.0;
                for (int i = 0; i < N; ++i) {
                    double dx = xbar_i[i] - mean_xb;
                    double dy = ybar_i[i] - mean_yb;
                    bxx += dx * dx; bxy += dx * dy;
                }
                if (bxx > 1e-12 && N > 2) {
                    double b_between = bxy / bxx;
                    double sse_between = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double dx = xbar_i[i] - mean_xb;
                        double e = (ybar_i[i] - mean_yb) - b_between * dx;
                        sse_between += e * e;
                    }
                    double sigma2_between = sse_between / (N - 2.0);
                    double sigma2_c = std::max(0.0, sigma2_between - sigma2_u / T);
                    double denom = sigma2_u + T * sigma2_c;
                    double theta = (denom > 1e-12) ? (1.0 - std::sqrt(sigma2_u / denom)) : 0.0;
                    theta = std::clamp(theta, 0.0, 1.0);
                    double sum_xs = 0.0, sum_ys = 0.0;
                    std::vector<double> xstar(NT), ystar(NT);
                    for (int i = 0; i < N; ++i) {
                        for (int t = 0; t < T; ++t) {
                            int idx = i * T + t;
                            xstar[idx] = xs[idx] - theta * xbar_i[i];
                            ystar[idx] = ys[idx] - theta * ybar_i[i];
                            sum_xs += xstar[idx]; sum_ys += ystar[idx];
                        }
                    }
                    double mxs = sum_xs / NT, mys = sum_ys / NT;
                    double sxx_star = 0.0, sxy_star = 0.0;
                    for (int idx = 0; idx < NT; ++idx) {
                        double dx = xstar[idx] - mxs;
                        double dy = ystar[idx] - mys;
                        sxx_star += dx * dx; sxy_star += dx * dy;
                    }
                    if (sxx_star > 1e-12) {
                        double b_re = sxy_star / sxx_star;
                        double se_re = std::sqrt(sigma2_u / sxx_star);
                        re_vals.push_back(b_re);
                        if (std::abs(b_re - c.beta1) <= tcrit * se_re) re_cov += 1.0;
                    }
                }
            }
        }
        summarize_vec(pooled_vals, c.beta1, res.pooled_mean, res.pooled_bias, res.sd_b1, res.pooled_rmse);
        summarize_vec(fe_vals, c.beta1, res.fe_mean, res.fe_bias, res.fe_sd, res.fe_rmse);
        summarize_vec(re_vals, c.beta1, res.re_mean, res.re_bias, res.re_sd, res.re_rmse);
        res.mean_b1 = res.fe_mean; res.bias_b1 = res.fe_bias; res.rmse_b1 = res.fe_rmse;
        res.fe_coverage = !fe_vals.empty() ? fe_cov / fe_vals.size() : 0.0;
        res.re_coverage = !re_vals.empty() ? re_cov / re_vals.size() : 0.0;
        res.coverage = res.fe_coverage;
        res.mc_se_bias = res.fe_sd / std::sqrt(static_cast<double>(std::max<size_t>(1, fe_vals.size())));
        fill_histogram(fe_vals, res);
        return res;
    }

    // 4 = Logit, 5 = Probit
    if (c.model_id == 4 || c.model_id == 5) {
        bool probit = (c.model_id == 5);
        std::vector<double> b1s; b1s.reserve(c.reps);
        int converged = 0, valid_total = 0, ame_valid = 0;
        double sum_true_p = 0.0, sum_est_y = 0.0, sum_ame_est = 0.0;
        res.ame_true = compute_true_ame(c.beta0, c.beta1, probit);

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(c.n), ys(c.n);
            int ones = 0;
            double r_true_p = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double x = norm(rng);
                double eta = std::clamp(c.beta0 + c.beta1 * x, -12.0, 12.0);
                double p = probit ? norm_cdf(eta) : (1.0 / (1.0 + std::exp(-eta)));
                double y = (unif01(rng) < p) ? 1.0 : 0.0;
                xs[i] = x; ys[i] = y;
                ones += static_cast<int>(y);
                r_true_p += p;
            }
            sum_true_p += r_true_p / c.n;
            sum_est_y += static_cast<double>(ones) / c.n;
            valid_total++;
            if (ones == 0 || ones == c.n) continue;
            double b0 = 0.0, b1 = 0.0;
            if (fit_binary_mle(xs, ys, probit, b0, b1)) {
                converged++;
                b1s.push_back(b1);
                double ame = 0.0;
                for (int i = 0; i < c.n; ++i) {
                    double eta = std::clamp(b0 + b1 * xs[i], -12.0, 12.0);
                    double slope;
                    if (probit) slope = norm_pdf(eta);
                    else { double p = 1.0 / (1.0 + std::exp(-eta)); slope = p * (1.0 - p); }
                    ame += slope * b1;
                }
                ame /= c.n;
                sum_ame_est += ame;
                ame_valid++;
            }
        }
        res.convergence_rate = valid_total > 0 ? static_cast<double>(converged) / valid_total : 0.0;
        res.true_default_rate = sum_true_p / c.reps;
        res.est_default_rate = sum_est_y / c.reps;
        summarize_vec(b1s, c.beta1, res.mean_b1, res.bias_b1, res.sd_b1, res.rmse_b1);
        res.ame_est = ame_valid > 0 ? sum_ame_est / ame_valid : 0.0;
        res.ame_bias = res.ame_est - res.ame_true;
        res.coverage = res.convergence_rate;
        res.mc_se_bias = res.sd_b1 / std::sqrt(static_cast<double>(std::max(1, converged)));
        fill_histogram(b1s, res);
        return res;
    }

    // 6 = OVB
    if (c.model_id == 6) {
        double rho = std::clamp(c.param1, -0.95, 0.95);
        double beta2 = c.param2;
        double root = std::sqrt(std::max(0.0, 1.0 - rho * rho));
        double tcrit = t_crit_95(c.n - 3);
        res.t_crit_used = tcrit;
        std::vector<double> short_vals, long_vals;
        short_vals.reserve(c.reps); long_vals.reserve(c.reps);
        double long_cov = 0.0, long_rej = 0.0;
        int long_valid = 0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> x1s(c.n), x2s(c.n), ys(c.n);
            double sx1 = 0.0, sx2 = 0.0, sy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double x1 = norm(rng), w = draw_error(rng, norm, unif01, c.err_dist);
                double x2 = rho * x1 + root * w;
                double u = draw_error(rng, norm, unif01, c.err_dist);
                double y = c.beta0 + c.beta1 * x1 + beta2 * x2 + u;
                x1s[i] = x1; x2s[i] = x2; ys[i] = y;
                sx1 += x1; sx2 += x2; sy += y;
            }
            double mx1 = sx1 / c.n, mx2 = sx2 / c.n, my = sy / c.n;
            double s11 = 0.0, s1y = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double d1 = x1s[i] - mx1;
                s11 += d1 * d1; s1y += d1 * (ys[i] - my);
            }
            if (s11 > 1e-12) short_vals.push_back(s1y / s11);

            double A[3][3] = {}, bvec[3] = {};
            for (int i = 0; i < c.n; ++i) {
                double row[3] = {1.0, x1s[i], x2s[i]};
                for (int j = 0; j < 3; ++j) {
                    bvec[j] += row[j] * ys[i];
                    for (int k = 0; k < 3; ++k) A[j][k] += row[j] * row[k];
                }
            }
            double coef[3];
            if (solve3(A, bvec, coef)) {
                double b0_l = coef[0], b1_l = coef[1], b2_l = coef[2];
                long_vals.push_back(b1_l);
                double sse = 0.0;
                for (int i = 0; i < c.n; ++i) {
                    double e = ys[i] - b0_l - b1_l * x1s[i] - b2_l * x2s[i];
                    sse += e * e;
                }
                double s2 = sse / (c.n - 3.0);
                double e2[3] = {0.0, 1.0, 0.0};
                double invcol[3];
                if (solve3(A, e2, invcol)) {
                    double var_b1 = s2 * invcol[1];
                    double se_b1 = var_b1 > 0 ? std::sqrt(var_b1) : 1e9;
                    if (std::abs(b1_l - c.beta1) <= tcrit * se_b1) long_cov += 1.0;
                    if (std::abs(b1_l) > tcrit * se_b1) long_rej += 1.0;
                }
                long_valid++;
            }
        }
        summarize_vec(short_vals, c.beta1, res.short_mean, res.short_bias, res.short_sd, res.short_rmse);
        summarize_vec(long_vals, c.beta1, res.long_mean, res.long_bias, res.long_sd, res.long_rmse);
        res.theoretical_ovb = beta2 * rho;
        res.mean_b1 = res.short_mean; res.bias_b1 = res.short_bias;
        res.sd_b1 = res.short_sd; res.rmse_b1 = res.short_rmse;
        res.coverage = long_valid > 0 ? long_cov / long_valid : 0.0;
        res.coverage_classic = res.coverage;
        res.rejection_rate = long_valid > 0 ? long_rej / long_valid : 0.0;
        res.mc_se_bias = res.short_sd / std::sqrt(static_cast<double>(c.reps));
        fill_histogram(short_vals, res);
        return res;
    }

    // 7 = AR(1) Serial Correlation + Newey-West HAC
    if (c.model_id == 7) {
        double rho_ar = std::clamp(c.param1, -0.95, 0.95);
        int nT = c.n;
        int autoL = static_cast<int>(std::floor(4.0 * std::pow(std::max(1, nT) / 100.0, 2.0 / 9.0)));
        int L = (c.param2 > 0.0) ? static_cast<int>(std::round(c.param2)) : std::max(1, autoL);
        L = std::clamp(L, 0, std::max(0, nT - 2));
        res.hac_lag_used = L;
        double tcrit = t_crit_95(nT - 2);
        res.t_crit_used = tcrit;

        std::vector<double> b1s; b1s.reserve(c.reps);
        double sum_cls=0, cov_cls=0, rej_cls=0;
        double sum_hac=0, cov_hac=0, rej_hac=0;
        int valid = 0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(nT), ys(nT), us(nT);
            double u_prev = draw_error(rng, norm, unif01, c.err_dist);
            for (int t = 0; t < nT; ++t) {
                double x = norm(rng);
                double e = draw_error(rng, norm, unif01, c.err_dist);
                double u = (t == 0) ? u_prev : (rho_ar * us[t - 1] + e);
                us[t] = u; xs[t] = x;
                ys[t] = c.beta0 + c.beta1 * x + u;
            }
            double sx=0, sy=0;
            for (int t=0;t<nT;t++){ sx+=xs[t]; sy+=ys[t]; }
            double mx=sx/nT, my=sy/nT;
            double sxx=0, sxy=0;
            for (int t=0;t<nT;t++){ double dx=xs[t]-mx; sxx+=dx*dx; sxy+=dx*(ys[t]-my); }
            if (sxx < 1e-12) continue;
            double b1 = sxy/sxx, b0 = my - b1*mx;
            b1s.push_back(b1);
            std::vector<double> ehat(nT), xt(nT);
            double sse = 0.0;
            for (int t=0;t<nT;t++){ ehat[t]=ys[t]-b0-b1*xs[t]; xt[t]=xs[t]-mx; sse+=ehat[t]*ehat[t]; }
            double s2 = sse/(nT-2.0);
            double se_cls = std::sqrt(s2/sxx);
            double meat = 0.0;
            for (int t=0;t<nT;t++){ double z=xt[t]*ehat[t]; meat+=z*z; }
            for (int l=1;l<=L;l++) {
                double weight = 1.0 - static_cast<double>(l)/(L+1.0);
                double sum_l = 0.0;
                for (int t=l;t<nT;t++){ sum_l += (xt[t]*ehat[t])*(xt[t-l]*ehat[t-l]); }
                meat += 2.0*weight*sum_l;
            }
            double se_hac = (meat > 0.0) ? std::sqrt(meat)/sxx : se_cls;
            sum_cls += se_cls; sum_hac += se_hac;
            if (std::abs(b1 - c.beta1) <= tcrit*se_cls) cov_cls += 1.0;
            if (std::abs(b1) > tcrit*se_cls) rej_cls += 1.0;
            if (std::abs(b1 - c.beta1) <= tcrit*se_hac) cov_hac += 1.0;
            if (std::abs(b1) > tcrit*se_hac) rej_hac += 1.0;
            valid++;
        }
        summarize_vec(b1s, c.beta1, res.mean_b1, res.bias_b1, res.sd_b1, res.rmse_b1);
        fill_histogram(b1s, res);
        if (valid > 0) {
            res.mean_se_classic = sum_cls/valid; res.coverage_classic = cov_cls/valid; res.rejection_classic = rej_cls/valid;
            res.mean_se_robust = sum_hac/valid; res.coverage_robust = cov_hac/valid; res.rejection_robust = rej_hac/valid;
            res.coverage = res.coverage_robust;
            res.rejection_rate = res.rejection_robust;
            res.mc_se_bias = res.sd_b1/std::sqrt(static_cast<double>(valid));
        }
        return res;
    }

    // 8 = DiD
    if (c.model_id == 8) {
        double delta = c.param1;
        double gamma_diff = c.param2;
        res.trend_violation = delta;
        int N = std::max(4, c.n);
        int N_T = N / 2, N_C = N - N_T;
        double tcrit = t_crit_95(N - 2);
        res.t_crit_used = tcrit;
        std::vector<double> naive_vals, did_vals;
        naive_vals.reserve(c.reps); did_vals.reserve(c.reps);
        double did_cov = 0.0, did_rej = 0.0;
        int did_valid = 0;

        for (int r = 0; r < c.reps; ++r) {
            double sum_post_T=0, sum_post_C=0, sum_pre_T=0, sum_pre_C=0;
            std::vector<double> dy_T, dy_C;
            dy_T.reserve(N_T); dy_C.reserve(N_C);
            for (int i = 0; i < N; ++i) {
                bool treated = (i < N_T);
                double ci = draw_error(rng, norm, unif01, c.err_dist);
                double e_pre = draw_error(rng, norm, unif01, c.err_dist);
                double e_post = draw_error(rng, norm, unif01, c.err_dist);
                double pre = c.beta0 + (treated ? gamma_diff : 0.0) + ci + e_pre;
                double post = c.beta0 + 0.5 + (treated ? gamma_diff : 0.0)
                              + (treated ? (c.beta1 + delta) : 0.0) + ci + e_post;
                if (treated) { sum_post_T += post; sum_pre_T += pre; dy_T.push_back(post - pre); }
                else { sum_post_C += post; sum_pre_C += pre; dy_C.push_back(post - pre); }
            }
            double naive = (sum_post_T/N_T) - (sum_post_C/N_C);
            double did = ((sum_post_T/N_T - sum_pre_T/N_T) - (sum_post_C/N_C - sum_pre_C/N_C));
            naive_vals.push_back(naive); did_vals.push_back(did);
            double mean_dy_T=0, mean_dy_C=0;
            for(double v:dy_T) mean_dy_T+=v; mean_dy_T/=N_T;
            for(double v:dy_C) mean_dy_C+=v; mean_dy_C/=N_C;
            double sse=0;
            for(double v:dy_T){ double e=v-mean_dy_T; sse+=e*e; }
            for(double v:dy_C){ double e=v-mean_dy_C; sse+=e*e; }
            int dof = N - 2;
            double s2 = (dof > 0) ? sse/dof : 1.0;
            double se_did = std::sqrt(s2 * (1.0/N_T + 1.0/N_C));
            if (std::abs(did - c.beta1) <= tcrit*se_did) did_cov += 1.0;
            if (std::abs(did) > tcrit*se_did) did_rej += 1.0;
            did_valid++;
        }
        summarize_vec(naive_vals, c.beta1, res.naive_mean, res.naive_bias, res.sd_b1, res.naive_rmse);
        summarize_vec(did_vals, c.beta1, res.did_mean, res.did_bias, res.did_sd, res.did_rmse);
        res.mean_b1 = res.did_mean; res.bias_b1 = res.did_bias; res.rmse_b1 = res.did_rmse;
        res.did_coverage = did_valid > 0 ? did_cov/did_valid : 0.0;
        res.coverage = res.did_coverage;
        res.rejection_rate = did_valid > 0 ? did_rej/did_valid : 0.0;
        res.mc_se_bias = res.did_sd/std::sqrt(static_cast<double>(std::max(1, did_valid)));
        fill_histogram(did_vals, res);
        return res;
    }

    // 9 = Multicollinearity / VIF
    if (c.model_id == 9) {
        double rho = std::clamp(c.param1, -0.95, 0.95);
        double root = std::sqrt(std::max(0.0, 1.0 - rho * rho));
        res.mc_vif = 1.0 / std::max(1e-6, 1.0 - rho * rho);
        double tcrit = t_crit_95(c.n - 3);
        res.t_crit_used = tcrit;
        std::vector<double> simple_b1s, long_b1s;
        simple_b1s.reserve(c.reps); long_b1s.reserve(c.reps);
        double sum_simple_se=0, sum_long_se=0, long_cov=0;
        int valid = 0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> x1s(c.n), x2s(c.n), ys(c.n);
            for (int i = 0; i < c.n; ++i) {
                double x1 = norm(rng);
                double w = draw_error(rng, norm, unif01, c.err_dist);
                double x2 = rho * x1 + root * w;
                double u = draw_error(rng, norm, unif01, c.err_dist);
                // True model: y = b0 + b1*x1 + 0*x2 + u (x2 irrelevant but correlated with x1)
                double y = c.beta0 + c.beta1 * x1 + u;
                x1s[i]=x1; x2s[i]=x2; ys[i]=y;
            }
            // Simple regression y ~ x1
            double mx1=0, my=0;
            for (int i=0;i<c.n;i++){ mx1+=x1s[i]; my+=ys[i]; }
            mx1/=c.n; my/=c.n;
            double s11=0, s1y=0;
            for (int i=0;i<c.n;i++){ double d1=x1s[i]-mx1; s11+=d1*d1; s1y+=d1*(ys[i]-my); }
            if (s11 > 1e-12) {
                double b1s = s1y/s11;
                simple_b1s.push_back(b1s);
                double sse=0;
                double b0s = my - b1s*mx1;
                for (int i=0;i<c.n;i++){ double e=ys[i]-b0s-b1s*x1s[i]; sse+=e*e; }
                double se_s = std::sqrt((sse/(c.n-2.0))/s11);
                sum_simple_se += se_s;
            }
            // Multiple regression y ~ 1 + x1 + x2
            double A[3][3] = {}, bvec[3] = {};
            for (int i=0;i<c.n;i++) {
                double row[3] = {1.0, x1s[i], x2s[i]};
                for (int j=0;j<3;j++) {
                    bvec[j] += row[j]*ys[i];
                    for (int k=0;k<3;k++) A[j][k] += row[j]*row[k];
                }
            }
            double coef[3];
            if (solve3(A, bvec, coef)) {
                double b0l=coef[0], b1l=coef[1], b2l=coef[2];
                long_b1s.push_back(b1l);
                double sse=0;
                for (int i=0;i<c.n;i++){ double e=ys[i]-b0l-b1l*x1s[i]-b2l*x2s[i]; sse+=e*e; }
                double s2 = sse/(c.n-3.0);
                double e2[3]={0.0,1.0,0.0}, invcol[3];
                if (solve3(A, e2, invcol)) {
                    double var_b1 = s2 * invcol[1];
                    double se_l = var_b1 > 0 ? std::sqrt(var_b1) : 1e9;
                    sum_long_se += se_l;
                    if (std::abs(b1l - c.beta1) <= tcrit * se_l) long_cov += 1.0;
                }
                valid++;
            }
        }
        double mean_s=0, mean_l=0, bias_s=0, sd_s=0, rmse_s=0, bias_l=0, sd_l=0, rmse_l=0;
        summarize_vec(simple_b1s, c.beta1, mean_s, bias_s, sd_s, rmse_s);
        summarize_vec(long_b1s, c.beta1, mean_l, bias_l, sd_l, rmse_l);
        res.mc_simple_sd = sd_s;
        res.mc_long_sd = sd_l;
        res.long_mean = mean_l;
        res.long_bias = bias_l;
        res.mean_b1 = mean_l;
        res.bias_b1 = bias_l;
        res.sd_b1 = sd_l;
        res.rmse_b1 = rmse_l;
        res.coverage = valid > 0 ? long_cov/valid : 0.0;
        res.coverage_classic = res.coverage;
        res.mean_se_classic = valid > 0 ? sum_long_se/valid : 0.0;
        res.mean_se_robust = valid > 0 ? sum_simple_se/valid : 0.0;
        res.mc_se_bias = sd_l / std::sqrt(static_cast<double>(std::max(1, valid)));
        fill_histogram(long_b1s, res);
        return res;
    }

    return res;
}

void write_result_csv(const std::string& path, const MCResult& res) {
    std::ofstream out(path);
    out << std::fixed << std::setprecision(8);
    out << "model_id,n,reps,beta0_true,beta1_true,mean_beta1,bias_beta1,sd_beta1,rmse_beta1,coverage,rejection_rate\n";
    out << res.model_id << "," << res.n << "," << res.reps << ","
        << res.beta0_true << "," << res.beta1_true << ","
        << res.mean_b1 << "," << res.bias_b1 << ","
        << res.sd_b1 << "," << res.rmse_b1 << ","
        << res.coverage << "," << res.rejection_rate << "\n";
}

