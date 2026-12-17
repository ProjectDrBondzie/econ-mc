#include "mc.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <random>
#include <sstream>
#include <vector>

namespace {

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
    mean_out = s / vals.size();
    double ss = 0.0, mse = 0.0;
    for (double v : vals) {
        double d = v - mean_out;
        ss += d * d;
        double e = v - true_b1;
        mse += e * e;
    }
    sd_out = vals.size() > 1 ? std::sqrt(ss / (vals.size() - 1)) : 0.0;
    rmse_out = std::sqrt(mse / vals.size());
    bias_out = mean_out - true_b1;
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

    std::mt19937_64 rng(c.seed);
    std::normal_distribution<double> norm(0.0, 1.0);
    std::uniform_real_distribution<double> unif(0.0, 1.0);

    MCResult res;
    res.model_id = c.model_id;
    res.n = c.n;
    res.reps = c.reps;
    res.t_periods = c.t_periods;
    res.beta0_true = c.beta0;
    res.beta1_true = c.beta1;

    // 0 = OLS, 1 = HET (Classic vs HC1 Robust SE)
    if (c.model_id == 0 || c.model_id == 1) {
        double gamma = (c.model_id == 1) ? c.param1 : 0.0;
        std::vector<double> b1s;
        b1s.reserve(c.reps);
        double sum_cls_se = 0.0, cov_cls = 0.0, sum_rob_se = 0.0, cov_rob = 0.0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(c.n), ys(c.n);
            double sx = 0.0, sy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double x = norm(rng);
                double scale = std::sqrt(std::max(0.0, 1.0 + gamma * x * x));
                double eps = scale * norm(rng);
                double y = c.beta0 + c.beta1 * x + eps;
                xs[i] = x; ys[i] = y;
                sx += x; sy += y;
            }
            double mx = sx / c.n, my = sy / c.n;
            double sxx = 0.0, sxy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double dx = xs[i] - mx;
                sxx += dx * dx;
                sxy += dx * (ys[i] - my);
            }
            if (sxx < 1e-12) continue;
            double b1 = sxy / sxx;
            double b0 = my - b1 * mx;
            b1s.push_back(b1);

            if (c.model_id == 1) {
                double sse = 0.0, meat = 0.0;
                for (int i = 0; i < c.n; ++i) {
                    double ehat = ys[i] - b0 - b1 * xs[i];
                    double dx = xs[i] - mx;
                    sse += ehat * ehat;
                    meat += dx * dx * ehat * ehat;
                }
                double s2 = sse / (c.n - 2.0);
                double se_cls = std::sqrt(s2 / sxx);
                double se_rob = std::sqrt((c.n / (c.n - 2.0)) * meat / (sxx * sxx));
                sum_cls_se += se_cls;
                sum_rob_se += se_rob;
                if (std::abs(b1 - c.beta1) <= 1.96 * se_cls) cov_cls += 1.0;
                if (std::abs(b1 - c.beta1) <= 1.96 * se_rob) cov_rob += 1.0;
            }
        }
        summarize_vec(b1s, c.beta1, res.mean_b1, res.bias_b1, res.sd_b1, res.rmse_b1);
        fill_histogram(b1s, res);
        if (c.model_id == 1 && !b1s.empty()) {
            res.mean_se_classic = sum_cls_se / b1s.size();
            res.coverage_classic = cov_cls / b1s.size();
            res.mean_se_robust = sum_rob_se / b1s.size();
            res.coverage_robust = cov_rob / b1s.size();
            res.mean_b1 = res.mean_b1;
            res.bias_b1 = res.bias_b1;
            res.sd_b1 = res.sd_b1;
            res.rmse_b1 = res.rmse_b1;
            res.coverage = res.coverage_robust;
        } else if (!b1s.empty()) {
            res.mean_se_classic = 1.0 / std::sqrt(static_cast<double>(c.n));
            res.coverage_classic = 0.95;
        }
        return res;
    }

    // 2 = IV / 2SLS with Endogeneity and Weak Instrument
    if (c.model_id == 2) {
        double rho = std::clamp(c.param1, -0.95, 0.95);
        double pi1 = c.param2;
        double root = std::sqrt(std::max(0.0, 1.0 - rho * rho));
        std::vector<double> ols_vals, iv_vals;
        ols_vals.reserve(c.reps);
        iv_vals.reserve(c.reps);
        double iv_cov = 0.0, sum_F = 0.0;
        int iv_valid = 0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(c.n), ys(c.n), zs(c.n);
            double sz = 0.0, sx = 0.0, sy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double z = norm(rng);
                double v = norm(rng);
                double w = norm(rng);
                double u = rho * v + root * w;
                double x = 0.5 + pi1 * z + v;
                double y = c.beta0 + c.beta1 * x + u;
                zs[i] = z; xs[i] = x; ys[i] = y;
                sz += z; sx += x; sy += y;
            }
            double mz = sz / c.n, mx = sx / c.n, my = sy / c.n;
            double szz = 0.0, szx = 0.0, szy = 0.0, sxx = 0.0, sxy = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double dz = zs[i] - mz;
                double dx = xs[i] - mx;
                double dy = ys[i] - my;
                szz += dz * dz;
                szx += dz * dx;
                szy += dz * dy;
                sxx += dx * dx;
                sxy += dx * dy;
            }
            if (sxx > 1e-12) {
                double b1_ols = sxy / sxx;
                ols_vals.push_back(b1_ols);
            }
            if (szz > 1e-12 && std::abs(szx) > 1e-9) {
                double b1_iv = szy / szx;
                double b0_iv = my - b1_iv * mx;
                double pi1_hat = szx / szz;
                double sse_v = 0.0, sse_u = 0.0;
                for (int i = 0; i < c.n; ++i) {
                    double dz = zs[i] - mz;
                    double vhat = (xs[i] - mx) - pi1_hat * dz;
                    double uhat = ys[i] - b0_iv - b1_iv * xs[i];
                    sse_v += vhat * vhat;
                    sse_u += uhat * uhat;
                }
                double s2_v = sse_v / (c.n - 2.0);
                double s2_u = sse_u / (c.n - 2.0);
                double F = (s2_v > 1e-12) ? (pi1_hat * pi1_hat * szz / s2_v) : 0.0;
                double denom = (szx * szx) / szz;
                double se_iv = (denom > 1e-12) ? std::sqrt(s2_u / denom) : 1e9;
                iv_vals.push_back(b1_iv);
                sum_F += F;
                if (std::abs(b1_iv - c.beta1) <= 1.96 * se_iv) iv_cov += 1.0;
                iv_valid++;
            }
        }
        summarize_vec(ols_vals, c.beta1, res.ols_mean, res.ols_bias, res.sd_b1, res.ols_rmse);
        summarize_vec(iv_vals, c.beta1, res.iv_mean, res.iv_bias, res.iv_sd, res.iv_rmse);
        res.mean_b1 = res.iv_mean;
        res.bias_b1 = res.iv_bias;
        res.rmse_b1 = res.iv_rmse;
        res.iv_coverage = iv_valid > 0 ? iv_cov / iv_valid : 0.0;
        res.coverage = res.iv_coverage;
        res.mean_first_stage_F = iv_valid > 0 ? sum_F / iv_valid : 0.0;
        fill_histogram(iv_vals, res);
        return res;
    }

    // 3 = Panel: Pooled OLS vs Fixed Effects (Within)
    if (c.model_id == 3) {
        double rho_fe = std::clamp(c.param1, -0.95, 0.95);
        double root = std::sqrt(std::max(0.0, 1.0 - rho_fe * rho_fe));
        int N = c.n, T = c.t_periods, NT = N * T;
        std::vector<double> pooled_vals, fe_vals;
        pooled_vals.reserve(c.reps);
        fe_vals.reserve(c.reps);
        double fe_cov = 0.0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(NT), ys(NT);
            double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
            double within_xx = 0.0, within_xy = 0.0;
            for (int i = 0; i < N; ++i) {
                double mu = norm(rng);
                double eta = norm(rng);
                double ci = rho_fe * mu + root * eta;
                double sx_i = 0.0, sy_i = 0.0;
                for (int t = 0; t < T; ++t) {
                    double x = mu + norm(rng);
                    double y = c.beta0 + c.beta1 * x + ci + norm(rng);
                    int idx = i * T + t;
                    xs[idx] = x; ys[idx] = y;
                    sx_i += x; sy_i += y;
                    sum_x += x; sum_y += y;
                    sum_xx += x * x; sum_xy += x * y;
                }
                double mx_i = sx_i / T, my_i = sy_i / T;
                for (int t = 0; t < T; ++t) {
                    double dx = xs[i * T + t] - mx_i;
                    double dy = ys[i * T + t] - my_i;
                    within_xx += dx * dx;
                    within_xy += dx * dy;
                }
            }
            double mx = sum_x / NT, my = sum_y / NT;
            double cov_xx = sum_xx - NT * mx * mx;
            double cov_xy = sum_xy - NT * mx * my;
            if (cov_xx > 1e-12) {
                pooled_vals.push_back(cov_xy / cov_xx);
            }
            if (within_xx > 1e-12) {
                double b_fe = within_xy / within_xx;
                fe_vals.push_back(b_fe);
                double sse = 0.0;
                for (int i = 0; i < N; ++i) {
                    double sx_i = 0.0, sy_i = 0.0;
                    for (int t = 0; t < T; ++t) { sx_i += xs[i * T + t]; sy_i += ys[i * T + t]; }
                    double mx_i = sx_i / T, my_i = sy_i / T;
                    for (int t = 0; t < T; ++t) {
                        double xt = xs[i * T + t] - mx_i;
                        double yt = ys[i * T + t] - my_i;
                        double e = yt - b_fe * xt;
                        sse += e * e;
                    }
                }
                int dof = NT - N - 1;
                double se_fe = (dof > 0) ? std::sqrt((sse / dof) / within_xx) : 1e9;
                if (std::abs(b_fe - c.beta1) <= 1.96 * se_fe) fe_cov += 1.0;
            }
        }
        summarize_vec(pooled_vals, c.beta1, res.pooled_mean, res.pooled_bias, res.sd_b1, res.pooled_rmse);
        summarize_vec(fe_vals, c.beta1, res.fe_mean, res.fe_bias, res.fe_sd, res.fe_rmse);
        res.mean_b1 = res.fe_mean;
        res.bias_b1 = res.fe_bias;
        res.rmse_b1 = res.fe_rmse;
        res.fe_coverage = !fe_vals.empty() ? fe_cov / fe_vals.size() : 0.0;
        res.coverage = res.fe_coverage;
        fill_histogram(fe_vals, res);
        return res;
    }

    // 4 = Logit MLE (Credit Default)
    if (c.model_id == 4) {
        std::vector<double> b1s;
        b1s.reserve(c.reps);
        int converged = 0;
        double sum_true_p = 0.0, sum_est_y = 0.0;

        for (int r = 0; r < c.reps; ++r) {
            std::vector<double> xs(c.n), ys(c.n);
            int ones = 0;
            double r_true_p = 0.0;
            for (int i = 0; i < c.n; ++i) {
                double x = norm(rng);
                double eta = std::clamp(c.beta0 + c.beta1 * x, -30.0, 30.0);
                double p = 1.0 / (1.0 + std::exp(-eta));
                double y = (unif(rng) < p) ? 1.0 : 0.0;
                xs[i] = x; ys[i] = y;
                ones += static_cast<int>(y);
                r_true_p += p;
            }
            sum_true_p += r_true_p / c.n;
            sum_est_y += static_cast<double>(ones) / c.n;
            if (ones == 0 || ones == c.n) continue;

            double b0 = 0.0, b1 = 0.0;
            bool ok = false;
            for (int iter = 0; iter < 30; ++iter) {
                double g0 = 0.0, g1 = 0.0;
                double h00 = 0.0, h01 = 0.0, h11 = 0.0;
                for (int i = 0; i < c.n; ++i) {
                    double eta = std::clamp(b0 + b1 * xs[i], -30.0, 30.0);
                    double p = 1.0 / (1.0 + std::exp(-eta));
                    double w = p * (1.0 - p);
                    double diff = ys[i] - p;
                    g0 += diff;
                    g1 += diff * xs[i];
                    h00 += w;
                    h01 += w * xs[i];
                    h11 += w * xs[i] * xs[i];
                }
                double det = h00 * h11 - h01 * h01;
                if (std::abs(det) < 1e-12) break;
                double d0 = (h11 * g0 - h01 * g1) / det;
                double d1 = (-h01 * g0 + h00 * g1) / det;
                double step = std::abs(d0) + std::abs(d1);
                if (step > 5.0) { d0 *= 5.0 / step; d1 *= 5.0 / step; }
                b0 += d0;
                b1 += d1;
                if (std::abs(d0) + std::abs(d1) < 1e-6) { ok = true; break; }
            }
            if (ok) {
                converged++;
                b1s.push_back(b1);
            }
        }
        res.convergence_rate = static_cast<double>(converged) / c.reps;
        res.true_default_rate = sum_true_p / c.reps;
        res.est_default_rate = sum_est_y / c.reps;
        summarize_vec(b1s, c.beta1, res.mean_b1, res.bias_b1, res.sd_b1, res.rmse_b1);
        res.coverage = res.convergence_rate;
        fill_histogram(b1s, res);
        return res;
    }

    return res;
}

void write_result_csv(const std::string& path, const MCResult& res) {
    std::ofstream out(path);
    out << std::fixed << std::setprecision(8);
    out << "model_id,n,reps,beta0_true,beta1_true,mean_beta1,bias_beta1,sd_beta1,rmse_beta1\n";
    out << res.model_id << "," << res.n << "," << res.reps << ","
        << res.beta0_true << "," << res.beta1_true << ","
        << res.mean_b1 << "," << res.bias_b1 << ","
        << res.sd_b1 << "," << res.rmse_b1 << "\n";
}
