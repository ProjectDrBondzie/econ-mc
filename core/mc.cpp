#include "mc.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <random>
#include <vector>

MCResult run_ols_mc(const MCConfig& cfg) {
    std::mt19937_64 rng(cfg.seed);
    std::normal_distribution<double> norm(0.0, 1.0);

    std::vector<double> b1_hats;
    b1_hats.reserve(cfg.reps);

    for (int r = 0; r < cfg.reps; ++r) {
        double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;

        for (int i = 0; i < cfg.n; ++i) {
            double x = norm(rng);
            double eps = norm(rng);
            double y = cfg.beta0 + cfg.beta1 * x + eps;

            sum_x += x;
            sum_y += y;
            sum_xx += x * x;
            sum_xy += x * y;
        }

        double mean_x = sum_x / cfg.n;
        double mean_y = sum_y / cfg.n;
        double cov_xy = (sum_xy / cfg.n) - mean_x * mean_y;
        double var_x = (sum_xx / cfg.n) - mean_x * mean_x;

        double beta1_hat = cov_xy / var_x;
        b1_hats.push_back(beta1_hat);
    }

    double sum_b1 = 0.0;
    for (double b : b1_hats) sum_b1 += b;
    double mean_b1 = sum_b1 / cfg.reps;

    double sum_sq_dev = 0.0;
    for (double b : b1_hats) {
        double d = b - mean_b1;
        sum_sq_dev += d * d;
    }
    double sd_b1 = std::sqrt(sum_sq_dev / (cfg.reps - 1));

    double bias = mean_b1 - cfg.beta1;
    double mse = 0.0;
    for (double b : b1_hats) {
        double e = b - cfg.beta1;
        mse += e * e;
    }
    mse /= cfg.reps;

    MCResult res;
    res.n = cfg.n;
    res.reps = cfg.reps;
    res.beta0_true = cfg.beta0;
    res.beta1_true = cfg.beta1;
    res.mean_b1 = mean_b1;
    res.bias_b1 = bias;
    res.sd_b1 = sd_b1;
    res.rmse_b1 = std::sqrt(mse);
    return res;
}

void write_result_csv(const std::string& path, const MCResult& res) {
    std::ofstream out(path);
    out << std::fixed << std::setprecision(8);
    out << "n,reps,beta0_true,beta1_true,mean_beta1,bias_beta1,sd_beta1,rmse_beta1\n";
    out << res.n << "," << res.reps << ","
        << res.beta0_true << "," << res.beta1_true << ","
        << res.mean_b1 << "," << res.bias_b1 << ","
        << res.sd_b1 << "," << res.rmse_b1 << "\n";
}
