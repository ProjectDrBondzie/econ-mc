#pragma once
#include <cstdint>
#include <string>
#include <vector>

struct MCConfig {
    int model_id = 0; // 0=OLS, 1=HET, 2=IV, 3=PANEL, 4=LOGIT, 5=PROBIT, 6=OVB
    int n = 30;
    int reps = 10000;
    int t_periods = 5;
    double beta0 = 1.0;
    double beta1 = 0.5;
    double param1 = 0.0; // HET: gamma | IV: rho | PANEL: rho_fe | OVB: rho(x1,x2)
    double param2 = 0.5; // IV: pi1 | OVB: beta2 (omitted coef)
    uint64_t seed = 42;
};

struct MCResult {
    int model_id = 0;
    int n = 0;
    int reps = 0;
    int t_periods = 1;
    double beta0_true = 0.0;
    double beta1_true = 0.0;

    double mean_b1 = 0.0;
    double bias_b1 = 0.0;
    double sd_b1 = 0.0;
    double rmse_b1 = 0.0;
    double coverage = 0.0;
    double rejection_rate = 0.0;

    double mean_se_classic = 0.0;
    double coverage_classic = 0.0;
    double mean_se_robust = 0.0;
    double coverage_robust = 0.0;
    double rejection_classic = 0.0;
    double rejection_robust = 0.0;

    double ols_mean = 0.0;
    double ols_bias = 0.0;
    double ols_rmse = 0.0;
    double iv_mean = 0.0;
    double iv_bias = 0.0;
    double iv_sd = 0.0;
    double iv_rmse = 0.0;
    double iv_coverage = 0.0;
    double mean_first_stage_F = 0.0;

    double pooled_mean = 0.0;
    double pooled_bias = 0.0;
    double pooled_rmse = 0.0;
    double fe_mean = 0.0;
    double fe_bias = 0.0;
    double fe_sd = 0.0;
    double fe_rmse = 0.0;
    double fe_coverage = 0.0;

    double short_mean = 0.0;
    double short_bias = 0.0;
    double short_sd = 0.0;
    double short_rmse = 0.0;
    double long_mean = 0.0;
    double long_bias = 0.0;
    double long_sd = 0.0;
    double long_rmse = 0.0;
    double theoretical_ovb = 0.0;

    double convergence_rate = 1.0;
    double true_default_rate = 0.0;
    double est_default_rate = 0.0;
    double ame_true = 0.0;
    double ame_est = 0.0;
    double ame_bias = 0.0;
    double mc_se_bias = 0.0;

    double hist_min = 0.0;
    double hist_max = 0.0;
    std::vector<int> hist_counts;
};

MCResult run_simulation(const MCConfig& cfg);
MCResult run_ols_mc(const MCConfig& cfg);
void write_result_csv(const std::string& path, const MCResult& res);
