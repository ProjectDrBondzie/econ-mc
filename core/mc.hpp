#pragma once
#include <cstdint>
#include <string>

struct MCConfig {
    int n = 30;
    int reps = 10000;
    double beta0 = 1.0;
    double beta1 = 0.5;
    uint64_t seed = 42;
};

struct MCResult {
    int n = 0;
    int reps = 0;
    double beta0_true = 0.0;
    double beta1_true = 0.0;
    double mean_b1 = 0.0;
    double bias_b1 = 0.0;
    double sd_b1 = 0.0;
    double rmse_b1 = 0.0;
};

MCResult run_ols_mc(const MCConfig& cfg);
void write_result_csv(const std::string& path, const MCResult& res);
