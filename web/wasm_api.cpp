#include "mc.hpp"
#include <emscripten/emscripten.h>
#include <iomanip>
#include <sstream>
#include <string>

extern "C" {

EMSCRIPTEN_KEEPALIVE
const char* run_simulation_json(
    int model_id, int n, int reps, int t_periods,
    double beta0, double beta1, double param1, double param2, double seed
) {
    MCConfig cfg;
    cfg.model_id = model_id;
    cfg.n = n;
    cfg.reps = reps;
    cfg.t_periods = t_periods;
    cfg.beta0 = beta0;
    cfg.beta1 = beta1;
    cfg.param1 = param1;
    cfg.param2 = param2;
    cfg.seed = static_cast<uint64_t>(seed);

    MCResult res = run_simulation(cfg);

    static std::string json;
    std::ostringstream oss;
    oss << std::setprecision(10)
        << "{\"model_id\":" << res.model_id
        << ",\"n\":" << res.n
        << ",\"reps\":" << res.reps
        << ",\"t_periods\":" << res.t_periods
        << ",\"beta0_true\":" << res.beta0_true
        << ",\"beta1_true\":" << res.beta1_true
        << ",\"mean_b1\":" << res.mean_b1
        << ",\"bias_b1\":" << res.bias_b1
        << ",\"sd_b1\":" << res.sd_b1
        << ",\"rmse_b1\":" << res.rmse_b1
        << ",\"coverage\":" << res.coverage
        << ",\"mean_se_classic\":" << res.mean_se_classic
        << ",\"coverage_classic\":" << res.coverage_classic
        << ",\"mean_se_robust\":" << res.mean_se_robust
        << ",\"coverage_robust\":" << res.coverage_robust
        << ",\"ols_mean\":" << res.ols_mean
        << ",\"ols_bias\":" << res.ols_bias
        << ",\"ols_rmse\":" << res.ols_rmse
        << ",\"iv_mean\":" << res.iv_mean
        << ",\"iv_bias\":" << res.iv_bias
        << ",\"iv_sd\":" << res.iv_sd
        << ",\"iv_rmse\":" << res.iv_rmse
        << ",\"iv_coverage\":" << res.iv_coverage
        << ",\"mean_first_stage_F\":" << res.mean_first_stage_F
        << ",\"pooled_mean\":" << res.pooled_mean
        << ",\"pooled_bias\":" << res.pooled_bias
        << ",\"pooled_rmse\":" << res.pooled_rmse
        << ",\"fe_mean\":" << res.fe_mean
        << ",\"fe_bias\":" << res.fe_bias
        << ",\"fe_sd\":" << res.fe_sd
        << ",\"fe_rmse\":" << res.fe_rmse
        << ",\"fe_coverage\":" << res.fe_coverage
        << ",\"convergence_rate\":" << res.convergence_rate
        << ",\"true_default_rate\":" << res.true_default_rate
        << ",\"est_default_rate\":" << res.est_default_rate
        << ",\"hist_min\":" << res.hist_min
        << ",\"hist_max\":" << res.hist_max
        << ",\"hist_counts\":[";
    for (size_t i = 0; i < res.hist_counts.size(); ++i) {
        if (i) oss << ",";
        oss << res.hist_counts[i];
    }
    oss << "]}";
    json = oss.str();
    return json.c_str();
}

EMSCRIPTEN_KEEPALIVE
const char* run_ols_mc_json(int n, int reps, double beta0, double beta1, double seed) {
    return run_simulation_json(0, n, reps, 1, beta0, beta1, 0.0, 0.0, seed);
}

}
