#include "mc.hpp"
#include <cmath>
#include <emscripten/emscripten.h>
#include <iomanip>
#include <sstream>
#include <string>

extern "C" {

static double finite_or_zero(double v) { return std::isfinite(v) ? v : 0.0; }

EMSCRIPTEN_KEEPALIVE
const char* run_simulation_json(
    int model_id, int n, int reps, int t_periods,
    double beta0, double beta1, double param1, double param2,
    double seed, int bootstrap_B, int err_dist
) {
    MCConfig cfg;
    cfg.model_id = model_id;
    cfg.n = n; cfg.reps = reps; cfg.t_periods = t_periods;
    cfg.beta0 = beta0; cfg.beta1 = beta1;
    cfg.param1 = param1; cfg.param2 = param2;
    cfg.bootstrap_B = bootstrap_B;
    cfg.err_dist = err_dist;
    cfg.seed = static_cast<uint64_t>(seed);

    MCResult res = run_simulation(cfg);
    auto f = finite_or_zero;

    static std::string json;
    std::ostringstream oss;
    oss << std::setprecision(10)
        << "{\"model_id\":" << res.model_id
        << ",\"n\":" << res.n
        << ",\"reps\":" << res.reps
        << ",\"t_periods\":" << res.t_periods
        << ",\"beta0_true\":" << f(res.beta0_true)
        << ",\"beta1_true\":" << f(res.beta1_true)
        << ",\"t_crit_used\":" << f(res.t_crit_used)
        << ",\"err_dist_used\":" << res.err_dist_used
        << ",\"mean_b1\":" << f(res.mean_b1)
        << ",\"bias_b1\":" << f(res.bias_b1)
        << ",\"sd_b1\":" << f(res.sd_b1)
        << ",\"rmse_b1\":" << f(res.rmse_b1)
        << ",\"coverage\":" << f(res.coverage)
        << ",\"rejection_rate\":" << f(res.rejection_rate)
        << ",\"mean_se_classic\":" << f(res.mean_se_classic)
        << ",\"coverage_classic\":" << f(res.coverage_classic)
        << ",\"rejection_classic\":" << f(res.rejection_classic)
        << ",\"mean_se_robust\":" << f(res.mean_se_robust)
        << ",\"coverage_robust\":" << f(res.coverage_robust)
        << ",\"rejection_robust\":" << f(res.rejection_robust)
        << ",\"mean_se_hc0\":" << f(res.mean_se_hc0)
        << ",\"coverage_hc0\":" << f(res.coverage_hc0)
        << ",\"rejection_hc0\":" << f(res.rejection_hc0)
        << ",\"mean_se_hc2\":" << f(res.mean_se_hc2)
        << ",\"coverage_hc2\":" << f(res.coverage_hc2)
        << ",\"rejection_hc2\":" << f(res.rejection_hc2)
        << ",\"mean_se_hc3\":" << f(res.mean_se_hc3)
        << ",\"coverage_hc3\":" << f(res.coverage_hc3)
        << ",\"rejection_hc3\":" << f(res.rejection_hc3)
        << ",\"mean_se_boot\":" << f(res.mean_se_boot)
        << ",\"coverage_boot\":" << f(res.coverage_boot)
        << ",\"rejection_boot\":" << f(res.rejection_boot)
        << ",\"bootstrap_B_used\":" << res.bootstrap_B_used
        << ",\"hac_lag_used\":" << res.hac_lag_used
        << ",\"ols_mean\":" << f(res.ols_mean)
        << ",\"ols_bias\":" << f(res.ols_bias)
        << ",\"ols_rmse\":" << f(res.ols_rmse)
        << ",\"iv_mean\":" << f(res.iv_mean)
        << ",\"iv_bias\":" << f(res.iv_bias)
        << ",\"iv_sd\":" << f(res.iv_sd)
        << ",\"iv_rmse\":" << f(res.iv_rmse)
        << ",\"iv_coverage\":" << f(res.iv_coverage)
        << ",\"mean_first_stage_F\":" << f(res.mean_first_stage_F)
        << ",\"pooled_mean\":" << f(res.pooled_mean)
        << ",\"pooled_bias\":" << f(res.pooled_bias)
        << ",\"pooled_rmse\":" << f(res.pooled_rmse)
        << ",\"fe_mean\":" << f(res.fe_mean)
        << ",\"fe_bias\":" << f(res.fe_bias)
        << ",\"fe_sd\":" << f(res.fe_sd)
        << ",\"fe_rmse\":" << f(res.fe_rmse)
        << ",\"fe_coverage\":" << f(res.fe_coverage)
        << ",\"re_mean\":" << f(res.re_mean)
        << ",\"re_bias\":" << f(res.re_bias)
        << ",\"re_sd\":" << f(res.re_sd)
        << ",\"re_rmse\":" << f(res.re_rmse)
        << ",\"re_coverage\":" << f(res.re_coverage)
        << ",\"short_mean\":" << f(res.short_mean)
        << ",\"short_bias\":" << f(res.short_bias)
        << ",\"short_sd\":" << f(res.short_sd)
        << ",\"short_rmse\":" << f(res.short_rmse)
        << ",\"long_mean\":" << f(res.long_mean)
        << ",\"long_bias\":" << f(res.long_bias)
        << ",\"long_sd\":" << f(res.long_sd)
        << ",\"long_rmse\":" << f(res.long_rmse)
        << ",\"theoretical_ovb\":" << f(res.theoretical_ovb)
        << ",\"naive_mean\":" << f(res.naive_mean)
        << ",\"naive_bias\":" << f(res.naive_bias)
        << ",\"naive_rmse\":" << f(res.naive_rmse)
        << ",\"did_mean\":" << f(res.did_mean)
        << ",\"did_bias\":" << f(res.did_bias)
        << ",\"did_sd\":" << f(res.did_sd)
        << ",\"did_rmse\":" << f(res.did_rmse)
        << ",\"did_coverage\":" << f(res.did_coverage)
        << ",\"trend_violation\":" << f(res.trend_violation)
        << ",\"mc_simple_sd\":" << f(res.mc_simple_sd)
        << ",\"mc_long_sd\":" << f(res.mc_long_sd)
        << ",\"mc_vif\":" << f(res.mc_vif)
        << ",\"convergence_rate\":" << f(res.convergence_rate)
        << ",\"true_default_rate\":" << f(res.true_default_rate)
        << ",\"est_default_rate\":" << f(res.est_default_rate)
        << ",\"ame_true\":" << f(res.ame_true)
        << ",\"ame_est\":" << f(res.ame_est)
        << ",\"ame_bias\":" << f(res.ame_bias)
        << ",\"mc_se_bias\":" << f(res.mc_se_bias)
        << ",\"hist_min\":" << f(res.hist_min)
        << ",\"hist_max\":" << f(res.hist_max)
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
    return run_simulation_json(0, n, reps, 1, beta0, beta1, 0.0, 0.0, seed, 0, 0);
}

}
