#include "mc.hpp"
#include <emscripten/emscripten.h>
#include <sstream>
#include <iomanip>
#include <string>

extern "C" {

EMSCRIPTEN_KEEPALIVE
const char* run_ols_mc_json(int n, int reps, double beta0, double beta1, double seed) {
    MCConfig cfg;
    cfg.n = n;
    cfg.reps = reps;
    cfg.beta0 = beta0;
    cfg.beta1 = beta1;
    cfg.seed = static_cast<unsigned long long>(seed);

    MCResult res = run_ols_mc(cfg);

    static std::string json;
    std::ostringstream oss;
    oss << std::setprecision(10)
        << "{\"n\":" << res.n
        << ",\"reps\":" << res.reps
        << ",\"beta0_true\":" << res.beta0_true
        << ",\"beta1_true\":" << res.beta1_true
        << ",\"mean_beta1\":" << res.mean_b1
        << ",\"bias_beta1\":" << res.bias_b1
        << ",\"sd_beta1\":" << res.sd_b1
        << ",\"rmse_beta1\":" << res.rmse_b1
        << "}";
    json = oss.str();
    return json.c_str();
}

}
