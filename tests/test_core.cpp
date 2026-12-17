#include "mc.hpp"
#include <cmath>
#include <iostream>

int main() {
    // 1. OLS determinism & unbiasedness
    MCConfig cfg;
    cfg.model_id = 0; cfg.n = 30; cfg.reps = 2000; cfg.seed = 12345;
    MCResult a = run_simulation(cfg);
    MCResult b = run_simulation(cfg);
    if (std::abs(a.mean_b1 - b.mean_b1) > 1e-12 || std::abs(a.bias_b1) > 0.03) {
        std::cerr << "FAIL: OLS test\n"; return 1;
    }

    // 2. Heteroskedasticity: HC1 robust SE > classic SE and better coverage
    cfg.model_id = 1; cfg.param1 = 4.0; cfg.reps = 2000;
    MCResult het = run_simulation(cfg);
    if (!(het.mean_se_robust > het.mean_se_classic) || !(het.coverage_robust > het.coverage_classic)) {
        std::cerr << "FAIL: HET test\n"; return 1;
    }

    // 3. IV: endogeneity biases OLS, strong IV fixes it
    cfg.model_id = 2; cfg.param1 = 0.8; cfg.param2 = 0.5; cfg.reps = 2000;
    MCResult iv = run_simulation(cfg);
    if (!(std::abs(iv.ols_bias) > 0.2) || !(std::abs(iv.iv_bias) < 0.08)) {
        std::cerr << "FAIL: IV test\n"; return 1;
    }

    // 4. Panel: correlated FE biases Pooled OLS, FE is unbiased
    cfg.model_id = 3; cfg.n = 30; cfg.t_periods = 5; cfg.param1 = 0.8; cfg.reps = 1000;
    MCResult pan = run_simulation(cfg);
    if (!(std::abs(pan.pooled_bias) > 0.2) || !(std::abs(pan.fe_bias) < 0.08)) {
        std::cerr << "FAIL: Panel test\n"; return 1;
    }

    // 5. Logit convergence
    cfg.model_id = 4; cfg.n = 100; cfg.beta0 = -1.0; cfg.beta1 = 1.0; cfg.reps = 500;
    MCResult logit = run_simulation(cfg);
    if (!(logit.convergence_rate > 0.85) || !(std::abs(logit.bias_b1) < 0.2)) {
        std::cerr << "FAIL: Logit test\n"; return 1;
    }

    std::cout << "All 5 econometric model tests passed.\n";
    return 0;
}
