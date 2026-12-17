#include "mc.hpp"
#include <cmath>
#include <iostream>

static bool check(bool cond, const char* name, double val = 0.0) {
    if (!cond) { std::cerr << "FAIL: " << name << " (val=" << val << ")\n"; return false; }
    return true;
}

int main() {
    bool ok = true;
    MCConfig cfg;

    cfg = MCConfig{};
    cfg.model_id = 0; cfg.n = 50; cfg.reps = 4000; cfg.seed = 12345;
    MCResult a = run_simulation(cfg);
    MCResult b = run_simulation(cfg);
    ok &= check(std::abs(a.mean_b1 - b.mean_b1) < 1e-12, "OLS determinism", a.mean_b1 - b.mean_b1);
    ok &= check(std::abs(a.bias_b1) < 0.02, "OLS unbiasedness", a.bias_b1);
    ok &= check(a.coverage_classic > 0.92 && a.coverage_classic < 0.97, "OLS CI coverage", a.coverage_classic);

    // Bootstrap test
    cfg = MCConfig{};
    cfg.model_id = 0; cfg.n = 50; cfg.reps = 400; cfg.bootstrap_B = 100; cfg.seed = 12345;
    MCResult boot = run_simulation(cfg);
    ok &= check(boot.bootstrap_B_used == 100, "Bootstrap B used", boot.bootstrap_B_used);
    ok &= check(boot.mean_se_boot > 0.08 && boot.mean_se_boot < 0.20, "Bootstrap SE sane", boot.mean_se_boot);

    cfg = MCConfig{};
    cfg.model_id = 0; cfg.n = 100; cfg.reps = 4000; cfg.beta1 = 0.0; cfg.seed = 12345;
    MCResult size = run_simulation(cfg);
    ok &= check(size.rejection_rate > 0.035 && size.rejection_rate < 0.065, "OLS test size", size.rejection_rate);

    cfg = MCConfig{};
    cfg.model_id = 1; cfg.n = 100; cfg.reps = 2000; cfg.param1 = 4.0; cfg.seed = 12345;
    MCResult het = run_simulation(cfg);
    ok &= check(het.mean_se_robust > het.mean_se_classic, "HET robust SE > classic", het.mean_se_robust - het.mean_se_classic);
    ok &= check(het.coverage_robust > het.coverage_classic + 0.05, "HET robust coverage > classic", het.coverage_robust - het.coverage_classic);
    ok &= check(het.coverage_robust > 0.90, "HET robust coverage > 90%", het.coverage_robust);

    cfg = MCConfig{};
    cfg.model_id = 2; cfg.n = 200; cfg.reps = 1000; cfg.param1 = 0.8; cfg.param2 = 0.8; cfg.seed = 12345;
    MCResult iv = run_simulation(cfg);
    ok &= check(std::abs(iv.ols_bias) > 0.2, "IV OLS bias large", iv.ols_bias);
    ok &= check(std::abs(iv.iv_bias) < 0.08, "IV bias small", iv.iv_bias);
    ok &= check(iv.iv_coverage > 0.88, "IV coverage", iv.iv_coverage);

    cfg = MCConfig{};
    cfg.model_id = 3; cfg.n = 30; cfg.t_periods = 5; cfg.param1 = 0.8; cfg.reps = 1000; cfg.seed = 12345;
    MCResult pan = run_simulation(cfg);
    ok &= check(std::abs(pan.pooled_bias) > 0.2, "Panel pooled bias large", pan.pooled_bias);
    ok &= check(std::abs(pan.fe_bias) < 0.08, "Panel FE bias small", pan.fe_bias);
    ok &= check(std::abs(pan.re_bias) < std::abs(pan.pooled_bias) + 0.15, "Panel RE computed", pan.re_bias);

    cfg = MCConfig{};
    cfg.model_id = 4; cfg.n = 100; cfg.beta0 = -1.0; cfg.beta1 = 1.0; cfg.reps = 500; cfg.seed = 12345;
    MCResult logit = run_simulation(cfg);
    ok &= check(logit.convergence_rate > 0.85, "Logit convergence", logit.convergence_rate);
    ok &= check(std::abs(logit.bias_b1) < 0.25, "Logit beta1 bias", logit.bias_b1);
    ok &= check(std::abs(logit.ame_bias) < 0.15, "Logit AME bias", logit.ame_bias);

    cfg = MCConfig{};
    cfg.model_id = 5; cfg.n = 200; cfg.beta0 = -0.5; cfg.beta1 = 1.0; cfg.reps = 400; cfg.seed = 12345;
    MCResult probit = run_simulation(cfg);
    ok &= check(probit.convergence_rate > 0.85, "Probit convergence", probit.convergence_rate);
    ok &= check(std::abs(probit.bias_b1) < 0.20, "Probit beta1 bias", probit.bias_b1);
    ok &= check(std::abs(probit.ame_bias) < 0.15, "Probit AME bias", probit.ame_bias);

    cfg = MCConfig{};
    cfg.model_id = 6; cfg.n = 100; cfg.reps = 2000;
    cfg.beta1 = 0.5; cfg.param1 = 0.6; cfg.param2 = 0.8; cfg.seed = 12345;
    MCResult ovb = run_simulation(cfg);
    ok &= check(std::abs(ovb.short_bias - 0.48) < 0.05, "OVB short bias ~ beta2*rho", ovb.short_bias);
    ok &= check(std::abs(ovb.long_bias) < 0.05, "OVB long bias ~ 0", ovb.long_bias);

    cfg = MCConfig{};
    cfg.model_id = 7; cfg.n = 200; cfg.reps = 1500; cfg.param1 = 0.7; cfg.param2 = 0.0; cfg.seed = 12345;
    MCResult ar1 = run_simulation(cfg);
    ok &= check(ar1.coverage_classic < 0.90, "AR1 classical coverage low", ar1.coverage_classic);
    ok &= check(ar1.coverage_robust > ar1.coverage_classic + 0.04, "AR1 HAC coverage > classical", ar1.coverage_robust - ar1.coverage_classic);
    ok &= check(std::abs(ar1.bias_b1) < 0.05, "AR1 unbiased", ar1.bias_b1);

    cfg = MCConfig{};
    cfg.model_id = 8; cfg.n = 100; cfg.reps = 1500;
    cfg.beta1 = 0.5; cfg.param1 = 0.4; cfg.param2 = 1.0; cfg.seed = 12345;
    MCResult did = run_simulation(cfg);
    ok &= check(std::abs(did.did_bias - 0.4) < 0.08, "DiD bias ~ delta", did.did_bias);
    ok &= check(std::abs(did.naive_bias - 1.4) < 0.12, "Naive post bias ~ gamma+delta", did.naive_bias);

    if (!ok) return 1;
    std::cout << "All econometric model tests passed.\n";
    return 0;
}
