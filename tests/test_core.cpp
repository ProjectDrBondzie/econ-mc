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

    // OLS baseline with t_{df} critical values and HC0-HC3
    cfg = MCConfig{};
    cfg.model_id = 0; cfg.n = 50; cfg.reps = 4000; cfg.seed = 12345;
    MCResult a = run_simulation(cfg);
    MCResult b = run_simulation(cfg);
    ok &= check(std::abs(a.mean_b1 - b.mean_b1) < 1e-12, "OLS determinism", a.mean_b1 - b.mean_b1);
    ok &= check(std::abs(a.bias_b1) < 0.02, "OLS unbiasedness", a.bias_b1);
    ok &= check(a.coverage_classic > 0.935 && a.coverage_classic < 0.965, "OLS CI coverage with t_df", a.coverage_classic);
    ok &= check(a.t_crit_used > 1.99 && a.t_crit_used < 2.03, "t_crit for df=48", a.t_crit_used);
    ok &= check(a.coverage_hc3 > 0.93 && a.coverage_hc3 < 0.97, "HC3 coverage OLS", a.coverage_hc3);

    // Bootstrap
    cfg = MCConfig{};
    cfg.model_id = 0; cfg.n = 50; cfg.reps = 400; cfg.bootstrap_B = 100; cfg.seed = 12345;
    MCResult boot = run_simulation(cfg);
    ok &= check(boot.bootstrap_B_used == 100, "Bootstrap B used", boot.bootstrap_B_used);
    ok &= check(boot.mean_se_boot > 0.08 && boot.mean_se_boot < 0.20, "Bootstrap SE sane", boot.mean_se_boot);

    // Non-normal error distribution: uniform OLS still unbiased
    cfg = MCConfig{};
    cfg.model_id = 0; cfg.n = 100; cfg.reps = 2000; cfg.err_dist = 1; cfg.seed = 12345;
    MCResult uni = run_simulation(cfg);
    ok &= check(std::abs(uni.bias_b1) < 0.03, "Uniform errors unbiased", uni.bias_b1);

    // Test size under H0 beta1=0 with tcrit
    cfg = MCConfig{};
    cfg.model_id = 0; cfg.n = 100; cfg.reps = 4000; cfg.beta1 = 0.0; cfg.seed = 12345;
    MCResult size = run_simulation(cfg);
    ok &= check(size.rejection_rate > 0.035 && size.rejection_rate < 0.065, "OLS test size", size.rejection_rate);

    // HET: classical coverage drops, HC3 restores
    cfg = MCConfig{};
    cfg.model_id = 1; cfg.n = 100; cfg.reps = 2000; cfg.param1 = 4.0; cfg.seed = 12345;
    MCResult het = run_simulation(cfg);
    ok &= check(het.mean_se_robust > het.mean_se_classic, "HET robust SE > classic", het.mean_se_robust - het.mean_se_classic);
    ok &= check(het.coverage_robust > het.coverage_classic + 0.05, "HET robust coverage > classic", het.coverage_robust - het.coverage_classic);
    ok &= check(het.coverage_hc3 > 0.90, "HET HC3 coverage > 90%", het.coverage_hc3);

    // IV
    cfg = MCConfig{};
    cfg.model_id = 2; cfg.n = 200; cfg.reps = 1000; cfg.param1 = 0.8; cfg.param2 = 0.8; cfg.seed = 12345;
    MCResult iv = run_simulation(cfg);
    ok &= check(std::abs(iv.ols_bias) > 0.2, "IV OLS bias large", iv.ols_bias);
    ok &= check(std::abs(iv.iv_bias) < 0.08, "IV bias small", iv.iv_bias);
    ok &= check(iv.iv_coverage > 0.88, "IV coverage", iv.iv_coverage);

    // Panel
    cfg = MCConfig{};
    cfg.model_id = 3; cfg.n = 30; cfg.t_periods = 5; cfg.param1 = 0.8; cfg.reps = 1000; cfg.seed = 12345;
    MCResult pan = run_simulation(cfg);
    ok &= check(std::abs(pan.pooled_bias) > 0.2, "Panel pooled bias large", pan.pooled_bias);
    ok &= check(std::abs(pan.fe_bias) < 0.08, "Panel FE bias small", pan.fe_bias);

    // Logit
    cfg = MCConfig{};
    cfg.model_id = 4; cfg.n = 100; cfg.beta0 = -1.0; cfg.beta1 = 1.0; cfg.reps = 500; cfg.seed = 12345;
    MCResult logit = run_simulation(cfg);
    ok &= check(logit.convergence_rate > 0.85, "Logit convergence", logit.convergence_rate);
    ok &= check(std::abs(logit.bias_b1) < 0.25, "Logit beta1 bias", logit.bias_b1);

    // Probit
    cfg = MCConfig{};
    cfg.model_id = 5; cfg.n = 200; cfg.beta0 = -0.5; cfg.beta1 = 1.0; cfg.reps = 400; cfg.seed = 12345;
    MCResult probit = run_simulation(cfg);
    ok &= check(probit.convergence_rate > 0.85, "Probit convergence", probit.convergence_rate);

    // OVB
    cfg = MCConfig{};
    cfg.model_id = 6; cfg.n = 100; cfg.reps = 2000;
    cfg.beta1 = 0.5; cfg.param1 = 0.6; cfg.param2 = 0.8; cfg.seed = 12345;
    MCResult ovb = run_simulation(cfg);
    ok &= check(std::abs(ovb.short_bias - 0.48) < 0.05, "OVB short bias ~ beta2*rho", ovb.short_bias);
    ok &= check(std::abs(ovb.long_bias) < 0.05, "OVB long bias ~ 0", ovb.long_bias);

    // AR1 HAC
    cfg = MCConfig{};
    cfg.model_id = 7; cfg.n = 200; cfg.reps = 1500; cfg.param1 = 0.7; cfg.param2 = 0.0; cfg.seed = 12345;
    MCResult ar1 = run_simulation(cfg);
    ok &= check(ar1.coverage_classic < 0.90, "AR1 classical coverage low", ar1.coverage_classic);
    ok &= check(ar1.coverage_robust > ar1.coverage_classic + 0.04, "AR1 HAC coverage > classical", ar1.coverage_robust - ar1.coverage_classic);

    // DiD
    cfg = MCConfig{};
    cfg.model_id = 8; cfg.n = 100; cfg.reps = 1500;
    cfg.beta1 = 0.5; cfg.param1 = 0.4; cfg.param2 = 1.0; cfg.seed = 12345;
    MCResult did = run_simulation(cfg);
    ok &= check(std::abs(did.did_bias - 0.4) < 0.08, "DiD bias ~ delta", did.did_bias);
    ok &= check(std::abs(did.naive_bias - 1.4) < 0.12, "Naive post bias ~ gamma+delta", did.naive_bias);

    // Multicollinearity VIF
    cfg = MCConfig{};
    cfg.model_id = 9; cfg.n = 100; cfg.reps = 1500;
    cfg.beta1 = 0.5; cfg.param1 = 0.8; cfg.seed = 12345;
    MCResult mc = run_simulation(cfg);
    ok &= check(std::abs(mc.long_bias) < 0.05, "Multicollinearity unbiased", mc.long_bias);
    ok &= check(mc.mc_long_sd > mc.mc_simple_sd * 2.0, "VIF inflates SD", mc.mc_long_sd / mc.mc_simple_sd);
    ok &= check(std::abs(mc.mc_vif - 2.777) < 0.05, "VIF = 1/(1-rho^2)", mc.mc_vif);

    // Bootstrap RNG independence: B=0 vs B=200 must give identical main estimates
    cfg = MCConfig{};
    cfg.model_id = 0; cfg.n = 50; cfg.reps = 500; cfg.bootstrap_B = 0; cfg.seed = 42;
    MCResult ib0 = run_simulation(cfg);
    cfg.bootstrap_B = 200;
    MCResult ib200 = run_simulation(cfg);
    ok &= check(std::abs(ib0.mean_b1 - ib200.mean_b1) < 1e-12, "Bootstrap RNG independence", ib0.mean_b1 - ib200.mean_b1);
    if (!ok) return 1;
    std::cout << "All econometric model tests passed.\n";
    return 0;
}

