#include "mc.hpp"
#include <cmath>
#include <iostream>

int main() {
    MCConfig cfg;
    cfg.n = 30;
    cfg.reps = 2000;
    cfg.seed = 12345;

    MCResult a = run_ols_mc(cfg);
    MCResult b = run_ols_mc(cfg);

    // 1. Determinism: same seed -> identical result
    if (std::abs(a.mean_b1 - b.mean_b1) > 1e-12) {
        std::cerr << "FAIL: same seed produced different results\n";
        return 1;
    }

    // 2. Unbiasedness sanity check: bias should be small
    if (std::abs(a.bias_b1) > 0.02) {
        std::cerr << "FAIL: bias unexpectedly large: " << a.bias_b1 << "\n";
        return 1;
    }

    // 3. Positive variability
    if (!(a.sd_b1 > 0.0) || !(a.rmse_b1 > 0.0)) {
        std::cerr << "FAIL: SD/RMSE not positive\n";
        return 1;
    }

    std::cout << "All core tests passed.\n";
    return 0;
}
