#include "mc.hpp"
#include <cstdlib>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    MCConfig cfg;
    std::string out_path;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--n" && i + 1 < argc) cfg.n = std::stoi(argv[++i]);
        else if (arg == "--reps" && i + 1 < argc) cfg.reps = std::stoi(argv[++i]);
        else if (arg == "--beta" && i + 1 < argc) cfg.beta1 = std::stod(argv[++i]);
        else if (arg == "--seed" && i + 1 < argc) cfg.seed = std::stoull(argv[++i]);
        else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    MCResult res = run_ols_mc(cfg);

    std::cout << "N           : " << res.n << "\n";
    std::cout << "Replications: " << res.reps << "\n";
    std::cout << "True beta1  : " << res.beta1_true << "\n";
    std::cout << "Mean beta1^ : " << res.mean_b1 << "\n";
    std::cout << "Bias        : " << res.bias_b1 << "\n";
    std::cout << "SD          : " << res.sd_b1 << "\n";
    std::cout << "RMSE        : " << res.rmse_b1 << "\n";

    if (!out_path.empty()) {
        write_result_csv(out_path, res);
        std::cout << "CSV written : " << out_path << "\n";
    }
    return 0;
}
