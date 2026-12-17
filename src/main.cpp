#include <iostream>
#include <random>

int main() {
    const int N = 30;
    const int R = 10000;
    const double beta0_true = 1.0;
    const double beta1_true = 0.5;

    std::mt19937 rng(42);
    std::normal_distribution<double> norm(0.0, 1.0);

    double sum_b1 = 0.0;

    for (int r = 0; r < R; ++r) {
        double sum_x = 0, sum_y = 0, sum_xx = 0, sum_xy = 0;

        for (int i = 0; i < N; ++i) {
            double x = norm(rng);
            double eps = norm(rng);
            double y = beta0_true + beta1_true * x + eps;

            sum_x += x;
            sum_y += y;
            sum_xx += x * x;
            sum_xy += x * y;
        }

        double mean_x = sum_x / N;
        double mean_y = sum_y / N;
        double cov_xy = (sum_xy / N) - mean_x * mean_y;
        double var_x = (sum_xx / N) - mean_x * mean_x;

        double beta1_hat = cov_xy / var_x;
        sum_b1 += beta1_hat;
    }

    double mean_b1 = sum_b1 / R;
    std::cout << "Replications: " << R << "\n";
    std::cout << "True beta1  : " << beta1_true << "\n";
    std::cout << "Mean beta1^ : " << mean_b1 << "\n";
    std::cout << "Bias        : " << (mean_b1 - beta1_true) << "\n";

    return 0;
}
