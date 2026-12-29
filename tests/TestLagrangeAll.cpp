#include <gtest/gtest.h>

#include <Interpolation/Lagrange.hpp>
#include <cmath>
#include <span>
#include <stdexcept>
#include <vector>

namespace {

// Chebyshev-Lobatto nodes on [-1, 1], increasing.
std::vector<double>
Nodes(std::size_t n) {
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) {
        x[i] = -std::cos(3.14159265358979323846 * static_cast<double>(i) /
                         static_cast<double>(n - 1));
    }
    return x;
}

} // namespace

TEST(LagrangeBasisAll, AgreesWithTheBasisFunctionsOneAtATime) {
    const auto x = Nodes(9);
    const Interpolation::LagrangeBasis basis{x};
    std::vector<double> value(9), first(9);
    for (auto k = 0; k <= 400; ++k) {
        const auto t = -1.0 + 2.0 * (k + 0.37) / 401.0;
        basis.EvaluateAll(t, value, first);
        for (std::size_t i = 0; i < 9; ++i) {
            EXPECT_NEAR(value[i], basis.Evaluate<0>(i, t), 2e-14);
            EXPECT_NEAR(first[i], basis.Evaluate<1>(i, t), 2e-12);
        }
    }
}

TEST(LagrangeBasisAll, IsExactOnTheNodes) {
    const auto x = Nodes(9);
    const Interpolation::LagrangeBasis basis{x};
    std::vector<double> value(9), first(9), second(9);
    for (std::size_t j = 0; j < 9; ++j) {
        basis.EvaluateAll(x[j], value, first, second);
        for (std::size_t i = 0; i < 9; ++i) {
            EXPECT_DOUBLE_EQ(value[i], i == j ? 1.0 : 0.0);
            EXPECT_NEAR(first[i], basis.Evaluate<1>(i, x[j]), 1e-12);
        }
    }
}

TEST(LagrangeBasisAll, DifferentiatesAPolynomialTwice) {
    const auto x = Nodes(9);
    const Interpolation::LagrangeBasis basis{x};
    std::vector<double> value(9), first(9), second(9);
    const auto p = [](double t) {
        return 1.0 - 2.0 * t + 0.5 * std::pow(t, 5) - std::pow(t, 8);
    };
    const auto dp = [](double t) {
        return -2.0 + 2.5 * std::pow(t, 4) - 8.0 * std::pow(t, 7);
    };
    const auto ddp = [](double t) {
        return 10.0 * std::pow(t, 3) - 56.0 * std::pow(t, 6);
    };
    auto worst = 0.0;
    for (const double t :
         {-1.0, -0.83, -0.2, 0.0, 1e-9, 0.4, x[5], x[5] + 1e-12, 0.97, 1.0}) {
        basis.EvaluateAll(t, value, first, second);
        auto v = 0.0, d = 0.0, dd = 0.0, one = 0.0, zero1 = 0.0, zero2 = 0.0;
        for (std::size_t i = 0; i < 9; ++i) {
            v += value[i] * p(x[i]);
            d += first[i] * p(x[i]);
            dd += second[i] * p(x[i]);
            one += value[i];
            zero1 += first[i];
            zero2 += second[i];
        }
        EXPECT_NEAR(v, p(t), 1e-14);
        EXPECT_NEAR(d, dp(t), 2e-13);
        EXPECT_NEAR(dd, ddp(t), 2e-11);
        EXPECT_NEAR(one, 1.0, 1e-14);
        EXPECT_NEAR(zero1, 0.0, 1e-12);
        EXPECT_NEAR(zero2, 0.0, 1e-10);
        worst = std::max(worst, std::abs(dd - ddp(t)));
    }
    std::printf("second derivative of a polynomial of degree 8 through 9 "
                "nodes: off by %.1e at most\n",
                worst);
}

TEST(LagrangeBasisAll, SkipsAnEmptyOutputAndRefusesAWrongLength) {
    const auto x = Nodes(5);
    const Interpolation::LagrangeBasis basis{x};
    std::vector<double> value(5), second(5), wrong(4);
    basis.EvaluateAll(0.3, value, {}, second);
    EXPECT_NEAR(value[2], basis.Evaluate<0>(2, 0.3), 1e-15);
    EXPECT_THROW(basis.EvaluateAll(0.3, wrong, {}), std::invalid_argument);
}
