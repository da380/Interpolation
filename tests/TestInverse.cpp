#include <gtest/gtest.h>

#include <Interpolation/Function.hpp>
#include <Interpolation/Inverse.hpp>
#include <Interpolation/MonotoneCubic.hpp>
#include <Interpolation/Polynomial.hpp>
#include <cmath>
#include <stdexcept>
#include <vector>

TEST(Inverse, OfACubicHasItsDerivativesByTheChainRule) {
    // f = x + x^3, increasing everywhere.
    const Interpolation::Polynomial<double> f{0.0, 1.0, 0.0, 1.0};
    const auto g = Interpolation::Inverse(Interpolation::Ref(f), 0.0, 2.0);
    for (auto x = 0.0; x <= 2.0; x += 0.0625) {
        const auto y = x + x * x * x;
        const auto d1 = 1.0 + 3.0 * x * x, d2 = 6.0 * x, d3 = 6.0;
        EXPECT_NEAR(g(y), x, 1e-14);
        EXPECT_NEAR(g.Evaluate<1>(y), 1.0 / d1, 1e-14);
        EXPECT_NEAR(g.Evaluate<2>(y), -d2 / (d1 * d1 * d1), 1e-13);
        EXPECT_NEAR(g.Evaluate<3>(y),
                    (3.0 * d2 * d2 - d1 * d3) / std::pow(d1, 5), 1e-12);
    }
    EXPECT_DOUBLE_EQ(g.Lower(), 0.0);
    EXPECT_DOUBLE_EQ(g.Upper(), 10.0);
}

TEST(Inverse, OfAMonotoneTableReturnsEveryAbscissa) {
    std::vector<double> x(40), y(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        x[i] = 0.1 * static_cast<double>(i);
        y[i] = std::tanh(1.5 * (x[i] - 2.0)) + 0.05 * x[i];
    }
    const Interpolation::MonotoneCubic f{x, y};
    const auto g =
        Interpolation::Inverse(Interpolation::Ref(f), x.front(), x.back());
    for (auto t = x.front(); t <= x.back(); t += 0.0137) {
        EXPECT_NEAR(g(f(t)), t, 1e-12);
    }
    for (auto k = 0; k <= 200; ++k) {
        const auto v = y.front() + (y.back() - y.front()) * k / 200.0;
        EXPECT_NEAR(f(g(v)), v, 1e-14);
    }
}

TEST(Inverse, OfADecreasingFunction) {
    // f = 5 - 2 x - x^3 / 3 on [0, 3]
    const Interpolation::Polynomial<double> f{5.0, -2.0, 0.0, -1.0 / 3.0};
    const auto g = Interpolation::Inverse(Interpolation::Ref(f), 0.0, 3.0);
    for (auto x = 0.0; x <= 3.0; x += 0.05) {
        EXPECT_NEAR(g(f(x)), x, 1e-14);
    }
    EXPECT_DOUBLE_EQ(g(5.0), 0.0);
    EXPECT_DOUBLE_EQ(g(-10.0), 3.0);
    EXPECT_LT(g.Evaluate<1>(1.0), 0.0);
}

TEST(Inverse, RefusesAValueTheFunctionDoesNotTake) {
    const Interpolation::Polynomial<double> f{0.0, 1.0};
    const auto g = Interpolation::Inverse(Interpolation::Ref(f), 1.0, 2.0);
    EXPECT_THROW((void) g(0.5), std::domain_error);
    EXPECT_THROW((void) g(2.5), std::domain_error);
    EXPECT_THROW((void) Interpolation::Inverse(Interpolation::Ref(f), 2.0, 1.0),
                 std::invalid_argument);
    const Interpolation::Polynomial<double> flat{3.0};
    EXPECT_THROW(
        (void) Interpolation::Inverse(Interpolation::Ref(flat), 0.0, 1.0),
        std::invalid_argument);
}

TEST(Inverse, ComposesWithItsFunctionToTheIdentity) {
    const Interpolation::Polynomial<double> f{1.0, 2.0, 0.0, 0.5};
    const auto g = Interpolation::Inverse(f, -1.0, 2.0);
    const auto identity = Interpolation::Compose(f, g);
    for (auto y = f(-1.0); y <= f(2.0); y += 0.1) {
        EXPECT_NEAR(identity(y), y, 1e-13);
        EXPECT_NEAR(identity.Evaluate<1>(y), 1.0, 1e-12);
    }
}
