#include <gtest/gtest.h>

#include <Interpolation/Function.hpp>
#include <Interpolation/MonotoneCubic.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

namespace {

// Uneven nodes on [0, 1]: finer towards the middle, where the test data are
// steep.
std::vector<double>
UnevenNodes(std::size_t n) {
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto t = static_cast<double>(i) / static_cast<double>(n - 1);
        x[i] = t + 0.08 * std::sin(2.0 * 3.14159265358979323846 * t);
    }
    return x;
}

} // namespace

TEST(MonotoneCubic, InterpolatesItsNodesAndReproducesAStraightLine) {
    const auto x = UnevenNodes(9);
    std::vector<double> y(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        y[i] = 3.0 - 2.0 * x[i];
    }
    const Interpolation::MonotoneCubic f{x, y};
    for (std::size_t i = 0; i < x.size(); ++i) {
        EXPECT_DOUBLE_EQ(f(x[i]), y[i]);
    }
    for (auto t = 0.0; t <= 1.0; t += 0.01) {
        EXPECT_NEAR(f(t), 3.0 - 2.0 * t, 1e-14);
        EXPECT_NEAR(f.Evaluate<1>(t), -2.0, 1e-13);
        EXPECT_NEAR(f.Evaluate<2>(t), 0.0, 1e-11);
    }
}

TEST(MonotoneCubic, RisesWhereverSteepDataRise) {
    // A front: a cubic spline through such data overshoots either side of it.
    const auto x = UnevenNodes(14);
    std::vector<double> y(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        y[i] = std::tanh(25.0 * (x[i] - 0.5));
    }
    const Interpolation::MonotoneCubic f{x, y};
    auto least = 1.0;
    for (auto k = 0; k <= 4000; ++k) {
        const auto t = k / 4000.0;
        least = std::min(least, f.Evaluate<1>(t));
        const auto i = f.Segment(t);
        EXPECT_GE(f(t), std::min(y[i], y[i + 1]) - 1e-15);
        EXPECT_LE(f(t), std::max(y[i], y[i + 1]) + 1e-15);
    }
    EXPECT_GE(least, 0.0);
    std::printf("the least slope of the interpolant of a rising front: %.3e\n",
                least);
}

TEST(MonotoneCubic, FallsWhereDataFallAndIsFlatWhereTheyAreFlat) {
    const std::vector<double> x{0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    const std::vector<double> y{5.0, 4.0, 4.0, 4.0, 1.0, 0.5, 0.4};
    const Interpolation::MonotoneCubic f{x, y};
    for (auto k = 0; k <= 600; ++k) {
        const auto t = k / 100.0;
        EXPECT_LE(f.Evaluate<1>(t), 1e-15) << "at " << t;
    }
    for (auto t = 1.0; t <= 3.0; t += 0.1) {
        EXPECT_DOUBLE_EQ(f(t), 4.0);
    }
}

TEST(MonotoneCubic, AnExtremumOfTheDataIsOneOfTheInterpolant) {
    const std::vector<double> x{0.0, 1.0, 2.0, 3.0, 4.0};
    const std::vector<double> y{0.0, 2.0, 3.0, 1.0, 0.0};
    const Interpolation::MonotoneCubic f{x, y};
    EXPECT_DOUBLE_EQ(f.Slope(2), 0.0);
    for (auto k = 0; k <= 400; ++k) {
        EXPECT_LE(f(k / 100.0), 3.0);
        EXPECT_GE(f(k / 100.0), 0.0);
    }
}

TEST(MonotoneCubic, FirstDerivativeIsContinuousAtTheNodes) {
    const auto x = UnevenNodes(11);
    std::vector<double> y(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        y[i] = std::exp(2.0 * x[i]);
    }
    const Interpolation::MonotoneCubic f{x, y};
    const auto left = f.NodeValues<1>(Interpolation::Side::Left);
    const auto right = f.NodeValues<1>(Interpolation::Side::Right);
    for (std::size_t i = 0; i < x.size(); ++i) {
        EXPECT_NEAR(left[i], right[i], 1e-12 * std::abs(right[i]));
        EXPECT_NEAR(right[i], f.Slope(i), 1e-12 * std::abs(right[i]));
    }
}

TEST(MonotoneCubic, ConvergesOnASmoothMonotoneFunction) {
    auto previous = 0.0;
    for (const auto n : {11, 21, 41, 81}) {
        std::vector<double> x(static_cast<std::size_t>(n)), y(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            x[i] = static_cast<double>(i) / (n - 1);
            y[i] = std::exp(x[i]);
        }
        const Interpolation::MonotoneCubic f{x, y};
        auto worst = 0.0;
        for (auto k = 0; k <= 2000; ++k) {
            const auto t = k / 2000.0;
            worst = std::max(worst, std::abs(f(t) - std::exp(t)));
        }
        if (previous > 0.0) {
            std::printf("%d nodes: error %.3e, %.2f times less than with half "
                        "as many intervals\n",
                        n, worst, previous / worst);
            // at least second order
            EXPECT_GT(previous / worst, 3.5);
        }
        previous = worst;
    }
    EXPECT_LT(previous, 1e-5);
}

TEST(MonotoneCubic, IntegratesThroughThePrimitive) {
    const auto x = UnevenNodes(9);
    std::vector<double> y(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        y[i] = 1.0 + 4.0 * x[i];
    }
    const Interpolation::MonotoneCubic f{x, y};
    const auto primitive = Interpolation::Primitive(Interpolation::Ref(f));
    EXPECT_NEAR(primitive.Integral(0.0, 1.0), 3.0, 1e-14);
    EXPECT_NEAR(primitive.Integral(0.25, 0.75), 0.5 + 2.0 * (0.5625 - 0.0625),
                1e-14);
    EXPECT_NEAR(primitive.Evaluate<1>(0.3), f(0.3), 1e-15);
}

TEST(MonotoneCubic, TwoNodesGiveTheLineThroughThem) {
    const std::vector<float> x{1.0f, 3.0f};
    const std::vector<float> y{2.0f, -4.0f};
    const Interpolation::MonotoneCubic f{x, y};
    EXPECT_FLOAT_EQ(f(2.0f), -1.0f);
    EXPECT_FLOAT_EQ(f.Evaluate<1>(2.5f), -3.0f);
}

TEST(MonotoneCubic, RefusesTooFewOrUnorderedNodes) {
    EXPECT_THROW((Interpolation::MonotoneCubic{std::vector<double>{0.0},
                                               std::vector<double>{1.0}}),
                 std::invalid_argument);
    EXPECT_THROW(
        (Interpolation::MonotoneCubic{std::vector<double>{0.0, 0.0, 1.0},
                                      std::vector<double>{1.0, 2.0, 3.0}}),
        std::invalid_argument);
}
