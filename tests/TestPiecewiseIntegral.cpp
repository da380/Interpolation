#include <gtest/gtest.h>

#include <Interpolation/Interpolation.hpp>
#include <cmath>
#include <utility>
#include <vector>

namespace {

const std::vector<double> kRadius{0.0, 1.0, 2.0, 3.0, 3.0, 4.0, 5.0, 6.0};
const std::vector<double> kDensity{8.0, 8.2, 8.6, 9.0, 12.0, 12.4, 12.9, 13.5};

auto
LayeredModel() {
    return Interpolation::SplitAtRepeats(kRadius, kDensity, [](auto r, auto d) {
        return Interpolation::CubicSpline{std::move(r), std::move(d)};
    });
}

} // namespace

TEST(PiecewiseIntegral, IsContinuousAcrossAJumpAndZeroAtTheStart) {
    const auto model = LayeredModel();
    const auto mass = Interpolation::Primitive(LayeredModel());
    EXPECT_DOUBLE_EQ(mass(0.0), 0.0);
    const auto below = mass.EvaluateFrom<0>(3.0, Interpolation::Side::Left);
    const auto above = mass.EvaluateFrom<0>(3.0, Interpolation::Side::Right);
    EXPECT_NEAR(below, above, 1e-13);
    EXPECT_NEAR(mass(3.0 - 1e-9), mass(3.0 + 1e-9), 1e-7);
}

TEST(PiecewiseIntegral, AddsThePiecesOwnIntegrals) {
    const auto model = LayeredModel();
    const auto mass = Interpolation::Primitive(LayeredModel());
    const auto first =
        Interpolation::Primitive(model.Piece(0)).Integral(0.0, 3.0);
    const auto second =
        Interpolation::Primitive(model.Piece(1)).Integral(3.0, 6.0);
    EXPECT_NEAR(mass(3.0), first, 1e-13);
    EXPECT_NEAR(mass(6.0), first + second, 1e-13);
    EXPECT_NEAR(mass.Integral(2.0, 4.5),
                Interpolation::Primitive(model.Piece(0)).Integral(2.0, 3.0) +
                    Interpolation::Primitive(model.Piece(1)).Integral(3.0, 4.5),
                1e-13);
}

TEST(PiecewiseIntegral, DifferentiatesBackToTheIntegrandOnTheNamedSide) {
    const auto model = LayeredModel();
    const auto mass = Interpolation::Primitive(LayeredModel());
    for (const double r : {0.3, 1.7, 2.9, 3.4, 5.5}) {
        EXPECT_DOUBLE_EQ(mass.Evaluate<1>(r), model(r));
        EXPECT_DOUBLE_EQ(mass.Evaluate<2>(r), model.Evaluate<1>(r));
    }
    EXPECT_DOUBLE_EQ(mass.EvaluateFrom<1>(3.0, Interpolation::Side::Left), 9.0);
    EXPECT_DOUBLE_EQ(mass.EvaluateFrom<1>(3.0, Interpolation::Side::Right),
                     12.0);
    EXPECT_DOUBLE_EQ(mass.Evaluate<1>(3.0), 12.0);
}

TEST(PiecewiseIntegral, OfPolynomialPiecesIsExact) {
    // 1 + x on [0, 1], then x^2 on [1, 2]
    using Poly = Interpolation::Polynomial<double>;
    auto f = Interpolation::Piecewise<Poly>{
        {0.0, 1.0, 2.0}, {Poly{1.0, 1.0}, Poly{0.0, 0.0, 1.0}}};
    const auto primitive = Interpolation::Primitive(std::move(f));
    EXPECT_DOUBLE_EQ(primitive(0.0), 0.0);
    EXPECT_NEAR(primitive(0.5), 0.5 + 0.125, 1e-15);
    EXPECT_NEAR(primitive(1.0), 1.5, 1e-15);
    EXPECT_NEAR(primitive(2.0), 1.5 + 7.0 / 3.0, 1e-15);
    EXPECT_NEAR(primitive.Integral(0.5, 1.5),
                (1.5 - 0.625) + (3.375 - 1.0) / 3.0, 1e-15);
    EXPECT_EQ(primitive.Integrand().PieceCount(), 2u);
}
