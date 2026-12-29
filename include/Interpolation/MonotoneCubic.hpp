#ifndef INTERPOLATION_MONOTONE_CUBIC_HPP
#define INTERPOLATION_MONOTONE_CUBIC_HPP

#include <cmath>
#include <cstddef>
#include <ranges>
#include <span>
#include <utility>
#include <vector>

#include <Interpolation/Concepts.hpp>
#include <Interpolation/Samples.hpp>
#include <Interpolation/Side.hpp>

namespace Interpolation {

/**
 * @brief Piecewise-cubic interpolation that keeps the data's monotonicity.
 *
 * A cubic Hermite interpolant whose nodal slopes are chosen so that it
 * rises wherever the data rise and falls wherever they fall, with no
 * overshoot between nodes (Fritsch and Carlson's condition, with Fritsch and
 * Butland's weighted harmonic mean of the neighbouring secants). Where the
 * secants either side of a node differ in sign the slope there is zero, so a
 * local extremum of the data is one of the interpolant. The interpolant has
 * a continuous first derivative; its second derivative jumps at the nodes.
 *
 * The ordinates are real: monotonicity has no meaning for complex data.
 * Construction takes ranges, borrowing lvalues and owning rvalues. Queries
 * outside the sample interval continue the first or final cubic piece.
 *
 * @tparam XView View over real abscissae.
 * @tparam YView View over real ordinates.
 */
template <typename XView, typename YView>
    requires InterpolationRanges<XView, YView> && std::ranges::view<XView> &&
             std::ranges::view<YView> &&
             ::Interpolation::Real<std::ranges::range_value_t<YView>>
class MonotoneCubic {
  public:
    /** @brief Abscissa precision. */
    using Real = std::ranges::range_value_t<XView>;
    /** @brief Ordinate type, real. */
    using Scalar = std::ranges::range_value_t<YView>;

    /**
     * @brief Construct from abscissa and ordinate ranges.
     * @param x Strictly increasing abscissae, at least two.
     * @param y Ordinates, the same length as `x`.
     * @throws std::invalid_argument if the ranges differ in length, are too
     *         short, or the abscissae are not strictly increasing.
     */
    MonotoneCubic(XView x, YView y) : _x{std::move(x)}, _y{std::move(y)} {
        Detail::ValidateSamples(_x, _y, 2, "MonotoneCubic");
        ComputeSlopes();
    }

    /** @brief Number of interpolation nodes. */
    std::size_t Size() const {
        return static_cast<std::size_t>(std::ranges::size(_x));
    }

    /**
     * @brief Evaluate the interpolant or its `N`th derivative.
     *
     * The pieces are cubic, so derivatives of order four and above are
     * identically zero. The second and third jump at the nodes, where the
     * piece to the right answers.
     *
     * @tparam N Derivative order; `0` is the value itself.
     * @param x Query abscissa.
     */
    template <std::size_t N = 0> Scalar Evaluate(Real x) const {
        if constexpr (N > 3) {
            return Scalar{};
        } else {
            const auto i = Detail::LocateSegment(_x, x);
            return Piece<N>(i, x - _x[i]);
        }
    }

    /** @brief Evaluate the interpolant; the same as `Evaluate<0>`. */
    Scalar operator()(Real x) const { return Evaluate<0>(x); }

    /**
     * @brief Evaluate the interpolant, or its `N`th derivative, at every node.
     *
     * Writes one value per node into `out`, in node order, without a segment
     * search. The second and third derivatives jump across an interior
     * node; `side` chooses which limit is reported, and defaults to the
     * right-hand one, so that `EvaluateAtNodes<N>(out)` agrees with
     * `Evaluate<N>(Node(k))` for every `k`.
     *
     * @tparam N Derivative order; `0` is the value itself.
     * @param out Output, one per node. Overwritten.
     * @param side Which adjoining segment to answer from at a node.
     * @throws std::invalid_argument if `out` has the wrong length.
     */
    template <std::size_t N = 0>
    void EvaluateAtNodes(std::span<Scalar> out, Side side = Side::Right) const {
        const auto n = Size();
        Detail::ValidateNodeOutput(out.size(), n, "MonotoneCubic");
        for (std::size_t k = 0; k < n; ++k) {
            if constexpr (N > 3) {
                out[k] = Scalar{};
            } else {
                const auto i = Detail::NodeSegment(n, k, side);
                out[k] = Piece<N>(i, _x[k] - _x[i]);
            }
        }
    }

    /**
     * @brief The nodal values or `N`th derivatives, in a fresh vector.
     *
     * The convenient form of EvaluateAtNodes. It allocates, so a caller
     * sweeping many lines should keep one buffer and call EvaluateAtNodes.
     */
    template <std::size_t N = 0>
    std::vector<Scalar> NodeValues(Side side = Side::Right) const {
        std::vector<Scalar> values(Size());
        EvaluateAtNodes<N>(std::span<Scalar>{values}, side);
        return values;
    }

    /** @brief Abscissa of node `i`. */
    Real Node(std::size_t i) const { return _x[i]; }

    /** @brief The slope the interpolant has at node `i`. */
    Scalar Slope(std::size_t i) const { return _s[i]; }

    /** @brief Index of the segment used to evaluate `x`. */
    std::size_t Segment(Real x) const { return Detail::LocateSegment(_x, x); }

    /**
     * @brief Integral of segment `i` from its left node over a width `t`.
     *
     * The piece is the cubic `y + s t + c t^2 + d t^3`, so the integral is
     * `y t + s t^2/2 + c t^3/3 + d t^4/4`.
     */
    Scalar SegmentIntegral(std::size_t i, Real t) const {
        const auto [c, d] = Coefficients(i);
        return _y[i] * t + _s[i] * (t * t) / static_cast<Real>(2) +
               c * (t * t * t) / static_cast<Real>(3) +
               d * (t * t * t * t) / static_cast<Real>(4);
    }

  private:
    XView _x;
    YView _y;
    std::vector<Scalar> _m; // Secant slopes, one per segment.
    std::vector<Scalar> _s; // Nodal slopes.

    // The quadratic and cubic coefficients of segment i about its left node.
    // They follow from the end values and the nodal slopes, so they are
    // recovered here rather than stored.
    std::pair<Scalar, Scalar> Coefficients(std::size_t i) const {
        const auto h = _x[i + 1] - _x[i];
        const auto two = static_cast<Scalar>(2);
        const auto three = static_cast<Scalar>(3);
        return {(three * _m[i] - two * _s[i] - _s[i + 1]) / h,
                (_s[i] + _s[i + 1] - two * _m[i]) / (h * h)};
    }

    template <std::size_t N> Scalar Piece(std::size_t i, Real t) const {
        const auto [c, d] = Coefficients(i);
        if constexpr (N == 3) {
            return static_cast<Scalar>(6) * d;
        } else if constexpr (N == 2) {
            return static_cast<Scalar>(2) * c + static_cast<Scalar>(6) * d * t;
        } else if constexpr (N == 1) {
            return _s[i] + t * (static_cast<Scalar>(2) * c +
                                static_cast<Scalar>(3) * d * t);
        } else {
            return _y[i] + t * (_s[i] + t * (c + d * t));
        }
    }

    static bool SameSign(Scalar a, Scalar b) {
        return (a > Scalar{} && b > Scalar{}) || (a < Scalar{} && b < Scalar{});
    }

    // The slope at an end node: that of the parabola through the end and its
    // two neighbours, limited so that the end piece keeps the data's shape.
    // `h0` and `m0` belong to the end segment, `h1` and `m1` to the next.
    static Scalar EndSlope(Real h0, Real h1, Scalar m0, Scalar m1) {
        const auto slope =
            ((static_cast<Scalar>(2) * h0 + h1) * m0 - h0 * m1) / (h0 + h1);
        if (!SameSign(slope, m0)) {
            return Scalar{};
        }
        if (!SameSign(m0, m1) &&
            std::abs(slope) > static_cast<Scalar>(3) * std::abs(m0)) {
            return static_cast<Scalar>(3) * m0;
        }
        return slope;
    }

    void ComputeSlopes() {
        const auto n = Size();

        _m.reserve(n - 1);
        for (std::size_t i = 0; i + 1 < n; ++i) {
            _m.push_back((_y[i + 1] - _y[i]) / (_x[i + 1] - _x[i]));
        }

        // Two nodes: the straight line through them.
        if (n == 2) {
            _s.assign(2, _m[0]);
            return;
        }

        _s.assign(n, Scalar{});
        for (std::size_t i = 1; i + 1 < n; ++i) {
            if (!SameSign(_m[i - 1], _m[i])) {
                continue;
            }
            const auto before = _x[i] - _x[i - 1];
            const auto after = _x[i + 1] - _x[i];
            const auto w1 = static_cast<Scalar>(2) * after + before;
            const auto w2 = after + static_cast<Scalar>(2) * before;
            _s[i] = (w1 + w2) / (w1 / _m[i - 1] + w2 / _m[i]);
        }
        _s[0] = EndSlope(_x[1] - _x[0], _x[2] - _x[1], _m[0], _m[1]);
        _s[n - 1] = EndSlope(_x[n - 1] - _x[n - 2], _x[n - 2] - _x[n - 3],
                             _m[n - 2], _m[n - 3]);
    }
};

/// Borrow lvalue containers and own rvalue ones.
template <std::ranges::viewable_range X, std::ranges::viewable_range Y>
MonotoneCubic(X &&, Y &&)
    -> MonotoneCubic<std::views::all_t<X>, std::views::all_t<Y>>;

} // namespace Interpolation

#endif // INTERPOLATION_MONOTONE_CUBIC_HPP
