#ifndef INTERPOLATION_INVERSE_HPP
#define INTERPOLATION_INVERSE_HPP

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include <Interpolation/Concepts.hpp>
#include <Interpolation/Function.hpp>

namespace Interpolation {

/**
 * @brief The inverse of a strictly monotone real function on an interval.
 *
 * Given `f`, increasing or decreasing on `[lower, upper]`, the node evaluates
 * `x = g(y)` with `f(x) = y`, and its derivatives from those of `f`:
 * `g' = 1 / f'`, `g'' = -f'' / f'^3`, `g''' = (3 f''^2 - f' f''') / f'^5`.
 * It models Function1D, so it composes like any other node.
 *
 * The value is found by Newton's method kept inside a bracket that shrinks
 * at every step, with bisection wherever a Newton step would leave the
 * bracket or the slope vanishes. Monotonicity is the caller's promise: it
 * is checked only at the two ends.
 *
 * @tparam F A Function1D with real values of its abscissa's type.
 */
template <Function1D F>
    requires std::same_as<typename F::Scalar, typename F::Real>
class InverseFunction {
  public:
    /** @brief Abscissa precision: the type of `f`'s values. */
    using Real = typename F::Real;
    /** @brief Value type: the type of `f`'s abscissae. */
    using Scalar = typename F::Real;

    /**
     * @brief Construct the inverse of `f` on `[lower, upper]`.
     * @throws std::invalid_argument if the interval is empty or `f` takes
     *         the same value at its two ends.
     */
    InverseFunction(F f, Real lower, Real upper)
        : _f{std::move(f)}, _lower{lower}, _upper{upper} {
        if (!(_lower < _upper)) {
            throw std::invalid_argument(
                "InverseFunction: the interval must have lower < upper");
        }
        _atLower = _f.template Evaluate<0>(_lower);
        _atUpper = _f.template Evaluate<0>(_upper);
        if (_atLower == _atUpper) {
            throw std::invalid_argument(
                "InverseFunction: the function takes the same value at both "
                "ends of the interval, so it is not strictly monotone there");
        }
        _increasing = _atLower < _atUpper;
    }

    /** @brief The least value `f` takes on the interval. */
    Real Lower() const { return std::min(_atLower, _atUpper); }

    /** @brief The greatest value `f` takes on the interval. */
    Real Upper() const { return std::max(_atLower, _atUpper); }

    /**
     * @brief Evaluate the inverse or its `N`th derivative, `N <= 3`.
     * @tparam N Derivative order; `0` is the value itself.
     * @param y A value of `f` on the interval.
     * @throws std::domain_error if `y` is not a value `f` takes there.
     */
    template <std::size_t N = 0> Scalar Evaluate(Real y) const {
        static_assert(N <= 3, "InverseFunction evaluates derivatives up to "
                              "the third.");
        const auto x = Solve(y);
        if constexpr (N == 0) {
            return x;
        } else {
            const auto d1 = _f.template Evaluate<1>(x);
            if constexpr (N == 1) {
                return static_cast<Real>(1) / d1;
            } else {
                const auto d2 = _f.template Evaluate<2>(x);
                if constexpr (N == 2) {
                    return -d2 / (d1 * d1 * d1);
                } else {
                    const auto d3 = _f.template Evaluate<3>(x);
                    return (static_cast<Real>(3) * d2 * d2 - d1 * d3) /
                           (d1 * d1 * d1 * d1 * d1);
                }
            }
        }
    }

    /** @brief Evaluate the inverse; the same as `Evaluate<0>`. */
    Scalar operator()(Real y) const { return Evaluate<0>(y); }

  private:
    F _f;
    Real _lower;
    Real _upper;
    Real _atLower{};
    Real _atUpper{};
    bool _increasing = true;

    Real Solve(Real y) const {
        if (y == _atLower) {
            return _lower;
        }
        if (y == _atUpper) {
            return _upper;
        }
        if (y < Lower() || y > Upper()) {
            throw std::domain_error(
                "InverseFunction: the value " + std::to_string(y) +
                " is outside the function's range on the interval, [" +
                std::to_string(Lower()) + ", " + std::to_string(Upper()) + "]");
        }

        // f - y changes sign between `below` and `above`; the root lies there.
        auto below = _increasing ? _lower : _upper; // f < y here
        auto above = _increasing ? _upper : _lower; // f > y here
        const auto width = _upper - _lower;
        const auto tolerance =
            static_cast<Real>(4) * std::numeric_limits<Real>::epsilon();

        // Start where the chord through the ends meets y.
        auto x = _lower + width * (y - _atLower) / (_atUpper - _atLower);
        for (auto step = 0; step < 200; ++step) {
            const auto residual = _f.template Evaluate<0>(x) - y;
            if (residual == Real{}) {
                return x;
            }
            (residual < Real{} ? below : above) = x;

            const auto slope = _f.template Evaluate<1>(x);
            auto next = slope != Real{}
                            ? x - residual / slope
                            : std::numeric_limits<Real>::quiet_NaN();
            const auto low = std::min(below, above);
            const auto high = std::max(below, above);
            if (!(next > low && next < high)) {
                next = low + (high - low) / static_cast<Real>(2);
            }
            const auto moved = std::abs(next - x);
            x = next;
            if (moved <= tolerance * std::max(std::abs(x), width) ||
                high - low <= tolerance * std::max(std::abs(x), width)) {
                return x;
            }
        }
        return x;
    }
};

/**
 * @brief The inverse of a strictly monotone function on `[lower, upper]`.
 *
 * Pass `Ref(f)` to invert a function without copying it.
 */
template <Function1D F>
    requires std::same_as<typename F::Scalar, typename F::Real>
auto
Inverse(F f, typename F::Real lower, typename F::Real upper) {
    return InverseFunction<F>{std::move(f), lower, upper};
}

} // namespace Interpolation

#endif // INTERPOLATION_INVERSE_HPP
