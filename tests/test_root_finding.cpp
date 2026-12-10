#include <doctest/doctest.h>
#include "../include/calculisto/root_finding/root_finding.hpp"
#include "test_tools.hpp"
    using namespace calculisto::root_finding;
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cmath>
#include <limits>
#include <optional>
#include <ranges>
#include <format>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <vector>
    using std::cos, std::sin, std::pow, std::exp, std::atan, std::fabs;

    namespace
doctest
{
    // Ranges are shown as [a, b, ...], recursively.
    template <std::ranges::range Range>
    requires (not std::convertible_to <Range const&, std::string_view>)
    struct
StringMaker <Range>
{
        static String
    convert (Range const& r)
    {
            auto
        result = std::string { "[" };
        for (auto const& element: r)
        {
            if (result.size () > 1)
            {
                result += ", ";
            }
                using
            element_t = std::remove_cvref_t <decltype (element)>;
            if constexpr (std::ranges::range <element_t>)
            {
                result
                    += StringMaker <element_t>::convert (element).c_str ();
            }
            else
            {
                result += std::format ("{}", element);
            }
        }
        result += "]";
        // String copies the characters.
        return String { result.c_str () };
    }
};
}

    auto
f1 = [] (auto x) { return cos (x) - pow (x, 3.0); };
    auto
df1 = [] (double x) { return -sin (x) - 3 * pow (x, 2.0); };
    auto const
target1 = 0.8654740331016144466206859011862287477929;

// The root of the multidimensional tests' mf and mf1, by Newton's method in
// __float128. The rounding of their terms, about 820 at the root, through
// the inverse of the Jacobian matrix, bounds the error of a root in double
// to 2.2 ulps for the first component and 6.0 for the second.
    auto const
mf_root = std::array {
      65.67176514794733594524889817993555
    , 138.5684897426787109589480393478455
};

    auto
f2 = [] (auto x) { return cos (x) - x; };
    auto
df2 = [] (double x) { return -sin (x) - 1; };
    auto const
target2 = 0.7390851332151606416553120876738734040134 ;

    auto
f3 = [] <class T> (T) -> T { throw int {}; };
    auto
df3 = [] (double) { return 0; };

    auto
f4 = [] (double) { return 1.; };
    auto
df4 = [] (double) { throw int {}; return 1.; };

    bool
cvg1 (double current, double previous, double, double f)
{
    return f == 0 or fabs (current - previous) < 1e-12;
}
// The methods call the function (and the derivative or the Jacobian) several
// times, so as an lvalue: a function callable only as an rvalue is rejected,
// one callable only as a non-const lvalue is accepted, even when passed as an
// rvalue.
    template <class F>
    struct
lvalue_only_t
{
        F
    f;
        auto
    operator () (auto const& x) &
    {
        return f (x);
    }
};

    template <class F>
    struct
rvalue_only_t
{
        F
    f;
        auto
    operator () (auto const& x) &&
    {
        return f (x);
    }
};

    struct
minus_one_t
{
        auto
    operator () (auto const& x) const
    {
        // Of the type of x (an int keeps a float a float).
        return x - 1;
    }
};

    struct
identity_t
{
        auto
    operator () (auto const& x) const
    {
        return x;
    }
};

    struct
unit_jacobian_t
{
        auto
    operator () (auto const&) const
    {
        return jacobian_t <double, 2> {{{ 1., 0. }, { 0., 1. }}};
    }
};

    template <class F>
    concept
newton_with_derivative_accepts = requires (F f)
{
    newton (std::move (f), std::move (f), 1.);
};
    template <class F>
    concept
newton_accepts = requires (F f)
{
    newton (std::move (f), 1.);
};
    template <class F, class J>
    concept
multidimensional_newton_with_jacobian_accepts = requires (F f, J j)
{
    newton (std::move (f), std::move (j), std::array { 1., 1. });
};
    template <class F>
    concept
multidimensional_newton_accepts = requires (F f)
{
    newton (std::move (f), std::array { 1., 1. });
};
static_assert (
    newton_with_derivative_accepts <lvalue_only_t <minus_one_t>>
);
static_assert (
    not newton_with_derivative_accepts <rvalue_only_t <minus_one_t>>
);
static_assert (newton_accepts <lvalue_only_t <minus_one_t>>);
static_assert (not newton_accepts <rvalue_only_t <minus_one_t>>);
// The values are floating-point numbers: the default convergence tests use
// std::numeric_limits, which the duals don't specialize (their epsilon is
// zero: the test was never met).
    struct
one_t
{
        auto
    operator () (auto const& x) const
    {
        return std::remove_cvref_t <decltype (x)> { 1 };
    }
};

    template <class V>
    concept
newton_with_derivative_accepts_value = requires (V v)
{
    newton (minus_one_t {}, one_t {}, v);
};
    template <class V>
    concept
newton_accepts_value = requires (V v)
{
    newton (minus_one_t {}, v);
};
    template <class V>
    concept
multidimensional_newton_accepts_value = requires (V v)
{
    newton (identity_t {}, std::array { v, v });
};
static_assert (newton_with_derivative_accepts_value <double>);
static_assert (newton_with_derivative_accepts_value <float>);
static_assert (
    not newton_with_derivative_accepts_value <
        calculisto::automatic_differentiation::dual_t <1>
    >
);
static_assert (newton_accepts_value <double>);
static_assert (newton_accepts_value <float>);
static_assert (
    not newton_accepts_value <calculisto::automatic_differentiation::dual_t <1>>
);
static_assert (multidimensional_newton_accepts_value <double>);
static_assert (
    not multidimensional_newton_accepts_value <
        calculisto::automatic_differentiation::dual_t <1>
    >
);

// With automatic differentiation, the function is called with a dual: one
// taking only a double is rejected, one taking only a dual is accepted.
    struct
double_only_t
{
        double
    operator () (double x) const
    {
        return x - 1.;
    }
};

    struct
dual_only_t
{
        calculisto::automatic_differentiation::dual_t <1>
    operator () (calculisto::automatic_differentiation::dual_t <1> const& x)
        const
    {
        return x - 1.;
    }
};
static_assert (not newton_accepts <double_only_t>);
static_assert (newton_accepts <dual_only_t>);
static_assert (
    multidimensional_newton_with_jacobian_accepts <
          lvalue_only_t <identity_t>
        , lvalue_only_t <unit_jacobian_t>
    >
);
static_assert (
    not multidimensional_newton_with_jacobian_accepts <
          rvalue_only_t <identity_t>
        , unit_jacobian_t
    >
);
static_assert (
    not multidimensional_newton_with_jacobian_accepts <
          identity_t
        , rvalue_only_t <unit_jacobian_t>
    >
);
static_assert (
    multidimensional_newton_accepts <lvalue_only_t <identity_t>>
);
static_assert (
    not multidimensional_newton_accepts <rvalue_only_t <identity_t>>
);

// Asking whether a method accepts arguments never instantiates the body of a
// generic function with arguments it wasn't written for, which can fail to
// compile: e.g. the options of newton with automatic differentiation, given
// where newton with a derivative expects its initial guess, or integer ends
// for brent.
    struct
square_minus_two_t
{
        auto
    operator () (auto const& x) const
    {
        return x * x - 2.;
    }
};
    struct
floating_point_only_t
{
        auto
    operator () (auto const& x) const
    {
            using
        value_t = std::remove_cvref_t <decltype (x)>;
        static_assert (std::floating_point <value_t>);
        return x;
    }
};
    template <class F>
    concept
newton_accepts_options = requires (
      F f
    , newton_options_t <double, double, double> const& options
){
    newton (f, 1., options);
};
    template <class F, class V>
    concept
newton_with_derivative_accepts_guess = requires (F f, V v)
{
    newton (f, f, v);
};
    template <class F, class V>
    concept
brent_accepts_ends = requires (F f, V v)
{
    brent (f, v, v);
};
static_assert (newton_accepts_options <square_minus_two_t>);
static_assert (
    newton_with_derivative_accepts_guess <floating_point_only_t, double>
);
static_assert (
    not newton_with_derivative_accepts_guess <floating_point_only_t, int>
);
static_assert (brent_accepts_ends <floating_point_only_t, double>);
static_assert (not brent_accepts_ends <floating_point_only_t, int>);

// The convergence tests have no precondition: they are noexcept, as are the
// functions making them, unless comparing the value of the function with 0
// can throw. The methods throw on a failure.
    struct
throwing_comparison_t
{
        friend bool
    operator == (throwing_comparison_t, int)
    {
        return false;
    }
};
static_assert (noexcept (make_newton_converged (1.)));
static_assert (noexcept (make_newton_converged (1.) (1., 1., 1., 1.)));
static_assert (noexcept (make_newton_converged (1.f) (1.f, 1.f, 1.f, 1.)));
static_assert (not noexcept (
    make_newton_converged (1.) (1., 1., 1., throwing_comparison_t {})
));
static_assert (noexcept (make_multidimensional_newton_converged <2> (1.)));
static_assert (noexcept (make_multidimensional_newton_converged <2> (1.) (
      std::array { 1., 1. }
    , std::array { 1., 1. }
    , std::array { 1., 1. }
    , std::array { 1., 1. }
)));
static_assert (noexcept (make_brent_converged (1.)));
static_assert (noexcept (make_brent_converged (1.) (1., 1., 1., 1.)));
static_assert (not noexcept (make_brent_converged (1.) (
      1.
    , 1.
    , throwing_comparison_t {}
    , throwing_comparison_t {}
)));
static_assert (not noexcept (newton (f1, df1, 1.)));
static_assert (not noexcept (newton (f1, 1.)));
static_assert (not noexcept (brent (f1, 0., 1.)));

// The default convergence tests, at their boundaries (dyadic values: every
// difference is exact). For a double, epsilon is 2^-52 and sqrt (epsilon)
// 2^-26.
TEST_CASE("Newton's default convergence test")
{
        constexpr auto
    infinity = std::numeric_limits <double>::infinity ();
        auto const
    converged = [] (double current, double previous, double before, double f)
    {
        return make_newton_converged <double> () (current, previous, before, f);
    };
    SUBCASE("f is zero")
    {
        CHECK(converged (1., 2., infinity, 0.));
    }
    SUBCASE("a step of at most epsilon")
    {
        CHECK(converged (1., 1. + 0x1p-52, infinity, 1.));
        CHECK(not converged (1., 1. + 0x1p-51, infinity, 1.));
        CHECK(converged (1., 1., infinity, 1.));
    }
    SUBCASE("a step no longer shrinking")
    {
        // At most sqrt (epsilon), and not shorter than the previous one.
        CHECK(converged (1., 1. + 0x1p-26, 1. + 0x1p-25, 1.));
        CHECK(converged (1., 1. + 0x1p-26, 1. + 0x1p-26 + 0x1p-27, 1.));
        // Shrinking.
        CHECK(not converged (1., 1. + 0x1p-26, 1. + 0x1p-26 + 0x1p-25, 1.));
        // Larger than sqrt (epsilon).
        CHECK(not converged (1., 1. + 0x1p-26 + 0x1p-50, 1., 1.));
        // The first step: there is no previous one.
        CHECK(not converged (1., 1. + 0x1p-30, infinity, 1.));
    }
    SUBCASE("relative to current")
    {
        CHECK(converged (4., 4. + 0x1p-50, infinity, 1.));
        CHECK(not converged (4., 4. + 0x1p-49, infinity, 1.));
        CHECK(converged (4., 4. + 0x1p-24, 4., 1.));
        CHECK(not converged (4., 4. + 0x1p-23, 4., 1.));
    }
    SUBCASE("relative to the scale below it")
    {
            auto const
        scaled = make_newton_converged (4.);
        CHECK(scaled (0., 0x1p-50, infinity, 1.));
        CHECK(not scaled (0., 0x1p-49, infinity, 1.));
        CHECK(scaled (0., 0x1p-24, 0., 1.));
        CHECK(not scaled (0., 0x1p-23, 0., 1.));
        // Above the scale, relative to current.
        CHECK(scaled (8., 8. + 0x1p-49, infinity, 1.));
        CHECK(not scaled (8., 8. + 0x1p-48, infinity, 1.));
        // Without a scale, not even a tiny step.
        CHECK(not converged (0., 0x1p-500, infinity, 1.));
    }
    SUBCASE("multidimensional")
    {
            using
        vector = std::array <double, 2>;
            auto const
        converged_2 = [] (
              vector const& current
            , vector const& previous
            , vector const& before
            , vector const& f
        ){
            return make_multidimensional_newton_converged <2, double> () (
                  current
                , previous
                , before
                , f
            );
        };
            auto const
        infinities = vector { infinity, infinity };
            auto const
        one = vector { 1., 0. };
            auto const
        nonzero = vector { 0., 1. };
        CHECK(converged_2 (one, { 2., 0. }, infinities, { 0., 0. }));
        CHECK(not converged_2 (one, { 2., 0. }, infinities, nonzero));
        CHECK(converged_2 (one, { 1., 0x1p-52 }, infinities, nonzero));
        CHECK(not converged_2 (one, { 1., 0x1p-51 }, infinities, nonzero));
        CHECK(converged_2 (one, { 1., 0x1p-26 }, { 1., 0x1p-25 }, nonzero));
        CHECK(not converged_2 (
              one
            , { 1., 0x1p-26 }
            , { 1., 0x1p-26 + 0x1p-25 }
            , nonzero
        ));
        CHECK(not converged_2 (one, { 1., 0x1p-26 + 0x1p-50 }, one, nonzero));
        CHECK(not converged_2 (one, { 1., 0x1p-30 }, infinities, nonzero));
        // The norm of the step, not its components: 3 and 4 times 2^-28
        // make 5 times 2^-28, more than 2^-26.
        CHECK(not converged_2 (
              one
            , { 1. + 3 * 0x1p-28, 4 * 0x1p-28 }
            , one
            , nonzero
        ));
        // Relative to the scale below it.
            auto const
        scaled = make_multidimensional_newton_converged <2> (4.);
            auto const
        zero = vector { 0., 0. };
        CHECK(scaled (zero, { 0., 0x1p-50 }, infinities, nonzero));
        CHECK(not scaled (zero, { 0., 0x1p-49 }, infinities, nonzero));
        CHECK(scaled (zero, { 0., 0x1p-24 }, zero, nonzero));
        CHECK(not scaled (zero, { 0., 0x1p-23 }, zero, nonzero));
        CHECK(scaled ({ 8., 0. }, { 8., 0x1p-49 }, infinities, nonzero));
        CHECK(not scaled ({ 8., 0. }, { 8., 0x1p-48 }, infinities, nonzero));
        CHECK(not converged_2 (zero, { 0., 0x1p-500 }, infinities, nonzero));
    }
}
// x plus a deterministic noise of at most 3e-12, absolute: the rounding of a
// function near a root at 0. Without a scale, Newton's method cycles in the
// noise; with one such that sqrt (epsilon) scale exceeds the noise, it stops
// there.
// The value of a double or of a dual.
    double
value_of (double x)
{
    return x;
}
    template <std::size_t N>
    double
value_of (calculisto::automatic_differentiation::dual_t <N> const& x)
{
    return x.value;
}

    double
noise (double x)
{
    return 1e-12 * (double (std::bit_cast <std::uint64_t> (x) % 7) - 3);
}

TEST_CASE("Newton's scale near a root at 0")
{
        auto const
    noisy = [] (auto const& x) { return x + noise (value_of (x)); };
        auto const
    one = [] (double) { return 1.; };
        using
    vector = std::array <double, 2>;
        auto const
    noisy_2 = [] (auto const& x)
    {
        return std::array {
              x[0] + noise (value_of (x[0]))
            , x[1] + noise (value_of (x[1]))
        };
    };
        auto const
    noisy_2_values = [&] (vector const& x) { return noisy_2 (x); };
        auto const
    identity = [] (vector const&)
    {
        return jacobian_t <double, 2> {{ { 1., 0. }, { 0., 1. } }};
    };
    for (auto const x0: { 1., -0.7, 1e-3, 3e5 })
    {
        CAPTURE(x0);
            auto const
        x0_2 = vector { x0, -x0 };
        CHECK_THROWS_AS(
              newton (noisy, one, x0)
            , newton_no_convergence_e <double>
        );
        CHECK_THROWS_AS(newton (noisy, x0), newton_no_convergence_e <double>);
        CHECK_THROWS_AS(
              newton (noisy_2, x0_2)
            , newton_no_convergence_e <vector>
        );
        CHECK_THROWS_AS(
              newton (noisy_2_values, identity, x0_2)
            , newton_no_convergence_e <vector>
        );
        // sqrt (epsilon) 1e-6 is 1.5e-14, below the noise.
        CHECK_THROWS_AS(
              newton (noisy, one, x0, { .scale = 1e-6 })
            , newton_no_convergence_e <double>
        );
        CHECK(fabs (newton (noisy, one, x0, { .scale = 1e-3 })) <= 3e-12);
        CHECK(fabs (newton (noisy, x0, { .scale = 1e-3 })) <= 3e-12);
        for (auto const x: newton (noisy_2, x0_2, { .scale = 1e-3 }))
        {
            CHECK(fabs (x) <= 3e-12);
        }
        for (auto const x: newton (
              noisy_2_values
            , identity
            , x0_2
            , { .scale = 1e-3 }
        )){
            CHECK(fabs (x) <= 3e-12);
        }
    }
}
// -----------------------------------------------------------------------------
TEST_CASE("Newton")
{
    // The rounding of exp x - c makes the iterates cycle 3 ulps apart: the
    // previous default test (a relative step below epsilon) was never met.
    // The default test stops when the step no longer shrinks.
    SUBCASE("newton converges despite the rounding of f")
    {
            volatile double
        opaque = 0x1.82d0e56041893p+0;
            double const
        c = opaque;
            auto const
        [ x, info ] = newton (
              [=] (auto const& y) { return exp (y) - c; }
            , [] (double y) { return exp (y); }
            , 0.
            , {}
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(
               fabs (x - std::log (c))
            <= 4 * std::numeric_limits <double>::epsilon () * std::log (c)
        );
    }
    // x^3 - 2x + 2 from 0: the iterates are 0, 1, 0, 1... The steps don't
    // shrink, but they are not small: it isn't converged.
    SUBCASE("newton doesn't stop on a cycle")
    {
            auto const
        [ x, info ] = newton (
              [] (auto const& y) { return y * y * y - 2. * y + 2.; }
            , [] (double y) { return 3. * y * y - 2.; }
            , 0.
            , {}
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.evaluation_count == 100);
    }
    SUBCASE("newton")
    {
            auto
        r = newton (f1, df1, 1.0);
        CHECK(within_ulps (r, target1, 4));

            auto
        s = newton (f2, df2, 1.0);
        CHECK(within_ulps (s, target2, 4));
    }
    SUBCASE("newton with custom convergence criterion")
    {
            auto
        r = newton (f1, df1, 1.0, { .converged = cvg1 });
        CHECK(within_ulps (r, target1, 4));
    }
    SUBCASE("newton throws if zero derivative")
    {
        CHECK_THROWS_AS(
              newton (f1, [] (auto) { return 0.0; }, 1.0)
            , newton_zero_derivative_e <double>
        );
    }
    SUBCASE("newton user function throws")
    {
        CHECK_THROWS_AS(
              newton (f3, df3, 1.0)
            , int
        );
        CHECK_THROWS_AS(
              newton (f4, df4, 1.0)
            , int
        );
    }
    SUBCASE("newton with options")
    {
        CHECK_THROWS_AS(
              newton (f1, df1, 1.0, { .maximum_iterations = 1 })
            , newton_no_convergence_e <double>
        );
    }
    SUBCASE("newton with info (evaluation count)")
    {
            auto
        calls = 0;
            auto const
        [ result, info ] = newton (
              [&] (auto x) { ++calls; return f1 (x); }
            , df1
            , 1.0
            , { /*default options*/ }
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(calls > 1);
        CHECK(info.evaluation_count == calls);
    }
    SUBCASE("newton with info (evaluation count) without convergence")
    {
            auto const
        [ result, info ] = newton (
              f1
            , df1
            , 1.0
            , { .maximum_iterations = 3 }
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.evaluation_count == 3);
    }
    // One entry per evaluation: the point, and f and its derivative there.
    SUBCASE("newton with info (convergence)")
    {
            auto const
        [ result, info ] = newton (
              f1
            , df1
            , 1.0
            , { /*default options*/ }
            , info::convergence
        );
        CHECK(info.converged);
        CHECK(info.convergence.size () > 1);
        CHECK(std::get <0> (info.convergence.front ()) == 1.0);
        for (auto const& [x, f, df]: info.convergence)
        {
            CHECK(f == f1 (x));
            CHECK(df == df1 (x));
        }
    }
    SUBCASE("newton with info (convergence) and a zero derivative")
    {
            auto const
        [ result, info ] = newton (
              f1
            , [] (double) { return 0.; }
            , 1.0
            , {}
            , info::convergence
        );
        CHECK(info.zero_derivative);
        REQUIRE(info.convergence.size () == 1);
        CHECK(info.convergence.front () == std::tuple { 1.0, f1 (1.0), 0. });
    }
    SUBCASE("newton with info convergence does not throw no_convergence_e!")
    {
            auto const
        [ result, info ] = newton (
              f1
            , df1
            , 1.0
            , { .maximum_iterations = 3 }
            , info::convergence
        );
        CHECK(info.convergence.size () == 3);
        CHECK(info.converged == false);
        for (auto&& [v, f ,df]: info.convergence)
        {
            MESSAGE (v, ", ", f, ", ", df);
        }
    }
    SUBCASE("In fact with any info never throw")
    {
            auto const
        [ result, info ] = newton (
              f1
            , [] (auto) { return 0.0; }
            , 1.0
            , {}
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.zero_derivative);
        CHECK(info.evaluation_count == 1);
    }
    SUBCASE("newton user function throws with info")
    {
            auto const
        [ result, info ] = newton (f3, df3, 1.0, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.function_threw);
        CHECK(info.evaluation_count == 1);
    }
    SUBCASE("newton user derivative throws with info")
    {
            auto const
        [ result, info ] = newton (f4, df4, 1.0, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.derivative_threw);
        CHECK(info.evaluation_count == 1);
    }
}
// -----------------------------------------------------------------------------
// There are no duals of integers: an integer initial guess is rejected by the
// constraints of the Newton methods with automatic differentiation.
    template <class Value>
    concept
newton_with_automatic_differentiation_accepts = requires (Value x)
{
    newton ([] (auto y) { return y * y - 2; }, x);
};
static_assert (newton_with_automatic_differentiation_accepts <double>);
static_assert (not newton_with_automatic_differentiation_accepts <int>);

    template <class Value>
    concept
multidimensional_newton_with_automatic_differentiation_accepts = requires (
    std::array <Value, 2> x
){
    newton (
          [] <class T> (std::array <T, 2> const& y)
          {
            return std::array <T, 2> { y[0] - y[1], y[0] * y[1] - 2 };
          }
        , x
    );
};
static_assert (
    multidimensional_newton_with_automatic_differentiation_accepts <double>
);
static_assert (
    not multidimensional_newton_with_automatic_differentiation_accepts <int>
);

TEST_CASE("Newton with automatic differentiation")
{
    // The rounding of exp x - c makes the iterates cycle 3 ulps apart: the
    // previous default test (a relative step below epsilon) was never met.
    // The default test stops when the step no longer shrinks.
    SUBCASE("newton converges despite the rounding of f")
    {
            volatile double
        opaque = 0x1.82d0e56041893p+0;
            double const
        c = opaque;
            auto const
        [ x, info ] = newton (
              [=] (auto const& y) { return exp (y) - c; }
            , 0.
            , {}
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(
               fabs (x - std::log (c))
            <= 4 * std::numeric_limits <double>::epsilon () * std::log (c)
        );
    }
    // x^3 - 2x + 2 from 0: the iterates are 0, 1, 0, 1... The steps don't
    // shrink, but they are not small: it isn't converged.
    SUBCASE("newton doesn't stop on a cycle")
    {
            auto const
        [ x, info ] = newton (
              [] (auto const& y) { return y * y * y - 2. * y + 2.; }
            , 0.
            , {}
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.evaluation_count == 100);
    }
    // The function is called with an independent variable: its derivative
    // stays 1 from one iterate to the next.
    SUBCASE("newton calls the function with a derivative of 1")
    {
            auto
        derivatives = std::vector <double> {};
            auto const
        x = newton (
              [&] (auto const& y)
              {
                  derivatives.push_back (y.differentials[0]);
                  return f1 (y);
              }
            , 1.
        );
        CHECK(within_ulps (x, target1, 4));
        CHECK(derivatives.size () > 1);
        CHECK(std::ranges::all_of (
              derivatives
            , [] (double d) { return d == 1; }
        ));
    }
    SUBCASE("newton with a function of a dual only")
    {
        CHECK(newton (dual_only_t {}, 3.) == 1.);
    }
    SUBCASE("newton")
    {
            auto
        r = newton (f1, 1.0);
        CHECK(within_ulps (r, target1, 4));

            auto
        s = newton (f2, 1.0);
        CHECK(within_ulps (s, target2, 4));
    }
    SUBCASE("newton with custom convergence criterion")
    {
            auto
        r = newton (f1, 1.0, { .converged = cvg1 });
        CHECK(within_ulps (r, target1, 4));
    }
    SUBCASE("newton throws if zero derivative")
    {
        CHECK_THROWS_AS(
              newton (f1, [] (auto) { return 0.0; }, 1.0)
            , newton_zero_derivative_e <double>
        );
    }
    SUBCASE("newton user function throws")
    {
        CHECK_THROWS_AS(
              newton (f3, 1.0)
            , int
        );
    }
    SUBCASE("newton with options")
    {
        CHECK_THROWS_AS(
              newton (f1, 1.0, { .maximum_iterations = 1 })
            , newton_no_convergence_e <double>
        );
    }
    SUBCASE("newton with info (evaluation count)")
    {
            auto
        calls = 0;
            auto const
        [ result, info ] = newton (
              [&] (auto x) { ++calls; return f1 (x); }
            , 1.0
            , { /*default options*/ }
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(calls > 1);
        CHECK(info.evaluation_count == calls);
    }
    SUBCASE("newton with info (evaluation count) without convergence")
    {
            auto const
        [ result, info ] = newton (
              f1
            , 1.0
            , { .maximum_iterations = 3 }
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.evaluation_count == 3);
    }
    // One entry per evaluation: the point, and f and its derivative there.
    SUBCASE("newton with info (convergence)")
    {
            auto const
        [ result, info ] = newton (
              f1
            , 1.0
            , { /*default options*/ }
            , info::convergence
        );
        CHECK(info.converged);
        CHECK(info.convergence.size () > 1);
        CHECK(std::get <0> (info.convergence.front ()) == 1.0);
            using
        calculisto::automatic_differentiation::independent_variable;
        for (auto const& [x, f, df]: info.convergence)
        {
                auto const
            f_df = f1 (independent_variable <1> (x, 0));
            CHECK(f == f_df.value);
            CHECK(df == f_df.differentials[0]);
        }
    }
    SUBCASE("newton with info convergence does not throw no_convergence_e!")
    {
            auto const
        [ result, info ] = newton (
              f1
            , 1.0
            , { .maximum_iterations = 3 }
            , info::convergence
        );
        CHECK(info.convergence.size () == 3);
        CHECK(info.converged == false);
        for (auto&& [v, f ,df]: info.convergence)
        {
            MESSAGE (v, ", ", f, ", ", df);
        }
    }
    SUBCASE("newton user function throws with info")
    {
            auto const
        [ result, info ] = newton (f3, 1.0, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.function_threw);
        CHECK(info.evaluation_count == 1);
    }
}
// -----------------------------------------------------------------------------
    namespace
{
// A function of a double which counts its evaluations.
    template <class F>
    struct
counting_t
{
        F
    f;
        int*
    count;
        double
    operator () (double x) const
    {
        ++*count;
        return f (x);
    }
};

    struct
brent_case_t
{
        char const*
    name;
        double
    (*f) (double);
        double
    a;
        double
    b;
        double
    root;
    // The number of iterations measured with the default options (gcc and
    // clang, x86-64): a bound, as for the multidimensional Newton methods.
    // Multiple roots need about 3 times the steps of a bisection, and roots
    // at zero go down to the underflow of f: the default maximum_iterations
    // must be enough for them.
        int
    max_iterations;
};
} // namespace

// Brent's method doesn't apply to integers (or to duals: it compares values).
    template <class Value>
    concept
brent_accepts = requires (Value a)
{
    brent ([] (auto x) { return x - 1; }, a, a);
};
static_assert (brent_accepts <double>);
static_assert (brent_accepts <float>);
static_assert (not brent_accepts <int>);
static_assert (
    not brent_accepts <calculisto::automatic_differentiation::dual_t <1>>
);

TEST_CASE("Brent")
{
        brent_case_t const
    cases[] = {
          { "cos x - x^3", [] (double x) { return cos (x) - x * x * x; }
          , 0., 10., target1, 15 }
        , { "cos x - x", [] (double x) { return cos (x) - x; }
          , 0., 10., target2, 6 }
        , { "x^3 - 2x - 5", [] (double x) { return x * x * x - 2 * x - 5; }
          , 2., 3., 2.0945514815423265, 6 }
        , { "exp x - 2", [] (double x) { return exp (x) - 2; }
          , 0., 2., 0.69314718055994531, 8 }
        , { "(x - 1)^3", [] (double x) { return (x - 1) * (x - 1) * (x - 1); }
          , 0., 3., 1., 154 }
        , { "x^9", [] (double x) { return pow (x, 9.); }
          , -1., 4., 0., 341 }
        , { "atan x", [] (double x) { return atan (x); }
          , -1., 1e3, 0., 12 }
        , { "x^3", [] (double x) { return x * x * x; }
          , -1., 2., 0., 1088 }
    };
    SUBCASE("brent finds the roots")
    {
        for (auto const& c: cases)
        {
                std::string const
            name = c.name;
            CAPTURE(name);
                auto
            count = 0;
                auto const
            [ x, info ] = brent (
                  counting_t { c.f, &count }
                , c.a
                , c.b
                , {}
                , info::evaluations
            );
            CHECK(info.converged);
            // Within Brent's tolerance, 4 epsilon relative, of the root, or a
            // root of f in floating point (x^9 underflows near 0).
            CHECK((
                   c.f (x) == 0
                or fabs (x - c.root)
                   <= 4 * std::numeric_limits <double>::epsilon ()
                      * fabs (c.root)
            ));
            CHECK(info.evaluation_count == count);
            CHECK(count - 2 <= c.max_iterations);
        }
    }
    SUBCASE("brent keeps a bracket")
    {
        for (auto const& c: cases)
        {
                std::string const
            name = c.name;
            CAPTURE(name);
                auto const
            [ x, info ] = brent (
                  c.f
                , c.a
                , c.b
                , {}
                , info::convergence
            );
            CHECK(info.converged);
            CHECK(info.convergence.size () > 1);
            for (auto const& [ best, other, f_best, f_other ]: info.convergence)
            {
                CAPTURE(best);
                CAPTURE(other);
                // A sign change, the best estimate the smaller value.
                CHECK(not (f_best > 0 and f_other > 0));
                CHECK(not (f_best < 0 and f_other < 0));
                CHECK(fabs (f_best) <= fabs (f_other));
                CHECK(std::min (c.a, c.b) <= std::min (best, other));
                CHECK(std::max (best, other) <= std::max (c.a, c.b));
            }
            CHECK(std::get <0> (info.convergence.back ()) == x);
        }
    }
    SUBCASE("brent returns an exact root")
    {
        // The secant gives the root exactly.
        CHECK(brent ([] (double x) { return x - 0.25; }, -1., 1.) == 0.25);
        CHECK(brent ([] (double x) { return x + 0.75; }, -1., 1.) == -0.75);
        // A root at an end.
            auto const
        [ x, info ] = brent (
              [] (double y) { return y - 1; }
            , -1.
            , 1.
            , {}
            , info::evaluations
        );
        CHECK(x == 1.);
        CHECK(info.converged);
        CHECK(info.evaluation_count == 2);
        CHECK(brent ([] (double y) { return y + 1; }, -1., 1.) == -1.);
        // Also with a convergence test that doesn't look at f: Brent's steps
        // would move away from the root.
            auto const
        ignoring_f = [] (double b, double c, double, double)
        {
            return fabs (b - c) < 1e-8;
        };
        CHECK(
               brent (
                  [] (double y) { return y + 1; }
                , -1.
                , 1.
                , { .converged = ignoring_f }
               )
            == -1.
        );
        CHECK(
               brent (
                  [] (double y) { return y - 1; }
                , -1.
                , 1.
                , { .converged = ignoring_f }
               )
            == 1.
        );
        // Returned at once, after evaluating f at the ends only.
        for (auto const end: { -1., 1. })
        {
                auto const
            [ root, info_end ] = brent (
                  [=] (double y) { return y - end; }
                , -1.
                , 1.
                , { .converged = ignoring_f }
                , info::evaluations
            );
            CHECK(root == end);
            CHECK(info_end.evaluation_count == 2);
        }
    }
    SUBCASE("brent's convergence test")
    {
        // |c - b| / 2 <= 2 epsilon |b| + tolerance / 2, or f (b) == 0, with
        // values for which every operation is exact.
            constexpr auto
        epsilon = std::numeric_limits <double>::epsilon ();
            auto const
        full = make_brent_converged <double> ();
        CHECK(full (1., 1. + 4 * epsilon, 1., -1.));
        CHECK(not full (1., 1. + 8 * epsilon, 1., -1.));
        CHECK(full (1., 1. - 4 * epsilon, 1., -1.));
        CHECK(not full (1., 1. - 8 * epsilon, 1., -1.));
        CHECK(full (1., 2., 0., -1.));
        CHECK(not full (1., 2., 1., 0.));
            constexpr auto
        tolerance = 0x1p-20;
            auto const
        coarse = make_brent_converged (tolerance);
        CHECK(coarse (1., 1. + 4 * epsilon + tolerance, 1., -1.));
        CHECK(not coarse (1., 1. + 8 * epsilon + tolerance, 1., -1.));
        CHECK(not coarse (1., 1. + 2 * tolerance, 1., -1.));
        // The default of the options is Brent's test with their tolerance.
            brent_options_t <double, double> const
        options { .tolerance = tolerance };
            auto const
        inside = 1. + 4 * epsilon + tolerance;
            auto const
        outside = 1. + 8 * epsilon + tolerance;
        CHECK(options.converged (1., inside, 1., -1.));
        CHECK(not options.converged (1., outside, 1., -1.));
    }
    SUBCASE("brent with a tolerance")
    {
            auto
        full = 0;
            auto
        coarse = 0;
        brent (counting_t { cases[0].f, &full }, 0., 10.);
            auto const
        x = brent (
              counting_t { cases[0].f, &coarse }
            , 0.
            , 10.
            , { .tolerance = 1e-6 }
        );
        CHECK(fabs (x - target1) <= 1e-6);
        CHECK(coarse < full);
    }
    SUBCASE("brent with a custom convergence test")
    {
        // As iapws: the ends within 1e-8 of each other.
            auto const
        x = brent (
              cases[0].f
            , 0.
            , 10.
            , { .converged = [] (double b, double c, double fb, double)
                {
                    return fb == 0 or fabs (b - c) < 1e-8;
                }
              }
        );
        CHECK(fabs (x - target1) < 1e-8);
            auto const
        y = brent (
              cases[0].f
            , 0.
            , 10.
            , { .converged = make_brent_converged (1e-6) }
        );
        CHECK(fabs (y - target1) <= 1e-6);
    }
    SUBCASE("brent with a convergence test never met")
    {
            auto const
        [ x, info ] = brent (
              cases[0].f
            , 0.
            , 10.
            , { .converged = [] (double, double, double, double)
                {
                    return false;
                }
              }
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.evaluation_count == 2000 + 2);
        CHECK(std::isfinite (x));
        CHECK(fabs (x - target1) <= 1e-14);
        CHECK_THROWS_AS(
              brent (
                  cases[0].f
                , 0.
                , 10.
                , { .converged = [] (double, double, double, double)
                    {
                        return false;
                    }
                  }
              )
            , brent_no_convergence_e <double>
        );
    }
    SUBCASE("brent with too few iterations")
    {
        CHECK_THROWS_AS(
              brent (cases[0].f, 0., 10., { .maximum_iterations = 1 })
            , brent_no_convergence_e <double>
        );
            auto const
        [ x, info ] = brent (
              cases[0].f
            , 0.
            , 10.
            , { .maximum_iterations = 3 }
            , info::convergence
        );
        CHECK(not info.converged);
        CHECK(info.convergence.size () == 4);
    }
    SUBCASE("brent without a sign change")
    {
        CHECK_THROWS_AS(
              brent (f1, 0.0, 0.1)
            , brent_no_sign_change_e <double, double>
        );
            auto const
        [ x, info ] = brent (f1, 0.0, 0.1, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.no_sign_change);
        CHECK(info.evaluation_count == 2);
    }
    SUBCASE("brent with a function that throws")
    {
        CHECK_THROWS_AS(brent (f3, 0.0, 0.1), int);
            auto const
        [ x, info ] = brent (f3, 0.0, 0.1, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.function_threw);
        CHECK(info.evaluation_count == 1);
    }
    SUBCASE("brent in float")
    {
            auto const
        x = brent ([] (float y) { return y * y - 2.f; }, 0.f, 2.f);
        static_assert (std::same_as <decltype (x), float const>);
        CHECK(
               fabs (x - std::sqrt (2.f))
            <= 4 * std::numeric_limits <float>::epsilon () * std::sqrt (2.f)
        );
    }
}
// -----------------------------------------------------------------------------
// The exception thrown by call, if of type Exception.
    template <class Exception>
    std::optional <Exception>
caught (auto const& call)
{
    try
    {
        call ();
    }
    catch (Exception const& e)
    {
        return e;
    }
    return std::nullopt;
}
// -----------------------------------------------------------------------------
    namespace
{
    struct
bracketed_newton_case_t
{
        char const*
    name;
        double
    (*f) (double);
        double
    (*df) (double);
        double
    guess;
        double
    a;
        double
    b;
        double
    root;
    // The number of iterations measured with the default options (gcc and
    // clang, x86-64): a bound, as for Brent's method.
        int
    max_iterations;
};

    auto const
not_a_number = std::numeric_limits <double>::quiet_NaN ();

// 1 / x - 1.25, with a root at 0.8, undefined (NaN) below 0.5, as a property
// of a phase beyond the limit of its stability.
    double
defined_above_half (double x)
{
    return x < 0.5 ? not_a_number : 1 / x - 1.25;
}
    double
d_defined_above_half (double x)
{
    return -1 / (x * x);
}
} // namespace

// The bracketed Newton doesn't apply to integers (or to duals: it compares
// values).
    template <class Value>
    concept
bracketed_newton_accepts = requires (Value a)
{
    bracketed_newton (
          [] (auto x) { return x - 1; }
        , [] (auto x) { return x / x; }
        , a
        , a
        , a
    );
};
static_assert (bracketed_newton_accepts <double>);
static_assert (bracketed_newton_accepts <float>);
static_assert (not bracketed_newton_accepts <int>);
static_assert (not bracketed_newton_accepts <
    calculisto::automatic_differentiation::dual_t <1>
>);

TEST_CASE("Bracketed Newton")
{
        bracketed_newton_case_t const
    cases[] = {
          { "cos x - x^3"
          , [] (double x) { return cos (x) - x * x * x; }
          , [] (double x) { return -sin (x) - 3 * x * x; }
          , 1., 0., 10., target1, 6 }
        , { "cos x - x"
          , [] (double x) { return cos (x) - x; }
          , [] (double x) { return -sin (x) - 1; }
          , 1., 0., 10., target2, 5 }
        , { "x^3 - 2x - 5"
          , [] (double x) { return x * x * x - 2 * x - 5; }
          , [] (double x) { return 3 * x * x - 2; }
          , 2., 2., 3., 2.0945514815423265, 6 }
        , { "exp x - 2"
          , [] (double x) { return exp (x) - 2; }
          , [] (double x) { return exp (x); }
          , 2., 0., 2., 0.69314718055994531, 6 }
        , { "(x - 1)^3"
          , [] (double x) { return (x - 1) * (x - 1) * (x - 1); }
          , [] (double x) { return 3 * (x - 1) * (x - 1); }
          , 0.1, 0., 3., 1., 88 }
        , { "x^9"
          , [] (double x) { return pow (x, 9.); }
          , [] (double x) { return 9 * pow (x, 8.); }
          , 1., -1., 4., 0., 256 }
        , { "atan x"
          , [] (double x) { return atan (x); }
          , [] (double x) { return 1 / (1 + x * x); }
          , 5., -1., 1e3, 0., 7 }
        , { "x^3"
          , [] (double x) { return x * x * x; }
          , [] (double x) { return 3 * x * x; }
          , 1., -1., 2., 0., 1224 }
    };
    SUBCASE("bracketed newton finds the roots")
    {
        for (auto const& c: cases)
        {
                std::string const
            name = c.name;
            CAPTURE(name);
                auto
            count = 0;
                auto const
            [ x, info ] = bracketed_newton (
                  counting_t { c.f, &count }
                , c.df
                , c.guess
                , c.a
                , c.b
                , {}
                , info::evaluations
            );
            CHECK(info.converged);
            // Within 4 epsilon relative of the root, or a root of f in
            // floating point (x^9 and x^3 underflow near 0).
            CHECK((
                   c.f (x) == 0
                or fabs (x - c.root)
                   <= 4 * std::numeric_limits <double>::epsilon ()
                      * fabs (c.root)
            ));
            CHECK(info.evaluation_count == count);
            CHECK(count - 2 <= c.max_iterations);
        }
    }
    SUBCASE("bracketed newton evaluates f in the bracket only")
    {
        for (auto const& c: cases)
        {
                std::string const
            name = c.name;
            CAPTURE(name);
                auto const
            [ x, info ] = bracketed_newton (
                  c.f
                , c.df
                , c.guess
                , c.a
                , c.b
                , {}
                , info::convergence
            );
            CHECK(info.converged);
            for (auto const& [ point, f, df ]: info.convergence)
            {
                CAPTURE(point);
                CHECK(c.a <= point);
                CHECK(point <= c.b);
                CHECK(f == c.f (point));
                // Not called where f is zero.
                CHECK((
                       (f == 0 and std::isnan (df))
                    or df == c.df (point)
                ));
            }
        }
        // From 5, Newton's own steps leave for ever larger values, until the
        // derivative underflows.
        CHECK_THROWS_AS(
              newton (cases[6].f, cases[6].df, 5.)
            , newton_zero_derivative_e <double>
        );
    }
    SUBCASE("bracketed newton returns a point of the bracket")
    {
        // Even with a test met at once, by a Newton step out of the bracket.
            auto const
        x = bracketed_newton (
              cases[6].f
            , cases[6].df
            , 5.
            , -1.
            , 1e3
            , { .converged = [] (double, double, double, double)
                {
                    return true;
                }
              }
        );
        CHECK(-1. <= x);
        CHECK(x <= 1e3);
    }
    SUBCASE("bracketed newton with a wrong derivative")
    {
        // A third of the derivative: Newton's steps overshoot, and bisections
        // follow.
            auto const
        [ x, info ] = bracketed_newton (
              [] (double y) { return y * y * y - 0.5; }
            , [] (double y) { return y * y; }
            , 0.3
            , 0.
            , 2.
            , {}
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(within_ulps (x, std::cbrt (0.5), 4));
    }
    SUBCASE("bracketed newton bisects where the derivative is zero")
    {
        // Everywhere: bisections only, until f (x) == 0.
            auto const
        [ x, info ] = bracketed_newton (
              [] (double y) { return y - 1. / 3; }
            , [] (double) { return 0.; }
            , 0.5
            , 0.
            , 1.
            , {}
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(x == 1. / 3);
        // At the initial guess only.
        CHECK(
               bracketed_newton (
                  [] (double y) { return y * y * y - 1; }
                , [] (double y) { return 3 * y * y; }
                , 0.
                , -1.
                , 2.
               )
            == 1.
        );
    }
    SUBCASE("bracketed newton stops at consecutive values")
    {
        // f jumps from -1 to 2 after 1 / 3 (rounded): it has no zero. The
        // derivative, zero, forces bisections.
            auto const
        third = 1. / 3;
            auto const
        f = [=] (double y) { return y <= third ? -1. : 2.; };
            auto const
        [ x, info ] = bracketed_newton (
              f
            , [] (double) { return 0.; }
            , 0.5
            , 0.
            , 1.
            , {}
            , info::convergence
        );
        CHECK(info.converged);
        // The end where |f| is smaller.
        CHECK(x == third);
        CHECK(info.convergence.size () < 60);
    }
    SUBCASE("bracketed newton near a root at 0")
    {
        CHECK(
               bracketed_newton (
                  [] (double y) { return sin (y); }
                , [] (double y) { return cos (y); }
                , 0.5
                , -1.
                , 1.3
               )
            == 0.
        );
        // In the noise of f: without a scale, Newton's test is never met
        // there, but the bracket shrinks to consecutive values within the
        // noise; with a scale, Newton's test stops it sooner.
            auto const
        noisy = [] (double y) { return y + noise (y); };
            auto const
        one = [] (double) { return 1.; };
        for (auto const x0: { 1., -0.7, 1e-3 })
        {
            CAPTURE(x0);
                auto const
            [ x, info ] = bracketed_newton (
                  noisy
                , one
                , x0
                , -1.
                , 4e5
                , {}
                , info::evaluations
            );
            CHECK(info.converged);
            CHECK(fabs (x) <= 3e-12);
                auto const
            [ x_scaled, info_scaled ] = bracketed_newton (
                  noisy
                , one
                , x0
                , -1.
                , 4e5
                , { .scale = 1e-3 }
                , info::evaluations
            );
            CHECK(info_scaled.converged);
            CHECK(fabs (x_scaled) <= 3e-12);
            CHECK(info_scaled.evaluation_count < info.evaluation_count);
        }
    }
    SUBCASE("bracketed newton returns a root at an end")
    {
        for (auto const end: { -1., 1. })
        {
                auto const
            [ x, info ] = bracketed_newton (
                  [=] (double y) { return y - end; }
                , [] (double) { return 1.; }
                , 0.5
                , -1.
                , 1.
                , {}
                , info::evaluations
            );
            CHECK(x == end);
            CHECK(info.converged);
            CHECK(info.evaluation_count == 2);
        }
    }
    SUBCASE("bracketed newton starts at the midpoint")
    {
        for (auto const x0: { -2., -1., 3., not_a_number })
        {
            CAPTURE(x0);
                auto const
            [ x, info ] = bracketed_newton (
                  cases[1].f
                , cases[1].df
                , x0
                , -1.
                , 3.
                , {}
                , info::convergence
            );
            CHECK(info.converged);
            CHECK(std::get <0> (info.convergence.front ()) == 1.);
        }
    }
    SUBCASE("bracketed newton where f is undefined at an end")
    {
        // From a guess where f is undefined.
            auto const
        [ x, info ] = bracketed_newton (
              defined_above_half
            , d_defined_above_half
            , 0.25
            , 0.
            , 2.
            , {}
            , info::convergence
        );
        CHECK(info.converged);
        CHECK(within_ulps (x, 0.8, 4));
            auto
        undefined_points = 0;
        for (auto const& [ point, f, df ]: info.convergence)
        {
            if (std::isnan (f))
            {
                ++undefined_points;
                CHECK(point < 0.5);
                CHECK(std::isnan (df));
            }
        }
        CHECK(undefined_points > 0);
        // The mirror image: undefined at the upper end.
            auto const
        y = bracketed_newton (
              [] (double z) { return defined_above_half (-z); }
            , [] (double z) { return -d_defined_above_half (-z); }
            , -1.5
            , -2.
            , 0.
        );
        CHECK(within_ulps (y, -0.8, 4));
    }
    SUBCASE("bracketed newton without a sign change")
    {
            auto const
        square = [] (double y) { return y * y + 1; };
            auto const
        d_square = [] (double y) { return 2 * y; };
        CHECK_THROWS_AS(
              bracketed_newton (square, d_square, 0.5, -1., 2.)
            , bracketed_newton_no_sign_change_e <double, double>
        );
            auto const
        [ x, info ] = bracketed_newton (
              square
            , d_square
            , 0.5
            , -1.
            , 2.
            , {}
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.no_sign_change);
        CHECK(info.evaluation_count == 2);
        // Undefined at both ends.
            auto const
        [ x_nan, info_nan ] = bracketed_newton (
              [] (double) { return not_a_number; }
            , [] (double) { return 1.; }
            , 0.5
            , -1.
            , 2.
            , {}
            , info::evaluations
        );
        CHECK(not info_nan.converged);
        CHECK(info_nan.no_sign_change);
        CHECK(info_nan.evaluation_count == 2);
    }
    SUBCASE("bracketed newton without a sign change where f is defined")
    {
        // Positive where defined: the bracket shrinks onto 0.5.
            auto const
        [ x_positive, info_positive ] = bracketed_newton (
              [] (double y) { return y < 0.5 ? not_a_number : 1 / y + 0.25; }
            , d_defined_above_half
            , 1.5
            , 0.
            , 2.
            , {}
            , info::evaluations
        );
        CHECK(not info_positive.converged);
        CHECK(info_positive.no_sign_change);
        // A double root, which Newton's method approaches from one side: it
        // converges before f changes sign.
            auto const
        [ x, info ] = bracketed_newton (
              [] (double y)
              {
                  return y < 0.5 ? not_a_number : (y - 1) * (y - 1);
              }
            , [] (double y) { return 2 * (y - 1); }
            , 1.5
            , 0.
            , 2.
            , {}
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.no_sign_change);
    }
    SUBCASE("bracketed newton where f is NaN inside the bracket")
    {
            auto const
        holed = [] (double y)
        {
            return fabs (y - 0.7) < 0.1 ? not_a_number : y - 1;
        };
            auto const
        one = [] (double) { return 1.; };
        CHECK_THROWS_AS(
              bracketed_newton (holed, one, 0.7, 0., 2.)
            , bracketed_newton_undefined_e <double>
        );
            auto const
        [ x, info ] = bracketed_newton (
              holed
            , one
            , 0.7
            , 0.
            , 2.
            , {}
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.undefined);
        CHECK(info.evaluation_count == 3);
    }
    SUBCASE("bracketed newton calls the derivative after the function")
    {
        // As a function computing what its derivative needs.
            auto
        last = not_a_number;
            auto
        mismatches = 0;
            auto const
        f = [&] (double y)
        {
            last = y;
            return defined_above_half (y);
        };
            auto const
        df = [&] (double y)
        {
            if (y != last or std::isnan (defined_above_half (y)))
            {
                ++mismatches;
            }
            return d_defined_above_half (y);
        };
        CHECK(within_ulps (bracketed_newton (f, df, 1.5, 0., 2.), 0.8, 4));
        CHECK(mismatches == 0);
        // Not where f is zero: the root is returned at once.
            auto const
        [ x, info ] = bracketed_newton (
              [] (double y) { return y - 0.25; }
            , [] (double y) { return y == 0.25 ? not_a_number : 1.; }
            , 0.5
            , 0.
            , 1.
            , {}
            , info::convergence
        );
        CHECK(x == 0.25);
        CHECK(info.convergence.size () == 2);
        CHECK(std::isnan (std::get <2> (info.convergence.back ())));
    }
    SUBCASE("bracketed newton with a function that throws")
    {
        CHECK_THROWS_AS(bracketed_newton (f3, df1, 0.5, 0., 1.), int);
            auto const
        [ x, info ] = bracketed_newton (
              f3
            , df1
            , 0.5
            , 0.
            , 1.
            , {}
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.function_threw);
        CHECK(info.evaluation_count == 1);
    }
    SUBCASE("bracketed newton with a derivative that throws")
    {
            auto const
        f = [] (double y) { return y - 0.25; };
        CHECK_THROWS_AS(bracketed_newton (f, df4, 0.5, 0., 1.), int);
            auto const
        [ x, info ] = bracketed_newton (
              f
            , df4
            , 0.5
            , 0.
            , 1.
            , {}
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.derivative_threw);
        CHECK(info.evaluation_count == 3);
    }
    SUBCASE("bracketed newton with too few iterations")
    {
        CHECK_THROWS_AS(
              bracketed_newton (
                  cases[0].f
                , cases[0].df
                , 1.
                , 0.
                , 10.
                , { .maximum_iterations = 1 }
              )
            , bracketed_newton_no_convergence_e <double>
        );
            auto const
        [ x, info ] = bracketed_newton (
              cases[0].f
            , cases[0].df
            , 1.
            , 0.
            , 10.
            , { .maximum_iterations = 3 }
            , info::convergence
        );
        CHECK(not info.converged);
        CHECK(info.convergence.size () == 3);
    }
    SUBCASE("bracketed newton with a custom convergence test")
    {
            auto const
        x = bracketed_newton (
              cases[0].f
            , cases[0].df
            , 1.
            , 0.
            , 10.
            , { .converged = cvg1 }
        );
        CHECK(fabs (x - target1) < 1e-12);
        // Never met: the bracket shrinks to consecutive values.
            auto const
        [ y, info ] = bracketed_newton (
              cases[0].f
            , cases[0].df
            , 1.
            , 0.
            , 10.
            , { .converged = [] (double, double, double, double)
                {
                    return false;
                }
              }
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(within_ulps (y, target1, 4));
    }
    SUBCASE("bracketed newton's options")
    {
        // The default test is Newton's, with the scale of the options.
            bracketed_newton_options_t <double, double> const
        options { .scale = 1. };
            auto const
        newton_converged = make_newton_converged (1.);
        for (auto const step: { 0x1p-52, 0x1p-51 })
        {
            CHECK(
                   options.converged (step, 0., 1., 1.)
                == newton_converged (step, 0., 1., 1.)
            );
        }
        CHECK(options.converged (0x1p-52, 0., 1., 1.));
        CHECK(not options.converged (0x1p-51, 0., 1., 1.));
    }
    SUBCASE("bracketed newton in float")
    {
            auto const
        x = bracketed_newton (
              [] (float y) { return y * y - 2.f; }
            , [] (float y) { return 2 * y; }
            , 1.f
            , 0.f
            , 2.f
        );
        static_assert (std::same_as <decltype (x), float const>);
        CHECK(within_ulps (x, std::sqrt (2.f), 1));
    }
}
// -----------------------------------------------------------------------------
// A custom convergence test of the multidimensional methods: a relative
// change of at most 1e-6. Newton's method converging quadratically, it stops
// one step before the default test.
    bool
custom_cvg (
      std::array <double, 2> const& current
    , std::array <double, 2> const& previous
    , std::array <double, 2> const& /* before_previous */
    , std::array <double, 2> const& result
){
        auto const
    change = std::hypot (
          previous[0] - current[0]
        , previous[1] - current[1]
    );
        auto const
    relative_change = change / std::hypot (current[0], current[1]);
    return
           relative_change < 1e-6
        or (result[0] == 0 and result[1] == 0)
    ;
}

TEST_CASE("Multidimensional Newton with automatic differentiation")
{
    // As in one dimension, the rounding of f made the iterates cycle, and the
    // previous default test was never met.
    SUBCASE("newton converges despite the rounding of f")
    {
            volatile double
        opaque_c = 0x1.883126e978d5p+0;
            volatile double
        opaque_d = 0x1.82de00d1b7176p+0;
            double const
        c = opaque_c;
            double const
        d = opaque_d;
            auto const
        [ x, info ] = newton (
              [=] <class T> (std::array <T, 2> const& y)
              {
                  return std::array { exp (y[0]) - c, exp (y[1]) - d };
              }
            , std::array { 0., 0. }
            , {}
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(
               fabs (x[0] - std::log (c))
            <= 4 * std::numeric_limits <double>::epsilon () * std::log (c)
        );
        CHECK(
               fabs (x[1] - std::log (d))
            <= 4 * std::numeric_limits <double>::epsilon () * std::log (d)
        );
    }
        auto
    mf = [] <class T> (std::array <T, 2> const& x)
    {
            auto
        r = std::array <T, 2> {};
            auto const&
        b = x[0];
            auto const&
        h = x[1];
        r[0] = 2272000 / h / b + 2 * b + 5
             + (h + b + 10) * (-2272000 / h / b / b + 2);
        r[1] = 2272000 / h / b + 2 * b + 5
             - (h + b + 10) * (2272000 / h / h / b);
        return r;
    };
        auto
    mg = [] <class T> (std::array <T, 2> const& x)
    {
            auto
        r = std::array <T, 2> {};
            auto const&
        X = x[0];
            auto const&
        Y = x[1];
            constexpr auto
        a = 1.;
            constexpr auto
        b = 10.;
        r[0] = a * (1 - X);
        r[1] = b * (Y - X * X);
        return r;
    };
    SUBCASE("newton")
    {
            auto const
        x0 = std::array { 100., 100. };
            auto
        r = newton <2> (mf, x0);
        CHECK(within_ulps (r[0], mf_root[0], 4));
        CHECK(within_ulps (r[1], mf_root[1], 8));
            auto const
        y0 = std::array { -10., -5. };
            auto
        s = newton <2> (mg, y0);
        CHECK(within_ulps (s[0], 1., 4));
        CHECK(within_ulps (s[1], 1., 4));
    }
    SUBCASE("newton with custom convergence criterion")
    {
            auto
        r = newton <2> (
              mf
            , std::array { 100., 100. }
            , { .converged = custom_cvg }
        );
        CHECK(within_ulps (r[0], mf_root[0], 4));
        CHECK(within_ulps (r[1], mf_root[1], 8));
    }
    SUBCASE("newton with info (evaluation count)")
    {
            auto
        calls = 0;
            auto const
        [ result, info ] = newton (
              [&] (auto const& x) { ++calls; return mf (x); }
            , std::array { 100., 100. }
            , { /*default options*/ }
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(calls > 1);
        CHECK(info.evaluation_count == calls);
    }
    // Newton's method converges quadratically near the root: a wrong
    // derivative makes it slower (e.g. a wrong Jacobian took 14 evaluations
    // instead of 7 for mf1). The bounds are the counts measured with gcc and
    // clang on x86-64; the count may vary with the rounding (e.g. with FMA
    // contraction), hence a bound rather than an equality.
    SUBCASE("newton evaluation count")
    {
            auto const
        x0 = std::array { 100., 100. };
            auto const
        [ r, info_r ] = newton (mf, x0, {}, info::evaluations);
        CHECK(info_r.converged);
        CHECK(info_r.evaluation_count <= 7);
            auto const
        y0 = std::array { -10., -5. };
            auto const
        [ s, info_s ] = newton (mg, y0, {}, info::evaluations);
        CHECK(info_s.converged);
        CHECK(info_s.evaluation_count <= 3);
    }
    SUBCASE("newton with the size deduced")
    {
            auto
        r = newton (mf, std::array { 100., 100. });
        CHECK(within_ulps (r[0], mf_root[0], 4));
        CHECK(within_ulps (r[1], mf_root[1], 8));
    }
    // Linear systems, whose solution Newton's method finds in one step, with
    // dyadic values for which every operation is exact.
    SUBCASE("newton linear system with a zero pivot")
    {
        // A zero in the top left corner: requires pivoting.
            auto
        f = [] <class T> (std::array <T, 3> const& x)
        {
            return std::array <T, 3> {
                  2. * x[1] + x[2] + 3.5
                , x[0] + x[1] + 1.
                , 4. * x[0] + 2. * x[2] - 5.
            };
        };
            auto const
        origin = std::array { 0., 0., 0. };
            auto const
        [ result, info ] = newton (f, origin, {}, info::evaluations);
        CHECK(result == std::array { 1., -2., 0.5 });
        CHECK(info.converged);
        CHECK(info.evaluation_count == 2);
    }
    SUBCASE("newton linear system with a tiny pivot")
    {
        // Without choosing the largest pivot, the first step gives
        // x[0] = 0 instead of 1.
            auto
        f = [] <class T> (std::array <T, 2> const& x)
        {
            return std::array <T, 2> {
                  1e-20 * x[0] + x[1] - 1.
                , x[0] + x[1] - 2.
            };
        };
            auto const
        origin = std::array { 0., 0. };
            auto const
        [ result, info ] = newton (f, origin, {}, info::evaluations);
        CHECK(result == std::array { 1., 1. });
        CHECK(info.converged);
        CHECK(info.evaluation_count == 2);
    }
    SUBCASE("newton singular jacobian")
    {
            auto
        f = [] <class T> (std::array <T, 2> const& x)
        {
            return std::array <T, 2> {
                  x[0] + 2. * x[1] - 1.
                , 2. * x[0] + 4. * x[1] - 3.
            };
        };
        CHECK_THROWS_AS(
              newton (f, std::array { 0., 0. })
            , newton_zero_derivative_e <std::array <double, 2>>
        );
            auto const
        origin = std::array { 0., 0. };
            auto const
        [ result, info ] = newton (f, origin, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.zero_derivative);
        CHECK(result == std::array { 0., 0. });
    }
    SUBCASE("newton with a function that throws")
    {
            auto const
        throws = [] <class T> (std::array <T, 2> const&) -> std::array <T, 2>
        {
            throw 1;
        };
            auto const
        origin = std::array { 0., 0. };
        CHECK_THROWS_AS(newton (throws, origin), int);
            auto const
        [ result, info ] = newton (throws, origin, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.function_threw);
        CHECK(not info.zero_derivative);
        CHECK(info.evaluation_count == 1);
        CHECK(result == origin);
    }
    SUBCASE("newton with too few iterations")
    {
            auto const
        x0 = std::array { 100., 100. };
        CHECK_THROWS_AS(
              newton (mf, x0, { .maximum_iterations = 3 })
            , newton_no_convergence_e <std::array <double, 2>>
        );
            auto const
        [ result, info ] = newton (
              mf
            , x0
            , { .maximum_iterations = 3 }
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(not info.function_threw);
        CHECK(info.evaluation_count == 3);
    }
    SUBCASE("newton with info (convergence)")
    {
            auto const
        x0 = std::array { 100., 100. };
            auto const
        [ r, info_r ] = newton (mf, x0, {}, info::evaluations);
            auto const
        [ s, info_s ] = newton (mf, x0, {}, info::convergence);
        CHECK(info_s.converged);
        CHECK(s == r);
        // One entry per evaluation: the point, and f and the Jacobian
        // matrix there.
        CHECK(
               info_s.convergence.size ()
            == static_cast <std::size_t> (info_r.evaluation_count)
        );
        CHECK(std::get <0> (info_s.convergence.front ()) == x0);
            using
        calculisto::automatic_differentiation::independent_variable;
        for (auto const& [x, f, j]: info_s.convergence)
        {
                auto const
            f_df = mf (std::array {
                  independent_variable <2> (x[0], 0)
                , independent_variable <2> (x[1], 1)
            });
            CHECK(f == std::array { f_df[0].value, f_df[1].value });
            CHECK(j[0] == f_df[0].differentials);
            CHECK(j[1] == f_df[1].differentials);
        }
    }

}
// -----------------------------------------------------------------------------
TEST_CASE("Multidimensional Newton with jacobian")
{
    // As in one dimension, the rounding of f made the iterates cycle, and the
    // previous default test was never met.
    SUBCASE("newton converges despite the rounding of f")
    {
            volatile double
        opaque_c = 0x1.883126e978d5p+0;
            volatile double
        opaque_d = 0x1.82de00d1b7176p+0;
            double const
        c = opaque_c;
            double const
        d = opaque_d;
            auto const
        [ x, info ] = newton (
              [=] <class T> (std::array <T, 2> const& y)
              {
                  return std::array { exp (y[0]) - c, exp (y[1]) - d };
              }
            , [] (std::array <double, 2> const& y)
              {
                  return jacobian_t <double, 2> {{
                        { exp (y[0]), 0. }
                      , { 0., exp (y[1]) }
                  }};
              }
            , std::array { 0., 0. }
            , {}
            , info::evaluations
        );
        CHECK(info.converged);
        CHECK(
               fabs (x[0] - std::log (c))
            <= 4 * std::numeric_limits <double>::epsilon () * std::log (c)
        );
        CHECK(
               fabs (x[1] - std::log (d))
            <= 4 * std::numeric_limits <double>::epsilon () * std::log (d)
        );
    }
        auto
    mf1 = [] <class T> (std::array <T, 2> const& x)
    {
            auto
        r = std::array <T, 2> {};
            auto const&
        b = x[0];
            auto const&
        h = x[1];
        r[0] = 2 * h + 4 * b + 25 - 2272000 / b / b - 10 * 2272000 / h / b / b;
        r[1] = 2 * b + 5 - 2272000 / h / h - 10 * 2272000 / h / h / b;
        return r;
    };
        auto
    mj1 = [] <class T> (std::array <T, 2> const& x)
    {
            auto
        r = jacobian_t <T, 2> {};
            auto const&
        b = x[0];
            auto const&
        h = x[1];
        r[0][0] = 4 + 2 * 2272000 / b / b / b + 20 * 2272000 / (h * b * b * b);
        r[1][1] = 2 * 2272000 * (b + 10) / (h * h * h * b);
        r[0][1] = 2 + 10 * 2272000 / (h * h * b * b);
        r[1][0] = r[0][1];
        return r;
    };
        auto
    mf2 = [] <class T> (std::array <T, 2> const& x)
    {
            auto
        r = std::array <T, 2> {};
            auto const&
        X = x[0];
            auto const&
        Y = x[1];
            constexpr auto
        a = 1.;
            constexpr auto
        b = 10.;
        r[0] = a * (1 - X);
        r[1] = b * (Y - X * X);
        return r;
    };
        auto
    mj2 = [] <class T> (std::array <T, 2> const& x)
    {
            auto
        r = jacobian_t <T, 2> {};
            auto const&
        X = x[0];
            constexpr auto
        a = 1.;
            constexpr auto
        b = 10.;
        r[0][0] = -a;
        r[1][1] = b;
        r[0][1] = 0;
        r[1][0] = -2 * b * X;
        return r;
    };
        auto const
    x0 = std::array { 100., 100. };
    SUBCASE("newton")
    {
            auto
        r = newton <2> (mf1, mj1, x0);
        CHECK(within_ulps (r[0], mf_root[0], 4));
        CHECK(within_ulps (r[1], mf_root[1], 8));
            auto const
        y0 = std::array { -10., -5. };
            auto
        s = newton <2> (mf2, mj2, y0);
        CHECK(within_ulps (s[0], 1., 4));
        CHECK(within_ulps (s[1], 1., 4));
    }
    SUBCASE("newton with custom convergence criterion")
    {
            auto
        r = newton <2> (mf1, mj1, x0, { .converged = custom_cvg });
        CHECK(within_ulps (r[0], mf_root[0], 4));
        CHECK(within_ulps (r[1], mf_root[1], 8));
    }
    // Newton's method converges quadratically near the root: a wrong
    // derivative makes it slower (e.g. a wrong Jacobian took 14 evaluations
    // instead of 7 for mf1). The bounds are the counts measured with gcc and
    // clang on x86-64; the count may vary with the rounding (e.g. with FMA
    // contraction), hence a bound rather than an equality.
    SUBCASE("newton evaluation count")
    {
            auto const
        [ r, info_r ] = newton (mf1, mj1, x0, {}, info::evaluations);
        CHECK(info_r.converged);
        CHECK(info_r.evaluation_count <= 7);
            auto const
        y0 = std::array { -10., -5. };
            auto const
        [ s, info_s ] = newton (mf2, mj2, y0, {}, info::evaluations);
        CHECK(info_s.converged);
        CHECK(info_s.evaluation_count <= 3);
    }
    SUBCASE("newton with the size deduced")
    {
            auto
        r = newton (mf1, mj1, x0);
        CHECK(within_ulps (r[0], mf_root[0], 4));
        CHECK(within_ulps (r[1], mf_root[1], 8));
    }
    // Linear systems, whose solution Newton's method finds in one step, with
    // dyadic values for which every operation is exact.
    SUBCASE("newton linear system with a zero pivot")
    {
        // A zero in the top left corner: requires pivoting.
            auto
        f = [] (std::array <double, 3> const& x)
        {
            return std::array {
                  2. * x[1] + x[2] + 3.5
                , x[0] + x[1] + 1.
                , 4. * x[0] + 2. * x[2] - 5.
            };
        };
            auto
        j = [] (std::array <double, 3> const&)
        {
            return jacobian_t <double, 3> {{
                  { 0., 2., 1. }
                , { 1., 1., 0. }
                , { 4., 0., 2. }
            }};
        };
            auto const
        origin = std::array { 0., 0., 0. };
            auto const
        [ result, info ] = newton (f, j, origin, {}, info::evaluations);
        CHECK(result == std::array { 1., -2., 0.5 });
        CHECK(info.converged);
        CHECK(info.evaluation_count == 2);
    }
    SUBCASE("newton linear system with a tiny pivot")
    {
        // Without choosing the largest pivot, the first step gives
        // x[0] = 0 instead of 1.
            auto
        f = [] (std::array <double, 2> const& x)
        {
            return std::array {
                  1e-20 * x[0] + x[1] - 1.
                , x[0] + x[1] - 2.
            };
        };
            auto
        j = [] (std::array <double, 2> const&)
        {
            return jacobian_t <double, 2> {{ { 1e-20, 1. }, { 1., 1. } }};
        };
            auto const
        origin = std::array { 0., 0. };
            auto const
        [ result, info ] = newton (f, j, origin, {}, info::evaluations);
        CHECK(result == std::array { 1., 1. });
        CHECK(info.converged);
        CHECK(info.evaluation_count == 2);
    }
    SUBCASE("newton singular jacobian")
    {
            auto
        f = [] (std::array <double, 2> const& x)
        {
            return std::array {
                  x[0] + 2. * x[1] - 1.
                , 2. * x[0] + 4. * x[1] - 3.
            };
        };
            auto
        j = [] (std::array <double, 2> const&)
        {
            return jacobian_t <double, 2> {{ { 1., 2. }, { 2., 4. } }};
        };
        CHECK_THROWS_AS(
              newton (f, j, std::array { 0., 0. })
            , newton_zero_derivative_e <std::array <double, 2>>
        );
            auto const
        origin = std::array { 0., 0. };
            auto const
        [ result, info ] = newton (f, j, origin, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.zero_derivative);
        CHECK(result == std::array { 0., 0. });
    }
    SUBCASE("newton with a function or a jacobian that throws")
    {
            auto const
        throws = [] (std::array <double, 2> const&) -> std::array <double, 2>
        {
            throw 1;
        };
            auto const
        throws_j = [] (std::array <double, 2> const&) -> jacobian_t <double, 2>
        {
            throw 2;
        };
        CHECK_THROWS_AS(newton (throws, mj1, x0), int);
        CHECK_THROWS_AS(newton (mf1, throws_j, x0), int);
            auto const
        [ result, info ] = newton (throws, mj1, x0, {}, info::evaluations);
        CHECK(not info.converged);
        CHECK(info.function_threw);
        CHECK(not info.derivative_threw);
        CHECK(info.evaluation_count == 1);
        CHECK(result == x0);
            auto const
        [ result_j, info_j ] = newton (
              mf1
            , throws_j
            , x0
            , {}
            , info::evaluations
        );
        CHECK(not info_j.converged);
        CHECK(not info_j.function_threw);
        CHECK(info_j.derivative_threw);
        CHECK(info_j.evaluation_count == 1);
        CHECK(result_j == x0);
    }
    SUBCASE("newton with too few iterations")
    {
        CHECK_THROWS_AS(
              newton (mf1, mj1, x0, { .maximum_iterations = 3 })
            , newton_no_convergence_e <std::array <double, 2>>
        );
            auto const
        [ result, info ] = newton (
              mf1
            , mj1
            , x0
            , { .maximum_iterations = 3 }
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(not info.function_threw);
        CHECK(not info.derivative_threw);
        CHECK(info.evaluation_count == 3);
    }
    SUBCASE("newton with info (convergence)")
    {
            auto const
        [ r, info_r ] = newton (mf1, mj1, x0, {}, info::evaluations);
            auto const
        [ s, info_s ] = newton (mf1, mj1, x0, {}, info::convergence);
        CHECK(info_s.converged);
        CHECK(s == r);
        // One entry per evaluation: the point, and f and the Jacobian
        // matrix there.
        CHECK(
               info_s.convergence.size ()
            == static_cast <std::size_t> (info_r.evaluation_count)
        );
        CHECK(std::get <0> (info_s.convergence.front ()) == x0);
        for (auto const& [x, f, j]: info_s.convergence)
        {
            CHECK(f == mf1 (x));
            CHECK(j == mj1 (x));
        }
    }

}

TEST_CASE("Exceptions")
{
        using
    vector = std::array <double, 2>;
        auto const
    zero = [] (auto) { return 0.; };
    // No real root: Newton's method wanders.
        auto const
    no_root = [] (auto const& x) { return x * x + 1.; };
        auto const
    d_no_root = [] (double x) { return 2 * x; };
        auto const
    no_root_2 = [] (auto const& x)
    {
        return std::array { x[0] * x[0] + 1., x[1] * x[1] + 1. };
    };
        auto const
    no_root_2_values = [&] (vector const& x) { return no_root_2 (x); };
        auto const
    d_no_root_2 = [] (vector const& x)
    {
        return jacobian_t <double, 2> {{ { 2 * x[0], 0. }, { 0., 2 * x[1] } }};
    };
        auto const
    singular = [] (vector const&)
    {
        return jacobian_t <double, 2> {{ { 1., 2. }, { 2., 4. } }};
    };
        auto const
    linear_2 = [] (auto const& x)
    {
        return std::array { x[0] + 2 * x[1], 2 * x[0] + 4 * x[1] };
    };
        auto const
    linear_2_values = [&] (vector const& x) { return linear_2 (x); };
    SUBCASE("newton: no convergence")
    {
            auto const
        options = newton_options_t <double, double, double> {
            .maximum_iterations = 3
        };
            auto const
        message = "newton: no convergence in 3 iterations";
        CHECK_THROWS_WITH_AS(
              newton (no_root, d_no_root, 0.5, options)
            , message
            , std::runtime_error
        );
        CHECK_THROWS_WITH_AS(
              newton (no_root, 0.5, options)
            , message
            , std::runtime_error
        );
            auto const
        e = caught <newton_no_convergence_e <double>> (
            [&] { newton (no_root, d_no_root, 0.5, options); }
        );
        REQUIRE(e);
        CHECK(e->last_iterate == newton (
              no_root
            , d_no_root
            , 0.5
            , options
            , info::evaluations
        ).first);
            auto const
        e_dual = caught <newton_no_convergence_e <double>> (
            [&] { newton (no_root, 0.5, options); }
        );
        REQUIRE(e_dual);
        CHECK(e_dual->last_iterate
            == newton (no_root, 0.5, options, info::evaluations).first
        );
    }
    SUBCASE("newton: zero derivative")
    {
        CHECK_THROWS_WITH_AS(
              newton (no_root, zero, 0.5)
            , "newton: the derivative is zero"
            , std::runtime_error
        );
        CHECK_THROWS_WITH_AS(
              newton (no_root, 0.)
            , "newton: the derivative is zero"
            , std::runtime_error
        );
            auto const
        e = caught <newton_zero_derivative_e <double>> (
            [&] { newton (no_root, zero, 0.5); }
        );
        REQUIRE(e);
        CHECK(e->point == 0.5);
            auto const
        e_dual = caught <newton_zero_derivative_e <double>> (
            [&] { newton (no_root, 0.); }
        );
        REQUIRE(e_dual);
        CHECK(e_dual->point == 0.);
    }
    SUBCASE("multidimensional newton: no convergence")
    {
            auto const
        options = multidimensional_newton_options_t <2, double> {
            .maximum_iterations = 3
        };
            auto const
        x0 = vector { 0.5, 0.25 };
            auto const
        message = "newton: no convergence in 3 iterations";
        CHECK_THROWS_WITH_AS(
              newton (no_root_2_values, d_no_root_2, x0, options)
            , message
            , std::runtime_error
        );
        CHECK_THROWS_WITH_AS(
              newton (no_root_2, x0, options)
            , message
            , std::runtime_error
        );
            auto const
        e = caught <newton_no_convergence_e <vector>> (
            [&] { newton (no_root_2_values, d_no_root_2, x0, options); }
        );
        REQUIRE(e);
        CHECK(e->last_iterate == newton (
              no_root_2_values
            , d_no_root_2
            , x0
            , options
            , info::evaluations
        ).first);
            auto const
        e_dual = caught <newton_no_convergence_e <vector>> (
            [&] { newton (no_root_2, x0, options); }
        );
        REQUIRE(e_dual);
        CHECK(e_dual->last_iterate
            == newton (no_root_2, x0, options, info::evaluations).first
        );
    }
    SUBCASE("multidimensional newton: singular Jacobian matrix")
    {
            auto const
        x0 = vector { 0.5, 0.25 };
            auto const
        message = "newton: the Jacobian matrix is singular";
        CHECK_THROWS_WITH_AS(
              newton (linear_2_values, singular, x0)
            , message
            , std::runtime_error
        );
        CHECK_THROWS_WITH_AS(
              newton (linear_2, x0)
            , message
            , std::runtime_error
        );
            auto const
        e = caught <newton_zero_derivative_e <vector>> (
            [&] { newton (linear_2_values, singular, x0); }
        );
        REQUIRE(e);
        CHECK(e->point == x0);
            auto const
        e_dual = caught <newton_zero_derivative_e <vector>> (
            [&] { newton (linear_2, x0); }
        );
        REQUIRE(e_dual);
        CHECK(e_dual->point == x0);
    }
    SUBCASE("brent: no convergence")
    {
            auto const
        options = brent_options_t <double, double> {
            .maximum_iterations = 3
        };
            auto const
        cube = [] (double x) { return x * x * x - 2; };
        CHECK_THROWS_WITH_AS(
              brent (cube, 0., 3., options)
            , "brent: no convergence in 3 iterations"
            , std::runtime_error
        );
            auto const
        e = caught <brent_no_convergence_e <double>> (
            [&] { brent (cube, 0., 3., options); }
        );
        REQUIRE(e);
            auto const
        last = brent (cube, 0., 3., options, info::convergence)
            .second.convergence.back ();
        CHECK(e->best == std::get <0> (last));
        CHECK(e->other == std::get <1> (last));
        CHECK(e->best != e->other);
    }
    SUBCASE("brent: no sign change")
    {
            auto const
        square = [] (double x) { return x * x + 1; };
        CHECK_THROWS_WITH_AS(
              brent (square, -1., 2.)
            , "brent: f (a) and f (b) have the same sign"
            , std::invalid_argument
        );
            auto const
        e = caught <brent_no_sign_change_e <double, double>> (
            [&] { brent (square, -1., 2.); }
        );
        REQUIRE(e);
        CHECK(e->a == -1.);
        CHECK(e->b == 2.);
        CHECK(e->f_a == 2.);
        CHECK(e->f_b == 5.);
    }
    SUBCASE("bracketed newton: no convergence")
    {
            auto const
        options = bracketed_newton_options_t <double, double> {
            .maximum_iterations = 3
        };
            auto const
        cube = [] (double x) { return x * x * x - 2; };
            auto const
        d_cube = [] (double x) { return 3 * x * x; };
        CHECK_THROWS_WITH_AS(
              bracketed_newton (cube, d_cube, 0.1, 0., 3., options)
            , "bracketed_newton: no convergence in 3 iterations"
            , std::runtime_error
        );
            auto const
        e = caught <bracketed_newton_no_convergence_e <double>> (
            [&] { bracketed_newton (cube, d_cube, 0.1, 0., 3., options); }
        );
        REQUIRE(e);
        // The ends of the bracket: the last points where f is negative and
        // positive.
            auto const
        convergence = bracketed_newton (
              cube
            , d_cube
            , 0.1
            , 0.
            , 3.
            , options
            , info::convergence
        ).second.convergence;
            auto
        negative = 0.;
            auto
        positive = 3.;
        for (auto const& [ x, f, df ]: convergence)
        {
            (f < 0 ? negative : positive) = x;
        }
        CHECK(e->a == negative);
        CHECK(e->b == positive);
        CHECK(e->a != 0.);
        CHECK(e->b != 3.);
    }
    SUBCASE("bracketed newton: no sign change")
    {
            auto const
        square = [] (double x) { return x * x + 1; };
            auto const
        d_square = [] (double x) { return 2 * x; };
        CHECK_THROWS_WITH_AS(
              bracketed_newton (square, d_square, 0.5, -1., 2.)
            , "bracketed_newton: f doesn't change sign between a and b"
            , std::invalid_argument
        );
            auto const
        e = caught <bracketed_newton_no_sign_change_e <double, double>> (
            [&] { bracketed_newton (square, d_square, 0.5, -1., 2.); }
        );
        REQUIRE(e);
        CHECK(e->a == -1.);
        CHECK(e->b == 2.);
        CHECK(e->f_a == 2.);
        CHECK(e->f_b == 5.);
        // Positive where defined: the bracket shrinks onto 0.5.
            auto const
        positive = [] (double y)
        {
            return y < 0.5 ? not_a_number : 1 / y + 0.25;
        };
            auto const
        e_undefined = caught <
            bracketed_newton_no_sign_change_e <double, double>
        > (
            [&]
            {
                bracketed_newton (positive, d_defined_above_half, 1.5, 0., 2.);
            }
        );
        REQUIRE(e_undefined);
        CHECK(e_undefined->a == std::nextafter (0.5, 0.));
        CHECK(e_undefined->b == 0.5);
        CHECK(std::isnan (e_undefined->f_a));
        CHECK(e_undefined->f_b == 2.25);
    }
    SUBCASE("bracketed newton: NaN inside the bracket")
    {
            auto const
        holed = [] (double y)
        {
            return fabs (y - 0.7) < 0.1 ? not_a_number : y - 1;
        };
            auto const
        one = [] (double) { return 1.; };
        CHECK_THROWS_WITH_AS(
              bracketed_newton (holed, one, 0.7, 0., 2.)
            , "bracketed_newton: f is NaN inside the bracket"
            , std::domain_error
        );
            auto const
        e = caught <bracketed_newton_undefined_e <double>> (
            [&] { bracketed_newton (holed, one, 0.75, 0., 2.); }
        );
        REQUIRE(e);
        CHECK(e->point == 0.75);
    }
}
// -----------------------------------------------------------------------------
// Two functions of the optional arguments' interface: the square root, by
// Newton's method from a guess, and the cube root, by Brent's method from a
// bracket (a guess of two values). Each counts the calls of its default
// guess.
    namespace
optional_arguments_test
{
        auto
    default_guesses = 0;

        template <class... Optional>
        requires optional_arguments <1, is_newton_options, Optional...>
        auto
    square_root (double x, Optional const&... optional)
    {
        return with_optional_arguments <1, is_newton_options> (
              [&] (double guess, auto const& options, auto const& info)
              {
                      auto const
                  f = [=] (double y) { return y * y - x; };
                      auto const
                  df = [] (double y) { return 2 * y; };
                  if constexpr (std::same_as <
                        std::remove_cvref_t <decltype (options)>
                      , default_options_t
                  >){
                      return newton (f, df, guess, {}, info);
                  }
                  else
                  {
                      return newton (f, df, guess, options, info);
                  }
              }
            , [&]
              {
                  ++default_guesses;
                  return std::tuple { x };
              }
            , optional...
        );
    }

        template <class... Optional>
        requires optional_arguments <2, is_brent_options, Optional...>
        auto
    cube_root (double x, Optional const&... optional)
    {
        return with_optional_arguments <2, is_brent_options> (
              [&] (double a, double b, auto const& options, auto const& info)
              {
                      auto const
                  f = [=] (double y) { return y * y * y - x; };
                  if constexpr (std::same_as <
                        std::remove_cvref_t <decltype (options)>
                      , default_options_t
                  >){
                      return brent (f, a, b, {}, info);
                  }
                  else
                  {
                      return brent (f, a, b, options, info);
                  }
              }
            , [&]
              {
                  ++default_guesses;
                  return std::tuple { 0., x + 1 };
              }
            , optional...
        );
    }

        template <class... Arguments>
        concept
    square_root_accepts = requires (Arguments const&... arguments)
    {
        square_root (arguments...);
    };
        template <class... Arguments>
        concept
    cube_root_accepts = requires (Arguments const&... arguments)
    {
        cube_root (arguments...);
    };

        using
    d = double;
        using
    newton_t = newton_options_t <double, double, double>;
        using
    brent_t = brent_options_t <double, double>;
        using
    multidimensional_t = multidimensional_newton_options_t <2, double>;
        using
    evaluations_t = decltype (info::evaluations);
        using
    convergence_t = decltype (info::convergence);

    // Every form, in the order guess, options, info.
    static_assert (square_root_accepts <d>);
    static_assert (square_root_accepts <d, d>);
    static_assert (square_root_accepts <d, float>);
    static_assert (square_root_accepts <d, newton_t>);
    static_assert (square_root_accepts <d, evaluations_t>);
    static_assert (square_root_accepts <d, d, newton_t>);
    static_assert (square_root_accepts <d, d, evaluations_t>);
    static_assert (square_root_accepts <d, newton_t, evaluations_t>);
    static_assert (square_root_accepts <d, d, newton_t, evaluations_t>);
    // Another order, too many or too few values, the options of another
    // method, something else.
    static_assert (not square_root_accepts <d, evaluations_t, d>);
    static_assert (not square_root_accepts <d, newton_t, d>);
    static_assert (not square_root_accepts <d, evaluations_t, newton_t>);
    static_assert (not square_root_accepts <d, d, d>);
    static_assert (not square_root_accepts <d, int>);
    static_assert (not square_root_accepts <d, brent_t>);
    static_assert (not square_root_accepts <d, multidimensional_t>);
    static_assert (not square_root_accepts <d, d, newton_t, d>);
    static_assert (
        not square_root_accepts <d, d, newton_t, evaluations_t, evaluations_t>
    );
    static_assert (cube_root_accepts <d>);
    static_assert (cube_root_accepts <d, d, d>);
    static_assert (cube_root_accepts <d, brent_t>);
    static_assert (cube_root_accepts <d, convergence_t>);
    static_assert (cube_root_accepts <d, d, d, brent_t, convergence_t>);
    static_assert (not cube_root_accepts <d, d>);
    static_assert (not cube_root_accepts <d, d, d, d>);
    static_assert (not cube_root_accepts <d, newton_t>);
    static_assert (not cube_root_accepts <d, d, brent_t>);

    // The traits.
    static_assert (is_newton_options_v <newton_t>);
    static_assert (
        is_newton_options_v <newton_options_t <float, float, float>>
    );
    static_assert (not is_newton_options_v <brent_t>);
    static_assert (not is_newton_options_v <double>);
    static_assert (is_brent_options_v <brent_t>);
    static_assert (not is_brent_options_v <newton_t>);
    static_assert (is_bracketed_newton_options_v <
        bracketed_newton_options_t <double, double>
    >);
    static_assert (not is_bracketed_newton_options_v <newton_t>);
    static_assert (not is_bracketed_newton_options_v <brent_t>);
    static_assert (not is_newton_options_v <
        bracketed_newton_options_t <double, double>
    >);
    static_assert (is_multidimensional_newton_options_v <multidimensional_t>);
    static_assert (not is_multidimensional_newton_options_v <newton_t>);

    // The info given decides the result.
    static_assert (optional_info_tag <> == info::tag::none);
    static_assert (optional_info_tag <d, newton_t> == info::tag::none);
    static_assert (optional_info_tag <evaluations_t> == info::tag::evaluations);
    static_assert (
        optional_info_tag <d, newton_t, convergence_t> == info::tag::convergence
    );
} // namespace optional_arguments_test

TEST_CASE("Optional arguments")
{
        using namespace optional_arguments_test;
        auto const
    sqrt_2 = std::sqrt (2.);
        auto const
    cbrt_2 = std::cbrt (2.);
    SUBCASE("the default guess only when the guess is omitted")
    {
        default_guesses = 0;
        CHECK(within_ulps (square_root (2.), sqrt_2, 1));
        CHECK(default_guesses == 1);
        CHECK(within_ulps (square_root (2., 1.), sqrt_2, 1));
        CHECK(within_ulps (square_root (2., 1., newton_t {}), sqrt_2, 1));
        CHECK(within_ulps (cube_root (2., 1., 2.), cbrt_2, 1));
        CHECK(default_guesses == 1);
        CHECK(within_ulps (cube_root (2.), cbrt_2, 1));
        CHECK(default_guesses == 2);
    }
    SUBCASE("the guess given is used")
    {
        // From 1.5, one step less than from 2.
            auto const
        from_default = square_root (2., info::evaluations).second;
            auto const
        from_guess = square_root (2., 1.5, info::evaluations).second;
        CHECK(from_guess.evaluation_count < from_default.evaluation_count);
        // A bracket without a sign change.
        CHECK_THROWS_AS(
              cube_root (2., 2., 3.)
            , brent_no_sign_change_e <double, double>
        );
    }
    SUBCASE("the options given are used")
    {
        CHECK_THROWS_AS(
              square_root (2., newton_t { .maximum_iterations = 1 })
            , newton_no_convergence_e <double>
        );
        CHECK_THROWS_AS(
              square_root (2., 2., newton_t { .maximum_iterations = 1 })
            , newton_no_convergence_e <double>
        );
        CHECK_THROWS_AS(
              cube_root (2., brent_t { .maximum_iterations = 1 })
            , brent_no_convergence_e <double>
        );
    }
    SUBCASE("the info given is returned")
    {
            auto const
        [ root, info ] = square_root (
              2.
            , 1.
            , newton_t { .maximum_iterations = 1 }
            , info::evaluations
        );
        CHECK(not info.converged);
        CHECK(info.evaluation_count == 1);
            auto const
        [ cube, convergence ] = cube_root (2., info::convergence);
        CHECK(within_ulps (cube, cbrt_2, 1));
        CHECK(not convergence.convergence.empty ());
    }
}
