#pragma once
#include <cmath>
#include <utility>
#include <type_traits>
#include <vector>
#include <tuple>
#include <array>
#include <functional>
#include <limits>
#include <numeric>
#include <concepts>
#include <cstddef>
#include <stdexcept>
#include <string>
// For automatic differentiation
#include <calculisto/automatic_differentiation/automatic_differentiation.hpp>

    namespace
calculisto::root_finding
{
    struct
info_tag_t
{
        int
    code;
        friend bool
    operator == (info_tag_t, info_tag_t) = default;
};

    template <info_tag_t>
    struct
info_t
{};

    namespace
info
{
        namespace
    tag
    {
            constexpr auto
        none = info_tag_t { 0 };
            constexpr auto
        evaluations = info_tag_t { 1 };
            constexpr auto
        convergence = info_tag_t { 2 };
    }
        constexpr auto
    none = info_t <tag::none> {};
        constexpr auto
    evaluations = info_t <tag::evaluations> {};
        constexpr auto
    convergence = info_t <tag::convergence> {};

        namespace
    data
    {
            struct
        base_t
        {
                bool
            converged = true;
                bool
            function_threw = false;
        };
            struct
        base_evaluations_t
            : base_t
        {
            // The number of calls of the function, including one that threw
            // (a derivative or a Jacobian is called at most as many times).
                int
            evaluation_count = 0;
        };

        // Select the right data type
            template <class T, info_tag_t, class... Ts>
            struct
        select
        {};

            template <class T, class... Ts>
            struct
        select <T, tag::none, Ts...>
        {
                using
            type = int const;
        };

            template <class T, info_tag_t Tag, class... Ts>
            using
        select_t = typename select <T, Tag, Ts...>::type;
    } // namespace data

} // namespace info

    namespace
detail
{
    // How a method ends. With info, it returns its result with the info,
    // which notes why it stopped; without, it returns its result, or throws on
    // a failure. A failure is noted by a function taking the info data.
        template <info_tag_t InfoTag, class Data>
        struct
    outcome_t
    {
            Data
        data {};

        // One more evaluation of the function.
            void
        count ()
        {
            if constexpr (InfoTag == info::tag::evaluations)
            {
                ++data.evaluation_count;
            }
        }

        // An iteration, with the convergence info.
            void
        add_iteration ([[maybe_unused]] auto const&... values)
        {
            if constexpr (InfoTag == info::tag::convergence)
            {
                data.convergence.push_back ({ values... });
            }
        }

        // The result, with the info if requested.
            auto
        result (auto const& x) const
        {
            if constexpr (InfoTag == info::tag::none)
            {
                return x;
            }
            else
            {
                return std::pair { x, data };
            }
        }

        // Calls call (). With info, an exception is noted by note and gives
        // false, instead of going through.
            bool
        attempt (auto const& call, [[maybe_unused]] auto const& note)
        {
            if constexpr (InfoTag == info::tag::none)
            {
                call ();
            }
            else
            {
                try
                {
                    call ();
                }
                catch (...)
                {
                    data.converged = false;
                    note (data);
                    return false;
                }
            }
            return true;
        }

        // A failure: with info, noted by note; without, the exception made
        // by make_exception is thrown.
            void
        fail (
              [[maybe_unused]] auto const& note
            , [[maybe_unused]] auto const& make_exception
        ){
            if constexpr (InfoTag == info::tag::none)
            {
                throw make_exception ();
            }
            else
            {
                data.converged = false;
                note (data);
            }
        }
    };

    // The result of calling a Function lvalue with a Value: no type unless
    // Value is a floating-point type. A default template argument using it
    // never calls the function with another type: that would instantiate
    // the body of a generic function, which can fail to compile (e.g. with
    // options given where the initial guess is expected), instead of
    // discarding the template.
        template <class Function, class Value>
        struct
    floating_point_result
    {};

        template <class Function, std::floating_point Value>
        requires std::invocable <Function&, Value const&>
        struct
    floating_point_result <Function, Value>
    {
            using
        type = std::invoke_result_t <Function&, Value const&>;
    };

        template <class Function, class Value>
        using
    floating_point_result_t
        = typename floating_point_result <Function, Value>::type;
} // namespace detail

//------------------------------------------------------------------------------
// Newton method
    struct
newton_tag_t
{};

// The convergence tests are called with the last three iterates, current,
// previous and before_previous (infinite at the first iteration), and with
// the function at previous.

// How it stops, by default: when f (previous) is zero, when the step is at
// most epsilon m, or when the step no longer shrinks while it is at most
// sqrt (epsilon) m, where m = max (|current|, scale). Near a simple root, a
// converging step shrinks quadratically: one that doesn't is the rounding
// noise of the function, and current is then as accurate as the function
// allows. The test against epsilon m alone is never met when that noise is
// larger, and the iterates cycle.
//
// The scale makes the test absolute below it. Without it, near a root at 0,
// where the noise of the function is absolute, the steps exceed
// sqrt (epsilon) |current|, and the test is never met. Choose it so that
// sqrt (epsilon) scale exceeds the noise of the root: e.g. 1e5 for a pressure
// in Pa whose noise is 1e-6 Pa.
    template <std::floating_point Value>
    constexpr auto
make_newton_converged (Value const& scale = 0) noexcept
{
    return [=] <class FunctionResult> (
          Value          const& current
        , Value          const& previous
        , Value          const& before_previous
        , FunctionResult const& f
    ) noexcept (noexcept (f == 0)) {
            using std::fabs, std::fmax, std::sqrt;
            constexpr auto
        epsilon = std::numeric_limits <Value>::epsilon ();
            auto const
        magnitude = fmax (fabs (current), scale);
            auto const
        step = fabs (current - previous);
            auto const
        previous_step = fabs (previous - before_previous);
        return
               f == 0
            or step <= epsilon * magnitude
            or (step >= previous_step and step <= sqrt (epsilon) * magnitude)
        ;
    };
}

// What options it can take
    template <
          class Value
        , class FunctionResult
        , class DerivativeResult
    >
    struct
newton_options_t
{
        int
    maximum_iterations = 100;
    // The scale of the default convergence test, given when the options are
    // initialized ({ .scale = 1e5 }): converged is made from it then.
        Value
    scale = 0;
        std::function <bool (
          Value const&
        , Value const&
        , Value const&
        , FunctionResult const&
    )>
    converged = make_newton_converged (scale);
};

// What it might throw. Value is the type of the unknowns: a floating-point
// type, or a std::array of them for the multidimensional methods.

// No convergence within the maximum number of iterations.
    template <class Value>
    struct
newton_no_convergence_e
    : std::runtime_error
{
    newton_no_convergence_e (int iterations, Value const& iterate)
        : std::runtime_error {
              "newton: no convergence in " + std::to_string (iterations)
            + " iterations"
          }
        , last_iterate { iterate }
    {}
        Value
    last_iterate;
};

// The derivative is zero, or the Jacobian matrix singular, at point.
    template <class Value>
    struct
newton_zero_derivative_e
    : std::runtime_error
{
    newton_zero_derivative_e (char const* message, Value const& at)
        : std::runtime_error { message }
        , point { at }
    {}
        Value
    point;
};

// What info it might return
    namespace
info::data
{
        struct
    newton_evaluations_t
        : base_evaluations_t
    {
            bool
        zero_derivative = false;
            bool
        derivative_threw = false;
    };

        template <
              class Value
            , class FunctionResult
            , class DerivativeResult
        >
        struct
    newton_convergence_t
        : base_t
    {
            bool
        zero_derivative = false;
            bool
        derivative_threw = false;
        // At each evaluation: the point, and the function and its derivative
        // (or the Jacobian matrix) there.
            std::vector <std::tuple <
                  Value
                , FunctionResult
                , DerivativeResult
            >>
        convergence;
    };

        template <class... Ts>
        struct
    select <newton_tag_t, tag::evaluations, Ts...>
    {
            using
        type = newton_evaluations_t;
    };

        template <
              class FunctionResult
            , class DerivativeResult
            , class Value
        >
        struct
    select <
          newton_tag_t
        , tag::convergence
        , FunctionResult
        , DerivativeResult
        , Value
    >
    {
            using
        type = newton_convergence_t <
              Value
            , FunctionResult
            , DerivativeResult
        >;
    };
} // namespace info::data

// The function itself
    template <
          class Function
        , class Derivative
        , std::floating_point Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult
              = detail::floating_point_result_t <Function, Value>
        , class DerivativeResult
              = detail::floating_point_result_t <Derivative, Value>
    >
    requires
            std::invocable <Function&, Value const&>
        and std::invocable <Derivative&, Value const&>
        and requires (
              Value& v
            , FunctionResult const& f
            , DerivativeResult const& df
            ){
                v -= f / df;
            }
    auto
newton (
      Function&&       function
    , Derivative&&     derivative
    , Value const&     initial_guess
    , newton_options_t <Value, FunctionResult, DerivativeResult> const&
          options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        auto
    outcome = detail::outcome_t <
          InfoTag
        , info::data::select_t <
              newton_tag_t
            , InfoTag
            , FunctionResult
            , DerivativeResult
            , Value
          >
    > {};
        auto
    before_previous = std::numeric_limits <Value>::infinity ();
        auto
    previous = before_previous;
        auto
    current = initial_guess;
    for (int i = 0; i < options.maximum_iterations; ++i)
    {
            auto
        f = FunctionResult {};
        outcome.count ();
        if (not outcome.attempt (
              [&] { f = function (current); }
            , [] (auto& data) { data.function_threw = true; }
        )){
            return outcome.result (current);
        }
            auto
        df = DerivativeResult {};
        if (not outcome.attempt (
              [&] { df = derivative (current); }
            , [] (auto& data) { data.derivative_threw = true; }
        )){
            return outcome.result (current);
        }
        outcome.add_iteration (current, f, df);
        if (df == 0.)
        {
            outcome.fail (
                  [] (auto& data) { data.zero_derivative = true; }
                , [&]
                  {
                      return newton_zero_derivative_e {
                            "newton: the derivative is zero"
                          , current
                      };
                  }
            );
            return outcome.result (current);
        }
        before_previous = previous;
        previous = current;
        current -= f / df;
        if (options.converged (current, previous, before_previous, f))
        {
            return outcome.result (current);
        }
    }
    outcome.fail (
          [] (auto&) {}
        , [&]
          {
              return newton_no_convergence_e {
                    options.maximum_iterations
                  , current
              };
          }
    );
    return outcome.result (current);
}

//------------------------------------------------------------------------------
// Newton method with automatic differentiation: the function is called with
// a dual_t <1, Value>, and gives a dual_t <1, Value> (the value and the
// derivative).
    template <
          class Function
        , class Value
        , info_tag_t InfoTag = info::tag::none
    >
    requires
            std::floating_point <Value>
        and std::convertible_to <
              std::invoke_result_t <
                  Function&
                , automatic_differentiation::dual_t <1, Value> const&
              >
            , automatic_differentiation::dual_t <1, Value>
            >
        and requires (Value& v) { v -= v / v; }
    auto
newton (
      Function&&       function
    , Value const&     initial_guess
    , newton_options_t <Value, Value, Value> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        auto
    outcome = detail::outcome_t <
          InfoTag
        , info::data::select_t <newton_tag_t, InfoTag, Value, Value, Value>
    > {};
        using
    dual_t = automatic_differentiation::dual_t <1, Value>;

        auto
    before_previous = std::numeric_limits <Value>::infinity ();
        auto
    previous = before_previous;
        auto
    current = automatic_differentiation::independent_variable <1, Value> (
          initial_guess
        , 0
    );
    for (int i = 0; i < options.maximum_iterations; ++i)
    {
            auto
        f_df = dual_t {};
        outcome.count ();
        if (not outcome.attempt (
              [&] { f_df = function (current); }
            , [] (auto& data) { data.function_threw = true; }
        )){
            return outcome.result (current.value);
        }
            auto const
        f = f_df.value;
            auto const
        df = f_df.differentials[0];
        outcome.add_iteration (current.value, f, df);
        if (df == 0.)
        {
            outcome.fail (
                  [] (auto& data) { data.zero_derivative = true; }
                , [&]
                  {
                      return newton_zero_derivative_e {
                            "newton: the derivative is zero"
                          , current.value
                      };
                  }
            );
            return outcome.result (current.value);
        }
        before_previous = previous;
        previous = current.value;
        current -= f / df;
        if (options.converged (current.value, previous, before_previous, f))
        {
            return outcome.result (current.value);
        }
    }
    outcome.fail (
          [] (auto&) {}
        , [&]
          {
              return newton_no_convergence_e {
                    options.maximum_iterations
                  , current.value
              };
          }
    );
    return outcome.result (current.value);
}

//------------------------------------------------------------------------------
// Brent's method: R. P. Brent, Algorithms for Minimization without
// Derivatives, chapter 4, Prentice-Hall, 1973, as translated in Forsythe,
// Malcolm and Moler's zeroin (netlib). Finds a root of f between a and b,
// where f changes sign, combining bisection, the secant rule and inverse
// quadratic interpolation: it always converges, in at most about the square
// of the number of steps of a bisection.
    struct
brent_tag_t
{};

// Brent's own convergence test: the root is known to within the given
// absolute tolerance, plus 4 epsilon relative to it. It is called with the
// best estimate b, the other end c of the bracket, and the values of f
// there: it stops when f (b) == 0 or |c - b| / 2 <= 2 epsilon |b| +
// tolerance / 2.
    template <std::floating_point Value>
    constexpr auto
make_brent_converged (Value const& tolerance = 0) noexcept
{
    return [=] <class FunctionResult> (
          Value const&          best
        , Value const&          other
        , FunctionResult const& f_best
        , FunctionResult const& /* f_other */
    ) noexcept (noexcept (f_best == 0)) {
            using std::fabs;
        return
               f_best == 0
            or fabs (other - best) / 2
               <= 2 * std::numeric_limits <Value>::epsilon () * fabs (best)
                + tolerance / 2
        ;
    };
}

    template <std::floating_point Value, std::floating_point FunctionResult>
    struct
brent_options_t
{
    // Brent's method always meets its own convergence test, but slowly in
    // some cases: about 3 times the steps of a bisection for a multiple root
    // (154 iterations for (x - 1)^3 from [0, 3]), and down to the underflow
    // of f for a root at zero with a zero tolerance (1088 for x^3 from
    // [-1, 2]). The limit guards against a convergence test never met.
        int
    maximum_iterations = 2000;
    // An absolute tolerance on the root, used by the default convergence test
    // and by Brent's steps: near the root, no step is shorter than
    // 2 epsilon |b| + tolerance / 2.
    // Give it when the options are initialized ({ .tolerance = 1e-6 }): the
    // default convergence test is made from it then.
        Value
    tolerance = 0;
    // Called with the best estimate, the other end of the bracket, and the
    // values of f there; Brent's own test by default.
        std::function <bool (
              Value const&
            , Value const&
            , FunctionResult const&
            , FunctionResult const&
        )>
    converged = make_brent_converged (tolerance);
};

// No convergence within the maximum number of iterations: the root lies
// between best, the best estimate, and other, the other end of the bracket.
    template <class Value>
    struct
brent_no_convergence_e
    : std::runtime_error
{
    brent_no_convergence_e (
          int          iterations
        , Value const& best_estimate
        , Value const& other_end
    )
        : std::runtime_error {
              "brent: no convergence in " + std::to_string (iterations)
            + " iterations"
          }
        , best { best_estimate }
        , other { other_end }
    {}
        Value
    best;
        Value
    other;
};

// f (a) and f (b) have the same sign, and neither is zero: no root is known
// to lie between a and b.
    template <class Value, class FunctionResult>
    struct
brent_no_sign_change_e
    : std::invalid_argument
{
    brent_no_sign_change_e (
          Value          const& first_end
        , Value          const& second_end
        , FunctionResult const& f_first_end
        , FunctionResult const& f_second_end
    )
        : std::invalid_argument { "brent: f (a) and f (b) have the same sign" }
        , a { first_end }
        , b { second_end }
        , f_a { f_first_end }
        , f_b { f_second_end }
    {}
        Value
    a;
        Value
    b;
        FunctionResult
    f_a;
        FunctionResult
    f_b;
};

    namespace
info::data
{
        struct
    brent_evaluations_t
        : base_evaluations_t
    {
            bool
        no_sign_change = false;
    };

        template <class Value, class FunctionResult>
        struct
    brent_convergence_t
        : base_t
    {
            bool
        no_sign_change = false;
        // At each convergence test: the best estimate, the other end of the
        // bracket, and the values of f there.
            std::vector <std::tuple <
                  Value
                , Value
                , FunctionResult
                , FunctionResult
            >>
        convergence;
    };

        template <class... Ts>
        struct
    select <brent_tag_t, tag::evaluations, Ts...>
    {
            using
        type = brent_evaluations_t;
    };

        template <class Value, class FunctionResult>
        struct
    select <brent_tag_t, tag::convergence, Value, FunctionResult>
    {
            using
        type = brent_convergence_t <Value, FunctionResult>;
    };
} // namespace info::data

// The root, or with info, the root and the info. If f (a) or f (b) is zero,
// that end is returned at once.
    template <
          class Function
        , std::floating_point Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult
              = detail::floating_point_result_t <Function, Value>
    >
    requires
            std::invocable <Function&, Value const&>
        and std::floating_point <FunctionResult>
    auto
brent (
      Function&& function
    , Value      a
    , Value      b
    , brent_options_t <Value, FunctionResult> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        auto
    outcome = detail::outcome_t <
          InfoTag
        , info::data::select_t <brent_tag_t, InfoTag, Value, FunctionResult>
    > {};

        using std::fabs;
        auto const
    same_sign = [] (FunctionResult const& x, FunctionResult const& y)
    {
        return (x > 0 and y > 0) or (x < 0 and y < 0);
    };
    // Evaluates f at x into fx; with info, false if it threw.
        auto
    evaluate = [&] (Value const& x, FunctionResult& fx)
    {
        outcome.count ();
        return outcome.attempt (
              [&] { fx = function (x); }
            , [] (auto& data) { data.function_threw = true; }
        );
    };

        auto
    fa = FunctionResult {};
        auto
    fb = FunctionResult {};
    if (not evaluate (a, fa) or not evaluate (b, fb))
    {
        return outcome.result (b);
    }
    if (fa == 0)
    {
        return outcome.result (a);
    }
    if (fb == 0)
    {
        return outcome.result (b);
    }
    if (same_sign (fa, fb))
    {
        outcome.fail (
              [] (auto& data) { data.no_sign_change = true; }
            , [&] { return brent_no_sign_change_e { a, b, fa, fb }; }
        );
        return outcome.result (b);
    }
    // b is the best estimate, c the other end of the bracket [b, c] (in
    // either order), a the previous value of b. d is the last step, e the one
    // before.
        auto
    c = a;
        auto
    fc = fa;
        auto
    d = b - a;
        auto
    e = d;
        constexpr auto
    epsilon = std::numeric_limits <Value>::epsilon ();
    for (int iteration = 0; ; ++iteration)
    {
        if (fabs (fc) < fabs (fb))
        {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        outcome.add_iteration (b, c, fb, fc);
        if (options.converged (b, c, fb, fc))
        {
            return outcome.result (b);
        }
        if (iteration == options.maximum_iterations)
        {
            break;
        }
            auto const
        tol1 = 2 * epsilon * fabs (b) + options.tolerance / 2;
            auto const
        xm = (c - b) / 2;
        if (fabs (e) < tol1 or fabs (fa) <= fabs (fb))
        {
            // Bisection.
            d = xm;
            e = d;
        }
        else
        {
                auto const
            s = fb / fa;
                auto
            p = s;
                auto
            q = s;
            if (a == c)
            {
                // Secant (linear interpolation).
                p = 2 * xm * s;
                q = 1 - s;
            }
            else
            {
                // Inverse quadratic interpolation.
                    auto const
                q_ = fa / fc;
                    auto const
                r = fb / fc;
                p = s * (2 * xm * q_ * (q_ - r) - (b - a) * (r - 1));
                q = (q_ - 1) * (r - 1) * (s - 1);
            }
            if (p > 0)
            {
                q = -q;
            }
            else
            {
                p = -p;
            }
                auto const
            e_before = e;
            e = d;
            // The interpolated point must fall well inside the bracket, and
            // the step must be less than half the step before last.
                auto const
            inside = 2 * p < 3 * xm * q - fabs (tol1 * q);
                auto const
            shrinking = p < fabs (e_before * q / 2);
            if (inside and shrinking)
            {
                // Accept the interpolation.
                d = static_cast <Value> (p / q);
            }
            else
            {
                // Bisection.
                d = xm;
                e = d;
            }
        }
        a = b;
        fa = fb;
        // Never a step shorter than tol1: closer points can't be told apart.
        b += fabs (d) > tol1 ? d : (xm > 0 ? tol1 : -tol1);
        if (not evaluate (b, fb))
        {
            return outcome.result (b);
        }
        if (same_sign (fb, fc))
        {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
    }
    outcome.fail (
          [] (auto&) {}
        , [&]
          {
              return brent_no_convergence_e {
                    options.maximum_iterations
                  , b
                  , c
              };
          }
    );
    return outcome.result (b);
}

//------------------------------------------------------------------------------
// Newton's method kept in a bracket: finds a root of f between a and b, where
// f changes sign, from an initial guess between them. Each point evaluated
// replaces the end of the bracket where f has its sign. A Newton step is
// replaced by a bisection when it would leave the bracket, or when it isn't
// shorter than half the step before last: it converges like Newton's method
// near a simple root, and the bracket shrinks otherwise.
//
// f may be undefined (NaN) on an interval containing a or b (e.g. a property
// of a phase beyond the limit of its stability): a point where f is NaN then
// replaces that end. The root is returned only once f has been found with
// both signs; if the bracket shrinks onto the limit of that interval without,
// there is no sign change. A NaN inside a bracket whose ends are both defined
// is an error.
//
// The derivative is called only where the function was just called, and
// gave a number other than zero and NaN: it can use what the function
// computed there.
    struct
bracketed_newton_tag_t
{};

// The convergence test is Newton's (see make_newton_converged). It is called
// after a Newton step only, with before_previous infinite when the step
// before was a bisection. Met before f has been found with both signs, it
// gives a bisection. The method also stops when the ends of the bracket are
// consecutive values: it returns then the end where |f| is smaller. Near a
// root at 0, it thus stops in the noise of f even without a scale, but in
// more iterations.
    template <std::floating_point Value, std::floating_point FunctionResult>
    struct
bracketed_newton_options_t
{
    // A Newton step shrinks a multiple root's distance by a constant factor
    // only (88 iterations for (x - 1)^3 from 0.1 in [0, 3]), and goes down to
    // the underflow of f for a root at zero (1224 for x^3 from 1 in [-1, 2]).
    // The limit guards against a convergence test never met.
        int
    maximum_iterations = 2000;
    // The scale of the default convergence test, given when the options are
    // initialized ({ .scale = 1e5 }): converged is made from it then.
        Value
    scale = 0;
        std::function <bool (
          Value const&
        , Value const&
        , Value const&
        , FunctionResult const&
    )>
    converged = make_newton_converged (scale);
};

// What it might throw.

// No convergence within the maximum number of iterations: the root lies
// between a and b, the ends of the bracket.
    template <class Value>
    struct
bracketed_newton_no_convergence_e
    : std::runtime_error
{
    bracketed_newton_no_convergence_e (
          int          iterations
        , Value const& first_end
        , Value const& second_end
    )
        : std::runtime_error {
              "bracketed_newton: no convergence in "
            + std::to_string (iterations) + " iterations"
          }
        , a { first_end }
        , b { second_end }
    {}
        Value
    a;
        Value
    b;
};

// f wasn't found with both signs between a and b: at the start, f (a) and
// f (b) have the same sign or are both NaN; or else the bracket shrank onto
// the limit of the interval where f is NaN, between a and b (one of f_a and
// f_b is NaN).
    template <class Value, class FunctionResult>
    struct
bracketed_newton_no_sign_change_e
    : std::invalid_argument
{
    bracketed_newton_no_sign_change_e (
          Value          const& first_end
        , Value          const& second_end
        , FunctionResult const& f_first_end
        , FunctionResult const& f_second_end
    )
        : std::invalid_argument {
              "bracketed_newton: f doesn't change sign between a and b"
          }
        , a { first_end }
        , b { second_end }
        , f_a { f_first_end }
        , f_b { f_second_end }
    {}
        Value
    a;
        Value
    b;
        FunctionResult
    f_a;
        FunctionResult
    f_b;
};

// f is NaN at point, inside a bracket whose ends are both defined.
    template <class Value>
    struct
bracketed_newton_undefined_e
    : std::domain_error
{
    explicit
    bracketed_newton_undefined_e (Value const& at)
        : std::domain_error {
              "bracketed_newton: f is NaN inside the bracket"
          }
        , point { at }
    {}
        Value
    point;
};

    namespace
info::data
{
        struct
    bracketed_newton_evaluations_t
        : base_evaluations_t
    {
            bool
        derivative_threw = false;
            bool
        no_sign_change = false;
            bool
        undefined = false;
    };

        template <
              class Value
            , class FunctionResult
            , class DerivativeResult
        >
        struct
    bracketed_newton_convergence_t
        : base_t
    {
            bool
        derivative_threw = false;
            bool
        no_sign_change = false;
            bool
        undefined = false;
        // At each evaluation inside the bracket: the point, and the function
        // and its derivative there (NaN where it isn't called).
            std::vector <std::tuple <
                  Value
                , FunctionResult
                , DerivativeResult
            >>
        convergence;
    };

        template <class... Ts>
        struct
    select <bracketed_newton_tag_t, tag::evaluations, Ts...>
    {
            using
        type = bracketed_newton_evaluations_t;
    };

        template <
              class FunctionResult
            , class DerivativeResult
            , class Value
        >
        struct
    select <
          bracketed_newton_tag_t
        , tag::convergence
        , FunctionResult
        , DerivativeResult
        , Value
    >
    {
            using
        type = bracketed_newton_convergence_t <
              Value
            , FunctionResult
            , DerivativeResult
        >;
    };
} // namespace info::data

// The root, or with info, the root and the info. If f (a) or f (b) is zero,
// that end is returned at once. An initial guess not strictly between a and b
// is replaced by their midpoint.
    template <
          class Function
        , class Derivative
        , std::floating_point Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult
              = detail::floating_point_result_t <Function, Value>
        , class DerivativeResult
              = detail::floating_point_result_t <Derivative, Value>
    >
    requires
            std::invocable <Function&, Value const&>
        and std::invocable <Derivative&, Value const&>
        and std::floating_point <FunctionResult>
        and std::floating_point <DerivativeResult>
    auto
bracketed_newton (
      Function&&       function
    , Derivative&&     derivative
    , Value const&     initial_guess
    , Value const&     a
    , Value const&     b
    , bracketed_newton_options_t <Value, FunctionResult> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        auto
    outcome = detail::outcome_t <
          InfoTag
        , info::data::select_t <
              bracketed_newton_tag_t
            , InfoTag
            , FunctionResult
            , DerivativeResult
            , Value
          >
    > {};
        using std::fabs, std::isnan;
    // Evaluates f at x into fx; with info, false if it threw.
        auto
    evaluate = [&] (Value const& x, FunctionResult& fx)
    {
        outcome.count ();
        return outcome.attempt (
              [&] { fx = function (x); }
            , [] (auto& data) { data.function_threw = true; }
        );
    };
        auto
    fa = FunctionResult {};
        auto
    fb = FunctionResult {};
    if (not evaluate (a, fa) or not evaluate (b, fb))
    {
        return outcome.result (b);
    }
    if (fa == 0)
    {
        return outcome.result (a);
    }
    if (fb == 0)
    {
        return outcome.result (b);
    }
    if (
           (isnan (fa) and isnan (fb))
        or (fa > 0 and fb > 0)
        or (fa < 0 and fb < 0)
    ){
        outcome.fail (
              [] (auto& data) { data.no_sign_change = true; }
            , [&]
              {
                  return bracketed_newton_no_sign_change_e { a, b, fa, fb };
              }
        );
        return outcome.result (b);
    }
    // The ends of the bracket where f is negative and positive, or NaN for
    // one of them. A point where f is NaN replaces the end where f was NaN at
    // the start, if any.
        auto const
    a_is_negative = fa < 0 or fb > 0;
        auto
    negative = a_is_negative ? a : b;
        auto
    f_negative = a_is_negative ? fa : fb;
        auto
    positive = a_is_negative ? b : a;
        auto
    f_positive = a_is_negative ? fb : fa;
        auto const
    undefined_end = isnan (f_negative) ? -1 : isnan (f_positive) ? 1 : 0;
        auto const
    strictly_inside = [&] (Value const& x)
    {
        return
               (negative < x and x < positive)
            or (positive < x and x < negative)
        ;
    };
        auto const
    inside = [&] (Value const& x)
    {
        return strictly_inside (x) or x == negative or x == positive;
    };
        auto
    current = strictly_inside (initial_guess)
        ? initial_guess
        : std::midpoint (negative, positive);
        auto
    previous = std::numeric_limits <Value>::infinity ();
        auto
    last_step = fabs (positive - negative);
        auto
    step_before_last = last_step;
        auto
    last_was_newton = false;
    for (int i = 0; i < options.maximum_iterations; ++i)
    {
            auto
        f = FunctionResult {};
        if (not evaluate (current, f))
        {
            return outcome.result (current);
        }
            auto
        df = std::numeric_limits <DerivativeResult>::quiet_NaN ();
        if (f == 0)
        {
            outcome.add_iteration (current, f, df);
            return outcome.result (current);
        }
        if (isnan (f))
        {
            if (undefined_end == 0)
            {
                outcome.add_iteration (current, f, df);
                outcome.fail (
                      [] (auto& data) { data.undefined = true; }
                    , [&]
                      {
                          return bracketed_newton_undefined_e { current };
                      }
                );
                return outcome.result (current);
            }
            (undefined_end < 0 ? negative : positive) = current;
            (undefined_end < 0 ? f_negative : f_positive) = f;
        }
        else
        {
            (f < 0 ? negative : positive) = current;
            (f < 0 ? f_negative : f_positive) = f;
            if (not outcome.attempt (
                  [&] { df = derivative (current); }
                , [] (auto& data) { data.derivative_threw = true; }
            )){
                return outcome.result (current);
            }
        }
        outcome.add_iteration (current, f, df);
            auto const
        sign_change = not isnan (f_negative) and not isnan (f_positive);
        // A Newton step, if f and its derivative are numbers. One shorter
        // than half an ulp ends on current, an end of the bracket: the
        // convergence test is called, but an end isn't evaluated again.
            auto
        next = current;
        next -= f / df;
            auto
        newton_step =
                inside (next)
            and fabs (next - current) <= step_before_last / 2;
        if (newton_step)
        {
            if (options.converged (
                  next
                , current
                , last_was_newton
                      ? previous
                      : std::numeric_limits <Value>::infinity ()
                , f
            )){
                if (sign_change)
                {
                    return outcome.result (next);
                }
                // Converged before the root is bracketed: bisect, towards
                // where f has the other sign.
                newton_step = false;
            }
            else
            {
                newton_step = strictly_inside (next);
            }
        }
        if (not newton_step)
        {
            next = std::midpoint (negative, positive);
            if (next == negative or next == positive)
            {
                // The ends are consecutive values.
                if (sign_change)
                {
                    return outcome.result (
                        fabs (f_negative) < fabs (f_positive)
                            ? negative
                            : positive
                    );
                }
                outcome.fail (
                      [] (auto& data) { data.no_sign_change = true; }
                    , [&]
                      {
                          return bracketed_newton_no_sign_change_e {
                                negative
                              , positive
                              , f_negative
                              , f_positive
                          };
                      }
                );
                return outcome.result (current);
            }
        }
        step_before_last = last_step;
        last_step = fabs (next - current);
        last_was_newton = newton_step;
        previous = current;
        current = next;
    }
    outcome.fail (
          [] (auto&) {}
        , [&]
          {
              return bracketed_newton_no_convergence_e {
                    options.maximum_iterations
                  , negative
                  , positive
              };
          }
    );
    return outcome.result (current);
}

//------------------------------------------------------------------------------
// Multidimensional Newton methods: the unknowns and the values of the function
// are in a std::array <Value, Size>, the Jacobian matrix in a
// std::array <std::array <Value, Size>, Size> (row i, column k: j[i][k]).
    struct
multidimensional_newton_tag_t
{};

    template <class Value, std::size_t Size>
    using
jacobian_t = std::array <std::array <Value, Size>, Size>;

    namespace
detail
{
    // The values of an array of duals.
        template <class Value, std::size_t Size, std::size_t N>
        std::array <Value, Size>
    values (
        std::array <automatic_differentiation::dual_t <N, Value>, Size> const& x
    ){
            auto
        r = std::array <Value, Size> {};
        for (std::size_t i = 0; i < Size; ++i)
        {
            r[i] = x[i].value;
        }
        return r;
    }

        template <class Value, std::size_t Size>
        Value
    euclidean_norm (std::array <Value, Size> const& x)
    {
            using std::sqrt;
            auto
        sum = Value {};
        for (auto const& v: x)
        {
            sum += v * v;
        }
        return sqrt (sum);
    }

    // Solves a x = b by Gaussian elimination with partial pivoting: b becomes
    // x. Returns false, with a and b in an unspecified state, if a is
    // singular (a pivot is zero).
        template <class Value, std::size_t Size>
        bool
    solve_linear_system (
          jacobian_t <Value, Size>& a
        , std::array <Value, Size>& b
    ){
            using std::abs;
        for (std::size_t k = 0; k < Size; ++k)
        {
                auto
            pivot = k;
            for (std::size_t i = k + 1; i < Size; ++i)
            {
                if (abs (a[i][k]) > abs (a[pivot][k]))
                {
                    pivot = i;
                }
            }
            if (a[pivot][k] == 0)
            {
                return false;
            }
            std::swap (a[k], a[pivot]);
            std::swap (b[k], b[pivot]);
            for (std::size_t i = k + 1; i < Size; ++i)
            {
                    auto const
                factor = a[i][k] / a[k][k];
                for (std::size_t j = k; j < Size; ++j)
                {
                    a[i][j] -= factor * a[k][j];
                }
                b[i] -= factor * b[k];
            }
        }
        for (std::size_t k = Size; k-- > 0;)
        {
            for (std::size_t j = k + 1; j < Size; ++j)
            {
                b[k] -= a[k][j] * b[j];
            }
            b[k] /= a[k][k];
        }
        return true;
    }
} // namespace detail

    namespace
info::data
{
        template <class... Ts>
        struct
    select <multidimensional_newton_tag_t, tag::evaluations, Ts...>
    {
            using
        type = newton_evaluations_t;
    };

        template <
              class FunctionResult
            , class DerivativeResult
            , class Range
        >
        struct
    select <
          multidimensional_newton_tag_t
        , tag::convergence
        , FunctionResult
        , DerivativeResult
        , Range
    >
    {
            using
        type = newton_convergence_t <
              Range
            , FunctionResult
            , DerivativeResult
        >;
    };
} // namespace info::data

// The default test of the multidimensional Newton methods: that of the
// one-dimensional ones (make_newton_converged), with the Euclidean norms of
// the steps and of current, and f (previous) zero in every component.
    template <std::size_t Size, std::floating_point Value>
    constexpr auto
make_multidimensional_newton_converged (Value const& scale = 0) noexcept
{
    return [=] (
          std::array <Value, Size> const& current
        , std::array <Value, Size> const& previous
        , std::array <Value, Size> const& before_previous
        , std::array <Value, Size> const& f
    ) noexcept {
            using std::fmax, std::sqrt;
            auto
        difference = std::array <Value, Size> {};
            auto
        previous_difference = std::array <Value, Size> {};
            auto
        f_is_zero = true;
        for (std::size_t i = 0; i < Size; ++i)
        {
            difference[i] = current[i] - previous[i];
            previous_difference[i] = previous[i] - before_previous[i];
            f_is_zero = f_is_zero and f[i] == 0;
        }
            constexpr auto
        epsilon = std::numeric_limits <Value>::epsilon ();
            auto const
        step = detail::euclidean_norm (difference);
            auto const
        previous_step = detail::euclidean_norm (previous_difference);
            auto const
        magnitude = fmax (detail::euclidean_norm (current), scale);
        return
               f_is_zero
            or step <= epsilon * magnitude
            or (step >= previous_step and step <= sqrt (epsilon) * magnitude)
        ;
    };
}

    template <std::size_t Size, class Value>
    struct
multidimensional_newton_options_t
{
        int
    maximum_iterations = 100;
    // The scale of the default convergence test, given when the options are
    // initialized: converged is made from it then.
        Value
    scale = 0;
        std::function <bool (
          std::array <Value, Size> const&
        , std::array <Value, Size> const&
        , std::array <Value, Size> const&
        , std::array <Value, Size> const&
    )>
    converged = make_multidimensional_newton_converged <Size> (scale);
};

//------------------------------------------------------------------------------
// Multidimensional Newton method with automatic differentiation
    template <
          std::size_t Size
        , class Function
        , class Value
        , info_tag_t InfoTag = info::tag::none
    >
    requires
            std::floating_point <Value>
        and std::convertible_to <
              std::invoke_result_t <
                  Function&
                , std::array <
                      automatic_differentiation::dual_t <Size, Value>
                    , Size
                  > const&
              >
            , std::array <automatic_differentiation::dual_t <Size, Value>, Size>
            >
    auto
newton (
      Function&& function
    , std::array <Value, Size> const& initial_guess
    , multidimensional_newton_options_t <Size, Value> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        using
    dual_t = automatic_differentiation::dual_t <Size, Value>;
        using
    vector_t = std::array <Value, Size>;
        using
    matrix_t = jacobian_t <Value, Size>;

        auto
    outcome = detail::outcome_t <
          InfoTag
        , info::data::select_t <
              multidimensional_newton_tag_t
            , InfoTag
            , vector_t
            , matrix_t
            , vector_t
          >
    > {};

        auto
    before_previous = vector_t {};
    before_previous.fill (std::numeric_limits <Value>::infinity ());
        auto
    previous = before_previous;
        auto
    current = std::array <dual_t, Size> {};

    for (std::size_t i = 0; i < Size; ++i)
    {
        current[i] = automatic_differentiation::independent_variable <
              Size
            , Value
        > (initial_guess[i], i);
    }
        auto
    jacobian = matrix_t {};
        auto
    delta = vector_t {};
        auto
    f_df = std::array <dual_t, Size> {};
    for (int iter = 0; iter < options.maximum_iterations; ++iter)
    {
        outcome.count ();
        if (not outcome.attempt (
              [&] { f_df = function (current); }
            , [] (auto& data) { data.function_threw = true; }
        )){
            return outcome.result (detail::values (current));
        }
        for (std::size_t i = 0; i < Size; ++i)
        {
            delta[i] = -f_df[i].value;
            for (std::size_t j = 0; j < Size; ++j)
            {
                jacobian[i][j] = f_df[i].differentials[j];
            }
        }
        outcome.add_iteration (
              detail::values (current)
            , detail::values (f_df)
            , jacobian
        );
        before_previous = previous;
        previous = detail::values (current);
        if (not detail::solve_linear_system (jacobian, delta))
        {
            outcome.fail (
                  [] (auto& data) { data.zero_derivative = true; }
                , [&]
                  {
                      return newton_zero_derivative_e {
                            "newton: the Jacobian matrix is singular"
                          , detail::values (current)
                      };
                  }
            );
            return outcome.result (detail::values (current));
        }
        for (std::size_t i = 0; i < Size; ++i)
        {
            current[i].value += delta[i];
        }
            auto const
        current_value = detail::values (current);
            auto const
        current_f = detail::values (f_df);
        if (options.converged (
              current_value
            , previous
            , before_previous
            , current_f
        )){
            return outcome.result (current_value);
        }
    }
    outcome.fail (
          [] (auto&) {}
        , [&]
          {
              return newton_no_convergence_e {
                    options.maximum_iterations
                  , detail::values (current)
              };
          }
    );
    return outcome.result (detail::values (current));
}
//------------------------------------------------------------------------------
// Multidimensional Newton method with a jacobian
    template <
          std::size_t Size
        , class Function
        , class Jacobian
        , std::floating_point Value
        , info_tag_t InfoTag = info::tag::none
    >
    requires (
            std::convertible_to <
              std::invoke_result_t <Function&, std::array <Value, Size> const&>
            , std::array <Value, Size>
            >
        and std::convertible_to <
              std::invoke_result_t <Jacobian&, std::array <Value, Size> const&>
            , jacobian_t <Value, Size>
            >
    )
    auto
newton (
      Function&& function
    , Jacobian&& jacobian
    , std::array <Value, Size> const& initial_guess
    , multidimensional_newton_options_t <Size, Value> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        using
    vector_t = std::array <Value, Size>;
        using
    matrix_t = jacobian_t <Value, Size>;

        auto
    outcome = detail::outcome_t <
          InfoTag
        , info::data::select_t <
              multidimensional_newton_tag_t
            , InfoTag
            , vector_t
            , matrix_t
            , vector_t
          >
    > {};

        auto
    before_previous = vector_t {};
    before_previous.fill (std::numeric_limits <Value>::infinity ());
        auto
    previous = before_previous;
        auto
    current = initial_guess;
    for (int i = 0; i < options.maximum_iterations; ++i)
    {
            auto
        f = vector_t {};
        outcome.count ();
        if (not outcome.attempt (
              [&] { f = function (current); }
            , [] (auto& data) { data.function_threw = true; }
        )){
            return outcome.result (current);
        }
            auto
        j = matrix_t {};
        if (not outcome.attempt (
              [&] { j = jacobian (current); }
            , [] (auto& data) { data.derivative_threw = true; }
        )){
            return outcome.result (current);
        }
        outcome.add_iteration (current, f, j);
        before_previous = previous;
        previous = current;
            auto
        delta = vector_t {};
        for (std::size_t k = 0; k < Size; ++k)
        {
            delta[k] = -f[k];
        }
            auto
        lu = j;
        if (not detail::solve_linear_system (lu, delta))
        {
            outcome.fail (
                  [] (auto& data) { data.zero_derivative = true; }
                , [&]
                  {
                      return newton_zero_derivative_e {
                            "newton: the Jacobian matrix is singular"
                          , current
                      };
                  }
            );
            return outcome.result (current);
        }
        for (std::size_t k = 0; k < Size; ++k)
        {
            current[k] += delta[k];
        }
        if (options.converged (current, previous, before_previous, f))
        {
            return outcome.result (current);
        }
    }
    outcome.fail (
          [] (auto&) {}
        , [&]
          {
              return newton_no_convergence_e {
                    options.maximum_iterations
                  , current
              };
          }
    );
    return outcome.result (current);
}

//------------------------------------------------------------------------------
// Optional arguments: an interface for functions that find roots with these
// methods. After their own arguments, they take an initial guess (one or more
// floating-point values), the options of the method and the info to return,
// in that order, each of which may be omitted:
//     inverse (x, y)
//     inverse (x, y, guess)
//     inverse (x, y, options)
//     inverse (x, y, info)
//     inverse (x, y, guess, options)
//     inverse (x, y, guess, info)
//     inverse (x, y, options, info)
//     inverse (x, y, guess, options, info)
// Such a function takes the optional arguments as a pack, constrained with
// optional_arguments, and passes them to with_optional_arguments.

// Stands for the options that weren't given: the solver then uses the
// method's default ones.
    struct
default_options_t
{};

// Whether T is the options of a method.
    template <class T>
    struct
is_newton_options
    : std::false_type
{};

    template <class Value, class FunctionResult, class DerivativeResult>
    struct
is_newton_options <newton_options_t <Value, FunctionResult, DerivativeResult>>
    : std::true_type
{};

    template <class T>
    inline constexpr bool
is_newton_options_v = is_newton_options <T>::value;

    template <class T>
    struct
is_brent_options
    : std::false_type
{};

    template <class Value, class FunctionResult>
    struct
is_brent_options <brent_options_t <Value, FunctionResult>>
    : std::true_type
{};

    template <class T>
    inline constexpr bool
is_brent_options_v = is_brent_options <T>::value;

    template <class T>
    struct
is_bracketed_newton_options
    : std::false_type
{};

    template <class Value, class FunctionResult>
    struct
is_bracketed_newton_options <
    bracketed_newton_options_t <Value, FunctionResult>
>
    : std::true_type
{};

    template <class T>
    inline constexpr bool
is_bracketed_newton_options_v = is_bracketed_newton_options <T>::value;

    template <class T>
    struct
is_multidimensional_newton_options
    : std::false_type
{};

    template <std::size_t Size, class Value>
    struct
is_multidimensional_newton_options <
    multidimensional_newton_options_t <Size, Value>
>
    : std::true_type
{};

    template <class T>
    inline constexpr bool
is_multidimensional_newton_options_v
    = is_multidimensional_newton_options <T>::value;

    namespace
detail
{
    // The tag of an info, and whether T is one.
        template <class T>
        struct
    info_tag_of
    {
            static constexpr info_tag_t
        value = info::tag::none;
            static constexpr bool
        is_info = false;
    };

        template <info_tag_t InfoTag>
        struct
    info_tag_of <info_t <InfoTag>>
    {
            static constexpr info_tag_t
        value = InfoTag;
            static constexpr bool
        is_info = true;
    };

    // Where the optional arguments are: the number of values of the guess
    // given (0 if omitted), whether the options and the info are given, and
    // whether the arguments are in the order of the interface.
        struct
    optional_arguments_layout_t
    {
            std::size_t
        guess_count;
            bool
        has_options;
            bool
        has_info;
            bool
        valid;
    };

        template <
              std::size_t GuessCount
            , template <class> class IsOptions
            , class... Optional
        >
        consteval optional_arguments_layout_t
    optional_arguments_layout ()
    {
        // One more element than arguments, so that none is empty.
            bool const
        is_guess [] = {
              std::floating_point <std::remove_cvref_t <Optional>>...
            , false
        };
            bool const
        is_options [] = {
              IsOptions <std::remove_cvref_t <Optional>>::value...
            , false
        };
            bool const
        is_info [] = {
              info_tag_of <std::remove_cvref_t <Optional>>::is_info...
            , false
        };
            auto
        count = sizeof... (Optional);
            bool const
        has_info = count > 0 and is_info [count - 1];
        count -= has_info;
            bool const
        has_options = count > 0 and is_options [count - 1];
        count -= has_options;
            auto
        valid = count == 0 or count == GuessCount;
        for (std::size_t i = 0; i < count; ++i)
        {
            valid = valid and is_guess [i];
        }
        return { count, has_options, has_info, valid };
    }
} // namespace detail

// The optional arguments of a function whose guess has GuessCount values, and
// whose method takes the options recognized by IsOptions (e.g.
// is_newton_options).
    template <
          std::size_t GuessCount
        , template <class> class IsOptions
        , class... Optional
    >
    concept
optional_arguments = detail::optional_arguments_layout <
      GuessCount
    , IsOptions
    , Optional...
> ().valid;

// The tag of the info given, info::tag::none if omitted: what the function
// returns depends on it.
    template <class... Optional>
    inline constexpr info_tag_t
optional_info_tag = []
{
        auto
    tag = info::tag::none;
    ((tag = detail::info_tag_of <std::remove_cvref_t <Optional>>::value), ...);
    return tag;
} ();

    namespace
detail
{
    // The guess, the options and the info, in a tuple: the values given, or
    // the guess computed by default_guess (a tuple of its values),
    // default_options_t and info::none.
        template <
              std::size_t GuessCount
            , template <class> class IsOptions
            , class... Optional
        >
        requires optional_arguments <GuessCount, IsOptions, Optional...>
        auto
    complete_optional_arguments (
          auto const& default_guess
        , Optional const&... optional
    ){
            constexpr auto
        layout = optional_arguments_layout <
              GuessCount
            , IsOptions
            , Optional...
        > ();
            auto const
        given = std::forward_as_tuple (optional...);
            auto const
        guess = [&]
        {
            if constexpr (layout.guess_count == 0)
            {
                return default_guess ();
            }
            else
            {
                return [&] <std::size_t... I> (std::index_sequence <I...>)
                {
                    return std::tuple { std::get <I> (given)... };
                } (std::make_index_sequence <GuessCount> {});
            }
        } ();
            auto const
        options = [&]
        {
            if constexpr (layout.has_options)
            {
                return std::get <layout.guess_count> (given);
            }
            else
            {
                return default_options_t {};
            }
        } ();
            auto const
        info = [&]
        {
            if constexpr (layout.has_info)
            {
                return std::get <sizeof... (Optional) - 1> (given);
            }
            else
            {
                return info::none;
            }
        } ();
        return std::tuple_cat (guess, std::tuple { options, info });
    }
} // namespace detail

// Calls solver with the guess, the options and the info: those given in
// optional, or else the guess computed by default_guess (a function giving a
// tuple of its values, called only if the guess is omitted),
// default_options_t {} and info::none.
    template <
          std::size_t GuessCount
        , template <class> class IsOptions
        , class... Optional
    >
    requires optional_arguments <GuessCount, IsOptions, Optional...>
    auto
with_optional_arguments (
      auto const& solver
    , auto const& default_guess
    , Optional const&... optional
){
    return std::apply (
          solver
        , detail::complete_optional_arguments <GuessCount, IsOptions> (
              default_guess
            , optional...
          )
    );
}
} // namespace calculisto::root_finding
