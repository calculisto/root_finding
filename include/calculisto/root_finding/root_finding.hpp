#pragma once
#include <cmath>
#include <utility>
#include <type_traits>
#include <vector>
#include <tuple>
#include <numbers>
#include <numbers>
#include <array>
#include <ranges>
#include <valarray>
#include <functional>
#include <limits>
#include <concepts>
#include <cstddef>
// For automatic differentiation
#include <calculisto/automatic_differentiation/automatic_differentiation.hpp>

    namespace
calculisto::root_finding
{
    namespace
defaults
{
        struct
    options_t
    {
            int
        max_iter = 100;
    };

        struct
    no_convergence_e
    {};
} // namespace defaults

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
        iterations = info_tag_t { 1 };
            constexpr auto
        convergence = info_tag_t { 2 };
    }
        constexpr auto
    none = info_t <tag::none> {};
        constexpr auto
    iterations = info_t <tag::iterations> {};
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
        base_iterations_t
            : base_t
        {
                int
            iteration_count;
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

//------------------------------------------------------------------------------
// Newton method
    struct
NewtonTag
{};

// How it stops, by default
    template <
          class Value
        , class FunctionResult
    >
    bool
newton_default_converged (
      Value            const& current
    , Value            const& past
    , FunctionResult   const& result
){
        using std::fabs;
    return
           fabs ((past - current) / current)
           <
           std::numeric_limits <Value>::epsilon ()
        || result == 0;
    ;
}

// Build an alternative simple convergence predicate
    template <class Value>
    auto
make_newton_simple_converged (Value const& tolerance)
{
    return [=](auto const& current, auto const& past, auto const& result)
    {
            using std::fabs;
        return fabs ((past - current) / current) < tolerance || result == 0;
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
    max_iter = 100;
        std::function <bool (
          Value const&
        , Value const&
        , FunctionResult const&
    )>
    converged = &newton_default_converged <Value, FunctionResult>;
};

// What it might throw
    using
newton_no_convergence_e = defaults::no_convergence_e;

    struct
newton_zero_derivative_e
{};

// What info it might return
    namespace
info::data
{
        struct
    newton_iterations_t
        : base_iterations_t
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
    convergence_newton_t
        : base_t
    {
            bool
        zero_derivative = false;
            bool
        derivative_threw = false;
            std::vector <std::tuple <
                  Value
                , FunctionResult
                , DerivativeResult
            >>
        convergence;
    };

        template <class... Ts>
        struct
    select <NewtonTag, tag::iterations, Ts...>
    {
            using
        type = newton_iterations_t;
    };

        template <
              class FunctionResult
            , class DerivativeResult
            , class Value
        >
        struct
    select <NewtonTag, tag::convergence, FunctionResult, DerivativeResult, Value>
    {
            using
        type = convergence_newton_t <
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
        , class Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult = std::invoke_result_t <Function, Value>
        , class DerivativeResult = std::invoke_result_t <Derivative, Value>
    >
    requires
           std::invocable <Function, Value>
        && std::invocable <Derivative, Value>
        && requires (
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
    , newton_options_t <Value, FunctionResult, DerivativeResult> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        constexpr static auto
    need_info_iterations = InfoTag == info::tag::iterations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_iterations || need_info_convergence;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          NewtonTag
        , InfoTag
        , FunctionResult
        , DerivativeResult
        , Value
    > {};

        Value
    past;
        Value
    current = initial_guess;
    for (int i = 0; i < options.max_iter; ++i)
    {
            auto
        f = FunctionResult {};
        try
        {
            f = std::forward <Function> (function) (current);
        }
        catch (...)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.function_threw = true;
                return std::pair { current, info_data };
            }
            else
            {
                throw;
            }
        }
            auto
        df = DerivativeResult {};
        try
        {
            df = std::forward <Derivative> (derivative) (current);
        }
        catch (...)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.derivative_threw = true;
                return std::pair { current, info_data };
            }
            else
            {
                throw;
            }
        }
        if (df == 0.)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.zero_derivative = true;
                return std::pair { current, info_data };
            }
            else
            {
                throw newton_zero_derivative_e {};
            }
        }
        past = current;
        current -= f / df;
        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({current, f, df});
        }
        if (options.converged (current, past, f))
        {
            if constexpr (need_info_iterations)
            {
                info_data.iteration_count = i;
            }
            if constexpr (need_info)
            {
                return std::pair { current, info_data };
            }
            else
            {
                return current;
            }
        }
    }
    if constexpr (need_info)
    {
        info_data.converged = false;
        return std::pair { current, info_data };
    }
    else
    {
        throw newton_no_convergence_e {};
    }
}

//------------------------------------------------------------------------------
// Newton method with automatic differenciation
    template <
          class Function
        , class Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult = std::invoke_result_t <Function, Value>
        , class DerivativeResult = FunctionResult
        , class Derivative = Function
    >
    requires
           automatic_differentiation::dual_value_type <Value>
        && std::invocable <Function, Value>
        && requires (Value& v) { v -= v / v; }
    auto
newton (
      Function&&       function
    , Value const&     initial_guess
    , newton_options_t <Value, FunctionResult, DerivativeResult> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
    static_assert (
          std::same_as <FunctionResult, Value>
        , "automatic differentiation requires this"
    );
        constexpr static auto
    need_info_iterations = InfoTag == info::tag::iterations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_iterations || need_info_convergence;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          NewtonTag
        , InfoTag
        , FunctionResult
        , DerivativeResult
        , Value
    > {};

        using
    dual_type = automatic_differentiation::dual_t <1, Value>;

        auto 
    past = dual_type {};
        auto
    current = automatic_differentiation::independent_variable <1, Value> (
          initial_guess
        , 0
    );
    for (int i = 0; i < options.max_iter; ++i)
    {
            auto
        f_df = dual_type {};
        try
        {
            f_df = std::forward <Function> (function) (current);
        }
        catch (...)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.function_threw = true;
                return std::pair { current.value, info_data };
            }
            else
            {
                throw;
            }
        }
            const auto
        f = f_df.value;
            const auto
        df = f_df.differentials[0];
        if (df == 0.)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.zero_derivative = true;
                return std::pair { current.value, info_data };
            }
            else
            {
                throw newton_zero_derivative_e {};
            }
        }
        past = current;
        current -= f / df;
        // FIXME: needed?
        current.differentials[0] = 1;

        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({current.value, f, df});
        }
        if (options.converged (current.value, past.value, f))
        {
            if constexpr (need_info_iterations)
            {
                info_data.iteration_count = i;
            }
            if constexpr (need_info)
            {
                return std::pair { current.value, info_data };
            }
            else
            {
                return current.value;
            }
        }
    }
    if constexpr (need_info)
    {
        info_data.converged = false;
        return std::pair { current.value, info_data };
    }
    else
    {
        throw newton_no_convergence_e {};
    }
}

//------------------------------------------------------------------------------
// Brent's method: R. P. Brent, Algorithms for Minimization without
// Derivatives, chapter 4, Prentice-Hall, 1973, as translated in Forsythe,
// Malcolm and Moler's zeroin (netlib). Finds a root of f between a and b,
// where f changes sign, combining bisection, the secant rule and inverse
// quadratic interpolation: it always converges, in at most about the square
// of the number of steps of a bisection.
    struct
BrentTag
{};

// Brent's own convergence test: the root is known to within the given
// absolute tolerance, plus 4 epsilon relative to it. It is called with the
// best estimate b, the other end c of the bracket, and the values of f
// there: it stops when f (b) == 0 or |c - b| / 2 <= 2 epsilon |b| +
// tolerance / 2.
    template <std::floating_point Value>
    auto
make_brent_converged (Value const& tolerance = 0)
{
    return [=] <class FunctionResult> (
          Value const&          best
        , Value const&          other
        , FunctionResult const& f_best
        , FunctionResult const& /* f_other */
    ){
            using std::fabs;
        return
               f_best == 0
            || fabs (other - best) / 2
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
    max_iter = 2000;
    // An absolute tolerance on the root, used by the default convergence test
    // and by Brent's steps: near the root, no step is shorter than
    // 2 epsilon |b| + tolerance / 2.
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

    using
brent_no_convergence_e = defaults::no_convergence_e;

// f (a) and f (b) have the same sign, and neither is zero: no root is known
// to lie between a and b.
    struct
brent_no_sign_change_e
{};

    namespace
info::data
{
        struct
    brent_iterations_t
        : base_iterations_t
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
    select <BrentTag, tag::iterations, Ts...>
    {
            using
        type = brent_iterations_t;
    };

        template <class Value, class FunctionResult>
        struct
    select <BrentTag, tag::convergence, Value, FunctionResult>
    {
            using
        type = brent_convergence_t <Value, FunctionResult>;
    };
} // namespace info::data

// The root, or with info, the root and the info. The iteration count is the
// number of evaluations of f besides those at a and b. If f (a) or f (b) is
// zero, that end is returned at once.
    template <
          class Function
        , std::floating_point Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult = std::invoke_result_t <Function&, Value const&>
    >
    requires
           std::invocable <Function&, Value const&>
        && std::floating_point <FunctionResult>
    auto
brent (
      Function&& function
    , Value      a
    , Value      b
    , brent_options_t <Value, FunctionResult> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        constexpr static auto
    need_info_iterations = InfoTag == info::tag::iterations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;
        constexpr static auto
    need_info = need_info_iterations || need_info_convergence;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          BrentTag
        , InfoTag
        , Value
        , FunctionResult
    > {};

        using std::fabs;
        auto const
    same_sign = [] (FunctionResult const& x, FunctionResult const& y)
    {
        return (x > 0 && y > 0) || (x < 0 && y < 0);
    };
    // The result, with the info if requested.
        auto const
    result = [&] (Value const& x)
    {
        if constexpr (need_info)
        {
            return std::pair { x, info_data };
        }
        else
        {
            return x;
        }
    };
    // Evaluates f; with info, records an exception instead of letting it
    // through.
        auto
    evaluate = [&] (Value const& x, FunctionResult& fx)
    {
        if constexpr (need_info)
        {
            try
            {
                fx = function (x);
            }
            catch (...)
            {
                info_data.converged = false;
                info_data.function_threw = true;
                return false;
            }
        }
        else
        {
            fx = function (x);
        }
        return true;
    };

    if constexpr (need_info_iterations)
    {
        info_data.iteration_count = 0;
    }
        auto
    fa = FunctionResult {};
        auto
    fb = FunctionResult {};
    if (not evaluate (a, fa) || not evaluate (b, fb))
    {
        return result (b);
    }
    if (fa == 0)
    {
        return result (a);
    }
    if (fb == 0)
    {
        return result (b);
    }
    if (same_sign (fa, fb))
    {
        if constexpr (need_info)
        {
            info_data.converged = false;
            info_data.no_sign_change = true;
            return result (b);
        }
        else
        {
            throw brent_no_sign_change_e {};
        }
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
        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({ b, c, fb, fc });
        }
        if (options.converged (b, c, fb, fc))
        {
            if constexpr (need_info_iterations)
            {
                info_data.iteration_count = iteration;
            }
            return result (b);
        }
        if (iteration == options.max_iter)
        {
            break;
        }
            auto const
        tol1 = 2 * epsilon * fabs (b) + options.tolerance / 2;
            auto const
        xm = (c - b) / 2;
        if (fabs (e) < tol1 || fabs (fa) <= fabs (fb))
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
            if (inside && shrinking)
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
            return result (b);
        }
        if (same_sign (fb, fc))
        {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
    }
    if constexpr (need_info)
    {
        info_data.converged = false;
        return result (b);
    }
    else
    {
        throw brent_no_convergence_e {};
    }
}

//------------------------------------------------------------------------------
// Bracket an extremum
    struct
BracketExtremaTag
{};
// https://stackoverflow.com/a/58876657/1622545
    struct
bracket_minimum_options_t
{
        int
    max_iter = 100;
        double
    gold = std::numbers::phi;
};

    struct
bracket_minimum_no_convergence_e
{};

    namespace
info::data
{
        struct
    bracket_minimum_iterations_t
        : base_iterations_t
    {};

        template <
              class Value
            , class FunctionResult
        >
        struct
    bracket_minimum_convergence_t
        : base_t
    {
            std::vector <std::array <std::pair <
                  Value
                , FunctionResult
            >, 3>>
        convergence;
    };
        template <class... Ts>
        struct
    select <BracketExtremaTag, tag::iterations, Ts...>
    {
            using
        type = bracket_minimum_iterations_t;
    };

        template <
              class Function
            , class Value
        >
        struct
    select <BracketExtremaTag, tag::convergence, Function, Value>
    {
            using
        type = bracket_minimum_convergence_t <
              Value
            , std::invoke_result_t <Function, Value>
        >;
    };
} // namespace info::data

    template <
          class Function
        , class Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult = std::invoke_result_t <Function, Value>
        , class Return = std::tuple <Value, Value, FunctionResult, FunctionResult>
    >
    requires std::invocable <Function, Value>
    auto
bracket_minimum (
      Function&& function
    , Value      a
    , Value      b
    , bracket_minimum_options_t const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        constexpr static auto
    need_info_iterations = InfoTag == info::tag::iterations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_iterations || need_info_convergence;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          BracketExtremaTag
        , InfoTag
        , Function
        , Value
    > {};

        FunctionResult
      fa
    , fb
    ;
    try
    {
        fa = std::forward <Function> (function) (a);
        fb = std::forward <Function> (function) (b);
    }
    catch (...)
    {
        if constexpr (need_info)
        {
            info_data.converged = false;
            info_data.function_threw = true;
            return std::pair { Return {}, info_data };
        }
        else
        {
            throw;
        }
    }
        auto
    h = b - a;
    if (fa < fb)
    {
        h = -h;
            using std::swap;
        swap (a, b);
        swap (fa, fb);
    }
    for (auto i = 0; i < options.max_iter; ++i)
    {
            const auto
        c = b + h;
            FunctionResult
        fc;
        try
        {
            fc = std::forward <Function> (function) (c);
        }
        catch (...)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.function_threw = true;
                return std::pair { Return { a, c, fa, fc }, info_data };
            }
            else
            {
                throw;
            }
        }
        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({{{ a, fa }, { b, fb }, { c, fc }}});
        }
        if (fc > fb)
        {
            if constexpr (need_info_iterations)
            {
                info_data.iteration_count = i;
            }
            if constexpr (need_info)
            {
                return std::pair { Return { a, c, fa, fc }, info_data };
            }
            else
            {
                return Return { a, c, fa, fc };
            }
        }
        a  = b;
        fa = fb;
        b  = c;
        fb = fc;
        h *= options.gold;
    }
    if constexpr (need_info)
    {
        info_data.converged = false;
        return std::pair { Return {}, info_data };
    }
    else
    {
        throw bracket_minimum_no_convergence_e {};
    }
}

//------------------------------------------------------------------------------
// Golden section search
    struct
GoldenSectionTag
{};

    template <class Value>
    struct
golden_section_options_t
{
        Value
    tolerance = std::numeric_limits <Value>::epsilon ();
        bracket_minimum_options_t
    bracket_minimum_options = bracket_minimum_options_t {};
};

    using
golden_section_no_convergence_e = defaults::no_convergence_e;

    namespace
info::data
{
        struct
    golden_section_iterations_t
        : base_iterations_t
    {
            bracket_minimum_iterations_t
        bracket_minimum_info;
    };

        template <
              class Value
            , class FunctionResult
        >
        struct
    golden_section_convergence_t
        : base_t
    {
            bracket_minimum_convergence_t <Value, FunctionResult>
        bracket_minimum_info;
            std::vector <std::tuple <
                  std::pair <Value, FunctionResult>
                , std::pair <Value, FunctionResult>
                , std::pair <Value, FunctionResult>
                , std::pair <Value, FunctionResult>
            >>
        convergence;
    };

        template <class... Ts>
        struct
    select <GoldenSectionTag, tag::iterations, Ts...>
    {
            using
        type = golden_section_iterations_t;
    };

        template <
              class Function
            , class Value
        >
        struct
    select <GoldenSectionTag, tag::convergence, Function, Value>
    {
            using
        type = golden_section_convergence_t <
              Value
            , std::invoke_result_t <Function, Value>
        >;
    };
} // namespace info::data

    template <
          class Function
        , class Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult = std::invoke_result_t <Function, Value>
    >
    requires std::invocable <Function, Value>
    auto
golden_section (
      Function&&        function
    , Value             a
    , Value             b
    , golden_section_options_t <Value> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        constexpr static auto
    need_info_iterations = InfoTag == info::tag::iterations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_iterations || need_info_convergence;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          GoldenSectionTag
        , InfoTag
        , Function
        , Value
    > {};

        FunctionResult
      fa
    , fb
    ;
    if constexpr (need_info)
    {
            auto
        [r, in] = bracket_minimum (
              std::forward <Function> (function)
            , a
            , b
            , options.bracket_minimum_options
            , info
        );
            std::tie
        (a, b, fa, fb) = std::move (r);
        info_data.bracket_minimum_info = std::move (in);
        if (!info_data.bracket_minimum_info.converged)
        {
            info_data.converged = false;
            return std::pair { 0., info_data};
        }
    }
    else
    {
            std::tie
        (a, b, fa, fb) = bracket_minimum (
              std::forward <Function> (function)
            , a
            , b
            , options.bracket_minimum_options
        );
    }
    if (a > b)
    {
            using std::swap;
        swap (a, b);
    }
        using std::numbers::phi;
        auto
    h = b - a;
        auto
    c = a + h / phi / phi;
        auto
    d = a + h / phi;
        FunctionResult
      fc
    , fd
    ;
    try
    {
        fc = std::forward <Function> (function) (c);
        fd = std::forward <Function> (function) (d);
    }
    catch (...)
    {
        if constexpr (need_info)
        {
            info_data.converged = false;
            info_data.function_threw = true;
            return std::pair { 0., info_data };
        }
        else
        {
            throw;
        }
    }
    // FIXME: check for overflow
        using std::ceil;
        const auto
    n = static_cast <int> (std::round (
        ceil (log (options.tolerance / h) / log (1. / phi))
    ));
    if constexpr (need_info_convergence)
    {
        info_data.convergence.push_back ({
              { a, fa }
            , { c, fc }
            , { d, fd }
            , { b, fb }
        });
    }
    for (auto i = 0; i < n; ++i)
    {
        if (fc < fd)
        {
            b  = d;
            d  = c;
            fd = fc;
            h  = h / phi;
            c  = a + h / phi / phi;
            try
            {
                fc = std::forward <Function> (function) (c);
            }
            catch (...)
            {
                if constexpr (need_info)
                {
                    info_data.converged = false;
                    info_data.function_threw = true;
                    return std::pair { 0., info_data };
                }
                else
                {
                    throw;
                }
            }
        }
        else
        {
            a  = c;
            c  = d;
            fc = fd;
            h  = h / phi;
            d  = a + h / phi;
            try
            {
                fd = std::forward <Function> (function) (d);
            }
            catch (...)
            {
                if constexpr (need_info)
                {
                    info_data.converged = false;
                    info_data.function_threw = true;
                    return std::pair { 0., info_data };
                }
                else
                {
                    throw;
                }
            }
        }
        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({ { a, fa }, { c, fc }, { d, fd }, { b, fb } });
        }
    }
    if constexpr (need_info_iterations)
    {
        info_data.iteration_count = n;
    }
    if (fc < fd)
    {
        if constexpr (need_info)
        {
            return std::pair { (a + d) / 2., info_data };
        }
        else
        {
            return (a + d) / 2.;
        }
    }
    if constexpr (need_info)
    {
        return std::pair { (c + b) / 2., info_data };
    }
    else
    {
        return (c + b) / 2.;
    }
}

//------------------------------------------------------------------------------
// Powell
    struct
PowellTag
{};

    template <class Value, class FunctionResult>
    struct
powell_options_t
{
        int
    max_iter = 100;
        FunctionResult
    tolerance = std::numeric_limits <FunctionResult>::epsilon ();
        golden_section_options_t <Value>
    golden_section_options = {};
};

    using
powell_no_convergence_e = defaults::no_convergence_e;

    namespace
info::data
{
        struct
    powell_iterations_t
        : base_iterations_t
    {
            golden_section_iterations_t
        golden_section_info;
    };

        template <
              class Function
            , class Value
            , class FunctionResult = std::invoke_result_t <Function, std::valarray <Value>>
        >
        struct
    powell_convergence_t
        : base_t
    {
            std::vector <golden_section_convergence_t <Value, FunctionResult>>
        golden_section_info;
            std::vector <std::tuple <
                  int
                , std::size_t
                , FunctionResult
                , std::valarray <Value>
            >>
        convergence;
    };

        template <class... Ts>
        struct
    select <PowellTag, tag::iterations, Ts...>
    {
            using
        type = powell_iterations_t;
    };

        template <
              class Function
            , class Value
        >
        struct
    select <PowellTag, tag::convergence, Function, Value>
    {
            using
        type = powell_convergence_t <
              Function
            , Value
        >;
    };
} // namespace info::data

/* Don't know how to properly mix lambda capture and perfect forwarding, so we
 * copy the functor. See
 * https://stackoverflow.com/q/54418941/1622545
 */
    template <
          class Function
        , class Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult = std::invoke_result_t <Function, std::valarray <Value>>
    >
    requires std::invocable <Function, std::valarray <Value>>
    auto
powell (
      Function                function
    , std::valarray <Value>&& init
    , powell_options_t <Value, FunctionResult> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        constexpr static auto
    need_info_iterations = InfoTag == info::tag::iterations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_iterations || need_info_convergence;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          PowellTag
        , InfoTag
        , Function
        , Value
    > {};

        const auto
    n = init.size ();
        auto
    xi = std::valarray (std::valarray (0., n), n);
    for (std::size_t i = 0; i < n; ++i)
    {
        xi[i][i] = 1.;
    }
        auto
    p = std::valarray (init);
        FunctionResult
    f;
    if constexpr (need_info)
    {
        try
        {
            f = function (p);
        }
        catch (...)
        {
            info_data.converged = false;
            info_data.function_threw = true;
            return std::pair { p, info_data };
        }
    }
    for (int j = 1; j <= options.max_iter; ++j)
    {
            auto
        p0 = p;
            auto
        f0 = f;
            auto
        delta = std::numeric_limits <Value>::min ();
            auto
        max_index = std::size_t {};
        for (std::size_t i = 0; i < n; ++i)
        {
                auto
            f_ = [&](auto lambda){ return function (p + lambda * xi[i]); };
                Value
            lambda;
            if constexpr (need_info)
            {
                    auto
                [ lam, inf ] = golden_section (f_, 0., 0.1, options.golden_section_options, info);
                info_data.golden_section_info.push_back (std::move (inf));
                if (!info_data.golden_section_info.back ().converged)
                {
                    info_data.converged = false;
                    return std::pair { p, info_data };
                }
                lambda = std::move (lam);
            }
            else
            {
                lambda = golden_section (f_, 0., 0.1, options.golden_section_options);
            }
            p += lambda * xi[i];
                const auto
            f_prev = f;
            if constexpr (need_info)
            {
                try
                {
                    f = function (p);
                }
                catch (...)
                {
                    info_data.converged = false;
                    info_data.function_threw = true;
                    return std::pair { p, info_data };
                }
            }
            if (f_prev - f > delta)
            {
                delta = f_prev - f;
                max_index = i;
            }
            if constexpr (need_info_convergence)
            {
                info_data.convergence.push_back ({j, i, f, p});
            }
        }
        // The function at the point extrapolated along the average direction.
            const auto
        f_extrapolated = function (2. * p - p0);
        if (f_extrapolated < f0 && (f0 - 2. * f + f_extrapolated)
            * pow (f0 - f - delta, 2.) < 0.5 * pow (f0 - f_extrapolated, 2.)
        ){
                const auto
            xi_ = p - p0;
                auto
            f_ = [&](auto lambda){ return function (p + lambda * xi_); };
                Value
            lambda;
            if constexpr (need_info)
            {
                    auto
                [ lam, inf ] = golden_section (f_, 0., 0.1, options.golden_section_options, info);
                info_data.golden_section_info.push_back (std::move (inf));
                if (!info_data.golden_section_info.back ().converged)
                {
                    info_data.converged = false;
                    return std::pair { p, info_data };
                }
                lambda = std::move (lam);
            }
            else
            {
                lambda = golden_section (f_, 0., 0.1, options.golden_section_options);
            }
            xi[max_index] = xi_;
            p += lambda * xi_;
            if constexpr (need_info)
            {
                try
                {
                    f = function (p);
                }
                catch (...)
                {
                    info_data.converged = false;
                    info_data.function_threw = true;
                    return std::pair { p, info_data };
                }
            }
            if constexpr (need_info_convergence)
            {
                info_data.convergence.push_back ({j, n, f, p});
            }
        }
        if (fabs (f - f0) < options.tolerance)
        {
            if constexpr (need_info)
            {
                return std::pair { p, info_data };
            }
            else
            {
                return p;
            }
        }
    }
    info_data.converged = false;
    return std::pair { p, info_data };
}

//------------------------------------------------------------------------------
// Multidimensional Newton methods: the unknowns and the values of the function
// are in a std::array <Value, Size>, the Jacobian matrix in a
// std::array <std::array <Value, Size>, Size> (row i, column k: j[i][k]).
    struct
MultidimensionalNewtonTag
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
    )
    {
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
    select <MultidimensionalNewtonTag, tag::iterations, Ts...>
    {
            using
        type = newton_iterations_t;
    };

        template <
              class FunctionResult
            , class DerivativeResult
            , class Range
        >
        struct
    select <MultidimensionalNewtonTag, tag::convergence, FunctionResult, DerivativeResult, Range>
    {
            using
        type = convergence_newton_t <
              Range
            , FunctionResult
            , DerivativeResult
        >;
    };
} // namespace info::data

    template <std::size_t Size, class Value>
    bool
default_multidimensional_newton_convergence_test (
      std::array <Value, Size> const& current
    , std::array <Value, Size> const& past
    , std::array <Value, Size> const& result
){
        auto
    difference = std::array <Value, Size> {};
        auto
    result_squared_norm = Value {};
    for (std::size_t i = 0; i < Size; ++i)
    {
        difference[i] = past[i] - current[i];
        result_squared_norm += result[i] * result[i];
    }
    return
            detail::euclidean_norm (difference)
            / detail::euclidean_norm (current)
            <
            std::numeric_limits <Value>::epsilon ()
        || result_squared_norm == 0
    ;
};
    template <std::size_t Size, class Value>
    struct
multidimensional_newton_options_t
{
        int
    max_iter = 100;
        std::function <bool (
          std::array <Value, Size> const&
        , std::array <Value, Size> const&
        , std::array <Value, Size> const&
    )>
    converged = &default_multidimensional_newton_convergence_test <Size, Value>;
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
           automatic_differentiation::dual_value_type <Value>
        && std::convertible_to <
              std::invoke_result_t <
                  Function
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
        constexpr static auto
    need_info_iterations = InfoTag == info::tag::iterations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_iterations || need_info_convergence;

        using
    dual_type = automatic_differentiation::dual_t <Size, Value>;
        using
    vector_type = std::array <Value, Size>;
        using
    matrix_type = jacobian_t <Value, Size>;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          MultidimensionalNewtonTag
        , InfoTag
        , vector_type
        , matrix_type
        , vector_type
    > {};

        auto
    past = std::array <dual_type, Size> {};
        auto
    current = std::array <dual_type, Size> {};

    for (std::size_t i = 0; i < Size; ++i)
    {
        current[i] = automatic_differentiation::independent_variable <
              Size
            , Value
        > (initial_guess[i], i);
    }
        auto
    jacobian = matrix_type {};
        auto
    delta = vector_type {};
        auto
    f_df = std::array <dual_type, Size> {};
    for (int iter = 0; iter < options.max_iter; ++iter)
    {
        try
        {
            f_df = std::forward <Function> (function) (current);
        }
        catch (...)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.function_threw = true;
                return std::pair { detail::values (current), info_data };
            }
            else
            {
                throw;
            }
        }
        for (std::size_t i = 0; i < Size; ++i)
        {
            delta[i] = -f_df[i].value;
            for (std::size_t j = 0; j < Size; ++j)
            {
                jacobian[i][j] = f_df[i].differentials[j];
            }
        }
        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({ detail::values (current), detail::values (f_df), jacobian});
        }
        past = current;
        if (not detail::solve_linear_system (jacobian, delta))
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.zero_derivative = true;
                return std::pair { detail::values (current), info_data };
            }
            else
            {
                throw newton_zero_derivative_e {};
            }
        }
        for (std::size_t i = 0; i < Size; ++i)
        {
            current[i].value += delta[i];
        }
            auto const
        current_value = detail::values (current);
            auto const
        current_f = detail::values (f_df);
        if (options.converged (current_value, detail::values (past), current_f))
        {
            if constexpr (need_info_iterations)
            {
                info_data.iteration_count = iter;
            }
            if constexpr (need_info)
            {
                return std::pair { current_value, info_data };
            }
            else
            {
                return current_value;
            }
        }
    }
    if constexpr (need_info)
    {
        info_data.converged = false;
        return std::pair { detail::values (current), info_data };
    }
    else
    {
        throw newton_no_convergence_e {};
    }
}
//------------------------------------------------------------------------------
// Multidimensional Newton method with a jacobian
    template <
          std::size_t Size
        , class Function
        , class Jacobian
        , class Value
        , info_tag_t InfoTag = info::tag::none
    >
    requires (
           std::convertible_to <
              std::invoke_result_t <Function, std::array <Value, Size> const&>
            , std::array <Value, Size>
           >
        && std::convertible_to <
              std::invoke_result_t <Jacobian, std::array <Value, Size> const&>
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
        constexpr static auto
    need_info_iterations = InfoTag == info::tag::iterations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_iterations || need_info_convergence;

        using
    vector_type = std::array <Value, Size>;
        using
    matrix_type = jacobian_t <Value, Size>;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          NewtonTag
        , InfoTag
        , vector_type
        , matrix_type
        , vector_type
    > {};

        vector_type
    past;
        vector_type
    current = initial_guess;
    for (int i = 0; i < options.max_iter; ++i)
    {
            auto
        f = vector_type {};
        try
        {
            f = std::forward <Function> (function) (current);
        }
        catch (...)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.function_threw = true;
                return std::pair { current, info_data };
            }
            else
            {
                throw;
            }
        }
            auto
        j = matrix_type {};
        try
        {
            j = std::forward <Jacobian> (jacobian) (current);
        }
        catch (...)
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.derivative_threw = true;
                return std::pair { current, info_data };
            }
            else
            {
                throw;
            }
        }
        past = current;
            auto
        delta = vector_type {};
        for (std::size_t k = 0; k < Size; ++k)
        {
            delta[k] = -f[k];
        }
            auto
        lu = j;
        if (not detail::solve_linear_system (lu, delta))
        {
            if constexpr (need_info)
            {
                info_data.converged = false;
                info_data.zero_derivative = true;
                return std::pair { current, info_data };
            }
            else
            {
                throw newton_zero_derivative_e {};
            }
        }
        for (std::size_t k = 0; k < Size; ++k)
        {
            current[k] += delta[k];
        }
        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({current, f, j});
        }
        if (options.converged (current, past, f))
        {
            if constexpr (need_info_iterations)
            {
                info_data.iteration_count = i;
            }
            if constexpr (need_info)
            {
                return std::pair { current, info_data };
            }
            else
            {
                return current;
            }
        }
    }
    if constexpr (need_info)
    {
        info_data.converged = false;
        return std::pair { current, info_data };
    }
    else
    {
        throw newton_no_convergence_e {};
    }
}
} // namespace calculisto::root_finding
