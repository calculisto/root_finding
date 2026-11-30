#pragma once
#include <cmath>
#include <utility>
#include <type_traits>
#include <vector>
#include <tuple>
#include <array>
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

//------------------------------------------------------------------------------
// Newton method
    struct
NewtonTag
{};

// The convergence tests are called with the last three iterates, current,
// previous and before_previous (infinite at the first iteration), and with
// the function at previous.

// How it stops, by default: when f (previous) is zero, when the step is at
// most epsilon |current|, or when the step no longer shrinks while it is at
// most sqrt (epsilon) |current|. Near a simple root, a converging step shrinks
// quadratically: one that doesn't is the rounding noise of the function, and
// current is then as accurate as the function allows. The test against
// epsilon |current| alone is never met when that noise is larger, and the
// iterates cycle.
    template <std::floating_point Value, class FunctionResult>
    bool
newton_default_converged (
      Value          const& current
    , Value          const& previous
    , Value          const& before_previous
    , FunctionResult const& f
){
        using std::fabs, std::sqrt;
        constexpr auto
    epsilon = std::numeric_limits <Value>::epsilon ();
        auto const
    step = fabs (current - previous);
        auto const
    previous_step = fabs (previous - before_previous);
    return
           f == 0
        || step <= epsilon * fabs (current)
        || (step >= previous_step && step <= sqrt (epsilon) * fabs (current))
    ;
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
    select <NewtonTag, tag::evaluations, Ts...>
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
        , std::floating_point Value
        , info_tag_t InfoTag = info::tag::none
        , class FunctionResult = std::invoke_result_t <Function&, Value const&>
        , class DerivativeResult
              = std::invoke_result_t <Derivative&, Value const&>
    >
    requires
           std::invocable <Function&, Value const&>
        && std::invocable <Derivative&, Value const&>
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
    need_info_evaluations = InfoTag == info::tag::evaluations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_evaluations || need_info_convergence;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          NewtonTag
        , InfoTag
        , FunctionResult
        , DerivativeResult
        , Value
    > {};

        auto
    before_previous = std::numeric_limits <Value>::infinity ();
        auto
    previous = before_previous;
        auto
    current = initial_guess;
    for (int i = 0; i < options.max_iter; ++i)
    {
            auto
        f = FunctionResult {};
        if constexpr (need_info_evaluations)
        {
            ++info_data.evaluation_count;
        }
        try
        {
            f = function (current);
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
            df = derivative (current);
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
        before_previous = previous;
        previous = current;
        current -= f / df;
        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({current, f, df});
        }
        if (options.converged (current, previous, before_previous, f))
        {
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
        && std::convertible_to <
              std::invoke_result_t <
                  Function&
                , automatic_differentiation::dual_t <1, Value> const&
              >
            , automatic_differentiation::dual_t <1, Value>
           >
        && requires (Value& v) { v -= v / v; }
    auto
newton (
      Function&&       function
    , Value const&     initial_guess
    , newton_options_t <Value, Value, Value> const& options = {}
    ,   [[maybe_unused]]
      info_t <InfoTag> info = info::none
){
        constexpr static auto
    need_info_evaluations = InfoTag == info::tag::evaluations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_evaluations || need_info_convergence;

        [[maybe_unused]]
        auto
    info_data = info::data::select_t <
          NewtonTag
        , InfoTag
        , Value
        , Value
        , Value
    > {};

        using
    dual_type = automatic_differentiation::dual_t <1, Value>;

        auto
    before_previous = std::numeric_limits <Value>::infinity ();
        auto
    previous = before_previous;
        auto
    current = automatic_differentiation::independent_variable <1, Value> (
          initial_guess
        , 0
    );
    for (int i = 0; i < options.max_iter; ++i)
    {
            auto
        f_df = dual_type {};
        if constexpr (need_info_evaluations)
        {
            ++info_data.evaluation_count;
        }
        try
        {
            f_df = function (current);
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
        before_previous = previous;
        previous = current.value;
        current -= f / df;
        // FIXME: needed?
        current.differentials[0] = 1;

        if constexpr (need_info_convergence)
        {
            info_data.convergence.push_back ({current.value, f, df});
        }
        if (options.converged (current.value, previous, before_previous, f))
        {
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
    select <BrentTag, tag::evaluations, Ts...>
    {
            using
        type = brent_evaluations_t;
    };

        template <class Value, class FunctionResult>
        struct
    select <BrentTag, tag::convergence, Value, FunctionResult>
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
    need_info_evaluations = InfoTag == info::tag::evaluations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;
        constexpr static auto
    need_info = need_info_evaluations || need_info_convergence;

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
        if constexpr (need_info_evaluations)
        {
            ++info_data.evaluation_count;
        }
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
    select <MultidimensionalNewtonTag, tag::evaluations, Ts...>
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

// The default test of the multidimensional Newton methods: that of the
// one-dimensional ones (newton_default_converged), with the Euclidean norms of
// the steps and of current, and f (previous) zero in every component.
    template <std::size_t Size, std::floating_point Value>
    bool
default_multidimensional_newton_convergence_test (
      std::array <Value, Size> const& current
    , std::array <Value, Size> const& previous
    , std::array <Value, Size> const& before_previous
    , std::array <Value, Size> const& f
){
        using std::sqrt;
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
        f_is_zero = f_is_zero && f[i] == 0;
    }
        constexpr auto
    epsilon = std::numeric_limits <Value>::epsilon ();
        auto const
    step = detail::euclidean_norm (difference);
        auto const
    previous_step = detail::euclidean_norm (previous_difference);
        auto const
    norm = detail::euclidean_norm (current);
    return
           f_is_zero
        || step <= epsilon * norm
        || (step >= previous_step && step <= sqrt (epsilon) * norm)
    ;
}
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
           std::floating_point <Value>
        && std::convertible_to <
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
        constexpr static auto
    need_info_evaluations = InfoTag == info::tag::evaluations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_evaluations || need_info_convergence;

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
    before_previous = vector_type {};
    before_previous.fill (std::numeric_limits <Value>::infinity ());
        auto
    previous = before_previous;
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
        if constexpr (need_info_evaluations)
        {
            ++info_data.evaluation_count;
        }
        try
        {
            f_df = function (current);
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
        before_previous = previous;
        previous = detail::values (current);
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
        if (options.converged (
              current_value
            , previous
            , before_previous
            , current_f
        ))
        {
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
        , std::floating_point Value
        , info_tag_t InfoTag = info::tag::none
    >
    requires (
           std::convertible_to <
              std::invoke_result_t <Function&, std::array <Value, Size> const&>
            , std::array <Value, Size>
           >
        && std::convertible_to <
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
        constexpr static auto
    need_info_evaluations = InfoTag == info::tag::evaluations;
        constexpr static auto
    need_info_convergence = InfoTag == info::tag::convergence;;
        constexpr static auto
    need_info = need_info_evaluations || need_info_convergence;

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

        auto
    before_previous = vector_type {};
    before_previous.fill (std::numeric_limits <Value>::infinity ());
        auto
    previous = before_previous;
        auto
    current = initial_guess;
    for (int i = 0; i < options.max_iter; ++i)
    {
            auto
        f = vector_type {};
        if constexpr (need_info_evaluations)
        {
            ++info_data.evaluation_count;
        }
        try
        {
            f = function (current);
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
            j = jacobian (current);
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
        before_previous = previous;
        previous = current;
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
        if (options.converged (current, previous, before_previous, f))
        {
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
