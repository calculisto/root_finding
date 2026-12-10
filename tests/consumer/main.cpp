#include <calculisto/root_finding/root_finding.hpp>
    using calculisto::root_finding::brent;
    using calculisto::root_finding::newton;

    int
main ()
{
    // The secant step of brent gives the root of a linear function exactly,
    // and newton, with automatic differentiation (the dependency), too.
        auto const
    linear = [] (auto const& x) { return x - 0.25; };
    return brent (linear, -1., 1.) == 0.25 and newton (linear, 1.) == 0.25
        ? 0
        : 1;
}
