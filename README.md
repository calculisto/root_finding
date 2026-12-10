# calculisto::root_finding
A C++20 header-only library to compute the root of numerical functions, using
Newton's method, Newton's method kept in a bracket, or Brent's method (R. P.
Brent, *Algorithms for Minimization without Derivatives*, chapter 4,
Prentice-Hall, 1973).

## Dependencies
- A C++20 compiler. gcc 13 rejects some uses of the methods ("info_tag_t's
  copy constructor used before its definition"): use gcc 14 or later.
- The [automatic_differentiation][ad] library,
  version 0.1. With CMake, if it isn't installed, CMake downloads it.
- [CMake](https://cmake.org) 3.25 or later, to install the library or run the
  tests.
- To run the tests, the [doctest](https://github.com/doctest/doctest) library,
  version 2.5 or later. If it isn't installed, CMake downloads it.

## Installation
This is a header-only library. It can be used in any of these ways:
- copy the `include` directory where your compiler can find it, with that of
  automatic_differentiation;
- from a CMake project, with `add_subdirectory` or `FetchContent`, then link to
  the `calculisto::root_finding` target;
- install it with CMake:
  ```
  cmake --preset dev
  cmake --install build/dev --prefix <directory>
  ```
  then, from a CMake project:
  ```cmake
  find_package (calculisto_root_finding 0.1 REQUIRED)
  target_link_libraries (<target> PRIVATE calculisto::root_finding)
  ```
  adding `<directory>` to `CMAKE_PREFIX_PATH` if it isn't a standard location.
  If CMake downloaded automatic_differentiation, it is installed too, in the
  same directory.

## Tests
To configure, build and run the tests with the default compiler, execute
```
cmake --workflow --preset dev
```
in the root directory of the project. The tests are compiled with warnings as
errors, and run with the address sanitizer and, except with MSVC and clang-cl,
the undefined behavior sanitizer. They also check that the installed library
can be used with `find_package`.

With clang-cl, the address sanitizer doesn't detect the use of the stack after
a return: its instrumentation crashes a function whose catch handler is left
by an exception ([llvm/llvm-project#215376][215376]).

Other presets select a compiler: `gcc`, `clang`, `clang-libcxx`, and on
Windows `msvc` and `clang-cl`. `cmake --list-presets=workflow` lists them.

## License
SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

## Affiliation
This material is developed by the Numerical Modelling platform at the
Institut des Sciences de la Terre d'Orléans (https://www.isto-orleans.fr),
a joint laboratory of the University of Orléans (https://www.univ-orleans.fr),
the french National Center For Scientific Research (https://www.cnrs.fr) and
the french Geological Survey (https://www.brgm.fr).

[![logo ISTO][isto-logo]][isto] &emsp;
[![logo CNRS][cnrs-logo]][cnrs] &emsp;
[![logo UO][uo-logo]][uo] &emsp;
[![logo BRGM][brgm-logo]][brgm]

[isto-logo]: https://calcul-isto.cnrs-orleans.fr/logos/isto-156.png
[isto]: https://www.isto-orleans.fr
[cnrs-logo]: https://calcul-isto.cnrs-orleans.fr/logos/cnrs-128.png
[cnrs]: https://www.cnrs.fr
[uo-logo]: https://calcul-isto.cnrs-orleans.fr/logos/uo-128.png
[uo]: https://www.univ-orleans.fr
[brgm-logo]: https://calcul-isto.cnrs-orleans.fr/logos/brgm-256.png
[brgm]: https://www.brgm.fr
[ad]: https://github.com/calculisto/automatic_differentiation
[215376]: https://github.com/llvm/llvm-project/issues/215376
