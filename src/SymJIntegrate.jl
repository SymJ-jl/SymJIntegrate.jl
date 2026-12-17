"""
    SymJIntegrate

Symbolic integration for [SymJ](https://github.com/SymJ-jl/SymJ.jl), from two backends:

* [RischIntegrate](https://github.com/SymJ-jl/RischIntegrate.jl), the Risch algorithm
  with extensions for special functions;
* [SymJOSR](https://github.com/SymJ-jl/SymJOSR.jl), RUBI's integration rules from
  OpenSymbolicRules.

```julia
using SymJ, SymJIntegrate
@syms x a
integrate(x * sin(x), x)
integrate(1 / (x^2 + a), x)              # by cases on the sign of a
integrate(exp(-x^2), (x, -Inf, Inf))     # definite
integrate(sin(x)^3, x; method = :risch)  # one backend only
```

`integrate` is SymJ's: SymJ does definite integrals, integration over ℝ and the rest, with
the antiderivatives SymJIntegrate registers (`SymJ.register_integrator!`). See
[`integrate`](@ref) and [`SymJIntegrate.Options`](@ref) for how the backends are combined.
"""
module SymJIntegrate

using SymJ
using SymJ: Sym, subs, N, integrate
using Base.ScopedValues: ScopedValue, with
import RischIntegrate
import SymJOSR
using PrecompileTools: @setup_workload, @compile_workload

export integrate

include("backends.jl")

"""
    integrate(f, x; method, timeout, risch_timeout, risch_quick, check, kw...)

With SymJIntegrate loaded, `integrate`'s antiderivatives come from RischIntegrate and
SymJOSR, combined by these keywords (see [`SymJIntegrate.Options`](@ref)):

* `method = :auto`: which backends, in which order (`:risch`, `:osr`, `:risch_osr`,
  `:osr_risch`, `:shortest`);
* `timeout = 30.0`: seconds for SymJOSR;
* `risch_timeout = nothing`: seconds for RischIntegrate (by default no limit for definite
  integrals; with `:auto`, 1 s for its first try on a rational integrand and 10 s as the
  fallback). RischIntegrate out of time as the fallback throws
  `RischIntegrate.TimedOut` in place of `NotElementary`;
* `risch_quick = 0`: with `:auto`, seconds of a first try of RischIntegrate on an
  integrand that is not rational, before SymJOSR (0: none);
* `check = true`: verify SymJOSR's answers numerically.

With no `domain`, `SymJIntegrate.Options`' `domain` (`:real`). `domain = :complex` runs
RischIntegrate in its (experimental) complex mode; integrands with `abs`, `sign`, `conj`
and the like are refused. Other keywords are passed to RischIntegrate's `risch_integrate`.

With no answer from any backend, RischIntegrate's exception is thrown: `NotElementary`
when there is provably no elementary antiderivative.
"""
SymJ.integrate

# the integrator SymJ's integrate uses: RischIntegrate's (from SymJ's extension) and
# SymJOSR's combined (a priority above theirs, 1 and 2)
function _register()
    R = _ri()
    SymJ.register_integrator!(SymJ.Integrator(; name = :symjintegrate, priority = 10,
        antiderivative = _core, enter = _enter, scope = _scope, unwrap = R.unwrap,
        not_elementary = R.not_elementary, takes_sign = R.takes_sign, record_sign = () -> !_QUICK[],
        continuous_abs = R.continuous_abs, symbolic_on = R.symbolic_on))
end

function __init__()
    _register()
end

include("precompile.jl")

end
