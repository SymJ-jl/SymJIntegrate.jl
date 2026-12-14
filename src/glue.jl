# RischIntegrate's answers for SymJ's integrate (src/integrate.jl and src/definite.jl in
# SymJ, which do the rest: integration over ℝ, pieces, cases on parameter signs, definite
# integrals): its wrappers of root sums and special-function terms as expressions where
# they are, their derivatives, and whether it takes a sign oracle.

# an answer with no root sums is its elementary part, an expression like any other
# (x*₂F₁(…) for 1/sqrt(1 + x^3), whose limit failed on the wrapper; SymPy #24879)
# A ₂F₁ term (HypTerm, c α^q x^(m+1)/(m+1) ₂F₁(-q, (m+1)/n; (m+1)/n + 1; -βxⁿ/α)) is
# such an expression too.
function _unwrap(r)
    _iscomplexwrapper(r) && return _unwrap_complex(r)
    r isa RischIntegrate.IntegralWithRootSums || return r
    isdefined(RischIntegrate, :HypTerm) || return r                      # (RischIntegrate 1.0)
    (r.elementary isa Union{Sym,Number} && all(t -> t isa RischIntegrate.HypTerm, r.rootsums)) || return r
    Sym(r.elementary) + SymJ._add_many(_hypterm(h) for h in r.rootsums)
end
# domain = :complex: RischIntegrate's ComplexIntegralWithRootSums (1.7) holds as terms what
# real mode gives as expressions, Ei, Si, Ci, Li₂, erfi of a Gaussian, and real mode's own
# answer kept for its complex check (ComplexSpecialTerm: atanh(x)/x, its li2 terms). An
# answer made only of such terms is their sum, an expression like real mode's (casbench's
# bench H took the wrapper for a Sym: its check failed). Implicit root sums keep the wrapper,
# as real mode keeps an IntegralWithRootSums.
_iscomplexwrapper(r) = isdefined(RischIntegrate, :ComplexIntegralWithRootSums) &&
    r isa RischIntegrate.ComplexIntegralWithRootSums
function _unwrap_complex(r)
    el = _csym(r.elementary)
    el === nothing && return r
    ts = Sym[]
    for t in r.rootsums
        s = _complex_term(t)
        s === nothing && return r
        push!(ts, s)
    end
    el + SymJ._add_many(ts)
end
_csym(v) = v isa Sym ? v : v isa Number ? Sym(v) : nothing
# a term as an expression (RischIntegrate's show of each term), or nothing
function _complex_term(t)
    parentmodule(typeof(t)) === RischIntegrate || return nothing
    k = nameof(typeof(t))
    fn(name, args...) = SymJ.apply_function(name, Sym[args...])
    S(f) = (v = _csym(getfield(t, f)); v === nothing ? throw(ArgumentError("not a term")) : v)
    try
        k === :ComplexSpecialTerm && return S(:t)
        k === :ComplexEiTerm && return S(:c) * exp(S(:p)) * fn(:expinti, S(:arg))
        k === :ComplexSinintTerm && return S(:c) * fn(:sinint, S(:arg))
        k === :ComplexCosintTerm && return S(:c) * fn(:cosint, S(:arg))
        if k === :ComplexDilogTerm
            v, kk = S(:v), S(:k)
            return S(:c) * (log(v) * log(1 - v / kk) + fn(:li2, v / kk))
        end
        if k === :ComplexGaussianTerm
            A = S(:A)
            return S(:c) * exp(S(:p)) * sqrt(Sym(π)) / (2 * sqrt(A)) * fn(:erfi, sqrt(A) * S(:arg))
        end
        if k === :ComplexGaussianPair
            a, b = _complex_term(t.first), _complex_term(t.second)
            return a === nothing || b === nothing ? nothing : a + b
        end
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
    nothing                                 # (root sums)
end

# d/dx of an answer with root sums: the elementary part's derivative plus each RootSum's,
# exact in ℚ(x) by RischIntegrate (diff of ∫ (4x - 5)/(x⁵ - x + 1) was a MethodError;
# SymPy #5231)
# (domain = :complex: its wrapper the same way, special-function terms as expressions)
function _diff_rootsums(F, x::SymJ.Sym)
    u = _unwrap(F)
    u isa SymJ.Sym && return diff(u, x)
    string(x) == F.var || throw(ArgumentError("diff: the integral is in $(F.var), not $x"))
    upoly(p) = SymJ._add_many(SymJ.Sym[Sym(SymJ.SymNumber(c)) * x^(i - 1) for (i, c) in enumerate(p.c)])
    d = diff(Sym(F.elementary), x)
    for rs in F.rootsums
        t = _iscomplexwrapper(F) ? _complex_term(rs) : nothing
        t === nothing || (d += diff(t, x); continue)
        r = _iscomplexwrapper(F) ? _pole_rootsum_derivative(rs, x) : nothing
        r === nothing || (d += r; continue)
        (rs isa RischIntegrate.RootSum && (rs.arg === nothing || string(rs.arg) == F.var)) ||
            throw(ArgumentError("diff: a root sum of this kind is not supported"))
        q = RischIntegrate.rootsum_derivative(rs)
        d += upoly(q.num) / upoly(q.den)
    end
    SymJ.cancel(d)
end

# d/dx of complex mode's Σ_{D(α) = 0} S(α) log(x - α) (D squarefree, from Hermite
# reduction): Σ S(α)/(x - α) = P/D with P = S D′ mod D, as P(α) = S(α) D′(α) and deg P <
# deg D; nothing for other root sums
function _pole_rootsum_derivative(rs, x::Sym)
    nameof(typeof(rs)) === :ComplexRationalPoleRootSum || return nothing
    (rs.var == string(x)) || return nothing
    cs = map(_csym, vcat(rs.den, rs.residue))
    any(isnothing, cs) && return nothing
    poly(c) = SymJ._add_many(Sym[_csym(a) * x^(i - 1) for (i, a) in enumerate(c)])
    D, S = poly(rs.den), poly(rs.residue)
    P = rem(SymJ.Poly(SymJ.expand(S * diff(D, x)), x), SymJ.Poly(D, x))
    Sym(P) / D
end

function _hypterm(h)
    q(v) = Sym(SymJ.SymNumber(v))
    x = Sym(Symbol(h.var))
    a = q(h.m + 1) / h.n
    q(h.c) * q(h.α)^q(h.q) * x^(h.m + 1) / (h.m + 1) *
        SymJ.apply_function(:_₂F₁, Sym[-q(h.q), a, a + 1, -q(h.β) / q(h.α) * x^h.n])
end

# the ₂F₁ form of an answer on (lo, hi), where each term's radicand α + βxⁿ is positive
# (no real root inside, positive in the middle); nothing otherwise
function _symbolic_on(F, x::Sym, lo::Sym, hi::Sym)
    (F isa RischIntegrate.IntegralWithRootSums && isdefined(RischIntegrate, :HypTerm)) || return nothing
    (all(t -> t isa RischIntegrate.HypTerm, F.rootsums) && !isempty(F.rootsums)) || return nothing
    (SymJ._hassymbol(lo) || SymJ._hassymbol(hi)) && return nothing
    l, h = Float64(N(lo)), Float64(N(hi))
    for t in F.rootsums
        α, β, n = Float64(t.α), Float64(t.β), t.n
        r(v) = α + β * v^n
        # the real roots of α + β xⁿ
        q = -α / β
        roots = isodd(n) ? [sign(q) * abs(q)^(1 / n)] : q > 0 ? [q^(1 / n), -q^(1 / n)] : Float64[]
        any(z -> l < z < h, roots) && return nothing
        m = isfinite(l) && isfinite(h) ? (l + h) / 2 : isfinite(l) ? l + 1 : isfinite(h) ? h - 1 : 0.0
        r(m) > 0 || return nothing
    end
    _unwrap(F)
end

# does risch_integrate take a sign oracle (RischIntegrate with PR #70)?
const _ORACLE = Ref{Union{Nothing,Bool}}(nothing)
function _has_oracle()
    _ORACLE[] === nothing && (_ORACLE[] = any(m -> :sign in Base.kwarg_decl(m), methods(RischIntegrate.risch_integrate)))
    _ORACLE[]::Bool
end
