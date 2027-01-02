"""Exact local contractions for the spin-two bulk energy trial."""
module Bulk

using LinearAlgebra, SHA, JSON3
import Nemo
using ..Pilot: Scalar, Spatial, RationalBig, read_result, write_result, study_metadata
using ..Pilot: verify_model_metadata, ROOT, DIRS, FILES

const R = Spatial.R
const Q = RationalBig
const BITS = 60
const FORMAT = "spin-2 bulk trial v1"
const SCALE = big(1)<<BITS
const TARGET = 4761248205//big(10)^9

blocks(l) = [(i, j) for i in 0:l for j in i:l if 2 in R.spins(i, j)]

function unpack(t)
    @assert length(t) == 2
    x, z = t
    @assert 3 <= length(x) <= 7 && all(v -> 1 <= length(v) <= 48, x)
    X = [parse.(Int, row) for row in x]
    @assert all(v -> all(>(0), v), X)
    m = length.(X)
    keys = blocks(length(m)-1)
    @assert length(keys) == length(z)
    A = Dict{Tuple{Int,Int},Nemo.ZZMatrix}()
    for ((i, j), row) in zip(keys, z)
        v = reshape(parse.(Int, row), m[i+1], m[j+1])
        @assert i != j || issymmetric(v)
        A[i, j] = Nemo.matrix(Nemo.ZZ, v)
        A[j, i] = transpose(A[i, j])
    end
    return (; X, m, A)
end

# The primitive tensors are just a choice of coefficients. No angular momentum
# identities are needed for the proof. Construct or check the transpose law.
function angular(i, j)
    p, _ = R.raw(min(i, j), max(i, j), 2)
    if i == j
        for ((a, b), v) in p
            @assert v*R.choose(i, b) == R.parity(a-b)*p[b, a]*R.choose(i, a)
        end
    end
    i <= j && return Dict(k => Q(v) for (k, v) in p)
    return Dict((a, b) => R.parity(a-b)*v*R.choose(i, a)//R.choose(j, b)
                for ((b, a), v) in p)
end

# For b=a the two components are T and T_z. For b=a+1 the second
# component is T_+, whose ladder factor cancels the binomial square root.
function factors(i, j, k, P, a, b)
    norm, spin = zero(Q), zero(Q)
    for c in (-k):k
        s = a-c
        abs(s) <= 2 && abs(b-c) <= 2 || continue
        t = P[i, k][a, c]*P[j, k][b, c]*R.choose(2, s)*R.choose(k, c)
        if a == b
            norm += t
            spin += s*t
        else
            spin += (2-s)*t
        end
    end
    return norm, spin
end

function coefficients(i, j, K, P)
    norm, spin = (zeros(Q, length(K), length(K)) for _ in 1:2)
    trace = zeros(Q, length(K))
    for a in (-i):i, b in a:(a+1)
        abs(b) <= j || continue
        terms = [factors(i, j, k, P, a, b) for k in K]
        d = R.choose(i, a)*R.choose(j, b)
        z, v = first.(terms), last.(terms)
        norm .+= (z*z') ./ d
        spin .+= (v*v') ./ d
        i == j && a == b && (trace .+= z ./ R.choose(i, a))
    end
    return norm, spin, trace
end

"""Return the exact invariants tr(X²), tr(XZ), tr(Z²) and minus the bond numerator."""
function contractions(t)
    (; X, m, A) = unpack(t)
    spins = 0:(length(m)-1)
    P = Dict((i, j) => angular(i, j) for (i, j) in keys(A))
    x2 = sum((2i+1)*dot(big.(X[i+1]), X[i+1]) for i in spins)
    xz, z2, gain = zero(Q), zero(Q), zero(Q)
    for i in spins, j in spins
        K = [k for k in spins if haskey(A, (i, k)) && haskey(A, (j, k))]
        isempty(K) && continue
        g, h, trace = coefficients(i, j, K, P)
        iszero(g) && iszero(h) && iszero(trace) && continue

        # Each row holds one multiplicity matrix. The same small Gram matrix
        # suffices for all magnetic components of this pair of spins.
        rows = Nemo.zero_matrix(Nemo.ZZ, length(K), m[i+1]*m[j+1])
        for (r, k) in enumerate(K)
            C = deepcopy(A[i, k])
            for b in 1:m[k+1], a in 1:m[i+1]
                C[a, b] = C[a, b]*X[k+1][b]
            end
            W = C*transpose(A[j, k])
            if !iszero(trace[r])
                xz += trace[r]*sum(BigInt(W[a, a])*X[i+1][a] for a in 1:m[i+1])
            end
            for b in 1:m[j+1], a in 1:m[i+1]
                rows[r, (b-1)*m[i+1]+a] = W[a, b]
            end
        end
        G = BigInt.(Matrix(rows*transpose(rows)))
        z2 += dot(G, g)
        gain += dot(G, h)
    end
    return (x2//SCALE^2, xz/SCALE^4, z2/SCALE^6, gain/SCALE^6)
end

function sufficient(values, target)
    x2, xz, z2, gain = values
    err = x2+z2-2xz
    margin = gain-target*xz
    # Keep the sign check when squaring. The cost uses ||h|| = 6.
    return xz > 0 && z2 >= 0 && err >= 0 && margin > 0 && margin^2 > 72err*(xz+z2)
end

config() = Dict("bits" => string(BITS), "target" => string(TARGET))
fingerprint(t) = bytes2hex(sha256(JSON3.write(t)))

"""Write a bulk trial only after it has passed the exact variational check."""
function record(path, t)
    values = contractions(t)
    @assert sufficient(values, TARGET)
    meta = study_metadata(config())
    meta["Nemo"] = string(pkgversion(Nemo))
    data = Dict("format" => FORMAT, "metadata" => meta, "trial" => t,
                "payload_sha256" => fingerprint(t), "values" => string.(values))
    write_result(path, data)
    return TARGET
end

"""Recompute all four exact contractions and verify the bulk hypothesis."""
function check(path)
    data = read_result(path)
    meta = data["metadata"]
    @assert data["format"] == FORMAT && meta["certified"] === false
    @assert meta["config"] == config() && TARGET >= Scalar.BULK
    verify_model_metadata(meta, ROOT; dirs = DIRS, files = FILES)
    t = data["trial"]
    @assert data["payload_sha256"] == fingerprint(t)
    values = contractions(t)
    @assert data["values"] == collect(string.(values)) && sufficient(values, TARGET)
    return TARGET
end

end
