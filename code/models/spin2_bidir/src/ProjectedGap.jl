"""Projected trace path, two directional bounds and ordinary two-purity seed."""
module ProjectedGap

using ..Pilot
using CertifiedGaps: certified_gap_bound
using ..Pilot.Scalar: Q, row, exact, exponential, power, FINE
using ..Pilot: read_result, write_result, sha256_file

const STUDIES = ("moments", "time16", "trial5", "time24", "trial7", "time36", "trial10",
                 "bulk", "long", "middle", "trial15", "trial22", "twists")
const FORMAT = "spin-2 Heisenberg projected comparison and ordinary seed v1"
const CLAIM = Q(3//200)
const L0 = 320
const COST = Q(64//3)
const A32 = exact("1.338")

bounds(file) = Pilot.parse_rational.(Pilot.read_result(file)["bounds"])

function early(path, full)
    seed = Pilot.check_seed(path("moments"); full)
    println("F(16,3) upper, units of 10^-8, direct ", ceil(BigInt, 10^8*seed.direct),
            ", polynomial ", ceil(BigInt, 10^8*seed.tighter))
    total = Pilot.RationalBig(28097//10000)
    @assert seed.tighter <= total
    n, b = 16, 3
    for c in (5, 7, 10)
        time_file = path("time$n")
        space_file = path("trial$c")
        full && GC.gc()
        time = Pilot.check_time(time_file, n; full)
        @assert time.b == b && time.c == c && total <= time.total
        incoming = Pilot.thermal(total, b, c, bounds(time_file)).coupled
        println("With the thermal trial, F($n,$c) <= ", incoming)
        step = Pilot.check(space_file, c; full)
        @assert step.coupled <= step.target && step.n == n && incoming <= step.total
        println("Separate displacement and mass bounds at beta = $c give ", step.result)
        println("Coupled comparison assuming F($n,$c) <= ", step.total,
                " gives F(", step.m, ",$c) <= ", step.coupled)
        joined = Pilot.comparison(c, bounds(space_file); incoming)
        @assert joined.coupled <= step.target
        total = joined.coupled
        println("With all preceding steps, F(", step.m, ",$c) <= ", total)
        n, b = step.m, c
    end
    @assert (n, b) == (54, 10)
    return total
end

function projected(directory, full)
    path(name) = joinpath(directory, name*".json")
    Pilot.Spatial.reflection()
    total = early(path, full)
    full && GC.gc()
    println("Bulk negative energy per site exceeds ", Pilot.Bulk.check(path("bulk")))
    t = Pilot.read_result(path("bulk"))["trial"]
    rows = Pilot.Long.check(path("long"), t; full)
    for (sites, row) in zip(Pilot.Long.LENGTHS, rows)
        println("Singlet trial at ", sites, " sites, variance upper ", last(row))
    end
    full && GC.gc()
    short, medium = Pilot.Middle.check(path("middle"), rows[1]; full)
    x = Pilot.thermal(total, 10, 15, short; pieces = 32).coupled
    println("F(54,15) <= ", x)
    file = path("trial15")
    full && GC.gc()
    step = Pilot.check(file, 15; full)
    @assert step.n == 54 && step.m == 80
    y = Pilot.comparison(15, bounds(file); incoming = x, pieces = 32).coupled
    println("F(80,15) <= ", y)
    z = Pilot.thermal(y, 15, 22, medium; pieces = 32).coupled
    println("F(80,22) <= ", z)

    file = path("trial22")
    full && GC.gc()
    step = Pilot.check(file, 22; full)
    @assert step.n == 80 && step.m == 160
    incoming = Pilot.comparison(22, bounds(file); incoming = z, pieces = 32).coupled
    println("F(160,22) <= ", incoming)
    full && GC.gc()
    Pilot.Twists.check(path("twists"), rows; full)
    tail = Pilot.Twists.propagate(rows, bounds(path("twists")), incoming)
    for (point, result) in zip(((160, 32), (256, 32), (256, 72)), tail)
        println("F", point, " <= ", result)
    end
    @assert tail[2] <= Pilot.Scalar.PATH[end-1][4] && tail[3] <= Pilot.Scalar.PATH[end][4]
    Pilot.Scalar.continuation()
    println(full ? "Local spectra and contractions replayed." : "Checked hashes and arithmetic.")
    println("The numerical inputs to the conditional projected trace theorem hold.")
    return tail[2], tail[3], [rows[3]; bounds(path("twists"))[3:4]]
end

# The four-site transverse Hamiltonian couples the total spins of the two
# sublattices. Check Sylvester's criterion in each fixed-weight block.
function transverse()
    r = exact("17.27")
    for j in 0:4, k in 0:4, m in (-j-k):(j+k)
        s = max(-j, m-k):min(j, m+k)
        a, b = Q(1), r
        for u in first(s):(last(s)-1)
            v = m-u
            h2 = (j-u)*(j+u+1)*(k+v)*(k-v+1)//4
            a, b = b, r*b-h2*a
            @assert b > 0
        end
    end
    @assert (22//7)^2*r/8 < COST
end

# A peak on one orientation uses the preceding mass in that orientation
# and an individual weight cap from the opposite orientation.
function crossing(x, t, U, V, j)
    p = t[j]/t[j-1]
    r = x[j+1]/x[j]
    h = power(U[j-1], x[j+1]/x[j-1], FINE)
    c = power(V[j+1], t[j-1]/t[j+1], FINE)
    @assert 1 < p && 1 < r && c <= h < 2c
    @assert power(c, p, FINE)+power(h-c, p, FINE) < power(U[j], r, FINE)-1//FINE
end

function grid()
    x = Q[256, 384, 576, 864, 1296, 1944, 2916, 4374, 8748]
    t = Q[60, 100, 150, 225, 675//2, 2025//4, 6075//8, 18225//16, 18225//8]
    w = Q(1//40000000)
    U = 1 .+ [row(".068 .03528273 .01659853 .005089451 .0008335411 .00005437692");
              exact(".0000009036189"); w/10; w^2/10]
    V = 1 .+ [row(".0437 .02999133 .01364758 .003936073 .000579653 .00003181382");
              exact(".0000004049793"); w/10; w^2/10]
    @assert length(U) == length(V) == length(x) == length(t) == 9
    @assert all(y -> denominator(y) == 1 && iseven(numerator(y)), x)
    @assert all(i -> 1 < x[i+1]/x[i] <= 2 && t[i+1] > t[i], 1:8)
    for j in 2:8
        crossing(x, t, U, V, j)
        crossing(t, x, V, U, j)
    end
    # In the doubling tail the next mass cap is at most 1+s^4/40.
    # Here s is the preceding small parameter, and s <= w.
    @assert x[9] == 2x[8] && t[9] == 2t[8] && U[9] == V[9] == 1+w^2/10
    @assert (1+w/10)^4-1 < exact(".401")*w && w^2/20+exact(".401")^2 < 1//5
    return (; x, t, U, V, w)
end

function start(g, f32, thermal_row)
    shift = 256*(Pilot.Bulk.TARGET-Pilot.SHIFT)
    @assert shift > 0 && f32*last(exponential(-32shift)) <= A32
    @assert first(g.x) == 256 && first(g.t) == 60 && g.t[2] == 100
    function at(t)
        z = Pilot.thermal(f32, 32, t, thermal_row; pieces = 32).coupled
        return z*last(exponential(-t*shift))
    end
    a, b = at(60), at(100)
    @assert a <= g.U[1] && b^3 <= g.V[1]^5
    println("Bulk-shifted F(256,60) and F(256,100) upper bounds ", (a, b))
    return (a, b)
end

# For fixed inverse temperature and length ratio d, the charged test
# involves (U^d-1)*exp(K/d). Its maximum is at an endpoint.
function windows(g)
    transverse()
    (; x, t, U, w) = g
    for d in (L0//256, 2//1)
        rhs = 6first(exponential(-32*(CLAIM+COST/(256d))))
        @assert power(A32, d)-1 < rhs
    end
    @assert U[1]^2-1 < first(exponential(-t[1]*CLAIM))
    for j in 1:7
        @assert U[j]^4-1 < first(exponential(-t[j]*CLAIM))
        for d in (2, 4)
            @assert U[j]^d-1 < 6first(exponential(-t[j]*(CLAIM+COST/(d*x[j]))))
        end
    end
    # Use powers of an exponential enclosure to avoid absolute rounding
    # at a fixed decimal grid when the trace excess is very small.
    for h in (1, 2, 4, 8)
        b = first(exponential(-t[8]*CLAIM))^h
        q = 1+w^h/10
        @assert q^4-1 < b
        for d in (2, 4)
            @assert q^d-1 < 6b*first(exponential(-t[8]*COST/(d*x[8])))
        end
    end
end

function ordinary(g)
    n = Int(32g.x[8])
    beta = 16g.t[8]
    z = g.w^16
    @assert n == 139968 && beta == 18225
    # The ground term contributes at least one in both traces. Restore
    # higher spins by counting and spin one by the two trial rotations.
    for (m, b, d, u) in ((n, beta, 2, z), (2n, beta, 4, z), (2n, 2beta, 2, z^2))
        c = max(Q(7), 2last(exponential(24b/m)))
        @assert c*((1+u/10)^d-1) <= 10u
    end
    defect = 20z
    answer = certified_gap_bound(defect, defect, beta)
    @assert answer.bound !== nothing && Q(answer.bound) > CLAIM
    println("Ordinary seed ", (n, beta), " gives interval lower bound ", answer.bound)
    return Dict("n0" => string(n), "beta0" => string(beta),
                "shifted_log_upper" => string.([10z, 10z, 10z^2]),
                "eps_s" => string(defect), "eps_t" => string(defect),
                "gap_lower_bound" => string(CLAIM))
end

config() = Dict("spin" => "2", "exchange" => "1", "boundary" => "periodic", "field" => "0")

function result(directory, full)
    f32, f72, r = projected(directory, full)
    g = grid()
    a, b = start(g, f32, r)
    windows(g)
    seed = ordinary(g)
    files = Dict(k => sha256_file(joinpath(directory, k*".json")) for k in STUDIES)
    return Dict("format" => FORMAT, "study_sha256" => files, "seed" => seed,
                "projected_kappa" => string.([f32, f72]), "projected_bulk" => string.([a, b]),
                "threshold" => string(L0), "strict_lower" => string(CLAIM))
end

"""Assemble the certificate from the thirteen checked enclosure files in directory."""
function record(directory)
    data = result(directory, false)
    meta = Pilot.model_metadata(Pilot.ROOT, config(); dirs = Pilot.DIRS, files = Pilot.FILES,
                                packages = (Pilot.JSON3, Pilot.IntervalArithmetic),
                                certified = true)
    for key in ("julia_threads", "blas_threads")
        meta[key] = string(meta[key])
    end
    data["metadata"] = meta
    write_result(joinpath(directory, "certificate.json"), data)
end

"""Replay both projected and ordinary steps and compare every stored bound and input hash."""
function check(directory; full = false)
    data = read_result(joinpath(directory, "certificate.json"))
    meta = pop!(data, "metadata")
    @assert meta["certified"] === true && meta["config"] == config()
    Pilot.verify_model_metadata(meta, Pilot.ROOT; dirs = Pilot.DIRS, files = Pilot.FILES)
    @assert data == result(directory, full)
    println("Gap > ", CLAIM, " for even periodic lengths >= ", L0)
end

end
