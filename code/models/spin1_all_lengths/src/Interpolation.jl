"""From the even rectangle to signed spatial traces, allowing a rotation on the seam."""
module Interpolation

using ..Comparison: ball, LENGTHS, TIMES, N, SEED, BETA, DEFECTS
using CertifiedGaps.ExactArithmetic: RationalBig as Q
using CertifiedGaps.Recurrence: squaring_defect
using IntervalArithmetic

# All quantities are excesses or shortfalls from one, sometimes far below
# machine precision. Avoid cancellation even in the final acceptance tests.
function budget(a, i, j, lo, hi, h, k)
    n, l = LENGTHS[i], LENGTHS[h]
    t, u = TIMES[j], TIMES[k]
    n <= lo <= hi <= N && l <= lo && l < N && t < u || error("invalid grid move")
    p = sup(expm1(ball(hi // n) * log1p(ball(a[i, j]))))
    q = ball(a[h, k])
    rest = q * N / (N-l)
    sup(rest) < 1//2 || error("spatial weight not isolated")
    # At u the leading absolute eigenvalue to power L contributes
    # at least 1 - q L/(N-l). All remaining terms can have either sign.
    d = sup(q * hi / (N-l) + rest^ball(lo // l))
    r = ball(u / t)
    e = sup(ball(d) + (2ball(p))^r)
    e <= p || error("ground weight estimate fails")
    sup((1 + ball(p))^r * ball(2)^(1 - r) + ball(d)) < 1 ||
        error("ground weight not isolated")
    return p, e
end

# Binary64 proposes a convenient pair of temperatures and a second length.
# The exact checker need not reproduce the search path.
function propose(a, i, lo, hi, target)
    best = Inf
    step = (0, 0, 0)
    for j in 1:length(TIMES)-1
        t = Float64(TIMES[j])
        p = expm1(log1p(a[i, j]) * hi / LENGTHS[i])
        scale = exp(t * target)
        p < 0.1 && p * scale < best || continue
        for k in j+1:min(j+6, length(TIMES)), h in max(1, i-6):i
            r = Float64(TIMES[k]) / t
            l = LENGTHS[h]
            q = a[h, k]
            q < 0.1 || continue
            d = q * hi / (N-l) + (q * N / (N-l))^(lo/l)
            e = d + (2p)^r
            e <= p && (1+p)^r * 2^(1-r) + d < 1 || continue
            val = (p+e) * scale / (1-e)
            if val < best
                best, step = val, (j, h, k)
            end
        end
    end
    return step
end

"Check a gap using the bound on the leading weight and any guaranteed momentum pairs."
function gap_test(excess, deficit, time, target, energies)
    ground = 1 - deficit
    sup(1 + excess - 2ground) < 0 || error("ground weight not isolated")
    threshold = ground * exp(-time * ball(target))
    credit = ball(0)
    for energy in energies
        b = exp(-time * ball(energy))
        sup(6b - 5threshold) <= 0 || error("trial too low for the credit test")
        credit += 6b
    end
    return sup((excess + deficit - credit) / threshold)
end

"Verify one length interval, with optional credits only on individual odd rings."
function check_range(a, approx, lo, hi, target, energies = BigFloat[])
    i = searchsortedlast(LENGTHS, lo)
    j, h, k = propose(approx, i, lo, hi, Float64(target))
    j > 0 || error("no comparison at $lo")
    p, e = budget(a, i, j, lo, hi, h, k)
    t = ball(TIMES[j])
    isempty(energies) || lo == hi && isodd(lo) ||
        error("momentum credits require one odd ring")
    ratio = gap_test(ball(p), ball(e), t, target, energies)
    ratio < 1 || error("gap test fails on [$lo,$hi] at $t with ratio $ratio")
    return ratio
end

"Verify the signed interpolation loss at the seed and the tail after the first doubling."
function check_tail(target)
    p, q = DEFECTS
    z = 1 - (1 - p)^2 * (1 - q)
    z <= 3//100 || error("excessive defect")
    next_p = squaring_defect(z)
    next_q = squaring_defect(1 - (1 - q)^2 * (1 - next_p))
    u = max(next_p, next_q)
    u <= 1//100 || error("outside the tail regime")
    # A signed trace gives a thermal defect at most (8/5) z. After
    # one step the uniform tail test handles every later doubling.
    f = Q(8, 5) * z
    sup(ball(f) * (1 + exp(ball(target) * BETA))) < 1 || error("first step fails")
    sup(6 * ball(u) * exp(ball(target) * 2BETA)) < 1 || error("tail fails")
    return true
end

end
