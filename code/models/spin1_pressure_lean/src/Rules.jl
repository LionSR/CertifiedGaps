"""
    Rules

The integer checker of `code/leaderboard/Leaderboard/PressureDefs.lean`, definition by
definition and with the same names, on `BigInt`. Indices are zero-based as in Lean, and a
missing entry has the default of the Lean accessor. Natural subtraction is `natsub`.
"""
module Rules

export WSC, LN10LO, LN10HI, LN3LO, BANDEXP, eLo, eHi, em1Lo, em1Hi, em1Ok, powOk, bandLo, bandHi,
    eNegHi, eNegLo, leExp, geExp, logHi, logLo, constsOk, frameOk, gridOk, rowOk, stepOk,
    thermalOk, spatialOk, seedOk, interpOk, interpAll, rateOk, check, decval

const WSC = big(10)^30
const LN10LO = big"2302585092994045684017991450000"
const LN10HI = big"2302585092994045684017991460000"
const LN3LO = big"1098612288668109691395245230000"
const BANDEXP = 1000

natsub(a, b) = max(a - b, zero(a))

function loA(p, q, a)
    for k in 40:-1:1
        a = WSC + (p * a) ÷ (q * k)
    end
    return a
end

function hiA(p, q, a)
    for k in 40:-1:1
        a = WSC + (p * a) ÷ (q * k) + 1
    end
    return a
end

"`eLo(neg, p, q) / WSC ≤ e^{±p/q} ≤ eHi(neg, p, q) / WSC` (the upper bound needs `p ≤ 40 q`)."
eLo(neg, p, q) = neg ? (40q < p ? big(0) : WSC^3 ÷ hiA(p, 2q, 2WSC)^2) : loA(p, 2q, WSC)^2 ÷ WSC
eHi(neg, p, q) = neg ? WSC^3 ÷ loA(p, 2q, WSC)^2 + 1 : hiA(p, 2q, 2WSC)^2 ÷ WSC + 1

constsOk() = eHi(false, LN10LO, WSC) <= 10WSC && 10WSC <= eLo(false, LN10HI, WSC) &&
             eHi(false, LN3LO, WSC) <= 3WSC

"Fractions enclosing `e^{p/q} - 1`."
em1Hi(p, q) = p * 10^9 <= q ? (p * (q + p), q * q) : (natsub(eHi(false, p, q), WSC), WSC)
em1Lo(p, q) = p * 10^9 <= q ? (p, q) : (natsub(eLo(false, p, q), WSC), WSC)
em1Ok(p, q) = 0 < q && p <= 20q

leExp(N, D, k, l) = k >= 0 ? N * WSC <= D * big(10)^k * eLo(false, l, WSC) :
                    N * big(10)^(-k) * WSC <= D * eLo(false, l, WSC)
geExp(N, D, k, l) = l <= 40WSC &&
                    (k >= 0 ? D * big(10)^k * eHi(false, l, WSC) <= N * WSC :
                     D * eHi(false, l, WSC) <= N * big(10)^(-k) * WSC)
logHi(k, l) = (k >= 0 ? k * LN10HI : k * LN10LO) + l
logLo(k, l) = (k >= 0 ? k * LN10LO : k * LN10HI) + l

"`m (u₊ / m)^(rn / rd) ≤ v` for `u = uN / uD`, `v = vN / vD`, `m = 3` or `1`, from log witnesses."
function powOk(three, uN, uD, vN, vD, rn, rd, ku, lu, kv, lv)
    (0 <= vN && 0 < rd && rd <= rn && 0 < uD && 0 < vD) || return false
    uN <= 0 && return true
    return leExp(uN, uD, ku, lu) && geExp(vN, vD, kv, lv) &&
           (rd - rn) * (three ? LN3LO : 0) + rn * logHi(ku, lu) <= rd * logLo(kv, lv)
end

bandLo(h, us) = sum(6 * eLo(true, h * u[1], 2 * u[2]) for u in us; init = big(0))

function eNegHi(p, q)
    k = (p * WSC) ÷ (q * LN10HI)
    return (k, eHi(true, p * WSC - k * (q * LN10HI), q * WSC))
end

function bandHi(h, us)
    s = big(0)
    for u in us
        k, c = eNegHi(h * u[1], 2 * u[2])
        s += 6 * (c * big(10)^natsub(BANDEXP, k))
    end
    return s
end

function eNegLo(p, q)
    k = (p * WSC) ÷ (q * LN10LO) + 1
    return (k, eLo(false, k * (q * LN10LO) - p * WSC, q * WSC))
end

# ------------------------------------------------------------------------------- data access
# `D` has the fields of the Lean structure `Data`: vectors `ns`, `hs`, `xs`, `ys` (pairs),
# `tbl` (rows of pairs `(m, e)`), `steps` (rows of tuples, for the columns `j ≥ 1`), `us`,
# `tw`, `sw`.
getd(v, i, default) = 0 <= i < length(v) ? v[i+1] : default
n(D, i) = getd(D.ns, i, 0)
h(D, j) = getd(D.hs, j, 0)
x(D, i) = getd(D.xs, i, (big(0), big(1)))
y(D, j) = getd(D.ys, j, (big(0), big(1)))
a(D, i, j) = getd(getd(D.tbl, i, ()), j, (big(0), 0))
st(D, i, j) = getd(getd(D.steps, i, ()), natsub(j, 1), (3, 0, 0, big(0), 0, big(0)))
u(D, i) = getd(D.us, i, ())
decval(d) = d[1] // big(10)^d[2]

function timeOk(D, i, j)
    _, k, ku, lu, kv, lv = st(D, i, j)
    q = 2 * x(D, i)[2]
    pj, pk = x(D, i)[1] * n(D, i) * h(D, j), x(D, i)[1] * n(D, i) * h(D, k)
    hi, lo = em1Hi(pj, q), em1Lo(pk, q)
    ao, an = a(D, i, k), a(D, i, j)
    return k < j && em1Ok(pj, q) && em1Ok(pk, q) &&
           powOk(true, ao[1] * lo[2] - lo[1] * big(10)^ao[2], big(10)^ao[2] * lo[2],
               an[1] * hi[2] - hi[1] * big(10)^an[2], big(10)^an[2] * hi[2], h(D, j), h(D, k),
               ku, lu, kv, lv)
end

function trialOk(D, i, j)
    _, _, ku, lu, kv, lv = st(D, i, j)
    q = 2 * x(D, i)[2]
    pj, p0 = x(D, i)[1] * n(D, i) * h(D, j), x(D, i)[1] * n(D, i) * h(D, 0)
    hi, lo = em1Hi(pj, q), em1Lo(p0, q)
    sb, an = a(D, i, 0), a(D, i, j)
    bl, bh = bandLo(h(D, 0), u(D, i)), bandHi(h(D, j), u(D, i))
    w = WSC * big(10)^BANDEXP
    return !isempty(u(D, i)) && all(v -> 0 < v[2], u(D, i)) && em1Ok(pj, q) && em1Ok(p0, q) &&
           powOk(true,
               sb[1] * WSC * lo[2] - bl * big(10)^sb[2] * lo[2] - lo[1] * big(10)^sb[2] * WSC,
               big(10)^sb[2] * WSC * lo[2],
               an[1] * hi[2] * w - hi[1] * big(10)^an[2] * w - bh * big(10)^an[2] * hi[2],
               big(10)^an[2] * hi[2] * w, h(D, j), h(D, 0), ku, lu, kv, lv)
end

function spaceOk(ms3, D, i, j)
    _, k, ku, lu, kv, lv = st(D, i, j)
    q = 2 * y(D, j)[2]
    pi, pk = y(D, j)[1] * n(D, i) * h(D, j), y(D, j)[1] * n(D, k) * h(D, j)
    hi, lo = em1Hi(pi, q), em1Lo(pk, q)
    ao, an = a(D, k, j), a(D, i, j)
    return k < i && em1Ok(pi, q) && em1Ok(pk, q) &&
           powOk(ms3, ao[1] * lo[2] - lo[1] * big(10)^ao[2], big(10)^ao[2] * lo[2],
               an[1] * hi[2] - hi[1] * big(10)^an[2], big(10)^an[2] * hi[2], n(D, i), n(D, k),
               ku, lu, kv, lv)
end

function stepOk(ms3, D, i, j)
    kind = st(D, i, j)[1]
    return kind == 0 ? timeOk(D, i, j) : kind == 1 ? trialOk(D, i, j) :
           kind == 2 ? spaceOk(ms3, D, i, j) : false
end

function thermalOk(D, i)
    j = getd(D.tw, i, 0)
    q, p = 2 * x(D, i)[2], x(D, i)[1] * n(D, i) * h(D, j)
    lo = em1Lo(p, q)
    return j < length(D.hs) && em1Ok(p, q) && a(D, i, j)[1] * lo[2] < lo[1] * big(10)^a(D, i, j)[2]
end

function spatialOk(D, j)
    i = getd(D.sw, j, 0)
    q, p = 2 * y(D, j)[2], y(D, j)[1] * n(D, i) * h(D, j)
    lo = em1Lo(p, q)
    return i < length(D.ns) && em1Ok(p, q) && a(D, i, j)[1] * lo[2] < lo[1] * big(10)^a(D, i, j)[2]
end

rowOk(ms3, D, i) = all(j -> j == 0 || stepOk(ms3, D, i, j), 0:length(D.hs)-1)

function frameOk(D)
    M, K = length(D.ns), length(D.hs)
    return 0 < M && 0 < K && x(D, M - 1)[1] == 0 &&
           all(i -> 0 < n(D, i) && 0 < x(D, i)[2], 0:M-1) &&
           all(j -> 0 < h(D, j) && 0 < y(D, j)[2], 0:K-1) &&
           all(i -> thermalOk(D, i), 0:M-2) && all(j -> spatialOk(D, j), 0:K-1)
end

function gridOk(D)
    M, K = length(D.ns), length(D.hs)
    return all(i -> n(D, i) < n(D, i + 1), 0:M-2) && all(j -> h(D, j) < h(D, j + 1), 0:K-2) &&
           all(0:M-1) do i
               n(D, i) % 2 == 0 &&
                   (isempty(u(D, i)) || a(D, i, 0)[1] <= 3 * big(10)^a(D, i, 0)[2])
           end
end

function seedOk(D, i, i′, j, len, hh, k)
    return i < length(D.ns) && i′ < length(D.ns) && j < length(D.hs) && n(D, i) == len &&
           n(D, i′) == 2len && h(D, j) == hh &&
           2 * a(D, i, j)[1] * big(10)^k <= big(10)^a(D, i, j)[2] &&
           a(D, i′, j)[1] * big(10)^k <= big(10)^a(D, i′, j)[2]
end

function interpOk(D, cn, cd, i, j)
    l, hh = n(D, i), n(D, i + 1)
    m, e = a(D, i, j)
    k, c = eNegLo(cn * h(D, j), 2 * big(cd))
    return j < length(D.hs) && 0 < cd && l <= hh && hh <= 2l &&
           (hh * m * big(10)^e + (hh - l) * m * m) * (WSC * big(10)^k) <
           3 * c * (l * big(10)^e * big(10)^e)
end

interpAll(D, cn, cd, top, cols) = all(i -> interpOk(D, cn, cd, i, getd(cols, i, 0)), 0:top-1)

rateOk(p, q, k, N) = 0 < q && p <= 40q && eHi(false, big(p), big(q))^k <= N * WSC^k

"The whole certificate, as the Lean `check`."
check(ms3, D) = constsOk() && frameOk(D) && all(i -> rowOk(ms3, D, i), 0:length(D.ns)-1)

end
