# The stored certificate: encoding, `certify` and `check`.

const FORMAT = "spin-1 pressure comparison as integers for the Lean kernel v1"
const THEOREMS = ["Leaderboard.Pressure.SpinOne.gap_of_inputs",
    "Leaderboard.Pressure.SpinOne.gap_even_of_inputs"]

strs(v) = collect(string.(v))
frac((p, q)) = "$p//$q"

function encode(D)
    return Dict{String,Any}(
        "lengths" => strs(D.ns), "doubled_times" => strs(D.hs),
        "thermal_rates" => frac.(D.xs), "spatial_rates" => frac.(D.ys),
        "table" => [[[string(a[1]), string(a[2])] for a in row] for row in D.tbl],
        "moves" => [[strs(s) for s in row] for row in D.steps],
        "trial_energies" => [frac.(u) for u in D.us],
        "thermal_columns" => strs(D.tw), "spatial_rows" => strs(D.sw),
        "interpolation_columns" => strs(D.cols))
end

function decode(cert)
    int(x) = parse(Int, string(x))
    bigint(x) = parse(BigInt, string(x))
    # A rate or an energy is stored as `p//q` with `q` a power of ten, not in lowest terms.
    raw(x) = (parts = split(string(x), "//"); (bigint(parts[1]), bigint(parts[2])))
    return (;
        ns = int.(cert["lengths"]), hs = int.(cert["doubled_times"]),
        xs = raw.(cert["thermal_rates"]), ys = raw.(cert["spatial_rates"]),
        tbl = [[(bigint(a[1]), int(a[2])) for a in row] for row in cert["table"]],
        steps = [[(int(s[1]), int(s[2]), int(s[3]), bigint(s[4]), int(s[5]), bigint(s[6]))
                  for s in row] for row in cert["moves"]],
        us = [Tuple{BigInt,BigInt}[raw(u) for u in row] for row in cert["trial_energies"]],
        tw = int.(cert["thermal_columns"]), sw = int.(cert["spatial_rows"]),
        cols = int.(cert["interpolation_columns"]))
end

"Hash of the certificate of `spin1_all_lengths`, which pins its inputs and its sources."
input_hashes() = Dict("spin1_all_lengths/certificate.json" => sha256_file(Upstream.CERTIFICATE))

"""
    verify_hypotheses(D, inp)

The numerical hypotheses of the Lean theorem follow from what `spin1_all_lengths` certifies:
the same grid and shift, each bound of the first column at least its bound `base`, and each
trial energy at least its verified upper bound, with the same number of trial energies.
"""
function verify_hypotheses(D, inp)
    D.ns == inp.lengths && D.hs == [Int(2t) for t in inp.times] || error("the grids differ")
    inp.shift == Q(Upstream.SHIFT) || error("the shifts differ")
    for (i, n) in enumerate(D.ns)
        inp.base[i] <= decval(D.tbl[i][1]) || error("the first bound at $n sites is too small")
        e = get(inp.energies, n, Q[])
        length(e) == length(D.us[i]) || error("the number of trial energies at $n sites differs")
        all(e[l] <= D.us[i][l][1] // D.us[i][l][2] for l in eachindex(e)) ||
            error("a trial energy at $n sites is too small")
    end
    return true
end

"""
    certify(; lean = LEAN_DATA, path = CERTIFICATE)

Take the inputs from `spin1_all_lengths`, build and check the data, and write the certificate
and the Lean data file.
"""
function certify(; lean = LEAN_DATA, path = CERTIFICATE)
    inp = upstream_inputs()
    D = design(inp)
    verify_hypotheses(D, inp)
    text = lean_data(D)
    c = chain()
    i, i′, j = seed_indices(D)
    cert = encode(D)
    cert["format"] = FORMAT
    cert["parameters"] = Dict("shift" => string(inp.shift), "base_time" => string(inp.times[1]),
        "weight_scale" => string(WSC), "table_digits" => TABLE_DIGITS,
        "rate_digits" => RATE_DIGITS, "energy_scale" => string(ENERGY_SCALE),
        "spatial_multiplicity" => 3, "thermal_multiplicity" => 3)
    cert["seed"] = Dict("n0" => SEED.n, "beta0" => SEED.beta,
        "eps_s" => "1//" * string(big(10)^SEED.k), "eps_t" => "2//" * string(big(10)^SEED.k),
        "rows" => [i, i′], "column" => j,
        "excess_n0" => frac(D.tbl[i+1][j+1]), "excess_2n0" => frac(D.tbl[i′+1][j+1]))
    cert["chain"] = Dict("s" => [frac(v) for v in c.s], "t" => [frac(v) for v in c.t],
        "epsilon" => frac(c.ε), "r" => "$(c.r[1])e$(c.r[2])",
        "gap_lower_bound" => string(chain_bound(c)))
    cert["interpolation"] = Dict("gap" => "$(CLAIM[1])//$(CLAIM[2])", "from" => D.ns[1],
        "to" => SEED.n)
    cert["lean"] = Dict("data_file" => relpath(lean, REPO),
        "data_sha256" => bytes2hex(sha256(text)), "theorems" => THEOREMS,
        "status" => "proved in Lean from the hypotheses Pressure.Inputs and TripletFirst")
    cert["input_sha256"] = input_hashes()
    cert["metadata"] = model_metadata(MODEL, "pressure comparison as integers for Lean";
        certified = true)
    write_result(path, cert)
    write(lean, text)
    summary(D)
    return cert
end

"Print the size of the data and the bounds at the seed."
function summary(D)
    i, i′, j = seed_indices(D)
    c = chain()
    println("grid ", length(D.ns), " x ", length(D.hs), ", ", count(!isempty, D.us),
        " lengths with trial energies (", sum(length, D.us), " energies)")
    println("A($(SEED.n), $(SEED.beta)) <= ", Float64(BigFloat(decval(D.tbl[i+1][j+1]))),
        ", A($(2 * SEED.n), $(SEED.beta)) <= ", Float64(BigFloat(decval(D.tbl[i′+1][j+1]))))
    println("chain: r = $(c.r[1])e$(c.r[2]), log r / $(SEED.beta) >= ",
        Float64(chain_bound(c)))
end

"""
    check(; full = false, lean = LEAN_DATA, path = CERTIFICATE)

Verify the stored certificate: source and input hashes, every integer condition of the Lean
kernel checks (`Rules`), the Lean data file byte for byte, and the chain literals of the Lean
theorem file. With `full`, recompute the inputs of `spin1_all_lengths` (its bounds at `t₀`, its
trial energies and its test of the ground energy at 16402 sites) and compare them with the
hypotheses of the Lean theorem.
"""
function check(; full = false, lean = LEAN_DATA, path = CERTIFICATE)
    cert = read_exact_json(path)
    cert["format"] == FORMAT || error("unknown certificate format")
    files = verify_model_metadata(cert["metadata"], MODEL)
    for (f, digest) in input_hashes()
        cert["input_sha256"][f] == digest || error("the input $f differs from its stored hash")
    end
    D = decode(cert)
    verify_rules(D)
    text = lean_data(D)
    bytes2hex(sha256(text)) == cert["lean"]["data_sha256"] && read(lean, String) == text ||
        error("the Lean data file differs from the certificate")
    c = chain()
    theorem_text = read(LEAN_THEOREM, String)
    squeeze(s) = replace(s, r"\s+" => " ")
    all(occursin(squeeze(l), squeeze(theorem_text)) for l in chain_literals(c)) ||
        error("the chain of the Lean theorem file differs")
    cert["chain"]["r"] == "$(c.r[1])e$(c.r[2])" || error("the stored chain differs")
    up = read_exact_json(Upstream.CERTIFICATE)
    seed = up["seed"]
    (string(seed["n0"]), string(seed["beta0"])) == (string(SEED.n), string(SEED.beta)) &&
        parse_rational(string(seed["eps_s"])) == 1 // big(10)^SEED.k &&
        parse_rational(string(seed["eps_t"])) == 2 // big(10)^SEED.k ||
        error("the seed of spin1_all_lengths differs")
    if full
        verify_hypotheses(D, upstream_inputs())
    end
    summary(D)
    println("ok ($files sources): Lean data file reproduced, integer conditions of ",
        length(D.ns), " rows hold",
        full ? ", inputs of spin1_all_lengths recomputed and compared" :
        " (inputs of spin1_all_lengths not recomputed; use --full)")
    return true
end
