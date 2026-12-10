# 10_nhmm_crossval.jl
#
# Three checks on the NHMM from 09_fit_nhmm.jl:
#
#   Part A. DRY-SPELL RISK in the water manager's terms (fast, no new fitting).
#           Using the full NHMM from 09: in a dry-looking, average, and wet-looking
#           year, what is the chance that a typical station gets a dry spell of at
#           least 10, 15 or 20 days in the season? Compared with the HMM (one answer
#           for every year) and with what was observed.
#
#   Part B. OUT-OF-SAMPLE TEST (slow: two NHMM fits).
#           The skill printed by 09 is "in-sample": the model was fitted and judged on
#           the same 24 years, so it may partly memorize them. Here the years are split
#           in two (two-fold cross-validation):
#               fold A: fit on the 12 odd-numbered seasons (1979, 1981, ...), predict the 12 others
#               fold B: fit on the 12 even-numbered seasons (1980, 1982, ...), predict the 12 others
#           so every year gets a prediction from a model that never saw it.
#           The ECHAM covariate is standardized with the TRAINING years' mean and
#           standard deviation only, so nothing about the test years leaks in.
#
#   Part C. A SIMPLE BENCHMARK (fast, same split as Part B).
#           A straight line fitted to the training years: observed statistic vs. ECHAM
#           rain. If this does as well as the NHMM, the NHMM's value is not better
#           forecasting but that it produces whole daily rain sequences at 10 stations.
#
# Scores (Parts B and C), for two statistics per season:
#   - longest dry spell, averaged over the 10 stations
#   - share of days with all 10 stations dry
# against "climatology" = the training years' average (the forecast you'd make with no
# information about the coming season):
#   correlation          does the prediction go up and down with the observed values?
#   skill vs. climatology = 1 - MSE(method) / MSE(climatology)
#                          0 = no better than the average, 1 = perfect, < 0 = worse.
# "Bias-corrected" NHMM: the HMM family makes dry spells a bit too short (see 08), so
# we also subtract the NHMM's average error on its training years. This uses only
# training years, so it is still out-of-sample.
#
# Needs: outputs of 02, 05 (echam_fma_ceara.csv), 06 (hmm_K4_cut5.32.jls) and the
#        FULL run of 09 (nhmm_K4_cut5.32.jls, quick_test = false).
# Output (data/processed/):
#   nhmm_<tag>_dryspell_risk.csv   Part A table
#   nhmm_cv_<tag><label>_by_year.csv      Parts B–C, each year's observed and predicted values
#   nhmm_cv_<tag><label>_skill.csv        Parts B–C, scores
#   nhmm_cv_<tag><label>_folds.csv        convergence and run time of each fold
#   nhmm_cv_<tag><label>_foldA_chain.jls  raw chains of each fold (also foldB)
#   (<label> = cv_label in the settings, e.g. "_2000draws"; the first run had no label)
# Output (figures/):
#   nhmm_<tag>_dryspell_risk.png   Part A
#   nhmm_cv_<tag><label>_by_year.png      Parts B–C
#
# Run time: Part A about a minute. Part B: two NHMM fits on half the data. First run
# (1000 draws, chains one after the other, 16 threads): fold A 22 min, fold B 107 min.
# The 2000-draw run with chains in parallel should take roughly as long, maybe longer.
# Run first with quick_test = true (a few minutes) to check that the code works.

include(joinpath(@__DIR__, "00_setup.jl"))

## ---------------------------------------------------------------------------
## Settings
## ---------------------------------------------------------------------------
cutoff_mm  = 5.32
K          = 4
quick_test = false      # true: small run to check the code; false: the real run
# Runs so far (the paper cites the first one):
#   1. Dec 8 morning: n_draws = 1000, parallel_chains = false, cv_label = "".
#      Fold A max R-hat 1.04, min ESS 81 (22 min); fold B 1.17 and 16 (107 min),
#      i.e. NOT converged with only 12 training seasons.
#   2. Dec 8 night: n_draws = 2000 (same as the full fit in 09, which converged),
#      parallel_chains = true, cv_label = "_2000draws" (so it does not overwrite run 1).
n_draws    = quick_test ? 100 : 2000   # per chain, for each cross-validation fold
n_chains   = quick_test ? 1 : 2
parallel_chains = true      # true: the chains run at the same time (MCMCThreads; needs Julia
                            # started with several threads, check Threads.nthreads());
                            # false: one after the other (MCMCSerial)
cv_label   = "_2000draws"   # added to the cross-validation file names ("" = no label)
n_sim_year = quick_test ? 50 : 300     # simulated seasons per year (Part B)
n_post     = quick_test ? 50 : 200     # posterior draws used in Part A
n_per_draw = 50                        # seasons simulated per draw in Part A
thresholds = [10, 15, 20]              # dry-spell lengths (days) for Part A

Random.seed!(543)
tag = "K$(K)_cut$(cutoff_mm)"
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")

## ---------------------------------------------------------------------------
## 1. Data (same as 06 and 09)
## ---------------------------------------------------------------------------
cpc = CSV.read(joinpath(procdir, "ceara_cpc_fma_mm.csv"), DataFrame)
@assert issorted(cpc.date) "rows must be in date order"
stations = names(cpc)[4:end]
S = length(stations)
wet = Matrix(cpc[:, stations]) .> cutoff_mm
season_years = unique(cpc.year)
obs_seqs = [[Vector{Bool}(wet[i, :]) for i in findall(cpc.year .== y)] for y in season_years]
Y = length(season_years)
N = length(obs_seqs[1])

echam = CSV.read(joinpath(procdir, "echam_fma_ceara.csv"), DataFrame)
@assert echam.year == season_years "ECHAM years must match the CPC seasons"
x_raw = echam.echam_fma_mm_day

## ---------------------------------------------------------------------------
## 2. Shared pieces: the NHMM (identical to 09), the simulator, season statistics
## ---------------------------------------------------------------------------
function trans_matrix(a, b, xy)
    L = a .+ b .* xy
    rows = [exp.(L[i, :] .- logsumexp(L[i, :])) for i in axes(L, 1)]
    return permutedims(reduce(hcat, rows))
end

@model function rain_nhmm(obs_seqs, x, K, S)
    init   ~ Dirichlet(ones(K))
    a_free ~ filldist(Normal(0, 3), K * (K - 1))
    b_free ~ filldist(Normal(0, 1), K * (K - 1))
    p      ~ filldist(Beta(1, 1), K * S)
    a = hcat(reshape(a_free, K, K - 1), zeros(K))
    b = hcat(reshape(b_free, K, K - 1), zeros(K))
    P = reshape(p, K, S)
    dists = [product_distribution(Bernoulli.(P[k, :]; check_args = false)) for k in 1:K]
    # seasons in parallel, as in 09
    season_logL(y) = logdensityof(HMM(init, trans_matrix(a, b, x[y]), dists), obs_seqs[y])
    l1 = season_logL(1)
    logLs = Vector{typeof(l1)}(undef, length(obs_seqs))
    logLs[1] = l1
    Threads.@threads for y in 2:length(obs_seqs)
        logLs[y] = season_logL(y)
    end
    @addlogprob! sum(logLs)
end

function simulate_season(init, trans, P, N)
    K, S = size(P)
    w = falses(N, S)
    k = rand(Categorical(init ./ sum(init)))
    for t in 1:N
        if t > 1
            row = trans[k, :]
            k = rand(Categorical(row ./ sum(row)))
        end
        for s in 1:S
            w[t, s] = rand() < P[k, s]
        end
    end
    return w
end

function longest_dry(x)
    best = run = 0
    for v in x
        run = v ? 0 : run + 1
        best = max(best, run)
    end
    return best
end

# For one season (days × stations): average longest dry spell over stations, share of
# days with all stations dry, and the share of stations whose longest dry spell
# reaches each threshold (= chance at a "typical" station)
function season_summary(w)
    L = [longest_dry(w[:, s]) for s in axes(w, 2)]
    return (longest = mean(L),
            alldry  = mean(.!vec(any(w, dims=2))),
            exceed  = [mean(L .>= T) for T in thresholds])
end

obs_sum     = [season_summary(permutedims(reduce(hcat, obs_seqs[y]))) for y in 1:Y]
obs_longest = [o.longest for o in obs_sum]
obs_alldry  = [o.alldry for o in obs_sum]
obs_exceed  = permutedims(reduce(hcat, [o.exceed for o in obs_sum]))     # Y × thresholds

## ===========================================================================
## PART A. Dry-spell risk from the full NHMM (09) and the HMM (06)
## ===========================================================================
nh  = deserialize(joinpath(procdir, "nhmm_$(tag).jls"))
hmm = deserialize(joinpath(procdir, "hmm_$(tag).jls"))
@assert nh.stations == stations && hmm.stations == stations "station order must match"
nh_fit = CSV.read(joinpath(procdir, "nhmm_$(tag)_fit.csv"), DataFrame)
nh_fit.chains[1] < 2 && @warn "nhmm_$(tag).jls looks like a QUICK TEST of 09. Run 09 with quick_test = false first."

nd, nc = size(nh.draws.P, 1), size(nh.draws.P, 2)
hd, hc = size(hmm.draws.P, 1), size(hmm.draws.P, 2)
nhmm_params(field) = () -> begin
    d, c = rand(1:nd), rand(1:nc)
    (nh.draws.init[d, c, :], getfield(nh.draws, field)[d, c, :, :], nh.draws.P[d, c, :, :])
end
hmm_params() = begin
    d, c = rand(1:hd), rand(1:hc)
    (hmm.draws.init[d, c, :], hmm.draws.trans[d, c, :, :], hmm.draws.P[d, c, :, :])
end

# For each of n_post posterior draws, simulate n_per_draw seasons and record the share
# of station-seasons reaching each threshold. The spread across draws = parameter uncertainty.
function risk(get_params)
    probs   = zeros(n_post, length(thresholds))
    longest = zeros(n_post)
    for i in 1:n_post
        init, trans, P = get_params()
        sims = [season_summary(simulate_season(init, trans, P, N)) for _ in 1:n_per_draw]
        probs[i, :] = vec(mean(reduce(hcat, [s.exceed for s in sims]), dims=2))
        longest[i]  = mean(s.longest for s in sims)
    end
    return (; probs, longest)
end

println("\nPart A: chance that a typical station has a dry spell of at least L days in the season")
risk_df = DataFrame(source = String[], threshold_days = Int[], prob = Float64[],
                    q05 = Float64[], q95 = Float64[])
longest_df = DataFrame(source = String[], mean_longest = Float64[], q05 = Float64[], q95 = Float64[])
scenarios = [("NHMM, dry-looking year (x = -1)",   nhmm_params(:trans_dry)),
             ("NHMM, average year (x = 0)",        nhmm_params(:trans_avg)),
             ("NHMM, wet-looking year (x = +1)",   nhmm_params(:trans_wet)),
             ("HMM, any year (no forecast)",       hmm_params)]
for (label, getp) in scenarios
    r = risk(getp)
    for (j, T) in enumerate(thresholds)
        push!(risk_df, (label, T, mean(r.probs[:, j]), quantile(r.probs[:, j], 0.05),
                        quantile(r.probs[:, j], 0.95)))
    end
    push!(longest_df, (label, mean(r.longest), quantile(r.longest, 0.05), quantile(r.longest, 0.95)))
end
# Observed, grouping years by the ECHAM covariate (lowest / highest third of years).
# Each third is only 8 seasons × 10 stations, so these are noisy. (The average of the
# lowest third of a standard normal is about -1.1, so it is comparable with x = -1.)
dry3 = nh.x .<= quantile(nh.x, 1 / 3)
wet3 = nh.x .>= quantile(nh.x, 2 / 3)
for (label, mask) in (("Observed, driest-looking third of years", dry3),
                      ("Observed, all years", trues(Y)),
                      ("Observed, wettest-looking third of years", wet3))
    for (j, T) in enumerate(thresholds)
        push!(risk_df, (label, T, mean(obs_exceed[mask, j]), NaN, NaN))
    end
    push!(longest_df, (label, mean(obs_longest[mask]), NaN, NaN))
end

@printf("  %-42s", "")
for T in thresholds
    @printf("   ≥ %2d days          ", T)
end
println()
for src in unique(risk_df.source)
    @printf("  %-42s", src)
    for r in eachrow(risk_df[risk_df.source .== src, :])
        if isnan(r.q05)
            @printf("   %.2f               ", r.prob)
        else
            @printf("   %.2f [%.2f–%.2f]   ", r.prob, r.q05, r.q95)
        end
    end
    println()
end
println("\n  Average longest dry spell per season (days, mean over stations):")
for r in eachrow(longest_df)
    if isnan(r.q05)
        @printf("  %-42s %5.1f\n", r.source, r.mean_longest)
    else
        @printf("  %-42s %5.1f [%.1f–%.1f]\n", r.source, r.mean_longest, r.q05, r.q95)
    end
end

for col in (:prob, :q05, :q95)
    risk_df[!, col] = round.(risk_df[!, col], digits=3)
end
CSV.write(joinpath(procdir, "nhmm_$(tag)_dryspell_risk.csv"), risk_df)

srcs = unique(risk_df.source)
offsets = range(-0.3, 0.3, length=length(srcs))
plt_risk = plot(xlabel="Dry spell of at least … days", ylabel="Chance at a typical station, per season",
                title="Chance of a long dry spell in the Feb–Apr season", titlefontsize=10,
                xticks=(1:length(thresholds), string.(thresholds)), ylims=(0, 1),
                size=(900, 480), legend=:topright, legendfontsize=7)
for (i, src) in enumerate(srcs)
    sub = risk_df[risk_df.source .== src, :]
    xs = (1:length(thresholds)) .+ offsets[i]
    if any(isnan, sub.q05)
        scatter!(plt_risk, xs, sub.prob; marker=:diamond, ms=7, label=src)
    else
        scatter!(plt_risk, xs, sub.prob; yerror=(sub.prob .- sub.q05, sub.q95 .- sub.prob),
                 marker=:circle, ms=6, label=src)
    end
end
savefig(plt_risk, joinpath(figdir, "nhmm_$(tag)_dryspell_risk.png"))

## ===========================================================================
## PARTS B and C. Two-fold cross-validation, and the straight-line benchmark
## ===========================================================================
# Fit the NHMM on the training seasons; return draws with states sorted driest-first and
# a transition matrix for EVERY year (training and test), using training-only standardization.
function fit_fold(train)
    tr = findall(train)
    μ, σ = mean(x_raw[tr]), std(x_raw[tr])
    xs = (x_raw .- μ) ./ σ
    model = rain_nhmm(obs_seqs[tr], xs[tr], K, S)
    chn = sample(model, NUTS(), parallel_chains ? MCMCThreads() : MCMCSerial(), n_draws, n_chains)

    n = size(Array(chn[@varname(p), chain=1, stack=true]), 1)
    init       = zeros(n, n_chains, K)
    P          = zeros(n, n_chains, K, S)
    trans_year = zeros(n, n_chains, Y, K, K)
    for c in 1:n_chains
        init_c = Array(chn[@varname(init),   chain=c, stack=true])
        a_c    = Array(chn[@varname(a_free), chain=c, stack=true])
        b_c    = Array(chn[@varname(b_free), chain=c, stack=true])
        p_c    = Array(chn[@varname(p),      chain=c, stack=true])
        for d in 1:n
            a  = hcat(reshape(a_c[d, :], K, K - 1), zeros(K))
            b  = hcat(reshape(b_c[d, :], K, K - 1), zeros(K))
            Pd = reshape(p_c[d, :], K, S)
            order = sortperm(vec(mean(Pd, dims=2)))
            init[d, c, :] = init_c[d, order]
            P[d, c, :, :] = Pd[order, :]
            for y in 1:Y
                trans_year[d, c, y, :, :] = trans_matrix(a, b, xs[y])[order, order]
            end
        end
    end
    pa = cat(reshape(init, n, n_chains, :), reshape(P, n, n_chains, :),
             reshape(trans_year[:, :, tr, :, :], n, n_chains, :); dims=3)
    diag = ess_rhat(pa)
    return (; init, P, trans_year, chn, max_rhat = maximum(diag.rhat), min_ess = minimum(diag.ess))
end

# Simulate n_sim_year seasons for each year from a fitted fold
function predict_years(f)
    n, ncf = size(f.P, 1), size(f.P, 2)
    map(1:Y) do y
        sims = [begin
                    d, c = rand(1:n), rand(1:ncf)
                    season_summary(simulate_season(f.init[d, c, :], f.trans_year[d, c, y, :, :],
                                                   f.P[d, c, :, :], N))
                end for _ in 1:n_sim_year]
        lg = [s.longest for s in sims]
        ad = [s.alldry for s in sims]
        (longest = mean(lg), longest_q05 = quantile(lg, 0.05), longest_q95 = quantile(lg, 0.95),
         alldry = mean(ad), alldry_q05 = quantile(ad, 0.05), alldry_q95 = quantile(ad, 0.95))
    end
end

folds = [("A (fit odd seasons, predict even)", isodd.(1:Y)),
         ("B (fit even seasons, predict odd)", iseven.(1:Y))]

cv = DataFrame(year = season_years, test_fold = fill("", Y),
               obs_longest = obs_longest, obs_alldry = obs_alldry)
for stat in ("longest", "alldry"), col in ("nhmm_", "nhmm_q05_", "nhmm_q95_", "nhmm_bc_", "reg_", "clim_")
    cv[!, col * stat] = fill(NaN, Y)
end
fold_diag = DataFrame(fold = String[], max_rhat = Float64[], min_ess = Float64[], minutes = Float64[])

for (name, train) in folds
    println("\nPart B, fold $(name): fitting the NHMM on $(count(train)) seasons, " *
            "$(n_chains) chain(s) × $(n_draws) draws ...")
    t0 = time()
    f = fit_fold(train)
    minutes = (time() - t0) / 60
    push!(fold_diag, (name, f.max_rhat, f.min_ess, minutes))
    @printf("  done in %.1f min. Convergence: max R-hat = %.3f (want < 1.01), min ESS = %.0f\n",
            minutes, f.max_rhat, f.min_ess)
    f.max_rhat > 1.01 && println("  WARNING: R-hat too high for this fold.")
    # Save the raw chains (states NOT yet sorted), so trace plots can show why a fold did or
    # did not converge (e.g., two states swapping labels) without refitting.
    serialize(joinpath(procdir, "nhmm_cv_$(tag)$(cv_label)_fold$(name[1])_chain.jls"), f.chn)

    pr = predict_years(f)
    tr, te = findall(train), findall(.!train)
    cv.test_fold[te] .= name
    for (stat, obsv) in (("longest", obs_longest), ("alldry", obs_alldry))
        pred = [getfield(pr[y], Symbol(stat)) for y in 1:Y]
        bias = mean(pred[tr] .- obsv[tr])                    # NHMM's average error on training years
        β = [ones(length(tr)) x_raw[tr]] \ obsv[tr]          # straight line: obs = β1 + β2 × ECHAM
        for y in te
            cv[y, "nhmm_" * stat]     = pred[y]
            cv[y, "nhmm_q05_" * stat] = getfield(pr[y], Symbol(stat, "_q05"))
            cv[y, "nhmm_q95_" * stat] = getfield(pr[y], Symbol(stat, "_q95"))
            cv[y, "nhmm_bc_" * stat]  = pred[y] - bias
            cv[y, "reg_" * stat]      = β[1] + β[2] * x_raw[y]
            cv[y, "clim_" * stat]     = mean(obsv[tr])
        end
    end
end

msess(o, p, ref) = 1 - mean((o .- p) .^ 2) / mean((o .- ref) .^ 2)
skill = DataFrame(statistic = String[], method = String[], correlation = Float64[],
                  skill_vs_climatology = Float64[])
println("\nParts B–C: out-of-sample scores (every year predicted by a model that did not see it)")
for (stat, label, insample_r) in (("longest", "longest dry spell (avg. over stations)", nh_fit.cor_longest[1]),
                                  ("alldry", "share of days all 10 stations dry", nh_fit.cor_alldry[1]))
    o, ref = cv[!, "obs_" * stat], cv[!, "clim_" * stat]
    println("  $(label):")
    for (m, col) in (("NHMM", "nhmm_"), ("NHMM, bias-corrected", "nhmm_bc_"),
                     ("straight line on ECHAM", "reg_"), ("climatology (training average)", "clim_"))
        p = cv[!, col * stat]
        r = m == "climatology (training average)" ? NaN : cor(o, p)
        s = msess(o, p, ref)
        push!(skill, (label, m, r, s))
        @printf("    %-32s correlation %5.2f   skill vs. climatology %+5.2f\n", m, r, s)
    end
    @printf("    (in-sample NHMM from 09, for reference: correlation %.2f)\n", insample_r)
end

for col in names(cv)[5:end]
    cv[!, col] = round.(cv[!, col], digits=3)
end
skill.correlation = round.(skill.correlation, digits=3)
skill.skill_vs_climatology = round.(skill.skill_vs_climatology, digits=3)
CSV.write(joinpath(procdir, "nhmm_cv_$(tag)$(cv_label)_by_year.csv"), cv)
CSV.write(joinpath(procdir, "nhmm_cv_$(tag)$(cv_label)_skill.csv"), skill)
CSV.write(joinpath(procdir, "nhmm_cv_$(tag)$(cv_label)_folds.csv"), fold_diag)

function cv_panel(stat, ylab, title_txt)
    m = cv[!, "nhmm_" * stat]
    p = plot(season_years, m; ribbon=(m .- cv[!, "nhmm_q05_" * stat], cv[!, "nhmm_q95_" * stat] .- m),
             fillalpha=0.25, lw=2, color=:steelblue, label="NHMM, out-of-sample (mean, 90% range)",
             xlabel="Year", ylabel=ylab, title=title_txt, titlefontsize=10)
    plot!(p, season_years, cv[!, "reg_" * stat]; lw=1.5, color=:darkorange, marker=:utriangle, ms=3,
          label="Straight line on ECHAM, out-of-sample")
    plot!(p, season_years, cv[!, "clim_" * stat]; lw=1.5, ls=:dash, color=:gray,
          label="Climatology (training average)")
    scatter!(p, season_years, cv[!, "obs_" * stat]; color=:black, ms=4, label="Observed")
    return p
end
# Legend below the plots: inside the top panel it hid the 1980 and 1981 points.
p_bottom = cv_panel("alldry", "share of days", "Share of days with all 10 stations dry")
plot!(p_bottom; xlabel="")      # the legend goes where this "Year" label was
plt_cv = plot(cv_panel("longest", "days", "Longest dry spell in the season (avg. over 10 stations)"),
              p_bottom;
              layout=(2, 1), size=(900, 700), legend=[false :outerbottom], legend_columns=2,
              legendfontsize=8)
savefig(plt_cv, joinpath(figdir, "nhmm_cv_$(tag)$(cv_label)_by_year.png"))

println("\nSaved Part A and Parts B–C results to data/processed/ and figures/")
quick_test && println("NOTE: this was a quick test (quick_test = true). Set it to false for the real run.")
plt_cv
