# 09_fit_nhmm.jl
#
# Fits the NON-HOMOGENEOUS hidden Markov model (NHMM): the same model as 06_fit_hmm.jl,
# except that the transition matrix changes from year to year with a seasonal
# large-scale covariate (Robertson et al. 2004, Eq. 4).
#
# The idea in one sentence: in a year the climate model (ECHAM4.5) says will be wet,
# the weather may switch into wet states more often and stay in dry states less, and
# vice versa. The NHMM lets the data say how strong that effect is.
#
# What is the same as 06:
#   - K hidden weather states; given the state, the 10 stations are independent coin
#     flips with probabilities P[k, s].
#   - Each Feb–Apr season is a separate sequence that starts from `init`.
#   - The hidden states are summed out with the forward algorithm; NUTS samples the
#     parameters. States are re-ordered driest-first after sampling (label switching).
#
# What is new:
#   - Covariate x_y: ECHAM4.5 Feb–Apr mean rain over the squares containing stations
#     (data/processed/echam_fma_ceara.csv, from 05_check_echam.jl), standardized so
#     x = 0 is an average year, x = -1 is one standard deviation drier, x = +1 wetter.
#     (Simpler than the PCA in the original plan; see LATER_CHECKS.md.)
#   - The covariate is ONE number per season, so each season gets its own transition
#     matrix, fixed for its 90 days. (Robertson et al. also used a seasonal covariate.)
#   - Transition probabilities from multinomial logistic regression ("softmax"):
#         P(tomorrow = j | today = i, year y) = exp(a[i,j] + b[i,j] x_y) / Σ_m exp(a[i,m] + b[i,m] x_y)
#     a[i,j] = baseline log-odds, b[i,j] = how much the covariate shifts them.
#     If every b = 0, this is exactly the HMM of 06.
#     One column per row is fixed at a = b = 0 (the "reference" column), because
#     adding the same number to every log-odds in a row changes nothing; without
#     this the model would have infinitely many equivalent answers.
#   - Priors: a ~ Normal(0, 3) (wide: allows staying probabilities near 0.99),
#     b ~ Normal(0, 1) (one standard deviation of ECHAM rain can shift log-odds by up
#     to about ±2; allows a strong effect but does not assume one).
#
# Two honest caveats for the paper:
#   - ECHAM4.5 was run with OBSERVED ocean temperatures, so this is a "best case"
#     forecast: a real forecast made before February would be less accurate.
#   - The covariate effect here is fitted and checked on the same 24 years (in-sample).
#     The out-of-sample check (leaving years out) is in 10_nhmm_crossval.jl.
#
# Needs:  data/processed/ceara_cpc_fma_mm.csv, echam_fma_ceara.csv, station_cells.csv,
#         hmm_K4_cut5.32.jls (06_fit_hmm.jl, for the comparison at the end)
# Output (data/processed/), <tag> = K<K>_cut<cutoff>:
#   nhmm_<tag>_rain_prob.csv     rain probability per state and station (posterior mean, 90% interval)
#   nhmm_<tag>_transitions.csv   transition matrix in a dry (x=-1), average (x=0), wet (x=+1) year
#   nhmm_<tag>_effect.csv        how much the covariate changes each state's staying probability
#   nhmm_<tag>_by_year.csv       observed vs. simulated dry-spell statistics, each year
#   nhmm_<tag>_fit.csv           log-likelihood, number of parameters, BIC, R-hat, ESS, skill
#   nhmm_<tag>.jls               all posterior draws
# Output (figures/):
#   nhmm_<tag>_trace.png         trace plots (convergence check)
#   nhmm_<tag>_by_year.png       each year: observed vs. NHMM vs. HMM (the key figure)
#
# Run time: a full run is roughly as long as the K = 4 HMM in 06 (30–60 min).
# Run first with quick_test = true (a few minutes) to check that the code works.

include(joinpath(@__DIR__, "00_setup.jl"))

## ---------------------------------------------------------------------------
## Settings
## ---------------------------------------------------------------------------
cutoff_mm  = 5.32
K          = 4
quick_test = false     # true: small run to check the code; false: the real run
n_draws    = quick_test ? 100 : 2000   # 1000 gave max R-hat 1.018. 2000 (Dec 8 run, ~41 min on
                                       # 16 threads): 75 of 76 summarized numbers < 1.01; the one
                                       # above is trans_wet[1->3] at 1.015 (chain means 0.161 / 0.173)
n_chains   = quick_test ? 1 : 2
n_sim_year = quick_test ? 50 : 300    # simulated seasons per year for the check in step 8

Random.seed!(543)
tag = "K$(K)_cut$(cutoff_mm)"
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")

## ---------------------------------------------------------------------------
## 1. Data: wet (1) / dry (0) at each station, split into 24 seasons (same as 06)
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

## ---------------------------------------------------------------------------
## 2. Covariate: ECHAM4.5 Feb–Apr rain, one number per season, standardized
## ---------------------------------------------------------------------------
echam = CSV.read(joinpath(procdir, "echam_fma_ceara.csv"), DataFrame)
@assert echam.year == season_years "ECHAM years must match the CPC seasons"
x_raw = echam.echam_fma_mm_day
x = (x_raw .- mean(x_raw)) ./ std(x_raw)     # 0 = average year; ±1 = one std. dev.

println("\nCovariate (ECHAM4.5 Feb–Apr rain, mm/day, and standardized):")
for y in 1:Y
    @printf("  %d  %5.2f  %+5.2f\n", season_years[y], x_raw[y], x[y])
end

## ---------------------------------------------------------------------------
## 3. The model
## ---------------------------------------------------------------------------
# Transition matrix for one year: row i = softmax of the log-odds a[i,:] + b[i,:] * x_y
function trans_matrix(a, b, xy)
    L = a .+ b .* xy                                          # K × K log-odds
    rows = [exp.(L[i, :] .- logsumexp(L[i, :])) for i in axes(L, 1)]   # each row sums to 1
    return permutedims(reduce(hcat, rows))                    # back to row i = from state i
end

@model function rain_nhmm(obs_seqs, x, K, S)
    init   ~ Dirichlet(ones(K))                     # P(state on day 1), same every year
    a_free ~ filldist(Normal(0, 3), K * (K - 1))    # baseline log-odds (last column fixed at 0)
    b_free ~ filldist(Normal(0, 1), K * (K - 1))    # covariate effects (last column fixed at 0)
    p      ~ filldist(Beta(1, 1), K * S)            # P(wet) for every (state, station), same as 06

    a = hcat(reshape(a_free, K, K - 1), zeros(K))
    b = hcat(reshape(b_free, K, K - 1), zeros(K))
    P = reshape(p, K, S)
    # check_args = false: see the comment in 06_fit_hmm.jl
    dists = [product_distribution(Bernoulli.(P[k, :]; check_args = false)) for k in 1:K]

    # Each season gets its own transition matrix; forward algorithm for each season.
    # The seasons don't depend on each other (given the parameters), so they run in
    # parallel on separate threads, as HiddenMarkovModels.jl does for the HMM in 06.
    # Season 1 runs first only to learn the number type (during sampling these are
    # ForwardDiff "Dual" numbers, which carry the gradient along).
    season_logL(y) = logdensityof(HMM(init, trans_matrix(a, b, x[y]), dists), obs_seqs[y])
    l1 = season_logL(1)
    logLs = Vector{typeof(l1)}(undef, length(obs_seqs))
    logLs[1] = l1
    Threads.@threads for y in 2:length(obs_seqs)
        logLs[y] = season_logL(y)
    end
    @addlogprob! sum(logLs)
end

## ---------------------------------------------------------------------------
## 4. Sample with NUTS (the slow part)
## ---------------------------------------------------------------------------
model = rain_nhmm(obs_seqs, x, K, S)
println("\nSampling NHMM: $(n_chains) chain(s) × $(n_draws) draws, K = $(K) ...")
@time chn = sample(model, NUTS(), MCMCSerial(), n_draws, n_chains)

## ---------------------------------------------------------------------------
## 5. Collect the draws, put the states in a fixed order (driest first, as in 06),
##    and compute each year's transition matrix for every draw
## ---------------------------------------------------------------------------
function collect_draws(chn, K, S, n_chains, x)
    n = size(Array(chn[@varname(p), chain=1, stack=true]), 1)
    Y = length(x)
    init       = zeros(n, n_chains, K)
    P          = zeros(n, n_chains, K, S)
    trans_year = zeros(n, n_chains, Y, K, K)     # transition matrix of every season
    trans_dry  = zeros(n, n_chains, K, K)        # at x = -1 (a dry-looking year)
    trans_avg  = zeros(n, n_chains, K, K)        # at x =  0 (an average year)
    trans_wet  = zeros(n, n_chains, K, K)        # at x = +1 (a wet-looking year)
    for c in 1:n_chains
        init_c = Array(chn[@varname(init),   chain=c, stack=true])
        a_c    = Array(chn[@varname(a_free), chain=c, stack=true])
        b_c    = Array(chn[@varname(b_free), chain=c, stack=true])
        p_c    = Array(chn[@varname(p),      chain=c, stack=true])
        for d in 1:n
            a  = hcat(reshape(a_c[d, :], K, K - 1), zeros(K))
            b  = hcat(reshape(b_c[d, :], K, K - 1), zeros(K))
            Pd = reshape(p_c[d, :], K, S)
            order = sortperm(vec(mean(Pd, dims=2)))    # driest state first
            init[d, c, :]    = init_c[d, order]
            P[d, c, :, :]    = Pd[order, :]
            for y in 1:Y
                trans_year[d, c, y, :, :] = trans_matrix(a, b, x[y])[order, order]
            end
            trans_dry[d, c, :, :] = trans_matrix(a, b, -1.0)[order, order]
            trans_avg[d, c, :, :] = trans_matrix(a, b,  0.0)[order, order]
            trans_wet[d, c, :, :] = trans_matrix(a, b,  1.0)[order, order]
        end
    end
    return (; init, P, trans_year, trans_dry, trans_avg, trans_wet)
end
draws = collect_draws(chn, K, S, n_chains, x)
n_kept = size(draws.P, 1)

## ---------------------------------------------------------------------------
## 6. Convergence check (on the re-ordered quantities, as in 06)
## ---------------------------------------------------------------------------
param_array = cat(reshape(draws.init, n_kept, n_chains, :),
                  reshape(draws.P, n_kept, n_chains, :),
                  reshape(draws.trans_dry, n_kept, n_chains, :),
                  reshape(draws.trans_wet, n_kept, n_chains, :); dims=3)
diagnostics = ess_rhat(param_array)
max_rhat = maximum(diagnostics.rhat)
min_ess  = minimum(diagnostics.ess)
@printf("\nConvergence: max R-hat = %.3f (want < 1.01), min ESS = %.0f (want > 100)\n", max_rhat, min_ess)
max_rhat > 1.01 && println("  WARNING: R-hat too high; run longer or check the trace plots.")

plt_trace = plot(layout=(2, K), size=(1300, 550), legend=false)
for k in 1:K, c in 1:n_chains
    plot!(plt_trace, draws.P[:, c, k, 1]; subplot=k, lw=0.6,
          title="P(wet) at $(stations[1]), state $k", titlefontsize=8)
    plot!(plt_trace, draws.trans_dry[:, c, k, k] .- draws.trans_wet[:, c, k, k]; subplot=K + k,
          lw=0.6, title="P(stay in $k): dry yr − wet yr", titlefontsize=8, xlabel="draw")
end
savefig(plt_trace, joinpath(figdir, "nhmm_$(tag)_trace.png"))

## ---------------------------------------------------------------------------
## 7. Results: states, transition matrices, and how big the covariate effect is
## ---------------------------------------------------------------------------
pmean(A) = dropdims(mean(A, dims=(1, 2)), dims=(1, 2))      # posterior mean over draws and chains
q(A, p) = quantile(vec(A), p)

P_mean = pmean(draws.P)
P_lo   = [q(draws.P[:, :, k, s], 0.05) for k in 1:K, s in 1:S]
P_hi   = [q(draws.P[:, :, k, s], 0.95) for k in 1:K, s in 1:S]
init_mean = vec(mean(draws.init, dims=(1, 2)))

println("\nRain probability by state (posterior mean); state 1 = driest:")
@printf("  %-20s", "station"); for k in 1:K; @printf("  state %d", k); end; println()
for s in 1:S
    @printf("  %-20s", stations[s]); for k in 1:K; @printf("  %7.2f", P_mean[k, s]); end; println()
end

trans_rows = DataFrame(year_type = String[], from_state = Int[])
for j in 1:K
    trans_rows[!, "to_$(j)"] = Float64[]
end
for (label, T) in (("dry (x=-1)", draws.trans_dry), ("average (x=0)", draws.trans_avg),
                   ("wet (x=+1)", draws.trans_wet))
    Tm = pmean(T)
    println("\nTransition matrix in a $(label) year (row = today, column = tomorrow):")
    for i in 1:K
        @printf("  from %d: ", i); for j in 1:K; @printf("%6.2f", Tm[i, j]); end; println()
        push!(trans_rows, vcat([label, i], round.(Tm[i, :], digits=3)))
    end
end

# Long-run share of days in each state for a given transition matrix (stationary distribution)
function stationary(G)
    v = fill(1 / size(G, 1), size(G, 1))
    for _ in 1:2000
        v = vec(v' * G)
    end
    return v ./ sum(v)
end

# The covariate effect, in numbers that don't depend on the state labels:
#   change in P(stay in state k) and in the long-run share of days in state k,
#   wet-looking year (x = +1) minus dry-looking year (x = -1).
# If the 90% interval excludes 0, the covariate clearly changes that state.
effect = DataFrame(state = Int[], quantity = String[], dry_year = Float64[], wet_year = Float64[],
                   wet_minus_dry = Float64[], q05 = Float64[], q95 = Float64[])
share_dry = [stationary(draws.trans_dry[d, c, :, :]) for d in 1:n_kept, c in 1:n_chains]
share_wet = [stationary(draws.trans_wet[d, c, :, :]) for d in 1:n_kept, c in 1:n_chains]
for k in 1:K
    stay_dry = vec(draws.trans_dry[:, :, k, k]); stay_wet = vec(draws.trans_wet[:, :, k, k])
    diff = stay_wet .- stay_dry
    push!(effect, (k, "P(stay)", mean(stay_dry), mean(stay_wet), mean(diff),
                   quantile(diff, 0.05), quantile(diff, 0.95)))
    sh_dry = [v[k] for v in vec(share_dry)]; sh_wet = [v[k] for v in vec(share_wet)]
    diff = sh_wet .- sh_dry
    push!(effect, (k, "share of days", mean(sh_dry), mean(sh_wet), mean(diff),
                   quantile(diff, 0.05), quantile(diff, 0.95)))
end
println("\nCovariate effect (wet-looking year minus dry-looking year; 90% interval):")
for r in eachrow(effect)
    clear = (r.q05 > 0 || r.q95 < 0) ? "  <- clearly not zero" : ""
    @printf("  state %d %-14s dry %.2f  wet %.2f  diff %+.2f [%+.2f, %+.2f]%s\n",
            r.state, r.quantity, r.dry_year, r.wet_year, r.wet_minus_dry, r.q05, r.q95, clear)
end

rain_df = DataFrame(station = stations)
for k in 1:K
    rain_df[!, "state$(k)_mean"] = round.(P_mean[k, :], digits=3)
    rain_df[!, "state$(k)_q05"]  = round.(P_lo[k, :], digits=3)
    rain_df[!, "state$(k)_q95"]  = round.(P_hi[k, :], digits=3)
end
CSV.write(joinpath(procdir, "nhmm_$(tag)_rain_prob.csv"), rain_df)
CSV.write(joinpath(procdir, "nhmm_$(tag)_transitions.csv"), trans_rows)
for col in (:dry_year, :wet_year, :wet_minus_dry, :q05, :q95)
    effect[!, col] = round.(effect[!, col], digits=3)
end
CSV.write(joinpath(procdir, "nhmm_$(tag)_effect.csv"), effect)

# Log-likelihood and BIC with posterior-mean parameters (as in 06)
trans_year_mean = pmean(draws.trans_year)                      # Y × K × K
dists_mean = [product_distribution(Bernoulli.(P_mean[k, :])) for k in 1:K]
logL = sum(1:Y) do y
    T = trans_year_mean[y, :, :]
    logdensityof(HMM(init_mean ./ sum(init_mean), T ./ sum(T, dims=2), dists_mean), [obs_seqs[y]], 1)
end
n_params = (K - 1) + 2 * K * (K - 1) + K * S
bic = -2 * logL + n_params * log(nrow(cpc))
hmm_fit = CSV.read(joinpath(procdir, "hmm_$(tag)_fit.csv"), DataFrame)
@printf("\nLog-likelihood = %.1f, parameters = %d, BIC = %.1f  (HMM with K = %d: BIC = %.1f)\n",
        logL, n_params, bic, K, hmm_fit.bic[1])

## ---------------------------------------------------------------------------
## 8. The key check: does the NHMM know which years have longer dry spells?
##
## For each year, simulate many seasons from the NHMM (that year's transition matrix)
## and from the HMM (same matrix every year), and compare with what was observed:
##   - longest dry spell in the season, averaged over the 10 stations
##   - share of days with all 10 stations dry
## The HMM predicts the same for every year, so it is the "no forecast" reference.
## ---------------------------------------------------------------------------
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

function longest_dry(x)          # longest run of dry days in one season at one station
    best = run = 0
    for v in x
        run = v ? 0 : run + 1
        best = max(best, run)
    end
    return best
end

season_summary(w) = (longest = mean(longest_dry(w[:, s]) for s in axes(w, 2)),
                     alldry  = mean(.!vec(any(w, dims=2))))

hmm = deserialize(joinpath(procdir, "hmm_$(tag).jls"))
@assert hmm.stations == stations "station order must match"
n_hmm, c_hmm = size(hmm.draws.P, 1), size(hmm.draws.P, 2)

println("\nSimulating $(n_sim_year) seasons per year from the NHMM and the HMM ...")
by_year = DataFrame(year = season_years, echam_x = round.(x, digits=2))
for stat in (:longest, :alldry)
    obs_v  = Float64[]; nh_m = Float64[]; nh_lo = Float64[]; nh_hi = Float64[]; hm_m = Float64[]
    for y in 1:Y
        push!(obs_v, getfield(season_summary(reduce(hcat, obs_seqs[y])'), stat))
        nh = [begin
                  d, c = rand(1:n_kept), rand(1:n_chains)
                  getfield(season_summary(simulate_season(draws.init[d, c, :],
                           draws.trans_year[d, c, y, :, :], draws.P[d, c, :, :], N)), stat)
              end for _ in 1:n_sim_year]
        hm = [begin
                  d, c = rand(1:n_hmm), rand(1:c_hmm)
                  getfield(season_summary(simulate_season(hmm.draws.init[d, c, :],
                           hmm.draws.trans[d, c, :, :], hmm.draws.P[d, c, :, :], N)), stat)
              end for _ in 1:n_sim_year]
        push!(nh_m, mean(nh)); push!(nh_lo, quantile(nh, 0.05)); push!(nh_hi, quantile(nh, 0.95))
        push!(hm_m, mean(hm))
    end
    by_year[!, "$(stat)_obs"]       = round.(obs_v, digits=3)
    by_year[!, "$(stat)_nhmm_mean"] = round.(nh_m, digits=3)
    by_year[!, "$(stat)_nhmm_q05"]  = round.(nh_lo, digits=3)
    by_year[!, "$(stat)_nhmm_q95"]  = round.(nh_hi, digits=3)
    by_year[!, "$(stat)_hmm_mean"]  = round.(hm_m, digits=3)
end
CSV.write(joinpath(procdir, "nhmm_$(tag)_by_year.csv"), by_year)

# Skill: how much closer is the NHMM to each year's observed value than the HMM?
#   correlation across years (the HMM's is ~0 by design: it predicts the same every year)
#   skill = 1 - MSE(NHMM) / MSE(HMM): 0 = no better than the HMM, 1 = perfect, < 0 = worse
skill_rows = []
println("\nDoes the NHMM track the year-to-year changes? (in-sample, 24 years)")
for (stat, label) in ((:longest, "longest dry spell (days, avg. over stations)"),
                      (:alldry, "share of days all 10 stations dry"))
    o  = by_year[!, "$(stat)_obs"]
    nh = by_year[!, "$(stat)_nhmm_mean"]
    hm = by_year[!, "$(stat)_hmm_mean"]
    r = cor(o, nh)
    skill = 1 - mean((o .- nh) .^ 2) / mean((o .- hm) .^ 2)
    # Dry-looking vs. wet-looking years (lowest / highest third of the ECHAM covariate)
    lo3 = x .<= quantile(x, 1 / 3); hi3 = x .>= quantile(x, 2 / 3)
    @printf("  %s\n", label)
    @printf("    correlation(observed, NHMM) = %.2f, skill vs. HMM = %.2f\n", r, skill)
    @printf("    driest-looking third of years: observed %.3f, NHMM %.3f, HMM %.3f\n",
            mean(o[lo3]), mean(nh[lo3]), mean(hm[lo3]))
    @printf("    wettest-looking third of years: observed %.3f, NHMM %.3f, HMM %.3f\n",
            mean(o[hi3]), mean(nh[hi3]), mean(hm[hi3]))
    push!(skill_rows, (stat, r, skill))
end

CSV.write(joinpath(procdir, "nhmm_$(tag)_fit.csv"),
          DataFrame(K = K, cutoff_mm = cutoff_mm, chains = n_chains, draws = n_kept,
                    logL = logL, n_params = n_params, bic = bic, hmm_bic = hmm_fit.bic[1],
                    max_rhat = max_rhat, min_ess = min_ess,
                    cor_longest = skill_rows[1][2], skill_longest = skill_rows[1][3],
                    cor_alldry = skill_rows[2][2], skill_alldry = skill_rows[2][3]))

## ---------------------------------------------------------------------------
## 9. Figure: each year, observed vs. NHMM (90% range) vs. HMM
## ---------------------------------------------------------------------------
function year_panel(stat, ylab, title_txt)
    m = by_year[!, "$(stat)_nhmm_mean"]
    p = plot(season_years, m; ribbon=(m .- by_year[!, "$(stat)_nhmm_q05"],
                                       by_year[!, "$(stat)_nhmm_q95"] .- m),
             fillalpha=0.25, lw=2, color=:steelblue, label="NHMM (mean, 90% range)",
             xlabel="Year", ylabel=ylab, title=title_txt, titlefontsize=10)
    plot!(p, season_years, by_year[!, "$(stat)_hmm_mean"]; lw=2, ls=:dash, color=:gray,
          label="HMM (same every year)")
    scatter!(p, season_years, by_year[!, "$(stat)_obs"]; color=:black, ms=4, label="Observed")
    return p
end
# Legend below the plots: inside the top panel it hid the 1980 and 1981 points.
p_bottom = year_panel(:alldry, "share of days", "Share of days with all 10 stations dry")
plot!(p_bottom; xlabel="")      # the legend goes where this "Year" label was
plt_year = plot(year_panel(:longest, "days", "Longest dry spell in the season (avg. over 10 stations)"),
                p_bottom;
                layout=(2, 1), size=(900, 650), legend=[false :outerbottom], legend_columns=3,
                legendfontsize=8)
savefig(plt_year, joinpath(figdir, "nhmm_$(tag)_by_year.png"))

## ---------------------------------------------------------------------------
## 10. Save everything
## ---------------------------------------------------------------------------
serialize(joinpath(procdir, "nhmm_$(tag).jls"),
          (; draws, stations, K, S, cutoff_mm, season_years, x, x_raw, logL, bic))
println("\nSaved NHMM results with tag $(tag) to data/processed/ and figures/")
quick_test && println("NOTE: this was a quick test (quick_test = true). Set it to false for the real run.")
plt_year
