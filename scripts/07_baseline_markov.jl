# 07_baseline_markov.jl
#
# Baseline approach: an independent two-state (wet/dry) Markov chain at each station.
#
# Assumption that differs from the HMM: each station's rain depends only on its OWN
# yesterday, and the stations are unrelated to each other (no shared weather state).
#
# For each station, three probabilities:
#   p01    = P(wet today | dry yesterday)
#   p11    = P(wet today | wet yesterday)
#   pfirst = P(wet on day 1 of a season)
# Each is estimated by counting, within each Feb–Apr season (never across seasons).
# With a flat Beta(1, 1) prior, the posterior is exactly
#   Beta(1 + number of "wet" outcomes, 1 + number of "dry" outcomes)
# (the conjugate-prior result from Lab 3), so no MCMC sampling is needed.
#
# Needs:  data/processed/ceara_cpc_fma_mm.csv   (02_extract_stations.jl)
# Output (data/processed/), tag = cut<cutoff>, e.g. cut5.32:
#   baseline_<tag>_params.csv  p01, p11, pfirst per station (posterior mean, 90% interval)
#   baseline_<tag>_fit.csv     log-likelihood, number of parameters, BIC
#   baseline_<tag>.jls         posterior draws (for the dry-spell script)

include(joinpath(@__DIR__, "00_setup.jl"))

## ---------------------------------------------------------------------------
## Settings
## ---------------------------------------------------------------------------
cutoff_mm = 5.32     # must match the HMM run you compare against
n_draws   = 2000     # posterior draws to save (they are exact draws, not MCMC)
Random.seed!(543)
tag = "cut$(cutoff_mm)"
procdir = joinpath(@__DIR__, "..", "data", "processed")

## ---------------------------------------------------------------------------
## 1. Data: wet/dry at each station, rows grouped by season
## ---------------------------------------------------------------------------
cpc = CSV.read(joinpath(procdir, "ceara_cpc_fma_mm.csv"), DataFrame)
@assert issorted(cpc.date) "rows must be in date order"
stations = names(cpc)[4:end]
S = length(stations)
wet = Matrix(cpc[:, stations]) .> cutoff_mm
season_years = unique(cpc.year)
rows_by_season = [findall(cpc.year .== y) for y in season_years]

## ---------------------------------------------------------------------------
## 2. Count transitions at each station (within seasons only)
##    n01 = dry yesterday -> wet today, n00 = dry -> dry, n11 = wet -> wet, n10 = wet -> dry
## ---------------------------------------------------------------------------
function count_transitions(w, rows_by_season)
    n00 = n01 = n10 = n11 = 0
    first_wet = first_dry = 0
    for rows in rows_by_season
        x = w[rows]
        x[1] ? (first_wet += 1) : (first_dry += 1)
        for t in 2:length(x)
            if !x[t-1] && !x[t]
                n00 += 1
            elseif !x[t-1] && x[t]
                n01 += 1
            elseif x[t-1] && !x[t]
                n10 += 1
            else
                n11 += 1
            end
        end
    end
    return (; n00, n01, n10, n11, first_wet, first_dry)
end
counts = [count_transitions(wet[:, s], rows_by_season) for s in 1:S]

## ---------------------------------------------------------------------------
## 3. Posterior for each probability: Beta(1 + successes, 1 + failures)
## ---------------------------------------------------------------------------
post_p01    = [Beta(1 + c.n01, 1 + c.n00) for c in counts]
post_p11    = [Beta(1 + c.n11, 1 + c.n10) for c in counts]
post_pfirst = [Beta(1 + c.first_wet, 1 + c.first_dry) for c in counts]

p01_draws    = [rand(post_p01[s]) for d in 1:n_draws, s in 1:S]      # draws × stations
p11_draws    = [rand(post_p11[s]) for d in 1:n_draws, s in 1:S]
pfirst_draws = [rand(post_pfirst[s]) for d in 1:n_draws, s in 1:S]

p01    = mean.(post_p01)
p11    = mean.(post_p11)
pfirst = mean.(post_pfirst)

# For a two-state Markov chain, the average dry spell lasts 1 / p01 days and the
# average wet spell 1 / (1 - p11) days.
println("\nIndependent Markov chain at each station (cutoff $(cutoff_mm) mm):")
@printf("  %-20s %6s %6s %6s %10s %10s\n", "station", "wet", "p01", "p11", "mean dry", "mean wet")
for s in 1:S
    @printf("  %-20s %6.2f %6.2f %6.2f %8.1f d %8.1f d\n", stations[s], mean(wet[:, s]),
            p01[s], p11[s], 1 / p01[s], 1 / (1 - p11[s]))
end

params_df = DataFrame(
    station     = stations,
    p01_mean    = round.(p01, digits=3),
    p01_q05     = round.(quantile.(post_p01, 0.05), digits=3),
    p01_q95     = round.(quantile.(post_p01, 0.95), digits=3),
    p11_mean    = round.(p11, digits=3),
    p11_q05     = round.(quantile.(post_p11, 0.05), digits=3),
    p11_q95     = round.(quantile.(post_p11, 0.95), digits=3),
    pfirst_mean = round.(pfirst, digits=3),
)
CSV.write(joinpath(procdir, "baseline_$(tag)_params.csv"), params_df)

## ---------------------------------------------------------------------------
## 4. Log-likelihood and BIC at the posterior means (same data and same BIC formula
##    as the HMM, so the two can be compared directly; lower BIC is better)
## ---------------------------------------------------------------------------
function station_loglik(c, p01, p11, pfirst)
    return c.first_wet * log(pfirst) + c.first_dry * log(1 - pfirst) +
           c.n01 * log(p01) + c.n00 * log(1 - p01) +
           c.n11 * log(p11) + c.n10 * log(1 - p11)
end
logL = sum(station_loglik(counts[s], p01[s], p11[s], pfirst[s]) for s in 1:S)
n_params = 3 * S
bic = -2 * logL + n_params * log(nrow(cpc))
@printf("\nBaseline: log-likelihood = %.1f, parameters = %d, BIC = %.1f\n", logL, n_params, bic)

CSV.write(joinpath(procdir, "baseline_$(tag)_fit.csv"),
          DataFrame(model = "independent Markov chains", cutoff_mm = cutoff_mm,
                    logL = logL, n_params = n_params, bic = bic))

# Compare with any HMM fits already run at the same cutoff
hmm_fits = filter(f -> startswith(f, "hmm_K") && endswith(f, "_cut$(cutoff_mm)_fit.csv"),
                  readdir(procdir))
if !isempty(hmm_fits)
    println("\nBIC comparison (lower is better):")
    @printf("  %-28s %10.1f\n", "independent Markov chains", bic)
    for f in sort(hmm_fits)
        h = CSV.read(joinpath(procdir, f), DataFrame)
        @printf("  %-28s %10.1f\n", "HMM, K = $(h.K[1])", h.bic[1])
    end
end

## ---------------------------------------------------------------------------
## 5. Save draws for the dry-spell script
## ---------------------------------------------------------------------------
serialize(joinpath(procdir, "baseline_$(tag).jls"),
          (; p01_draws, p11_draws, pfirst_draws, stations, cutoff_mm, logL, bic))
println("\nSaved baseline results with tag $(tag) to data/processed/")
