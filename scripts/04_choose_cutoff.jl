# 04_choose_cutoff.jl
#
# Chooses the wet-day cutoff (mm) so that CPC grid squares have about as many
# wet days as the rain gauges in Robertson et al. (2004).
#
# Why: CPC values are averages over ~55 km squares, so they record light rain far
# more often than a single gauge. Using ">0 mm" (the paper's rule) makes ~90% of
# days wet, versus roughly 25–55% at the paper's gauges.
#
# The script:
#   1. Prints wet-day fractions for a range of cutoffs at every station
#   2. Finds ONE cutoff for all stations that matches the paper's average fraction
#   3. Finds a SEPARATE cutoff for each station that matches its own target
#   4. Saves both versions of the 1/0 (wet/dry) table and a plot
#
# Needs:  data/processed/ceara_cpc_fma_mm.csv   (from 02_extract_stations.jl)
# Output: data/processed/cutoffs.csv
#         data/processed/ceara_wet_common.csv     (one cutoff for all stations)
#         data/processed/ceara_wet_perstation.csv (one cutoff per station)
#         figures/cutoff_curves.png
#
# DECISION (Nov 23): main analysis uses the common cutoff (Option A), 5.32 mm.
#   At that cutoff, per-station wet-day fractions match the paper's within ~0.05,
#   except Guaraciaba do Norte (CPC 0.40 vs. paper ~0.50; likely highland gauge
#   vs. grid-square average).
#
# TODO (later): SENSITIVITY TEST, after the full analysis works with 5.32 mm:
#   1. Make a second wet/dry table with another cutoff (e.g. 1 mm).
#   2. Rerun every step after this one with it (HMM fit, choice of K, state maps,
#      dry-spell lengths, ...).
#   3. Compare the key results between the two cutoffs and report in the paper
#      (index.qmd, "Season and wet-day definition" and Discussion) whether they changed.
#   Also still TODO: check the paper_target values below against the paper's
#   Fig. 1 / Fig. 2 before relying on 5.32 mm.

using CSV, DataFrames, Statistics, StatsPlots, Printf   # StatsPlots includes all of Plots

procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir = joinpath(@__DIR__, "..", "figures")
mkpath(figdir)

df = CSV.read(joinpath(procdir, "ceara_cpc_fma_mm.csv"), DataFrame)
stations = names(df)[4:end]          # columns after date, year, season_day

# ---------------------------------------------------------------------------
# Target wet-day fractions from the paper (Feb–Apr, rain gauges, >0 mm)
#
# !! APPROXIMATE: eyeballed from circle sizes in Fig. 1 and the curves in Fig. 2
# !! of Robertson et al. (2004). The paper does not list exact values.
# !! Check these against the figures and edit if you read them differently.
# ---------------------------------------------------------------------------
paper_target = Dict(
    "Acopiara"          => 0.30,
    "Aracoiaba"         => 0.40,
    "Barbalha"          => 0.35,
    "BoaViagem"         => 0.30,
    "Camocim"           => 0.45,
    "CamposSales"       => 0.30,
    "Caninde"           => 0.35,
    "Crateus"           => 0.30,
    "GuaraciabaDoNorte" => 0.50,
    "Ibiapina"          => 0.50,
)
target_mean = mean(values(paper_target))

wetfrac(x, c) = mean(x .> c)

# ---------------------------------------------------------------------------
# 1. Wet-day fractions for a range of cutoffs
# ---------------------------------------------------------------------------
test_cutoffs = [0, 0.5, 1, 2, 3, 4, 5, 7, 10]

println("\nWet-day fraction for each cutoff (mm):")
@printf("%-20s", "Station")
for c in test_cutoffs
    @printf("  >%-4s", string(c))
end
@printf("   paper\n")

for s in stations
    @printf("%-20s", s)
    for c in test_cutoffs
        @printf("  %5.2f", wetfrac(df[!, s], c))
    end
    @printf("   %5.2f\n", paper_target[s])
end

@printf("%-20s", "MEAN")
for c in test_cutoffs
    @printf("  %5.2f", mean(wetfrac(df[!, s], c) for s in stations))
end
@printf("   %5.2f\n", target_mean)

# ---------------------------------------------------------------------------
# 2. One common cutoff that matches the paper's AVERAGE fraction
#    (found by bisection: keep halving the search range until it matches)
# ---------------------------------------------------------------------------
mean_frac(c) = mean(wetfrac(df[!, s], c) for s in stations)

# Inside a function so lo/hi are plain local variables. (A top-level loop that
# assigns to global lo/hi fails with "UndefVarError: lo not defined in local
# scope" when the file is run as a script.)
function find_common_cutoff(target)
    lo, hi = 0.0, 50.0                  # search between 0 and 50 mm
    for _ in 1:60
        mid = (lo + hi) / 2
        if mean_frac(mid) > target      # still too many wet days -> cutoff must be higher
            lo = mid
        else                            # too few wet days -> cutoff must be lower
            hi = mid
        end
    end
    return (lo + hi) / 2
end
common_cutoff = round(find_common_cutoff(target_mean), digits=2)

println("\nOption A: one cutoff for all stations")
@printf("  Cutoff = %.2f mm  →  average wet-day fraction = %.2f (paper ≈ %.2f)\n",
        common_cutoff, mean_frac(common_cutoff), target_mean)

# ---------------------------------------------------------------------------
# 3. A separate cutoff for each station that matches its own target
#    (the cutoff is the rain amount exceeded on exactly that fraction of days)
# ---------------------------------------------------------------------------
println("\nOption B: a separate cutoff for each station")
@printf("  %-20s %8s %10s %10s\n", "Station", "Cutoff", "Achieved", "Target")
perstation_cutoff = Dict{String,Float64}()
for s in stations
    c = quantile(df[!, s], 1 - paper_target[s])
    perstation_cutoff[s] = round(c, digits=2)
    @printf("  %-20s %8.2f %10.2f %10.2f\n", s, c, wetfrac(df[!, s], c), paper_target[s])
end

# ---------------------------------------------------------------------------
# 4. Save cutoffs and the two wet/dry (1/0) tables
# ---------------------------------------------------------------------------
cut_table = DataFrame(
    station = stations,
    paper_target = [paper_target[s] for s in stations],
    common_cutoff_mm = fill(common_cutoff, length(stations)),
    common_fraction = [round(wetfrac(df[!, s], common_cutoff), digits=3) for s in stations],
    perstation_cutoff_mm = [perstation_cutoff[s] for s in stations],
    perstation_fraction = [round(wetfrac(df[!, s], perstation_cutoff[s]), digits=3) for s in stations],
)
CSV.write(joinpath(procdir, "cutoffs.csv"), cut_table)

wet_common = df[:, [:date, :year, :season_day]]
wet_perst = df[:, [:date, :year, :season_day]]
for s in stations
    wet_common[!, s] = Int.(df[!, s] .> common_cutoff)
    wet_perst[!, s] = Int.(df[!, s] .> perstation_cutoff[s])
end
CSV.write(joinpath(procdir, "ceara_wet_common.csv"), wet_common)
CSV.write(joinpath(procdir, "ceara_wet_perstation.csv"), wet_perst)

# ---------------------------------------------------------------------------
# Plot: how the wet-day fraction drops as the cutoff rises, for each station
# ---------------------------------------------------------------------------
cgrid = 0:0.25:15
plt = plot(xlabel = "Wet-day cutoff (mm)", ylabel = "Fraction of wet days (Feb–Apr)",
           title = "Choosing the wet-day cutoff for CPC grid squares",
           legend = :outerright, size = (900, 500), ylims = (0, 1))
for s in stations
    plot!(plt, cgrid, [wetfrac(df[!, s], c) for c in cgrid]; label = s, lw = 1.5)
end
hspan!(plt, [0.25, 0.55]; color = :gray, alpha = 0.15, label = "Paper's range (approx.)")
vline!(plt, [common_cutoff]; color = :black, ls = :dash, lw = 2,
       label = "Common cutoff ($(common_cutoff) mm)")
savefig(plt, joinpath(figdir, "cutoff_curves.png"))

println("\nSaved cutoffs.csv, ceara_wet_common.csv, ceara_wet_perstation.csv, and figures/cutoff_curves.png")
plt
