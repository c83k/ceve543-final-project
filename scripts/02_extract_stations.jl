# 02_extract_stations.jl
#
# Pulls daily rainfall at the 10 Ceará station locations from Robertson et al. (2004)
# out of the yearly CPC files in data/raw/, keeps the 90-day rainy season starting
# Feb 1 (as in the paper), and saves a small table to data/processed/.
#
# Each "station" is the 0.5° CPC grid square containing that town.
#
# Output: data/processed/ceara_cpc_fma_mm.csv
#   one row per day, columns: date, year, season_day, then one column per station (mm)

using NCDatasets, DataFrames, CSV, Dates, Statistics

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
years = 1979:2002
season_length = 90          # paper: 90-day period beginning 1 February
rawdir = joinpath(@__DIR__, "..", "data", "raw")
outdir = joinpath(@__DIR__, "..", "data", "processed")
mkpath(outdir)

# Station coordinates (approximate town centers; decimal degrees, west is negative).
# Numbering follows the paper's Figure 1.
stations = DataFrame(
    id   = 1:10,
    name = ["Acopiara", "Aracoiaba", "Barbalha", "BoaViagem", "Camocim",
            "CamposSales", "Caninde", "Crateus", "GuaraciabaDoNorte", "Ibiapina"],
    lat  = [-6.09, -4.37, -7.31, -5.13, -2.90, -7.07, -4.36, -5.18, -4.17, -3.92],
    lon  = [-39.45, -38.81, -39.30, -39.73, -40.84, -40.37, -39.31, -40.67, -40.75, -40.89],
)

# CPC files use longitudes from 0 to 360, so convert (e.g. -39.45 -> 320.55)
stations.lon360 = mod.(stations.lon, 360)

# ---------------------------------------------------------------------------
# Find which grid square each station falls in (using the first file)
# ---------------------------------------------------------------------------
first_file = joinpath(rawdir, "precip.$(first(years)).nc")
ds0 = NCDataset(first_file)
grid_lon = ds0["lon"][:]
grid_lat = ds0["lat"][:]
close(ds0)

nearest(v, x) = argmin(abs.(v .- x))
stations.ilon = [nearest(grid_lon, x) for x in stations.lon360]
stations.ilat = [nearest(grid_lat, y) for y in stations.lat]
stations.cell_lon = grid_lon[stations.ilon]
stations.cell_lat = grid_lat[stations.ilat]

println("Grid square chosen for each station:")
show(stations[:, [:id, :name, :lat, :lon360, :cell_lat, :cell_lon]], allrows=true)
println()

# Warn if two stations landed in the same grid square
cells = collect(zip(stations.ilon, stations.ilat))
if length(unique(cells)) < length(cells)
    @warn "Two or more stations share the same CPC grid square. Check the coordinates."
end

# ---------------------------------------------------------------------------
# Extract the rainy season from each year
# ---------------------------------------------------------------------------
rows = DataFrame()

for yr in years
    f = joinpath(rawdir, "precip.$(yr).nc")
    isfile(f) || error("Missing file $f. Run 01_download_cpc.jl first.")

    NCDataset(f) do ds
        t = ds["time"][:]                       # dates for every day of the year
        start = Date(yr, 2, 1)
        season_dates = start .+ Day.(0:season_length-1)
        it = [findfirst(==(d), Date.(t)) for d in season_dates]
        any(isnothing, it) && error("Some season dates missing in $f")

        df = DataFrame(date = season_dates, year = yr, season_day = 1:season_length)
        pr = ds["precip"]                       # dimensions: lon, lat, time
        for s in eachrow(stations)
            df[!, s.name] = pr[s.ilon, s.ilat, it]
        end
        append!(rows, df)
    end
    println("Extracted $yr")
end

# ---------------------------------------------------------------------------
# Checks and save
# ---------------------------------------------------------------------------
station_cols = stations.name
nmissing = sum(count(ismissing, rows[!, c]) for c in station_cols)
println("\nTotal days: $(nrow(rows))  |  Missing values: $nmissing")

# Quick comparison with the paper's Figure 1 (Feb–Apr chance of rain is roughly 0.3–0.6)
println("\nFraction of wet days by station (two possible wet-day cutoffs):")
for c in station_cols
    x = collect(skipmissing(rows[!, c]))
    println(rpad(c, 20), "  >0 mm: ", round(mean(x .> 0), digits=2),
            "   >1 mm: ", round(mean(x .> 1), digits=2))
end

outfile = joinpath(outdir, "ceara_cpc_fma_mm.csv")
CSV.write(outfile, rows)
CSV.write(joinpath(outdir, "station_cells.csv"),
          stations[:, [:id, :name, :lat, :lon, :cell_lat, :cell_lon]])
println("\nSaved $outfile")
