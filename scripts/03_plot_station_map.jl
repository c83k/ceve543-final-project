# 03_plot_station_map.jl
#
# Map of the CPC 0.5° grid over Ceará, Brazil, showing:
#   - background color: average daily rain in the Feb–Apr season (1979–2002)
#   - thin lines: the edges of each CPC grid square
#   - red boxes: the grid square used for each station
#   - numbered dots: the station (town) locations, numbered as in the paper's Fig. 1
#
# Needs: data/raw/precip.YYYY.nc (from 01_download_cpc.jl)
#        data/processed/station_cells.csv (from 02_extract_stations.jl)
# Output: figures/station_map.png

using NCDatasets, StatsPlots, Dates, Statistics, CSV, DataFrames   # StatsPlots includes all of Plots

years = 1979:2002
season_length = 90
rawdir = joinpath(@__DIR__, "..", "data", "raw")
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir = joinpath(@__DIR__, "..", "figures")
mkpath(figdir)

# Map area (CPC uses longitudes 0–360; 318–322.5 is about 42°W–37.5°W)
lonmin, lonmax = 318.0, 322.5
latmin, latmax = -8.5, -2.0

# ---------------------------------------------------------------------------
# Average Feb–Apr daily rain in each grid square
# ---------------------------------------------------------------------------
ds0 = NCDataset(joinpath(rawdir, "precip.$(first(years)).nc"))
lon_all = ds0["lon"][:]
lat_all = ds0["lat"][:]
close(ds0)

ilon = findall(x -> lonmin <= x <= lonmax, lon_all)
ilat = findall(y -> latmin <= y <= latmax, lat_all)
lons = lon_all[ilon]
lats = lat_all[ilat]

total = zeros(length(ilon), length(ilat))
count = zeros(Int, length(ilon), length(ilat))

for yr in years
    NCDataset(joinpath(rawdir, "precip.$(yr).nc")) do ds
        t = Date.(ds["time"][:])
        start = Date(yr, 2, 1)
        it = findall(d -> start <= d < start + Day(season_length), t)
        pr = ds["precip"][ilon, ilat, it]          # lon × lat × days, may contain missing
        total .+= dropdims(sum(coalesce.(pr, 0.0), dims=3), dims=3)
        count .+= dropdims(sum(.!ismissing.(pr), dims=3), dims=3)
    end
end

meanpr = [c == 0 ? NaN : s / c for (s, c) in zip(total, count)]   # NaN = ocean (no data)

# Heatmaps need increasing latitude
p = sortperm(lats)
lats = lats[p]
meanpr = meanpr[:, p]

# Show longitude as degrees East with West negative (e.g. -39.5)
lons_w = lons .- 360

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
plt = heatmap(lons_w, lats, meanpr';
    c = :Blues,
    colorbar_title = "Mean daily rain, Feb–Apr (mm/day)",
    xlabel = "Longitude (°, negative = West)",
    ylabel = "Latitude (°, negative = South)",
    title = "CPC 0.5° grid over Ceará and the 10 stations",
    aspect_ratio = :equal,
    xlims = (lonmin - 360, lonmax - 360),
    ylims = (latmin, latmax),
    size = (750, 800),
)

# Grid square edges (CPC centers are at x.25 and x.75, so edges are every 0.5°)
vline!(plt, collect(lonmin:0.5:lonmax) .- 360; color = :gray, alpha = 0.4, lw = 0.5, label = "")
hline!(plt, collect(latmin:0.5:latmax); color = :gray, alpha = 0.4, lw = 0.5, label = "")

# Stations and the grid square used for each
st = CSV.read(joinpath(procdir, "station_cells.csv"), DataFrame)
for s in eachrow(st)
    cx, cy = s.cell_lon - 360, s.cell_lat
    plot!(plt, Shape([cx - 0.25, cx + 0.25, cx + 0.25, cx - 0.25],
                     [cy - 0.25, cy - 0.25, cy + 0.25, cy + 0.25]);
          fillalpha = 0, linecolor = :red, lw = 2, label = "")
end
scatter!(plt, st.lon, st.lat; color = :black, markersize = 4, label = "Station location")
for s in eachrow(st)
    annotate!(plt, s.lon + 0.12, s.lat + 0.12, text(string(s.id), 9, :black, :left))
end
plot!(plt, [NaN], [NaN]; color = :red, lw = 2, label = "Grid square used")

outfile = joinpath(figdir, "station_map.png")
savefig(plt, outfile)
println("Saved $outfile")
plt
