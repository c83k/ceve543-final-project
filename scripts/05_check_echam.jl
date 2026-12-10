# 05_check_echam.jl
#
# Checks and visualizes the ECHAM4.5 model rainfall that will be used to build the
# large-scale covariate (PCA -> leading PC) for the NHMM.
#
# What the file is: monthly total precipitation from the ECHAM4.5 atmospheric model,
# run 24 times with observed sea-surface temperatures and averaged over the 24 runs
# ("ensemble mean"). Averaging cancels out random weather and keeps the part driven
# by the ocean, i.e. the part that is predictable season to season.
#
# Source: IRI/LDEO Climate Data Library, ECHAM4.5 "History" runs (forced with
# observed SSTs), monthly, variable "Total Precipitation" (prcp), averaged over the
# 24 ensemble members (M), cut to 80°W–0°, 21°S–7°N, Jan 1979 – Dec 2002.
# Downloaded Nov 23, 2026 as netCDF and saved to data/raw/echam45_prcp_monthly.nc.
#   Dataset page: https://iridl.ldeo.columbia.edu/SOURCES/.IRI/.FD/.ECHAM4p5/.History/.MONTHLY/.surface/.prcp/
#   Download URL (selection + ensemble average built into the address):
#   https://iridl.ldeo.columbia.edu/SOURCES/.IRI/.FD/.ECHAM4p5/.History/.MONTHLY/.surface/.prcp/X/280/360/RANGEEDGES/Y/-21/7/RANGEEDGES/T/(Jan%201979)/(Dec%202002)/RANGEEDGES/[M]average/data.nc
# The returned grid is slightly bigger than the request (lon 281.25–360 °E,
# lat 23.7°S–9.8°N) because it includes every model square touching the edges.
# NOTE: the IRI Data Library has announced it will shut down, so this URL may stop
# working. The downloaded file is kept in the repo (see .gitignore) so the analysis
# stays reproducible.
#
# Needs:  data/raw/echam45_prcp_monthly.nc
#         data/processed/ceara_cpc_fma_mm.csv  (from 02_extract_stations.jl)
#         data/processed/station_cells.csv    (from 02_extract_stations.jl)
#         data/raw/precip.1979.nc             (CPC, only used to draw land vs. ocean)
# Output (figures/):
#   echam_domain_map.png           where Ceará is, the ECHAM grid and download box,
#                                  and ECHAM squares vs. the CPC squares used
#   echam_fma_map.png              average Feb–Apr rain map + ECHAM squares with stations + stations
#   echam_seasonal_cycle.png       average rain in each month over Ceará
#   echam_vs_cpc_fma.png           Feb–Apr rain each year: ECHAM vs. CPC observations
#   echam_cpc_correlation_map.png  where the model's Feb–Apr rain tracks Ceará's observed rain
# Output (data/processed/):
#   echam_fma_ceara.csv            Feb–Apr mean rain per year, ECHAM (squares with stations) and CPC

using NCDatasets, CSV, DataFrames, Statistics, Plots, StatsPlots, Printf

rawdir  = joinpath(@__DIR__, "..", "data", "raw")
procdir = joinpath(@__DIR__, "..", "data", "processed")
figdir  = joinpath(@__DIR__, "..", "figures")
mkpath(figdir)

years = 1979:2002
fma_months = [2, 3, 4]                     # Feb, Mar, Apr

# The "Ceará average" of ECHAM rain uses the ECHAM squares that contain at least
# one station (found in section 1), not a hand-drawn box.

# ---------------------------------------------------------------------------
# 1. Read the file and print basic checks
# ---------------------------------------------------------------------------
ds = NCDataset(joinpath(rawdir, "echam45_prcp_monthly.nc"))
println(ds)                                # prints dimensions, variables, attributes

lon = Float64.(ds["X"][:])                 # 29 longitudes, 281.25 ... 360 °E
lat = Float64.(ds["Y"][:])                 # 13 latitudes, -23.7 ... 9.8 °N
traw = Float64.(ds["T"].var[:])            # raw numbers: "months since 1960-01-01" (360-day calendar)
pr_raw = ds["prcp"][:, :, :]               # lon × lat × time (Julia reverses the file's T,Y,X order)
close(ds)

@assert !any(ismissing, pr_raw) "prcp has missing values"
pr = Float64.(pr_raw) .* 86_400_000        # m/s -> mm/day  (1000 mm/m × 86400 s/day)

# Turn "months since 1960-01" into year and month. 228.5 = middle of Jan 1979.
month_index = floor.(Int, traw)            # 228 = Jan 1979, 229 = Feb 1979, ...
yr  = 1960 .+ month_index .÷ 12
mon = month_index .% 12 .+ 1

println("\nGrid: ", length(lon), " lon × ", length(lat), " lat × ", length(traw), " months")
println("Time: ", first(yr), "-", lpad(first(mon), 2, '0'), " to ", last(yr), "-", lpad(last(mon), 2, '0'))
@printf("Rain (mm/day): min %.2f, mean %.2f, max %.2f, negative values: %d\n",
        minimum(pr), mean(pr), maximum(pr), count(<(0), pr))

# --- Which ECHAM squares contain the stations? ---
st = CSV.read(joinpath(procdir, "station_cells.csv"), DataFrame)   # st.lon is °E with West negative
lon_w = lon .- 360                         # ECHAM longitudes with West negative

# Edges of the ECHAM squares: halfway between neighbouring centres
# (ECHAM latitudes are not evenly spaced, so compute them rather than assume 2.8°)
function cell_edges(c)
    mids = (c[1:end-1] .+ c[2:end]) ./ 2
    return [c[1] - (mids[1] - c[1]); mids; c[end] + (c[end] - mids[end])]
end
lon_edges = cell_edges(lon_w)
lat_edges = cell_edges(lat)

# Square number k contains x if edges[k] <= x < edges[k+1]
which_square(x, edges) = searchsortedlast(edges, x)
station_square = [(which_square(st.lon[k], lon_edges), which_square(st.lat[k], lat_edges))
                  for k in 1:nrow(st)]
station_squares = unique(station_square)   # each square listed once

println("\nECHAM squares that contain stations (used for the Ceará average):")
for (i, j) in station_squares
    @printf("  centre %.2f°, %.2f°: %s\n", lon_w[i], lat[j],
            join(st.name[station_square .== Ref((i, j))], ", "))
end

# Ceará average for every month: mean over those squares (one number per month)
box_series = [mean(pr[i, j, t] for (i, j) in station_squares) for t in eachindex(traw)]

# Outline of a rectangle, and of the station squares, for the maps below
box_shape(x1, x2, y1, y2) = Shape([x1, x2, x2, x1], [y1, y1, y2, y2])
function draw_station_squares!(p; color = :red)
    for (k, (i, j)) in enumerate(station_squares)
        plot!(p, box_shape(lon_edges[i], lon_edges[i+1], lat_edges[j], lat_edges[j+1]);
              fillalpha = 0, linecolor = color, lw = 2,
              label = k == 1 ? "ECHAM squares with stations" : "")
    end
    return p
end

# ---------------------------------------------------------------------------
# 2. Average Feb–Apr rain map
# ---------------------------------------------------------------------------
is_fma = in.(mon, Ref(fma_months)) .& in.(yr, Ref(years))
fma_mean_map = dropdims(mean(pr[:, :, is_fma], dims=3), dims=3)    # lon × lat

p_map = heatmap(lon_w, lat, fma_mean_map';  # heatmap wants lat × lon, hence the '
    c = :Blues, aspect_ratio = :equal,
    xlabel = "Longitude (°, negative = West)", ylabel = "Latitude (°)",
    colorbar_title = "mm/day",
    title = "ECHAM4.5 mean Feb–Apr rain, 1979–2002",
    legend = :outerbottom,   # below the map: inside, it covered grid squares
    size = (900, 500),
    xlims = extrema(lon_w), ylims = extrema(lat))
draw_station_squares!(p_map; color = :red)
scatter!(p_map, st.lon, st.lat; color = :black, markersize = 2, label = "Stations")
savefig(p_map, joinpath(figdir, "echam_fma_map.png"))

# ---------------------------------------------------------------------------
# 3. Seasonal cycle over Ceará (should peak in Feb–Apr)
# ---------------------------------------------------------------------------
in_years = in.(yr, Ref(years))
clim = [mean(box_series[in_years .& (mon .== m)]) for m in 1:12]
month_names = ["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"]

p_cycle = bar(1:12, clim;
    xticks = (1:12, month_names), legend = false,
    color = [m in fma_months ? :steelblue : :lightgray for m in 1:12],
    ylabel = "mm/day", title = "ECHAM4.5 rain in the squares with stations, by month (1979–2002)",
    titlefontsize = 11,   # the full title did not fit at the default size
    size = (700, 350))
savefig(p_cycle, joinpath(figdir, "echam_seasonal_cycle.png"))

println("\nMonthly mean over Ceará (mm/day):")
for m in 1:12
    @printf("  %s %5.2f\n", month_names[m], clim[m])
end

# ---------------------------------------------------------------------------
# 4. Feb–Apr rain each year: ECHAM (squares with stations) vs. CPC (mean of the 10 stations)
# ---------------------------------------------------------------------------
echam_fma = [mean(box_series[(yr .== y) .& in.(mon, Ref(fma_months))]) for y in years]

cpc = CSV.read(joinpath(procdir, "ceara_cpc_fma_mm.csv"), DataFrame)
stations = names(cpc)[4:end]               # columns after date, year, season_day
cpc.all_stations = vec(mean(Matrix(cpc[:, stations]), dims=2))   # mean over stations, each day
cpc_year = combine(groupby(cpc, :year), :all_stations => mean => :cpc_fma)
cpc_fma = [cpc_year.cpc_fma[cpc_year.year .== y][1] for y in years]

r = cor(echam_fma, cpc_fma)
@printf("\nCorrelation of Feb–Apr rain, ECHAM vs. CPC, 1979–2002: r = %.2f\n", r)

# The model and the observations have different typical amounts, so compare
# "standardized anomalies": (value - average) / standard deviation.
zscore(x) = (x .- mean(x)) ./ std(x)

p_ts = plot(years, zscore(cpc_fma); marker = :circle, lw = 2, label = "CPC observed (10 stations)",
    xlabel = "Year", ylabel = "Standardized anomaly",
    title = @sprintf("Feb–Apr rain, Ceará: model vs. observed (r = %.2f)", r))
plot!(p_ts, years, zscore(echam_fma); marker = :square, lw = 2, label = "ECHAM4.5 (squares with stations)")
hline!(p_ts, [0]; color = :gray, ls = :dash, label = "")

p_sc = scatter(echam_fma, cpc_fma; legend = false,
    xlabel = "ECHAM4.5 Feb–Apr rain (mm/day)", ylabel = "CPC Feb–Apr rain (mm/day)",
    title = "Each dot = one year")
annotate!(p_sc, [(echam_fma[i], cpc_fma[i], text(" " * string(years[i])[3:4], 7, :left))
                 for i in eachindex(years)])

p_cmp = plot(p_ts, p_sc; layout = (1, 2), size = (1200, 450), margin = 5Plots.mm)
savefig(p_cmp, joinpath(figdir, "echam_vs_cpc_fma.png"))

CSV.write(joinpath(procdir, "echam_fma_ceara.csv"),
          DataFrame(year = collect(years), echam_fma_mm_day = echam_fma, cpc_fma_mm_day = cpc_fma))

# ---------------------------------------------------------------------------
# 5. Where does the model's Feb–Apr rain go up and down with Ceará's observed rain?
#    (helps choose the region for the PCA later)
# ---------------------------------------------------------------------------
fma_by_year = [mean(pr[i, j, (yr .== y) .& in.(mon, Ref(fma_months))])
               for i in eachindex(lon), j in eachindex(lat), y in years]      # lon × lat × year
cor_map = [cor(fma_by_year[i, j, :], cpc_fma) for i in eachindex(lon), j in eachindex(lat)]

p_cor = heatmap(lon_w, lat, cor_map';
    c = :RdBu, clims = (-1, 1), aspect_ratio = :equal,
    xlabel = "Longitude (°, negative = West)", ylabel = "Latitude (°)",
    colorbar_title = "correlation",
    title = "Correlation: ECHAM Feb–Apr rain at each point vs. CPC Ceará",
    legend = :outerbottom,   # below the map: inside, it covered grid squares
    size = (900, 500),
    xlims = extrema(lon_w), ylims = extrema(lat))
draw_station_squares!(p_cor; color = :black)
savefig(p_cor, joinpath(figdir, "echam_cpc_correlation_map.png"))

# ---------------------------------------------------------------------------
# 6. Context map: where Ceará is, the ECHAM grid, and the ECHAM download box
#    Land is drawn from CPC (CPC only has values over land, so empty = ocean).
# ---------------------------------------------------------------------------

# Land mask from CPC, January 1979 (a square counts as land if it has any value that month)
cpc_land = NCDataset(joinpath(rawdir, "precip.1979.nc")) do dsc
    clon = Float64.(dsc["lon"][:])
    clat = Float64.(dsc["lat"][:])
    ic = findall(x -> 276 <= x <= 360, clon)
    jc = findall(y -> -28 <= y <= 14, clat)
    jan = dsc["precip"][ic, jc, 1:31]
    has_data = dropdims(any(.!ismissing.(jan), dims=3), dims=3)
    land = [h ? 1.0 : NaN for h in has_data]            # NaN = ocean (not drawn)
    order = sortperm(clat[jc])                           # heatmap needs increasing latitude
    (lon = clon[ic] .- 360, lat = clat[jc][order], land = land[:, order])
end

# All grid lines as one series (NaN breaks the line between segments)
function grid_lines(xe, ye)
    xs, ys = Float64[], Float64[]
    for x in xe
        append!(xs, [x, x, NaN]); append!(ys, [ye[1], ye[end], NaN])
    end
    for y in ye
        append!(xs, [xe[1], xe[end], NaN]); append!(ys, [y, y, NaN])
    end
    return xs, ys
end
gx, gy = grid_lines(lon_edges, lat_edges)

requested = (-80.0, 0.0, -21.0, 7.0)       # what was asked from IRI: 80°W–0°, 21°S–7°N

function base_map(; xlims, ylims, title)
    p = heatmap(cpc_land.lon, cpc_land.lat, cpc_land.land';
        c = cgrad([:tan, :tan]), colorbar = false,
        background_color_inside = :aliceblue,
        aspect_ratio = :equal, xlims = xlims, ylims = ylims,
        xlabel = "Longitude (°, negative = West)", ylabel = "Latitude (°)",
        title = title, label = "")
    plot!(p, gx, gy; color = :gray30, lw = 0.6, alpha = 0.7, label = "ECHAM grid squares")
    return p
end

# Panel A: the whole ECHAM area
pA = base_map(xlims = (-84, 4), ylims = (-27, 13),
              title = "ECHAM4.5 area (2.8° squares ≈ 300 km)")
plot!(pA, box_shape(requested...); fillalpha = 0, linecolor = :blue, ls = :dash, lw = 2,
      label = "Box requested from IRI")
draw_station_squares!(pA; color = :red)
scatter!(pA, st.lon, st.lat; color = :black, markersize = 2, label = "Stations")
annotate!(pA, [(-30, -3, text("Atlantic\nOcean", 9, :navy)),
               (-55, -12, text("Brazil", 10, :saddlebrown)),
               (-39.75, -1.0, text("Ceará", 9, :red))])

# Panel B: zoom on Ceará, ECHAM squares vs. the CPC squares used for each station
pB = base_map(xlims = (-45, -35), ylims = (-10, -1),
              title = "Zoom on Ceará: ECHAM (≈300 km) vs. CPC (≈55 km)")
scatter!(pB, vec([x for x in lon_w, y in lat]), vec([y for x in lon_w, y in lat]);
         marker = :cross, color = :gray30, markersize = 5, label = "ECHAM square centres")
draw_station_squares!(pB; color = :red)
for (k, s) in enumerate(eachrow(st))
    cx, cy = s.cell_lon - 360, s.cell_lat
    plot!(pB, box_shape(cx - 0.25, cx + 0.25, cy - 0.25, cy + 0.25);
          fillalpha = 0, linecolor = :darkorange, lw = 1.5,
          label = k == 1 ? "CPC square used (0.5°)" : "")
end
scatter!(pB, st.lon, st.lat; color = :black, markersize = 3, label = "Stations")
annotate!(pB, [(s.lon + 0.15, s.lat + 0.15, text(string(s.id), 7, :left)) for s in eachrow(st)])

p_ctx = plot(pA, pB; layout = (1, 2), size = (1400, 600), margin = 5Plots.mm,
             legend = :bottomleft, legendfontsize = 7)
savefig(p_ctx, joinpath(figdir, "echam_domain_map.png"))

println("\nSaved 5 figures to figures/ and echam_fma_ceara.csv to data/processed/")
p_ctx
