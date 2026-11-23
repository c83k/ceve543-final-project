
# 01_download_cpc.jl
# ] add NCDatasets DataFrames CSV
# Downloads NOAA CPC Global Unified daily precipitation (0.5° grid),
# one NetCDF file per year, into data/raw/.
#
# Each file covers the whole globe and is about 63 MB.
# Files that are already downloaded are skipped, so it's safe to rerun.
#
# Data source: NOAA PSL, CPC Global Unified Gauge-Based Analysis of Daily Precipitation
# https://psl.noaa.gov/thredds/catalog/Datasets/cpc_global_precip/catalog.html

using Downloads

# Years to download (Robertson et al. 2004 used 1975–2002; CPC starts in 1979)
years = 1979:2002

# Folder to save into (relative to the project root)
outdir = joinpath(@__DIR__, "..", "data", "raw")
mkpath(outdir)

# NOAA serves the same files from two addresses; try the first, then the second
base_urls = [
    "https://psl.noaa.gov/thredds/fileServer/Datasets/cpc_global_precip/",
    "https://downloads.psl.noaa.gov/Datasets/cpc_global_precip/",
]

for yr in years
    fname = "precip.$(yr).nc"
    dest = joinpath(outdir, fname)

    if isfile(dest)
        println("Already have $fname, skipping")
        continue
    end

    downloaded = false
    for base in base_urls
        try
            println("Downloading $fname from $base ...")
            Downloads.download(base * fname, dest)
            downloaded = true
            break
        catch err
            println("  Failed from $base: $err")
            isfile(dest) && rm(dest)   # remove any partial file
        end
    end

    downloaded || println("Could not download $fname. Try again later or download it by hand.")
end

println("Done. Files are in $outdir")
