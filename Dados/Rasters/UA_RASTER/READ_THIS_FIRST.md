# The per-unit rasters are not in this repository

Script `00_recompute_class_metrics.R` reads 67 GeoTIFF rasters from this folder, one per sampling unit,
named `ud<N>_<taxon>1.tif` (for example, `ud1_aguariba1.tif`). Together they occupy about 2.6 GB, more
than a Git repository should carry, so this folder holds only this note. They have not been deposited in
a public data repository.

Each raster holds the land cover map of the study (MapBiomas Collection 10.1, reference year 2024,
aggregated into the classes listed in script 00) inside one sampling unit. To run script 00, place the 67
files here without renaming them.

No other script reads the rasters. Script 00 recomputes the class-level metrics from them, checks that
the stored values reproduce, and writes `Dados/Processados/Tabela_Metricas_Recomputada.csv`, which is
in the repository. Scripts 01 to 08 start from that table and from the other inputs listed in
`README.md`.
