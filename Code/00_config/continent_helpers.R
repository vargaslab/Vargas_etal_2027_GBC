build_continent_polygons <- function() {
  # Collapse country polygons into six broad continents used throughout the
  # continental summaries.
  sf::sf_use_s2(FALSE)
  world <- rnaturalearth::ne_countries(scale = "small", returnclass = "sf")
  world <- sf::st_make_valid(world)
  world$continent6 <- data.table::fcase(
    world$continent == "North America", "North America",
    world$continent == "South America", "South America",
    world$continent == "Europe", "Europe",
    world$continent == "Africa", "Africa",
    world$continent == "Asia", "Asia",
    world$continent == "Oceania", "Oceania",
    default = NA_character_
  )
  world <- world[!is.na(world$continent6), ]
  world |>
    dplyr::group_by(continent6) |>
    dplyr::summarise(geometry = sf::st_union(geometry), .groups = "drop") |>
    sf::st_make_valid()
}

assign_continent_nearest <- function(dt, cont_sf, chunk_size = 250000L) {
  # Assign every grid cell to its nearest continent polygon. This keeps coastal
  # MODIS cells from being dropped because of small polygon/raster mismatches.
  out <- rep(NA_character_, nrow(dt))
  idx <- split(seq_len(nrow(dt)), ceiling(seq_len(nrow(dt)) / chunk_size))
  for (i in seq_along(idx)) {
    rows <- idx[[i]]
    pts <- sf::st_as_sf(
      dt[rows, .(lon, lat)],
      coords = c("lon", "lat"),
      crs = 4326,
      remove = FALSE
    )
    nearest_ids <- sf::st_nearest_feature(pts, cont_sf)
    out[rows] <- cont_sf$continent6[nearest_ids]
    if (i %% 5 == 0 || i == length(idx)) {
      message("Assigned continents for chunk ", i, " of ", length(idx))
    }
  }
  out
}

