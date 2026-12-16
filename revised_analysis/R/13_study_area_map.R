# Step 13: study area map (manuscript Figure 1), drawn from open data. Run from the repository root.
# Rivers, lakes: OpenStreetMap contributors (ODbL), downloaded with the Overpass API on 2026-12-15
#   (data/study_area_osm.json.gz). Elevation: AWS Terrain Tiles, zoom 9 (data/study_area_elevation.tif,
#   downloaded on the first run). State outlines in the inset: spData::us_states (US Census Bureau).
# Dam coordinates: OpenStreetMap. Confluences: where each river line meets the Columbia River line.
.libPaths(c(.libPaths(), "~/Rlibs"))
suppressPackageStartupMessages({library(sf); library(terra); library(ggplot2); library(ggspatial); library(shadowtext); library(patchwork)})
D <- "revised_analysis/data/"
box <- c(xmin = -120.80, xmax = -119.45, ymin = 47.33, ymax = 48.17)

# ---- elevation and hillshade ----
dem_file <- paste0(D, "study_area_elevation.tif")
if (!file.exists(dem_file)) {
  z <- 9; n <- 2^z; R <- 20037508.342789
  tx <- function(lon) floor((lon + 180) / 360 * n)
  ty <- function(lat) floor((1 - asinh(tan(lat * pi / 180)) / pi) / 2 * n)
  tiles <- expand.grid(x = tx(box["xmin"]):tx(box["xmax"]), y = ty(box["ymax"]):ty(box["ymin"]))
  r <- lapply(seq_len(nrow(tiles)), function(i) {
    f <- tempfile(fileext = ".png")
    download.file(sprintf("https://s3.amazonaws.com/elevation-tiles-prod/terrarium/%d/%d/%d.png", z, tiles$x[i], tiles$y[i]),
                  f, mode = "wb", quiet = TRUE)
    t <- rast(f); w <- 2 * R / n
    ext(t) <- c(-R + tiles$x[i] * w, -R + (tiles$x[i] + 1) * w, R - (tiles$y[i] + 1) * w, R - tiles$y[i] * w)
    crs(t) <- "EPSG:3857"
    t[[1]] * 256 + t[[2]] + t[[3]] / 256 - 32768
  })
  writeRaster(do.call(merge, r), dem_file, datatype = "INT2S", gdal = "COMPRESS=DEFLATE")
}
crs_map <- 32610                                                         # UTM zone 10N
dem <- project(rast(dem_file), paste0("EPSG:", crs_map), res = 200)
shade <- shade(terrain(dem * 1.5, "slope", unit = "radians"), terrain(dem * 1.5, "aspect", unit = "radians"), 45, 315)
hs <- as.data.frame(shade, xy = TRUE, na.rm = TRUE); names(hs)[3] <- "v"

# ---- rivers and lakes ----
osm <- jsonlite::fromJSON(gzfile(paste0(D, "study_area_osm.json.gz")), simplifyVector = FALSE)
ln <- function(e, role) st_sfc(lapply(Filter(function(l) l$role == role, e$lines),
  function(l) st_linestring(do.call(rbind, lapply(l$xy, unlist)))), crs = 4326)
poly <- function(x) st_union(st_collection_extract(st_polygonize(st_union(x)), "POLYGON"))
invisible(suppressMessages(sf_use_s2(FALSE)))
is_river <- vapply(osm, function(e) e$kind == "river", TRUE)
river <- do.call(rbind, lapply(osm[is_river], function(e) st_sf(name = e$name, geometry = ln(e, "outer"))))
water <- do.call(c, lapply(osm[!is_river], function(e) {
  p <- poly(ln(e, "outer")); i <- ln(e, "inner")
  if (length(i)) st_difference(p, poly(i)) else p
}))
river <- st_transform(river, crs_map); water <- st_transform(water, crs_map)

# ---- points ----
columbia <- st_union(river[river$name == "Columbia River", ])
mouth <- do.call(rbind, lapply(c("Entiat River", "Wenatchee River"), function(n)
  st_sf(name = n, geometry = st_cast(st_nearest_points(columbia, st_union(river[river$name == n, ])), "POINT")[1])))
dams <- st_transform(st_as_sf(data.frame(name = c("Wells Dam", "Rocky Reach Dam"), lon = c(-119.86513, -120.29633),
  lat = c(47.94702, 47.53228)), coords = c("lon", "lat"), crs = 4326), crs_map)
gap <- as.numeric(st_distance(dams, columbia)); cat("Dam distance to river line (m):", round(gap), "\n"); stopifnot(gap < 500)
lab <- function(label, lon, lat, ...) cbind(data.frame(label = label, st_coordinates(st_transform(
  st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"), crs = 4326), crs_map))), ...)
riv_lab <- rbind(
  lab("Columbia River", -119.965, 47.765, a = 42), lab("Wenatchee River", -120.475, 47.578, a = -24),
  lab("Entiat River", -120.50, 47.80, a = -50), lab("Lake Chelan", -120.335, 47.965, a = -38),
  lab("Methow River", -120.165, 48.10, a = 0), lab("Okanogan River", -119.80, 48.165, a = 0))
towns <- lab(c("Wenatchee", "Entiat", "Chelan", "Pateros", "Brewster"), c(-120.3103, -120.2090, -120.0165, -119.9031, -119.7806),
             c(47.4235, 47.6757, 47.8410, 48.0510, 48.0960), hj = c(-0.2, -0.25, 1.1, 1.1, 1.15), vj = c(0.5, 0.2, 1.7, 1.5, 0.1))
dl <- cbind(name = dams$name, as.data.frame(st_coordinates(dams)))
ml <- cbind(name = paste0(mouth$name, "\nconfluence"), as.data.frame(st_coordinates(mouth)))

blue <- "#2b6ca3"; fill <- "#a9cfe8"
b <- st_bbox(st_transform(st_as_sfc(st_bbox(box, crs = 4326)), crs_map))
main <- ggplot() +
  geom_raster(data = hs, aes(x, y, alpha = v), fill = "white", show.legend = FALSE) +
  scale_alpha_continuous(range = c(0.35, 1)) +
  geom_sf(data = river, colour = blue, linewidth = 0.45) +
  geom_sf(data = water, fill = fill, colour = blue, linewidth = 0.2) +
  geom_point(data = towns, aes(X, Y), size = 1, colour = "grey25") +
  geom_shadowtext(data = towns, aes(X, Y, label = label, hjust = hj, vjust = vj), size = 2.9, colour = "grey25", bg.colour = "white") +
  geom_shadowtext(data = riv_lab, aes(X, Y, label = label, angle = a), size = 3.2, fontface = "italic", colour = "#1d4f7a", bg.colour = "white") +
  geom_sf(data = mouth, shape = 21, size = 3.6, stroke = 1, fill = "#f2a900", colour = "black") +
  geom_shadowtext(data = ml, aes(X, Y, label = name), size = 3.2, hjust = 1, nudge_x = -2500, nudge_y = -2300, lineheight = 0.9, colour = "black", bg.colour = "white") +
  geom_sf(data = dams, shape = 22, size = 4, stroke = 0.8, fill = "#c5221f", colour = "black") +
  geom_shadowtext(data = dl, aes(X, Y, label = name), size = 3.9, fontface = "bold", hjust = 0, nudge_x = 2500, colour = "black", bg.colour = "white") +
  annotation_scale(location = "br", width_hint = 0.25, unit_category = "metric", text_cex = 0.75) +
  annotation_north_arrow(location = "tr", height = unit(1, "cm"), width = unit(0.75, "cm"), style = north_arrow_orienteering(text_size = 8)) +
  coord_sf(xlim = b[c("xmin", "xmax")], ylim = b[c("ymin", "ymax")], crs = crs_map, expand = FALSE) +
  scale_x_continuous(breaks = seq(-120.75, -119.5, 0.25)) + scale_y_continuous(breaks = seq(47.4, 48.2, 0.2)) +
  labs(x = NULL, y = NULL) + theme_bw(base_size = 9) +
  theme(panel.background = element_rect(fill = "#8f8a80"), panel.grid = element_blank())
pnw <- st_transform(subset(spData::us_states, NAME %in% c("Washington", "Oregon", "Idaho")), crs_map)
wa <- st_bbox(pnw[pnw$NAME == "Washington", ])
inset <- ggplot(pnw) + geom_sf(fill = "grey93", colour = "grey45", linewidth = 0.25) +
  geom_sf(data = st_as_sfc(b), fill = NA, colour = "#c5221f", linewidth = 0.8) +
  annotate("text", x = wa["xmin"] + 330000, y = wa["ymin"] + 115000, label = "Washington", size = 2.6) +
  coord_sf(xlim = wa[c("xmin", "xmax")] + c(-2e4, 2e4), ylim = wa[c("ymin", "ymax")] + c(-2e4, 2e4), expand = FALSE) +
  theme_void() + theme(panel.background = element_rect(fill = "white", colour = NA),
                       panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.6))
fig <- main + inset_element(inset, left = 0.655, bottom = 0.085, right = 0.985, top = 0.265, align_to = "panel")
ggsave("revised_analysis/results/study_area_map.png", fig, width = 6.5, height = 5.85, dpi = 300, bg = "white")
cat("Saved study_area_map.png\n"); print(st_coordinates(st_transform(mouth, 4326)))
