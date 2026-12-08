# ==============================================================================
# Figure 1 (Map Panel Only): Study Area & Monitoring Networks
# ==============================================================================
# Generates figures/for_manuscript/main/figure_1_map.png
# Workflow diagram (Panel B) and composite assembly remain manual author work.
# ==============================================================================

.find_main_dir <- function() {
  if (file.exists("scripts/manuscript_figures/main/common_main.R")) return("scripts/manuscript_figures/main")
  f_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(f_arg) > 0) {
    d <- dirname(normalizePath(sub("^--file=", "", f_arg[1]), winslash = "/", mustWork = FALSE))
    if (file.exists(file.path(d, "common_main.R"))) return(d)
  }
  stop("Cannot locate common_main.R")
}
source(file.path(.find_main_dir(), "common_main.R"))

suppressPackageStartupMessages({
  library(sf)
  library(tmap)
  library(rnaturalearth)
})

ROOT_DIR <- resolve_workflow_root()
BORDERS_GDB <- file.path(ROOT_DIR, "data", "raw_inputs", "gis", "AdministrativniCleneni_v13.gdb")
DENDRO_FILE <- file.path(ROOT_DIR, "data", "raw_inputs", "DendroNetwork_plot_list.csv")
QA2_FILE <- file.path(ROOT_DIR, "data", "analysis", "qa2_records.csv")
VALIDATION_FILE <- file.path(ROOT_DIR, "data", "raw_inputs", "coords.csv")
GROUND_FILE <- file.path(ROOT_DIR, "data", "analysis", "ground_positioning_records.csv")

OUT_DIR <- file.path(ROOT_DIR, "figures", "for_manuscript", "main")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_PNG <- file.path(OUT_DIR, "figure_1_map.png")

SHARED_OFFSET_DEG <- 0.025

if (dir.exists(BORDERS_GDB) || file.exists(BORDERS_GDB)) {
  borders <- st_read(BORDERS_GDB, layer = "StatPolygon", quiet = TRUE) %>% st_transform(4326)
  kraje <- st_read(BORDERS_GDB, layer = "KrajePolygony", quiet = TRUE) %>% st_transform(4326)
} else {
  message("[INFO] CUZK AdministrativniCleneni_v13.gdb not present; using Natural Earth country border without regional boundaries.")
  borders <- ne_countries(country = "Czechia", scale = "medium", returnclass = "sf") %>% st_transform(4326)
  kraje <- NULL
}

# Calibration sites: strictly the 30 BE/OK sites in the frozen QA2 dataset
qa2_sites <- as_tibble(fread(QA2_FILE)) %>%
  distinct(Site = as.character(Site))

dendronet <- as_tibble(fread(DENDRO_FILE)) %>%
  mutate(Site = as.character(plot_ID)) %>%
  inner_join(qa2_sites, by = "Site") %>%
  select(Site, plot_name, species, longitude, latitude) %>%
  filter(str_to_lower(species) %in% c("beech", "oak")) %>%
  mutate(
    species = str_to_lower(species),
    group = "DendroNetwork",
    longitude_plot = longitude,
    latitude_plot = latitude
  ) %>%
  select(plot_name, species, longitude, latitude, longitude_plot, latitude_plot, group)

stopifnot(nrow(dendronet) == 30L, sum(dendronet$species == "beech") == 16L, sum(dendronet$species == "oak") == 14L)

if (file.exists(VALIDATION_FILE) && file.exists(GROUND_FILE)) {
  ground_units <- as_tibble(fread(GROUND_FILE)) %>% distinct(Site, Species_CZ)
  validation <- as_tibble(fread(VALIDATION_FILE)) %>%
    transmute(plot_name = Název, species_raw = str_to_lower(Druh), longitude = Longitude, latitude = Latitude, good = Good) %>%
    filter(good == TRUE) %>%
    mutate(species_cz = case_when(species_raw == "oba" ~ "buk,dub", species_raw %in% c("buk", "dub") ~ species_raw, TRUE ~ NA_character_)) %>%
    filter(!is.na(species_cz)) %>% separate_rows(species_cz, sep = ",") %>%
    mutate(species = if_else(species_cz == "buk", "beech", "oak")) %>%
    semi_join(ground_units, by = c("plot_name" = "Site", "species_cz" = "Species_CZ")) %>%
    group_by(plot_name) %>%
    mutate(
      is_paired = n() > 1 && any(species == "beech") && any(species == "oak"),
      center_lon = mean(longitude), center_lat = mean(latitude),
      longitude_plot = case_when(is_paired & species == "beech" ~ center_lon - SHARED_OFFSET_DEG, is_paired & species == "oak" ~ center_lon + SHARED_OFFSET_DEG, TRUE ~ longitude),
      latitude_plot  = case_when(is_paired & species == "beech" ~ center_lat + SHARED_OFFSET_DEG * 0.8, is_paired & species == "oak" ~ center_lat - SHARED_OFFSET_DEG * 0.8, TRUE ~ latitude),
      group = "CHMI ground phenology"
    ) %>% ungroup() %>% select(plot_name, species, longitude, latitude, longitude_plot, latitude_plot, group)
} else {
  message("[INFO] Restricted CHMI station coordinates not present; plotting DendroNetwork calibration sites only.")
  validation <- tibble(plot_name=character(), species=character(), longitude=numeric(), latitude=numeric(), longitude_plot=numeric(), latitude_plot=numeric(), group=character())
}

plots <- bind_rows(dendronet, validation) %>%
  mutate(
    species = factor(species, levels = c("beech", "oak"), labels = c("Beech", "Oak")),
    group = factor(group, levels = c("DendroNetwork", "CHMI ground phenology"))
  ) %>%
  st_as_sf(coords = c("longitude_plot", "latitude_plot"), crs = 4326)

# Europe inset map
europe <- ne_countries(scale = "medium", continent = "Europe", returnclass = "sf") %>%
  st_transform(4326)
europe_bbox <- st_as_sfc(st_bbox(c(xmin = -13, xmax = 45, ymin = 32, ymax = 68), crs = st_crs(4326)))
europe_crop <- suppressWarnings(st_intersection(europe, europe_bbox)) %>%
  mutate(inset_fill = if_else(admin == "Czechia", "cz", "other"))

inset_map <-
  tm_shape(europe_crop) +
  tm_polygons(
    fill = "inset_fill",
    fill.scale = tm_scale_categorical(values = c("other" = "grey75", "cz" = "grey30")),
    col = "white",
    lwd = 1.4,
    fill.legend = tm_legend_hide()
  ) +
  tm_layout(
    frame = FALSE,
    bg.color = NA,
    outer.margins = 0,
    inner.margins = 0
  )

map_bbox <- st_bbox(borders)
map_bbox["xmin"] <- map_bbox["xmin"] - 1.15
map_bbox["ymin"] <- map_bbox["ymin"] - 0.45
map_bbox["xmax"] <- map_bbox["xmax"] + 1.35
map_bbox["ymax"] <- map_bbox["ymax"] + 0.65

map_a <- if (!is.null(kraje)) {
  tm_shape(kraje, bbox = map_bbox) + tm_borders(col = "grey78", lwd = 0.7) + tm_shape(borders)
} else {
  tm_shape(borders, bbox = map_bbox)
}
map_a <- map_a +
  tm_borders(col = "black", lwd = 2.6) +
  tm_shape(plots) +
  tm_symbols(
    shape = "group",
    shape.scale = tm_scale_categorical(
      values = c("DendroNetwork" = 21, "CHMI ground phenology" = 22)
    ),
    shape.legend = tm_legend(
      title = "Site group",
      col = "black",
      fill = "black",
      position = tm_pos_in(pos.h = "left", pos.v = "bottom")
    ),
    fill = "species",
    fill.scale = tm_scale_categorical(
      values = c("Beech" = "#007C91", "Oak" = "#D89000"),
      levels = c("Beech", "Oak")
    ),
    fill.legend = tm_legend(
      title = "Species",
      position = tm_pos_in(pos.h = "left", pos.v = "bottom")
    ),
    fill_alpha = 0.75,
    col = "black",
    lwd = 1.0,
    size = 0.72
  ) +
  tm_inset(
    inset_map,
    position = tm_pos_in("right", "top"),
    width = 12,
    height = 12,
    frame = FALSE,
    main_frame = FALSE,
    bg = FALSE
  ) +
  tm_scalebar(
    breaks = c(0, 50, 100),
    width = 14,
    allow_clipping = TRUE,
    text.size = 0.75,
    text.color = "grey25",
    color.dark = "grey25",
    lwd = 1.2,
    position = tm_pos_in(pos.h = 0.68, pos.v = 0.08)
  ) +
  tm_layout(
    frame = FALSE,
    bg.color = "white",
    text.fontfamily = PLOT_FONT,
    legend.text.size = 0.80,
    legend.title.size = 0.95
  )

showtext::showtext_opts(dpi = 300)
tmap_save(map_a, filename = OUT_PNG, width = 10, height = 6.2, units = "in", dpi = 300, bg = "white")

message(sprintf("Figure 1 map saved: %s (%d DendroNetwork, %d CHMI units)", OUT_PNG, nrow(dendronet), nrow(validation)))
