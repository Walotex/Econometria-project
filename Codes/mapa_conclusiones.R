# Mapa de conclusiones: tipología de municipios según productividad (PB) e informalidad manufacturera (NRM)
# Ejecutar desde la carpeta Proyecto_E1:  Rscript mapa_conclusiones.R
suppressMessages({library(readr); library(dplyr); library(ggplot2); library(sf)})
dir.create("figuras", showWarnings = FALSE)

u <- read_csv("datos/SAIC_unificado_2003_2023.csv", show_col_types = FALSE, col_types = cols(CVEGEO = col_character())) |> filter(ANIO == 2023)
tot <- u |> filter(NIVEL == "total")       |> select(CVEGEO, NOM_MUN, H001A, J000A, A111A)
man <- u |> filter(NIVEL == "manufactura") |> select(CVEGEO, H001A_M = H001A, H010A_M = H010A)
shp <- st_read("datos/2024_1_31_MUN_EDITED/2024_1_31_MUN_EDITED.shp", quiet = TRUE) |> st_transform(32616) |> select(CVEGEO)
d <- shp |> left_join(tot, by = "CVEGEO") |> left_join(man, by = "CVEGEO") |>
  mutate(PB = A111A * 1e3 / H001A, NRM = (H001A_M - H010A_M) / H001A_M, REM = J000A * 1e3 / H001A)

cut_pb <- median(d$PB); cut_nrm <- median(d$NRM)
niv <- c("Baja productividad e informalidad alta",
         "Baja productividad, manufactura más formal",
         "Alta productividad pero informalidad alta",
         "Alta productividad y manufactura más formal")
d <- d |> mutate(tipo = factor(case_when(
  PB <  cut_pb & NRM >= cut_nrm ~ niv[1],
  PB <  cut_pb & NRM <  cut_nrm ~ niv[2],
  PB >= cut_pb & NRM >= cut_nrm ~ niv[3],
  TRUE                          ~ niv[4]), levels = niv))

res <- d |> st_drop_geometry() |> group_by(tipo) |>
  summarise(municipios = n(), ocupados = sum(H001A), REM_mediana = median(REM), .groups = "drop") |>
  mutate(pct_ocupados = round(100 * ocupados / sum(ocupados), 1))
print(res)
cat(sprintf("Cortes (medianas): PB = %.0f mil pesos por persona; NRM = %.1f%%\n", cut_pb, 100 * cut_nrm))
for (k in niv) cat("\n", k, ":", paste(sort(d$NOM_MUN[d$tipo == k]), collapse = ", "), "\n")

cols <- setNames(c("#bd0026", "#fd8d3c", "#fed976", "#41b6c4"), niv)
etq  <- setNames(sprintf("%s (%d)", niv, res$municipios[match(niv, res$tipo)]), niv)
mer <- d |> filter(NOM_MUN == "Mérida") |> st_centroid()

g <- ggplot(d) + geom_sf(aes(fill = tipo), colour = "white", linewidth = .15) +
  scale_fill_manual(values = cols, labels = etq, name = NULL, drop = FALSE) +
  geom_sf_text(data = mer, aes(label = "Mérida"), size = 4, fontface = "bold", nudge_y = 9000) +
  labs(title = "Dónde atender primero: productividad e informalidad manufacturera",
       subtitle = sprintf("Municipios de Yucatán, 2023. Cortes en la mediana: PB = %.0f mil pesos por persona; NRM = %.0f%% del personal manufacturero sin sueldo",
                          cut_pb, 100 * cut_nrm),
       caption = "Entre paréntesis, número de municipios. Fuente: Censos Económicos 2023 (SAIC)") +
  theme_void(base_size = 14) +
  theme(plot.title = element_text(face = "bold", size = 17), plot.subtitle = element_text(size = 11, colour = "grey30"),
        plot.caption = element_text(size = 10, colour = "grey40"), legend.position = "right",
        legend.text = element_text(size = 12), plot.margin = margin(10, 10, 10, 10))
ggsave("figuras/lamina_resultados7_mapa_conclusiones.png", g, width = 13, height = 6.6, dpi = 200, bg = "white")
cat("\nFigura lista\n")
