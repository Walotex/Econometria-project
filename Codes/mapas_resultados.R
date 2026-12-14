# Mapas de resultados: informalidad manufacturera (NRM) y residuales del modelo extendido
# Ejecutar desde la carpeta Proyecto_E1:  Rscript mapas_resultados.R
suppressMessages({library(readr); library(dplyr); library(ggplot2); library(sf); library(spdep); library(patchwork)})
set.seed(2026)
dir.create("figuras", showWarnings = FALSE)

u <- read_csv("datos/SAIC_unificado_2003_2023.csv", show_col_types = FALSE, col_types = cols(CVEGEO = col_character())) |> filter(ANIO == 2023)
tot <- u |> filter(NIVEL == "total")       |> select(CVEGEO, NOM_MUN, H001A, H001C, J000A, A111A)
man <- u |> filter(NIVEL == "manufactura") |> select(CVEGEO, H001A_M = H001A, H010A_M = H010A)
shp <- st_read("datos/2024_1_31_MUN_EDITED/2024_1_31_MUN_EDITED.shp", quiet = TRUE) |> st_transform(32616) |> select(CVEGEO)
d <- shp |> left_join(tot, by = "CVEGEO") |> left_join(man, by = "CVEGEO") |>
  mutate(MAN = H001A_M / H001A, MUJ = H001C / H001A, NRM = (H001A_M - H010A_M) / H001A_M,
         lnREM = log(J000A * 1e3 / H001A), lnPB = log(A111A * 1e3 / H001A), lnPBc = lnPB - mean(lnPB))
lw <- nb2listw(poly2nb(d, queen = TRUE), style = "W")

m <- lm(lnREM ~ MAN + lnPBc + I(lnPBc^2) + MUJ + NRM, d)
d$res <- as.numeric(residuals(m))
mo <- moran.mc(d$res, lw, nsim = 999)

tema_mapa <- theme_void(base_size = 14) + theme(plot.title = element_text(face = "bold"), legend.position = "right")
mer <- d |> filter(NOM_MUN == "Mérida") |> st_centroid()

# --- Mapa 1: NRM en quintiles (misma paleta que el ESDA) ---
q <- quantile(d$NRM, probs = seq(0, 1, .2), na.rm = TRUE)
d$NRM_q <- cut(d$NRM, q, include.lowest = TRUE, dig.lab = 2,
               labels = sprintf("%.0f%% a %.0f%%", 100 * head(q, -1), 100 * tail(q, -1)))
m1 <- ggplot(d) + geom_sf(aes(fill = NRM_q), colour = "white", linewidth = .15) +
  scale_fill_brewer(palette = "YlOrRd", name = "% sin sueldo\nen manufactura\n(quintiles)") +
  geom_sf_text(data = mer, aes(label = "Mérida"), size = 4, fontface = "bold", nudge_y = 9000) +
  labs(title = "Informalidad manufacturera (NRM), 2023") + tema_mapa

# --- Mapa 2: residuales del modelo extendido (MCO) ---
lim <- max(abs(d$res))
m2 <- ggplot(d) + geom_sf(aes(fill = res), colour = "white", linewidth = .15) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-lim, lim),
                       name = "Residual\n(MCO extendido)") +
  geom_sf_text(data = mer, aes(label = "Mérida"), size = 4, fontface = "bold", nudge_y = 9000) +
  labs(title = "Residuales del modelo extendido",
       subtitle = sprintf("I de Moran = %.2f (p = %.3f). Rojo: remuneración mayor a la esperada", mo$statistic, mo$p.value)) + tema_mapa

ggsave("figuras/lamina_resultados6_mapas_NRM_residuos.png", m1 + m2, width = 14, height = 6.2, dpi = 200, bg = "white")

# --- Municipios con mayores residuales (para citar en la exposición) ---
top <- d |> st_drop_geometry() |> arrange(desc(abs(res))) |> slice_head(n = 8) |> select(NOM_MUN, res, NRM)
print(top)
cat(sprintf("Moran residuales MCO extendido: I = %.3f, p = %.3f\n", mo$statistic, mo$p.value))
