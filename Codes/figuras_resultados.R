# Figuras para las láminas de resultados (modelo base y extendido, 2023)
# Ejecutar desde la carpeta ESDA:  Rscript figuras_resultados.R
suppressMessages({library(readr); library(dplyr); library(tidyr); library(ggplot2); library(sf)
                  library(spdep); library(spatialreg); library(patchwork)})
set.seed(2026); options(scipen = 999)
dir.create("figuras", showWarnings = FALSE)
c_base <- "#fd8d3c"; c_ext <- "#bd0026"; gris <- "grey35"
tema <- theme_minimal(base_size = 15) + theme(plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))

# ---- datos --------------------------------------------------------------
u <- read_csv("datos/SAIC_unificado_2003_2023.csv", show_col_types = FALSE,
              col_types = cols(CVEGEO = col_character())) |> filter(ANIO == 2023)
tot <- u |> filter(NIVEL == "total")       |> select(CVEGEO, NOM_MUN, H001A, H001C, H010A, H010C, J000A, A111A)
man <- u |> filter(NIVEL == "manufactura") |> select(CVEGEO, H001A_M = H001A, H010A_M = H010A)
shp <- st_read("datos/2024_1_31_MUN_EDITED/2024_1_31_MUN_EDITED.shp", quiet = TRUE) |> st_transform(32616) |> select(CVEGEO)
raw <- shp |> left_join(tot, by = "CVEGEO") |> left_join(man, by = "CVEGEO")
construir <- function(raw, den = "ocupado") {
  x <- if (den == "ocupado") mutate(raw, N = H001A, NM = H001A_M, NF = H001C) else
                             mutate(raw, N = H010A, NM = H010A_M, NF = H010C)
  x |> mutate(REM = J000A * 1e3 / N, PB = A111A * 1e3 / N, MAN = NM / N, MUJ = NF / N,
              NRM = (H001A_M - H010A_M) / H001A_M, lnREM = log(REM), lnPB = log(PB))
}
pesos <- function(x, tipo = "reina") {
  nb <- if (tipo == "reina") poly2nb(x, queen = TRUE) else make.sym.nb(knn2nb(knearneigh(st_centroid(st_geometry(x)), k = 5)))
  nb2listw(nb, style = "W", zero.policy = TRUE)
}
f_base <- lnREM ~ MAN + lnPBc + I(lnPBc^2) + MUJ
f_ext  <- lnREM ~ MAN + lnPBc + I(lnPBc^2) + MUJ + NRM
prep <- function(x) mutate(x, lnPBc = lnPB - mean(lnPB))
ajusta <- function(f, x, lw) list(
  MCO = lm(f, x), SAR = lagsarlm(f, x, lw, zero.policy = TRUE), SEM = errorsarlm(f, x, lw, zero.policy = TRUE),
  SAC = sacsarlm(f, x, lw, zero.policy = TRUE), SLX = lmSLX(f, x, lw, zero.policy = TRUE),
  SDM = lagsarlm(f, x, lw, Durbin = TRUE, zero.policy = TRUE), SDEM = errorsarlm(f, x, lw, Durbin = TRUE, zero.policy = TRUE))
comparar <- function(mods, lw) {
  mm <- lapply(mods, function(m) moran.mc(as.numeric(residuals(m)), lw, nsim = 999, zero.policy = TRUE))
  tibble(modelo = names(mods), AIC = sapply(mods, AIC),
         rho = sapply(mods, function(m) if (inherits(m, "Sarlm") && !is.null(m$rho)) unname(m$rho) else NA_real_),
         lambda = sapply(mods, function(m) if (inherits(m, "Sarlm") && !is.null(m$lambda)) unname(m$lambda) else NA_real_),
         I = sapply(mm, function(z) unname(z$statistic)), p = sapply(mm, function(z) z$p.value)) |>
    arrange(AIC) |> mutate(dAIC = AIC - min(AIC))
}
coefdf <- function(m, nombre) {                      # estimador e IC 95%
  if (inherits(m, "Sarlm")) { cm <- summary(m)$Coef; b <- cm[, 1]; se <- cm[, 2] }
  else { cm <- summary(m)$coefficients; b <- cm[, 1]; se <- cm[, 2] }
  tibble(term = rownames(cm), est = b, lo = b - 1.96 * se, hi = b + 1.96 * se, modelo = nombre)
}
etq <- c(MAN = "MAN (peso manufacturero)", lnPBc = "ln(PB)", `I(lnPBc^2)` = "ln(PB)²",
         MUJ = "MUJ (% mujeres)", NRM = "NRM (% sin sueldo en manuf.)")

# ---- 1. referencia ------------------------------------------------------
d <- prep(construir(raw)); lw <- pesos(d)
mb <- ajusta(f_base, d, lw); me <- ajusta(f_ext, d, lw)
cb <- comparar(mb, lw); ce <- comparar(me, lw)

# ---- Fig. 1: tabla comparativa de modelos ------------------------------
tabla_plot <- function(cmp, titulo, col) {
  cmp <- cmp |> mutate(y = rev(seq_len(n())),
    AICt = sprintf("%.1f", AIC), dA = sprintf("%+.1f", dAIC),
    par = case_when(!is.na(rho) & !is.na(lambda) ~ sprintf("ρ=%.2f λ=%.2f", rho, lambda),
                    !is.na(rho) ~ sprintf("ρ=%.2f", rho), !is.na(lambda) ~ sprintf("λ=%.2f", lambda), TRUE ~ "—"),
    mor = sprintf("%.3f (p=%.2f)", I, p), mejor = dAIC == 0)
  cab <- tibble(x = c(.8, 2.4, 3.5, 5.6), lab = c("Modelo", "AIC", "Δ AIC", "ρ / λ"))
  ggplot(cmp) +
    geom_rect(data = filter(cmp, mejor), aes(xmin = .3, xmax = 8.3, ymin = y - .45, ymax = y + .45), fill = col, alpha = .25) +
    geom_text(aes(.8, y, label = modelo, fontface = ifelse(mejor, "bold", "plain")), hjust = 0, size = 5.2) +
    geom_text(aes(2.4, y, label = AICt), hjust = 0, size = 5.2) +
    geom_text(aes(3.5, y, label = dA), hjust = 0, size = 5.2) +
    geom_text(aes(4.6, y, label = par), hjust = 0, size = 5.2) +
    geom_text(aes(6.6, y, label = mor), hjust = 0, size = 5.2) +
    annotate("text", x = c(.8, 2.4, 3.5, 4.6, 6.6), y = nrow(cmp) + 1,
             label = c("Modelo", "AIC", "Δ AIC", "ρ / λ", "I Moran resid."), hjust = 0, fontface = "bold", size = 5.2) +
    scale_x_continuous(limits = c(.3, 8.3)) + scale_y_continuous(limits = c(.4, nrow(cmp) + 1.5)) +
    labs(title = titulo) + theme_void(base_size = 15) + theme(plot.title = element_text(face = "bold", size = 17))
}
f1 <- tabla_plot(cb, "Modelo base: ¿qué tan bien ajusta cada modelo?", c_base) /
      tabla_plot(ce, "Modelo extendido (+ NRM)", c_ext)
ggsave("figuras/lamina_resultados1_comparacion_modelos.png", f1, width = 11, height = 9.5, dpi = 200, bg = "white")

# ---- Fig. 2: coeficientes MCO base vs extendido ------------------------
cf <- bind_rows(coefdf(mb$MCO, "Base"), coefdf(me$MCO, "Extendido")) |>
  filter(term %in% names(etq)) |> mutate(term = factor(etq[term], levels = etq), modelo = factor(modelo, c("Base", "Extendido")))
f2 <- ggplot(cf, aes(est, modelo, colour = modelo)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi), linewidth = 1, size = .8) +
  geom_text(aes(label = sprintf("%.2f", est)), vjust = -1.1, size = 4.6, show.legend = FALSE) +
  facet_wrap(~term, scales = "free_x", ncol = 2) +
  scale_colour_manual(values = c(Base = c_base, Extendido = c_ext)) +
  labs(title = "Coeficientes MCO con IC 95%", subtitle = "Variable dependiente: ln(REM). El peso manufacturero deja de ser significativo al agregar NRM",
       x = NULL, y = NULL) + tema + theme(legend.position = "none")
ggsave("figuras/lamina_resultados2_coeficientes.png", f2, width = 11, height = 8.5, dpi = 200, bg = "white")

# ---- Fig. 3: robustez (SAR) -------------------------------------------
esc <- list("Referencia" = list("ocupado", "reina", NULL), "W 5 vecinos" = list("ocupado", "knn5", NULL),
            "Sin Mérida" = list("ocupado", "reina", "31050"), "Manuf. ≥100 ocup." = list("ocupado", "reina", "chicos"),
            "Denom. remunerado" = list("remunerado", "reina", NULL))
rob <- function(f, nm) bind_rows(lapply(names(esc), function(e) {
  s <- esc[[e]]; x <- construir(raw, s[[1]])
  if (identical(s[[3]], "chicos")) x <- filter(x, H001A_M >= 100) else if (!is.null(s[[3]])) x <- filter(x, !CVEGEO %in% s[[3]])
  if (s[[1]] == "remunerado" && "NRM" %in% all.vars(f)) return(NULL)
  x <- prep(x); m <- lagsarlm(f, x, pesos(x, s[[2]]), zero.policy = TRUE)
  mutate(coefdf(m, nm), escenario = e) }))
rb <- bind_rows(rob(f_base, "Base"), rob(f_ext, "Extendido")) |> filter(term %in% names(etq)) |>
  mutate(term = factor(etq[term], levels = etq), modelo = factor(modelo, c("Base", "Extendido")),
         escenario = factor(escenario, rev(names(esc))))
f3 <- ggplot(rb, aes(est, escenario, colour = modelo)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(.6), linewidth = .7, size = .5) +
  facet_wrap(~term, scales = "free_x", ncol = 3) +
  scale_colour_manual(values = c(Base = c_base, Extendido = c_ext), name = NULL) +
  labs(title = "Robustez: coeficientes SAR bajo distintos supuestos", subtitle = "Signo y magnitud estables, salvo ln(PB) con el denominador remunerado", x = NULL, y = NULL) +
  tema + theme(legend.position = "bottom")
ggsave("figuras/lamina_resultados3_robustez.png", f3, width = 12.5, height = 7.5, dpi = 200, bg = "white")

# ---- Fig. 4: productividad (cuadrática) y NRM --------------------------
dd <- st_drop_geometry(d) |> mutate(etq = ifelse(NOM_MUN == "Mérida", "Mérida", NA))
pcur <- tibble(lnPB = seq(min(dd$lnPB), max(dd$lnPB), length.out = 200)) |> mutate(lnPBc = lnPB - mean(dd$lnPB))
b <- coef(mb$MCO)
pcur$fit <- b["(Intercept)"] + b["MAN"] * mean(dd$MAN) + b["lnPBc"] * pcur$lnPBc + b["I(lnPBc^2)"] * pcur$lnPBc^2 + b["MUJ"] * mean(dd$MUJ)
fa <- ggplot(dd, aes(lnPB, lnREM)) + geom_point(colour = c_base, alpha = .75, size = 2.4) +
  geom_line(data = pcur, aes(y = fit), colour = c_ext, linewidth = 1.3) +
  geom_text(aes(label = etq), hjust = 1.15, size = 4.5, na.rm = TRUE) +
  labs(title = "Productividad: efecto creciente y cóncava", x = "ln(PB), productividad aparente", y = "ln(REM)") + tema
fb <- ggplot(dd, aes(NRM, lnREM)) + geom_point(colour = c_base, alpha = .75, size = 2.4) +
  geom_smooth(method = "lm", se = FALSE, colour = c_ext, linewidth = 1.3) +
  geom_text(aes(label = etq), hjust = -.15, size = 4.5, na.rm = TRUE) +
  labs(title = "Informalidad manufacturera y remuneración", x = "NRM: % de personal sin sueldo en la manufactura", y = "ln(REM)") +
  scale_x_continuous(labels = scales::percent) + tema
ggsave("figuras/lamina_resultados4_productividad_y_NRM.png", fa + fb, width = 13, height = 5.8, dpi = 200, bg = "white")
cat("Listo\n")

# ---- Fig. 5: panel, coeficientes de MAN y NRM según estimador ----------
suppressMessages({library(plm); library(lmtest); library(sandwich)})
tt <- u |> filter(TRUE)   # (u ya está filtrado a 2023; se relee completo)
ua <- read_csv("datos/SAIC_unificado_2003_2023.csv", show_col_types = FALSE, col_types = cols(CVEGEO = col_character()))
pt_ <- ua |> filter(NIVEL == "total") |> select(ANIO, CVEGEO, H001A, H001C, J000A, A111A) |>
  left_join(ua |> filter(NIVEL == "manufactura") |> select(ANIO, CVEGEO, H001A_M = H001A, H010A_M = H010A), by = c("ANIO", "CVEGEO")) |>
  mutate(lnREM = log(J000A * 1e3 / H001A), lnPB = log(A111A * 1e3 / H001A), MAN = H001A_M / H001A, MUJ = H001C / H001A,
         NRM = (H001A_M - H010A_M) / H001A_M) |>
  group_by(ANIO) |> mutate(lnPBw = lnPB - mean(lnPB[is.finite(lnPB)])) |> ungroup()
ok <- pt_ |> mutate(ok = is.finite(lnREM) & is.finite(lnPBw) & is.finite(MAN) & is.finite(MUJ) & is.finite(NRM)) |>
  group_by(CVEGEO) |> summarise(ok = all(ok), n = n(), .groups = "drop") |> filter(ok, n == 5)
pbal <- pt_ |> filter(CVEGEO %in% ok$CVEGEO) |> arrange(CVEGEO, ANIO) |> as.data.frame()
pdd <- pdata.frame(pbal, index = c("CVEGEO", "ANIO"))
fb <- lnREM ~ MAN + lnPBw + I(lnPBw^2) + MUJ + factor(ANIO); fe_ <- update(fb, . ~ . + NRM)
est_p <- function(f, nom) {
  mods <- list("MCO 2023 (corte)" = NULL,
               "MCO agrupado" = plm(f, pdd, model = "pooling"),
               "Efectos aleatorios" = plm(f, pdd, model = "random", effect = "individual"),
               "Efectos fijos" = plm(f, pdd, model = "within", effect = "individual"))
  d23 <- pbal |> filter(ANIO == 2023); d23$lnPBw <- d23$lnPBw
  mods[[1]] <- lm(update(f, . ~ . - factor(ANIO)), d23)
  bind_rows(lapply(names(mods), function(n) { m <- mods[[n]]
    ct <- if (inherits(m, "plm")) coeftest(m, vcov = vcovHC(m, type = "HC1", cluster = "group")) else coeftest(m)
    v <- intersect(c("MAN", "NRM"), rownames(ct))
    tibble(modelo = nom, estimador = n, term = v, est = ct[v, 1], lo = ct[v, 1] - 1.96 * ct[v, 2], hi = ct[v, 1] + 1.96 * ct[v, 2]) }))
}
pp <- bind_rows(est_p(fb, "Base"), est_p(fe_, "Extendido")) |>
  mutate(term = recode(term, MAN = "MAN (peso manufacturero)", NRM = "NRM (% sin sueldo en manuf.)"),
         estimador = factor(estimador, rev(c("MCO 2023 (corte)", "MCO agrupado", "Efectos aleatorios", "Efectos fijos"))),
         modelo = factor(modelo, c("Base", "Extendido")))
f5 <- ggplot(pp, aes(est, estimador, colour = modelo)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(.6), linewidth = .8, size = .6) +
  facet_wrap(~term, scales = "free_x") +
  scale_colour_manual(values = c(Base = c_base, Extendido = c_ext), name = NULL) +
  labs(title = "Panel 2003–2023: con efectos fijos el efecto de MAN es mayor, no menor",
       subtitle = "Coeficientes con IC 95% (errores agrupados por municipio). 99 municipios, 5 censos", x = NULL, y = NULL) +
  tema + theme(legend.position = "bottom")
ggsave("figuras/lamina_resultados5_panel.png", f5, width = 12, height = 5.2, dpi = 200, bg = "white")
cat("Fig 5 lista\n")
