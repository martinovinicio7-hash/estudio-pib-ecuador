###############################################################
# MODELO DE SERIES DE TIEMPO DEL PIB REAL DE ECUADOR
# Fuente: API Banco Mundial (WDI)
# Frecuencia: Anual
# Horizonte de pronóstico: 5 años
###############################################################

# ============================
# 1) CARGA DE LIBRERÍAS
# ============================
# Instala paquetes si no existen
required_packages <- c(
  "WDI",        # Descarga de datos del Banco Mundial
  "dplyr",      # Manipulación de datos
  "ggplot2",    # Visualización
  "forecast",   # Modelado ARIMA/ETS y pronóstico
  "tseries",    # Prueba ADF
  "zoo",        # Interpolación de NA
  "Metrics",    # Métricas RMSE y MAE
  "scales"      # Formato de ejes en gráficos
)

installed <- rownames(installed.packages())
for (pkg in required_packages) {
  if (!(pkg %in% installed)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

# Carga de paquetes
lapply(required_packages, library, character.only = TRUE)

# ============================
# 2) OBTENCIÓN DE DATOS
# ============================
# Indicador del PIB real (precios constantes):
# NY.GDP.MKTP.KD = GDP (constant 2015 US$)
indicator_code <- "NY.GDP.MKTP.KD"
country_code   <- "ECU"
start_year     <- 2000
end_year       <- as.integer(format(Sys.Date(), "%Y"))

raw_data <- WDI(
  country = country_code,
  indicator = indicator_code,
  start = start_year,
  end = end_year,
  extra = FALSE,
  cache = NULL
)

# ============================
# 3) PREPROCESAMIENTO
# ============================
# Limpieza, orden temporal y manejo de valores faltantes
pib_data <- raw_data %>%
  select(year, pib_real = all_of(indicator_code)) %>%
  arrange(year)

# Si hay huecos en años o valores NA, completamos secuencia anual
full_years <- data.frame(year = seq(min(pib_data$year), max(pib_data$year), by = 1))
pib_data <- full_years %>%
  left_join(pib_data, by = "year")

# Interpolación lineal para NA intermedios y arrastre para extremos
# Nota económica:
# - Si existe NA en años internos, interpolar evita perder continuidad de la serie.
# - Si faltan extremos, se usa LOCF/NOCB para no truncar la muestra.
pib_data$pib_real <- zoo::na.approx(pib_data$pib_real, na.rm = FALSE)
pib_data$pib_real <- zoo::na.locf(pib_data$pib_real, na.rm = FALSE)
pib_data$pib_real <- zoo::na.locf(pib_data$pib_real, fromLast = TRUE, na.rm = FALSE)

# Construcción de objeto ts (frecuencia anual = 1)
pib_ts <- ts(pib_data$pib_real, start = min(pib_data$year), frequency = 1)

# ============================
# 4) ANÁLISIS EXPLORATORIO
# ============================
# 4.1 Gráfico de la serie temporal
p1 <- ggplot(pib_data, aes(x = year, y = pib_real)) +
  geom_line(color = "#2C3E50", linewidth = 1) +
  geom_point(color = "#18BC9C", size = 2) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = "PIB Real de Ecuador (precios constantes)",
    subtitle = paste0("Fuente: Banco Mundial (", indicator_code, ")"),
    x = "Año",
    y = "PIB real (US$ constantes)"
  ) +
  theme_minimal()

print(p1)

# Interpretación económica (comentario):
# La tendencia del PIB real permite identificar fases de expansión y desaceleración.
# Caídas abruptas pueden asociarse a choques externos (p. ej., precios del petróleo,
# crisis financieras, pandemia), mientras que recuperaciones reflejan reactivación económica.

# 4.2 Descomposición de la serie
# Para series anuales no suele haber estacionalidad fuerte; STL requiere frecuencia > 1.
# Por ello usamos decompose aditivo, que mostrará tendencia y residuo.
decomp <- decompose(pib_ts, type = "additive")
plot(decomp, main = "Descomposición aditiva del PIB real de Ecuador")

# Interpretación económica:
# - Tendencia: crecimiento estructural de largo plazo.
# - Estacionalidad: en datos anuales normalmente mínima o nula.
# - Residuo: choques transitorios no explicados por la tendencia.

# ============================
# 5) PRUEBA DE ESTACIONARIEDAD (ADF)
# ============================
adf_original <- tseries::adf.test(pib_ts)
cat("\n================ ADF Serie Original ================\n")
print(adf_original)

# Regla práctica: si p-value > 0.05, no estacionaria -> diferenciar
if (adf_original$p.value > 0.05) {
  d <- ndiffs(pib_ts, alpha = 0.05, test = "adf")
} else {
  d <- 0
}

cat("\nOrden de diferenciación sugerido (d): ", d, "\n", sep = "")

# Aplicar diferencia para inspección
if (d > 0) {
  pib_diff <- diff(pib_ts, differences = d)
  adf_diff <- tseries::adf.test(pib_diff)
  cat("\n================ ADF Serie Diferenciada ================\n")
  print(adf_diff)

  plot(pib_diff, main = paste("Serie diferenciada (d =", d, ")"), ylab = "Δ PIB real")

  # Interpretación económica:
  # Al diferenciar, analizamos la variación interanual del PIB (crecimiento absoluto),
  # removiendo la tendencia para modelar mejor la dinámica de corto plazo.
}

# ============================
# 6) MODELADO ARIMA (y ETS opcional)
# ============================
set.seed(123)

# auto.arima selecciona (p,d,q) con criterio AICc
modelo_arima <- auto.arima(
  pib_ts,
  d = d,
  seasonal = FALSE,
  stepwise = FALSE,
  approximation = FALSE,
  trace = FALSE
)

cat("\n================ MODELO ARIMA SELECCIONADO ================\n")
print(summary(modelo_arima))

# Modelo ETS opcional para comparación
modelo_ets <- ets(pib_ts)
cat("\n================ MODELO ETS (Opcional) ================\n")
print(summary(modelo_ets))

# Interpretación económica:
# ARIMA captura persistencia y dinámica temporal del PIB.
# Un buen ajuste sugiere que la trayectoria reciente contiene información útil
# para anticipar el crecimiento futuro, aunque no incorpora variables exógenas.

# ============================
# 7) VALIDACIÓN DEL MODELO
# ============================
# Diagnóstico de residuos ARIMA
checkresiduals(modelo_arima)

# Cálculo de métricas en muestra (ajuste)
fitted_arima <- fitted(modelo_arima)
actual <- as.numeric(pib_ts)
pred_in_sample <- as.numeric(fitted_arima)

rmse_arima <- Metrics::rmse(actual, pred_in_sample)
mae_arima  <- Metrics::mae(actual, pred_in_sample)

cat("\n================ MÉTRICAS ARIMA (EN MUESTRA) ================\n")
cat("RMSE:", format(round(rmse_arima, 2), big.mark = ","), "\n")
cat("MAE :", format(round(mae_arima, 2), big.mark = ","), "\n")

# Métricas para ETS (opcional)
fitted_ets <- fitted(modelo_ets)
rmse_ets <- Metrics::rmse(actual, as.numeric(fitted_ets))
mae_ets  <- Metrics::mae(actual, as.numeric(fitted_ets))

cat("\n================ MÉTRICAS ETS (EN MUESTRA, OPCIONAL) ================\n")
cat("RMSE:", format(round(rmse_ets, 2), big.mark = ","), "\n")
cat("MAE :", format(round(mae_ets, 2), big.mark = ","), "\n")

# ============================
# 8) PRONÓSTICO A 5 AÑOS
# ============================
h <- 5
forecast_arima <- forecast(modelo_arima, h = h, level = 95)

cat("\n================ PRONÓSTICO ARIMA (5 AÑOS) ================\n")
print(forecast_arima)

# Tabla de resultados
future_years <- data.frame(
  year = seq(end_year + 1, end_year + h, by = 1),
  forecast = as.numeric(forecast_arima$mean),
  lower_95 = as.numeric(forecast_arima$lower[, 1]),
  upper_95 = as.numeric(forecast_arima$upper[, 1])
)

print(future_years)

# Gráfico de pronóstico
autoplot(forecast_arima) +
  labs(
    title = "Pronóstico del PIB real de Ecuador (ARIMA)",
    subtitle = "Horizonte: 5 años | Intervalo de confianza al 95%",
    x = "Año",
    y = "PIB real (US$ constantes)"
  ) +
  theme_minimal()

# Interpretación económica:
# - La trayectoria central refleja el escenario más probable según la dinámica histórica.
# - El intervalo al 95% cuantifica incertidumbre: mientras más amplio, mayor riesgo.
# - El pronóstico debe complementarse con análisis estructural (política fiscal, petróleo,
#   inversión, shocks globales) para decisiones de política económica o negocio.

# ============================
# 9) EXPORTAR RESULTADOS (OPCIONAL)
# ============================
# write.csv(pib_data, "pib_ecuador_historico.csv", row.names = FALSE)
# write.csv(future_years, "pronostico_pib_ecuador_5_anios.csv", row.names = FALSE)

cat("\nScript ejecutado correctamente.\n")
