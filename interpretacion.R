#-----------PROPORCIONES DE UNA MUESTRA: PROP AND BINOM TEST----------------
interpretar_proporciones_una_muestra <- function(x, n, p_nula = 0.5, alfa = 0.05, alternativa = "two.sided", contexto = "la proporción") {
  
  # 1. Calcular Condiciones de Aplicabilidad (CA)
  exitos_esp <- n * p_nula
  fracasos_esp <- n * (1 - p_nula)
  cumple_ca <- (exitos_esp > 5) && (fracasos_esp > 5)
  
  # 2. Ejecutar el test adecuado según CA y Alternativa
  if (cumple_ca) {
    metodo <- "prop.test (Aproximación Normal)"
    test_obj <- prop.test(x = x, n = n, p = p_nula, alternative = alternativa, conf.level = 1 - alfa)
  } else {
    metodo <- "binom.test (Exacto)"
    test_obj <- binom.test(x = x, n = n, p = p_nula, alternative = alternativa, conf.level = 1 - alfa)
  }
  
  p_val <- test_obj$p.value
  
  # 3. Traducir la hipótesis alternativa para el informe
  texto_ha <- switch(alternativa,
                     "two.sided" = paste("es diferente de", p_nula),
                     "greater"   = paste("es mayor que", p_nula),
                     "less"      = paste("es menor que", p_nula))
  
  # 4. Imprimir informe
  cat("\n============================================")
  cat("\n   INFORME DE INFERENCIA DE PROPORCIÓN")
  cat("\n============================================")
  cat("\nContexto: ", contexto)
  cat("\nTest:     ", metodo)
  cat("\nCA:       ", ifelse(cumple_ca, "✅ Cumplidas", "❌ No cumplidas (Test exacto)"))
  cat("\nHa:       ", alternativa, "(", texto_ha, ")")
  
  cat("\n\n--- RESULTADOS ---")
  cat("\np-value:             ", round(p_val, 5))
  cat("\nProporción observada: ", round(x/n, 4))
  
  cat("\n\n--- CONCLUSIÓN FINAL ---")
  if (p_val < alfa) {
    cat("\nResultado: SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: Existe evidencia significativa de que", contexto, texto_ha)
    cat("\n⚠️ Riesgo: Decisión tomada con un Riesgo Alfa de", alfa)
  } else {
    cat("\nResultado: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: No hay evidencia suficiente para afirmar que", contexto, texto_ha)
    cat("\n⚠️ Riesgo: Decisión tomada con un Riesgo Beta (no detectar efecto real).")
  }
  cat("\n============================================\n")
}

#---------Proporciones multinomiales: chisq.test o Montecarlo-----------------------------

interpretar_multinomial_proporciones <- function(fab, p, contexto = "las categorías", alfa = 0.05) {
  
  # 1. Ejecución del test y extracción de datos
  test_obj <- chisq.test(fab, p = p)
  frec_esperadas <- test_obj$expected
  residuos_crudos <- test_obj$residuals 
  
  # 2. Condición de Aplicabilidad (CA)
  cumple_ca <- all(frec_esperadas > 5)
  
  # 3. Decidir el método (Asintótico vs Monte Carlo) e identificar gl
  if (cumple_ca) {
    metodo <- "Chi-squared test (Asintótico)"
    test_final <- test_obj
    df_valor <- as.numeric(test_final$parameter)
  } else {
    metodo <- "Chi-squared test con Simulación Monte Carlo"
    set.seed(123)
    test_final <- chisq.test(fab, p = p, simulate.p.value = TRUE, B = 1000)
    df_valor <- length(fab) - 1 
  }
  
  p_val <- test_final$p.value
  proporciones_texto <- paste0("(", paste(p, collapse = ", "), ")")
  
  # 4. Informe por Consola
  cat("\n============================================")
  cat("\n    INFORME MULTINOMIAL (CHI-CUADRADO)")
  cat("\n============================================")
  cat("\nContexto:          ", contexto)
  cat("\nTest ejecutado:    ", metodo)
  cat("\nCA (Esperados > 5):", ifelse(cumple_ca, "✅ Cumplidas", "❌ NO cumplidas"))
  
  # SECCIÓN A: TABLA DE FRECUENCIAS
  cat("\n\n--- TABLA DE FRECUENCIAS ---")
  print(data.frame(Obs = fab, Esp = round(frec_esperadas, 2)))
  
  # SECCIÓN B: RESULTADOS ESTADÍSTICOS
  cat("\n--- RESULTADOS ---")
  cat("\nEstadístico X-squared: ", ifelse(is.null(test_final$statistic), "N/A", round(test_final$statistic, 4)))
  cat("\np-value:               ", round(p_val, 5))
  cat("\nGrados de libertad:    ", df_valor)
  cat("\nNota gl: k - 1 (número de categorías menos 1)")
  
  # SECCIÓN C: CONCLUSIÓN Y RIESGOS
  cat("\n\n--- CONCLUSIÓN Y RIESGOS ---")
  if (p_val < alfa) {
    cat("\nResultado: SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: Existe evidencia significativa de que las proporciones de", contexto, "son DISTINTAS de las teóricas.")
    cat("\nInterpretación: NO se cumplen las proporciones esperadas:", proporciones_texto)
    cat("\n⚠️ Riesgo Alfa (Tipo I): Hay un", alfa*100, "% de probabilidad de rechazar la Ho siendo esta cierta (Falso Positivo).")
  } else {
    cat("\nResultado: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: No hay evidencia suficiente para afirmar que las proporciones de", contexto, "difieran de las teóricas.")
    cat("\nInterpretación: Se asumen como válidas las proporciones de Ho:", proporciones_texto)
    cat("\n⚠️ Riesgo Beta (Tipo II): Existe el riesgo de no haber detectado una diferencia real por falta de potencia o muestra insuficiente (Falso Negativo).")
  }
  cat("\n============================================\n")
}

#---------------MEDIAS DE UNA MUESTRA: t-test o bootstrap--------------------------

interpretar_media_una_muestra <- function(datos, mu_nula = 0, alternativa = "two.sided", contexto = "la media") {
  
  # Calculamos el tamaño del vector de datos
  n <- length(datos)
  alfa <- 0.05
  
  # Verificación mínima de seguridad
  if (n < 3) {
    stop("Error: El vector de datos debe tener al menos 3 elementos.")
  }
  
  # Condición de Aplicabilidad (CA)
  cumple_ca <- n >= 30
  
  if (cumple_ca) {
    # METODO PARAMÉTRICO
    metodo <- "t.test (Paramétrico - t de Student)"
    test_obj <- t.test(datos, mu = mu_nula, alternative = alternativa, conf.level = 1 - alfa)
    p_val <- test_obj$p.value
    gl <- test_obj$parameter
  } else {
    # METODO NO PARAMÉTRICO (Bootstrap)
    metodo <- "Bootstrap (No paramétrico - n < 30)"
    gl <- "N/A (Simulación)"
    
    set.seed(123)
    B <- 1000
    res_boot <- numeric(B)
    
    # Bajo Ho, los datos se centran en mu_nula
    datos_centrados <- datos - mean(datos) + mu_nula
    
    for(i in 1:B) {
      res_boot[i] <- mean(sample(datos_centrados, size = n, replace = TRUE))
    }
    
    media_obs <- mean(datos)
    if(alternativa == "two.sided") {
      p_val <- mean(abs(res_boot - mu_nula) >= abs(media_obs - mu_nula))
    } else if(alternativa == "greater") {
      p_val <- mean(res_boot >= media_obs)
    } else if(alternativa == "less") {
      p_val <- mean(res_boot <= media_obs)
    }
  }
  
  # Traducción de la hipótesis para el informe
  texto_ha <- switch(alternativa,
                     "two.sided" = paste("diferente de", mu_nula),
                     "greater"   = paste("mayor que", mu_nula),
                     "less"      = paste("menor que", mu_nula))
  
  # Informe final
  cat("\n============================================")
  cat("\n   INFORME DE INFERENCIA DE MEDIA")
  cat("\n============================================")
  cat("\nContexto:          ", contexto)
  cat("\nTamaño muestra (n):", n)
  cat("\nCA (n >= 30):      ", ifelse(cumple_ca, "✅ Cumplida", "⚠️ No cumplida"))
  cat("\nTest ejecutado:    ", metodo)
  cat("\nGrados Libertad:   ", gl)
  cat("\nHipótesis Alt.:    ", texto_ha)
  
  cat("\n\n--- RESULTADOS ---")
  cat("\nMedia observada:   ", round(mean(datos), 4))
  cat("\np-value:           ", round(p_val, 5))
  
  cat("\n\n--- CONCLUSIÓN ---")
  if (p_val < alfa) {
    cat("\nResultado: SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: Evidencia significativa de que", contexto, texto_ha)
    cat("\n⚠️ Riesgo Alfa: Admites un riesgo de 0.05 de falso positivo.")
  } else {
    cat("\nResultado: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: No hay evidencia suficiente para afirmar que", contexto, texto_ha)
    cat("\n⚠️ Riesgo Beta: Posible error de no detectar una diferencia real.")
  }
  cat("\n============================================\n")
}


#--------HOMOGENEIDAD DE PROPORCIONES DE DATOS INDEPENDIENTES: Chisq.test o fisher.test-------------
interpretar_homogeneidad_proporciones_independientes <- function(cat1, cat2, contexto = "los grupos", alfa = 0.05) {
  
  # 1. Crear la tabla de contingencia
  tabla <- table(cat1, cat2)
  
  # 2. CÁLCULO DE GRADOS DE LIBERTAD
  gl_calculados <- (nrow(tabla) - 1) * (ncol(tabla) - 1)
  
  # 3. Ejecución inicial para obtener frecuencias esperadas
  test_previo <- chisq.test(tabla)
  frec_esperadas <- test_previo$expected
  
  # 4. Comprobar CA: ¿Todas las esperadas > 5?
  cumple_ca <- all(frec_esperadas > 5)
  
  # 5. Decidir el test final
  if (cumple_ca) {
    metodo <- "Chi-cuadrado de Pearson (Asintótico)"
    test_final <- test_previo
  } else {
    metodo <- "Test Exacto de Fisher (Muestras pequeñas)"
    test_final <- fisher.test(tabla)
  }
  
  p_val <- test_final$p.value
  
  # 6. Informe por Consola
  cat("\n============================================")
  cat("\n   TEST DE HOMOGENEIDAD (INDEPENDIENTES)")
  cat("\n============================================")
  cat("\nContexto:             ", contexto)
  cat("\nTest ejecutado:       ", metodo)
  cat("\nCA (Esperados > 5):   ", ifelse(cumple_ca, "✅ Cumplidas", "❌ NO cumplidas"))
  
  cat("\n\n--- TABLA DE CONTINGENCIA (Observados) ---\n")
  print(tabla)
  
  cat("\n--- RESULTADOS ---")
  cat("\np-value:             ", round(p_val, 5))
  cat("\nGrados de libertad:  ", gl_calculados)
  cat("\nNota: gl = (número de filas - 1) * (número de columnas - 1)")
  
  cat("\n\n--- CONCLUSIÓN Y RIESGOS ---")
  if (p_val < alfa) {
    cat("\nResultado: SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: Existe evidencia significativa de que las proporciones de", contexto, "son DISTINTAS.")
    cat("\n⚠️ Riesgo Alfa (Tipo I): Hay un", alfa*100, "% de probabilidad de haber detectado una diferencia que no existe (Falso Positivo).")
  } else {
    cat("\nResultado: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: No hay evidencia suficiente para afirmar que las proporciones de", contexto, "sean distintas.")
    cat("\nInterpretación: Las proporciones se consideran HOMOGÉNEAS.")
    cat("\n⚠️ Riesgo Beta (Tipo II): Existe el riesgo de no haber detectado una diferencia que sí es real (Falso Negativo). Esto depende de la potencia del test.")
  }
  cat("\n============================================\n")
}
#-----------Homogeneidad de mas de 2 proporciones---------------

#------------------------HOMOGENEIDAD DE DOS PROPROCINONES DE DATOS EMPAREJADOS: McNemar.test--------
interpretar_mcnemar_pareados <- function(v1, v2, contexto = "el cambio", alfa = 0.05) {
  
  # 1. Crear tabla asegurando que sea 2x2
  categorias <- sort(unique(c(as.character(v1), as.character(v2))))
  f1 <- factor(v1, levels = categorias)
  f2 <- factor(v2, levels = categorias)
  tabla <- table(f1, f2)
  
  # 2. Validación de dimensiones
  if (nrow(tabla) != 2 || ncol(tabla) != 2) {
    cat("\n❌ Error: McNemar requiere 2 categorías.")
    return(NULL)
  }
  
  # 3. Ejecución del test (Igual que mcnemar.test por defecto)
  test_final <- mcnemar.test(tabla, correct = TRUE)
  p_val <- test_final$p.value
  
  # 4. Informe por consola
  cat("\n============================================")
  cat("\n    TEST DE MCNEMAR (DATOS PAREADOS)")
  cat("\n============================================")
  cat("\nContexto analizado:     ", contexto)
  cat("\np-value:                ", round(p_val, 5))
  cat("\nGrados de libertad (df): 1")
  
  cat("\n\n--- TABLA DE CONTINGENCIA ---")
  print(tabla)
  
  cat("\n--- CONCLUSIÓN CONTEXTUAL ---")
  if (p_val < alfa) {
    cat("\n✅ RESULTADO: SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nCONCLUSIÓN: Existe evidencia estadística suficiente para afirmar que se ha")
    cat("\nproducido un CAMBIO significativo en cuanto a:", contexto)
    
    cat("\n\n--- EVALUACIÓN DE RIESGOS ---")
    cat("\n⚠️ Riesgo Alfa (Tipo I): Hay un", alfa*100, "% de probabilidad de concluir erróneamente")
    cat("\nque existe un cambio en", contexto, "cuando en realidad no ha ocurrido.")
  } else {
    cat("\n❌ RESULTADO: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nCONCLUSIÓN: No hay evidencia suficiente para afirmar que exista un cambio")
    cat("\nsignificativo en:", contexto, ". Las proporciones se consideran estables.")
    
    cat("\n\n--- EVALUACIÓN DE RIESGOS ---")
    cat("\n⚠️ Riesgo Beta (Tipo II): Existe el riesgo de no haber detectado un cambio real")
    cat("\nen", contexto, "(Falso Negativo). Esto suele ocurrir si la muestra es pequeña.")
  }
  cat("\n============================================\n")
}
#-------------HOMOGENEIDAD DE DATOS INDEPENDIENTES: var.test + fligner.test + t.test-------------
interpretar_media_dos_muestras_indep <- function(g1, g2, normalidad = TRUE, contexto = "los grupos", alternativa = "two.sided", alfa = 0.05) {
  
  n1 <- length(g1)
  n2 <- length(g2)
  m1 <- mean(g1, na.rm = TRUE)
  m2 <- mean(g2, na.rm = TRUE)
  
  cat("\n============================================")
  cat("\n    ANÁLISIS DE DOS MUESTRAS INDEPENDIENTES")
  cat("\n============================================")
  cat("\nContexto:            ", contexto)
  cat("\nMedias observadas:    Grupo 1:", round(m1, 4), "| Grupo 2:", round(m2, 4))
  cat("\nTamaños muestrales:   n1 =", n1, "| n2 =", n2)
  
  if (n1 < 30 || n2 < 30) {
    cat("\n\n⚠️ CA (n >= 30): NO CUMPLIDA. Usando TEST DE PERMUTACIÓN.")
    
    set.seed(123)
    n_permutaciones <- 5000
    datos_combinados <- c(g1, g2)
    dif_observada <- m1 - m2
    
    dif_permutadas <- replicate(n_permutaciones, {
      indices <- sample(length(datos_combinados), n1, replace = FALSE)
      mean(datos_combinados[indices]) - mean(datos_combinados[-indices])
    })
    
    if(alternativa == "two.sided") p_val_final <- mean(abs(dif_permutadas) >= abs(dif_observada))
    else if(alternativa == "greater") p_val_final <- mean(dif_permutadas >= dif_observada)
    else p_val_final <- mean(dif_permutadas <= dif_observada)
    
    res_boot <- replicate(1000, {
      mean(sample(g1, replace=T)) - mean(sample(g2, replace=T))
    })
    ic <- quantile(res_boot, probs = c(alfa/2, 1 - alfa/2))
    metodo_usado <- "Test de Permutación (No paramétrico)"
    df_valor <- n1 + n2 - 2
    nota_df <- "n1 + n2 - 2 (Grados teóricos)"
    
  } else {
    cat("\n\n✅ CA (n >= 30): CUMPLIDA. Procediendo con Test Paramétrico.")
    
    if (normalidad) {
      prueba_var <- var.test(g1, g2)
    } else {
      prueba_var <- fligner.test(list(g1, g2))
    }
    
    var_iguales <- prueba_var$p.value > alfa
    test_medias <- t.test(g1, g2, alternative = alternativa, var.equal = var_iguales, conf.level = 1-alfa)
    
    p_val_final <- test_medias$p.value
    ic <- test_medias$conf.int
    df_valor <- as.numeric(test_medias$parameter)
    metodo_usado <- ifelse(var_iguales, "t-test Clásico (Student)", "t-test de Welch")
    nota_df <- ifelse(var_iguales, "n1 + n2 - 2", "Aproximación de Welch (Satterthwaite)")
  }
  
  # --- INFORME DE RESULTADOS ---
  cat("\n--------------------------------------------")
  cat("\nMetodología:        ", metodo_usado)
  cat("\np-value final:      ", round(p_val_final, 5))
  cat("\nGrados de libertad: ", round(df_valor, 2))
  cat("\nNota gl:            ", nota_df)
  cat("\nIC", (1-alfa)*100, "% de la dif: [", round(ic[1], 4), ",", round(ic[2], 4), "]")
  cat("\n--------------------------------------------")
  
  cat("\n\n--- CONCLUSIÓN CONTEXTUAL ---")
  if (p_val_final < alfa) {
    cat("\n✅ RESULTADO: SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nCONCLUSIÓN: Las medias de", contexto, "son significativamente DIFERENTES.")
    cat("\n⚠️ Riesgo Alfa (Tipo I):", alfa*100, "% de riesgo de falso positivo en", contexto)
  } else {
    cat("\n❌ RESULTADO: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nCONCLUSIÓN: No hay evidencia de diferencia entre las medias de", contexto)
    cat("\n⚠️ Riesgo Beta (Tipo II): Riesgo de falso negativo por falta de potencia.")
  }
  cat("\n============================================\n")
}

#--------------HOMOGENEIDAD DE MEDIAS DE DATOS PAREADOS: t.test(paired=T) + shapiro o permutations test----
ininterpretar_media_pareada <- function(antes, despues, contexto = "el estudio", alfa = 0.05) {
  
  n <- length(antes)
  diferencias <- antes - despues
  media_dif <- mean(diferencias, na.rm = TRUE)
  # Grados de libertad para datos pareados: n - 1
  gl_valor <- n - 1
  
  cat("\n============================================")
  cat("\n    ANÁLISIS DE MEDIAS (DATOS PAREADOS)")
  cat("\n============================================")
  cat("\nContexto:            ", contexto)
  cat("\nTamaño muestra (n):  ", n)
  cat("\nMedia de la dif:     ", round(media_dif, 4), "(antes - despues)")
  
  # --- PASO 1: VERIFICAR TAMAÑO MUESTRAL Y NORMALIDAD ---
  cumple_n30 <- n >= 30
  proceder_t_test <- FALSE
  
  if (cumple_n30) {
    cat("\n✅ CA (n >= 30): CUMPLIDA. Se asume normalidad por TLC.")
    proceder_t_test <- TRUE
  } else {
    cat("\n⚠️ CA (n >= 30): NO CUMPLIDA. Verificando normalidad de las diferencias...")
    test_shapiro <- shapiro.test(diferencias)
    p_shapiro <- test_shapiro$p.value
    
    if (p_shapiro > alfa) {
      cat("\nNormalidad (Shapiro): ✅ p =", round(p_shapiro, 4), "(No se rechaza)")
      proceder_t_test <- TRUE
    } else {
      cat("\nNormalidad (Shapiro): ❌ p =", round(p_shapiro, 4), "(Se rechaza)")
      proceder_t_test <- FALSE
    }
  }
  
  # --- PASO 2: EJECUCIÓN DEL TEST FINAL ---
  if (proceder_t_test) {
    metodo <- "t-test pareado (Paramétrico)"
    res_test <- t.test(antes, despues, paired = TRUE, conf.level = 1 - alfa)
    p_val_final <- res_test$p.value
    ic <- res_test$conf.int
  } else {
    metodo <- "Test de Permutaciones (No paramétrico)"
    set.seed(123)
    # Permutación de signos para datos pareados
    dif_obs <- mean(diferencias)
    dist_nula <- replicate(5000, mean(diferencias * sample(c(-1, 1), n, replace = TRUE)))
    p_val_final <- mean(abs(dist_nula) >= abs(dif_obs))
    
    # IC por Bootstrap para la diferencia media
    res_boot <- replicate(1000, mean(sample(diferencias, replace = TRUE)))
    ic <- quantile(res_boot, probs = c(alfa/2, 1 - alfa/2))
  }
  
  # --- INFORME DE RESULTADOS ---
  cat("\n--------------------------------------------")
  cat("\nMetodología:        ", metodo)
  cat("\np-value final:      ", round(p_val_final, 5))
  cat("\nGrados de libertad: ", gl_valor)
  cat("\nNota gl:             n - 1 (pares de datos)")
  cat("\nIC", (1-alfa)*100, "% de la dif: [", round(ic[1], 4), ",", round(ic[2], 4), "]")
  cat("\n--------------------------------------------")
  
  cat("\n\n--- CONCLUSIÓN CONTEXTUAL ---")
  if (p_val_final < alfa) {
    cat("\n✅ RESULTADO: SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nCONCLUSIÓN: Existe evidencia significativa de un cambio en", contexto)
    cat("\nentre el 'antes' y el 'después'.")
    
    cat("\n\n--- EVALUACIÓN DE RIESGOS ---")
    cat("\n⚠️ Riesgo Alfa (Tipo I): Hay un", alfa*100, "% de probabilidad de concluir que")
    cat("\nhay un efecto en", contexto, "cuando en realidad la diferencia es azarosa.")
  } else {
    cat("\n❌ RESULTADO: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nCONCLUSIÓN: No hay evidencia suficiente para afirmar que exista un cambio")
    cat("\nsignificativo en", contexto, ". Las medias se consideran iguales.")
    
    cat("\n\n--- EVALUACIÓN DE RIESGOS ---")
    cat("\n⚠️ Riesgo Beta (Tipo II): Riesgo de no detectar un cambio real en", contexto)
    cat("\n(Falso Negativo), posiblemente por falta de potencia o muestra pequeña.")
  }
  cat("\n============================================\n")
}
#----------------ANALISIS DE NORMALIDAD----------------
analizar_normalidad <- function(datos, contexto = "la variable", alfa = 0.05) {
  
  # 1. Preparación Visual (QQ-Plot escalado)
  # Escalamos los datos para que sean comparables con la normal estándar (0,1)
  cat("\nGenerando gráfico de diagnóstico visual...")
  qqnorm(scale(datos), pch = 16, main = paste("QQ-Plot:", contexto))
  abline(0, 1, col = "red", lwd = 2)
  
  # 2. Test de Shapiro-Wilk (El más potente para muestras pequeñas/medianas)
  test_shapiro <- shapiro.test(datos)
  p_shapiro <- test_shapiro$p.value
  
  # 3. Test de Kolmogorov-Smirnov (Lilliefors)
  # Usamos ks.test comparando con la distribución normal acumulada (pnorm)
  # tras estandarizar los datos (media 0, sd 1)
  datos_std <- (datos - mean(datos)) / sd(datos)
  test_ks <- ks.test(datos_std, "pnorm")
  p_ks <- test_ks$p.value
  
  # 4. Informe por Consola
  cat("\n============================================")
  cat("\n      INFORME DE NORMALIDAD")
  cat("\n============================================")
  cat("\nContexto: ", contexto)
  cat("\nTamaño de muestra (n):", length(datos))
  
  cat("\n\n--- 1. TEST DE SHAPIRO-WILK ---")
  cat("\np-value: ", round(p_shapiro, 5))
  if (p_shapiro < alfa) {
    cat("\nResultado: SE RECHAZA Ho (p <", alfa, ")")
    cat("\nConclusión: Los datos NO siguen una distribución normal.")
  } else {
    cat("\nResultado: NO SE RECHAZA Ho (p >", alfa, ")")
    cat("\nConclusión: Los datos siguen una distribución normal.")
  }
  
  cat("\n\n--- 2. TEST DE KOLMOGOROV-SMIRNOV ---")
  cat("\np-value: ", round(p_ks, 5))
  if (p_ks < alfa) {
    cat("\nResultado: SE RECHAZA Ho")
    cat("\nConclusión: Existe evidencia de que los datos no son normales.")
  } else {
    cat("\nResultado: NO SE RECHAZA Ho")
    cat("\nConclusión: No hay evidencia para rechazar la normalidad.")
  }
  
  cat("\n\n--- INTERPRETACIÓN FINAL ---")
  if (p_shapiro > alfa && p_ks > alfa) {
    cat("\nVERDICTO: Puedes usar tests paramétricos (t-test, ANOVA).")
  } else if (p_shapiro <= alfa || p_ks <= alfa) {
    cat("\nVERDICTO: Se recomienda usar tests NO paramétricos o Transformaciones.")
  }
  cat("\n============================================\n")
}

#----------------CORRELACION: CONDICIONES DE APLICABILIDAD---------------
evaluar_ca_correlacion <- function(x, y, nombre_x = "X", nombre_y = "Y") {
  # 1. Gráfico de dispersión para linealidad
  plot(x, y, pch = 16, col = "steelblue", 
       main = paste("Diagrama de Dispersión:", nombre_x, "vs", nombre_y),
       xlab = nombre_x, ylab = nombre_y)
  abline(lm(y ~ x), col = "red", lwd = 2) # Línea de tendencia
  
  # 2. Test de Normalidad para X e Y
  shapiro_x <- shapiro.test(x)
  shapiro_y <- shapiro.test(y)
  
  cat("\n============================================")
  cat("\n   EVALUACIÓN DE CONDICIONES (CORRELACIÓN)")
  cat("\n============================================")
  cat("\n1. Normalidad de", nombre_x, ": p-value =", round(shapiro_x$p.value, 5))
  cat("\n   ", ifelse(shapiro_x$p.value > 0.05, "✅ Normal", "❌ No normal"))
  
  cat("\n2. Normalidad de", nombre_y, ": p-value =", round(shapiro_y$p.value, 5))
  cat("\n   ", ifelse(shapiro_y$p.value > 0.05, "✅ Normal", "❌ No normal"))
  
  cat("\n\nInstrucción: Si ambos son normales y el gráfico es lineal, usa lineal = TRUE.")
  cat("\nSi falla la normalidad o no es lineal, usa lineal = FALSE (Spearman).")
  cat("\n============================================\n")
}

#------------------------ANALISIS DE CORRELACION COR.TEST(spearman o no) + intervalo de confianza-----------------
ejecutar_correlacion <- function(x, y, lineal = TRUE, contexto = "las variables", alfa = 0.05) {
  
  # 1. Definir método
  metodo <- ifelse(lineal, "pearson", "spearman")
  
  # 2. Ejecutar cor.test oficial
  test_corr <- cor.test(x, y, method = metodo, conf.level = 1 - alfa)
  r_obs <- test_corr$estimate
  p_val <- test_corr$p.value
  
  cat("\n============================================")
  cat("\n       ANÁLISIS DE CORRELACIÓN FINAL")
  cat("\n============================================")
  cat("\nMétodo seleccionado: ", toupper(metodo))
  cat("\nCoeficiente r/rho:   ", round(r_obs, 4))
  cat("\np-value:             ", round(p_val, 5))
  
  # 3. Lógica Condicional para el Intervalo de Confianza
  if (lineal) {
    # Para Pearson, usamos el intervalo analítico que da cor.test
    ic <- test_corr$conf.int
    cat("\nIC Analítico (", (1-alfa)*100, "%): [", round(ic[1], 4), ", ", round(ic[2], 4), "]")
    cat("\nNota: Intervalo calculado mediante transformación de Fisher.")
  } else {
    # Para Spearman, R no da IC, así que activamos Bootstrap
    cat("\nCalculando Intervalo por Bootstrap (Spearman)...")
    set.seed(123)
    B <- 1000
    res_boot <- replicate(B, {
      indices <- sample(1:length(x), replace = TRUE)
      cor(x[indices], y[indices], method = "spearman")
    })
    ic_boot <- quantile(res_boot, probs = c(alfa/2, 1 - alfa/2))
    cat("\nIC Bootstrap (", (1-alfa)*100, "%): [", round(ic_boot[1], 4), ", ", round(ic_boot[2], 4), "]")
  }
  
  # 4. Conclusión Final
  cat("\n\n--- CONCLUSIÓN ---")
  if (p_val < alfa) {
    cat("\nResultado: SE RECHAZA la Hipótesis Nula (Ho: correlación = 0).")
    cat("\nConclusión: Existe una correlación significativa entre", contexto)
  } else {
    cat("\nResultado: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nConclusión: No hay evidencia de correlación significativa en", contexto)
  }
  cat("\n============================================\n")
}

#-----------------ANOVA: DATOS INDEPENDIENTES + TUKEY HSD-----------------
interpretar_anova_experto <- function(variable, grupo, data, contexto = "los grupos", alfa = 0.05) {
  
  datos <- data 
  
  # 1. ANÁLISIS DESCRIPTIVO Y GRÁFICO
  cat("\n============================================")
  cat("\n      ANÁLISIS DESCRIPTIVO: ", toupper(contexto))
  cat("\n============================================\n")
  print(by(variable, grupo, summary))
  
  boxplot(variable ~ grupo, data = datos, 
          main = paste("Distribución de", contexto), 
          xlab = "Grupos", ylab = "Valores",
          col = terrain.colors(length(unique(grupo))), pch = 16)
  
  # 2. MODELO Y RESIDUOS
  modelo <- aov(variable ~ grupo, data = datos)
  residus <- residuals(modelo)
  n_total <- length(variable)
  
  # 3. VALIDACIÓN DE CA (Con conclusiones detalladas)
  cat("\n\n============================================")
  cat("\n   VALIDACIÓN DE CONDICIONES (CA)")
  cat("\n============================================\n")
  
  # A. Tamaño muestral
  cat("1. Tamaño muestral (n >= 30): ", ifelse(n_total >= 30, "✅ SÍ", "❌ NO"), " (n =", n_total, ")\n")
  
  # B. Normalidad (Shapiro-Wilk)
  p_shapiro <- shapiro.test(residus)$p.value
  es_normal <- p_shapiro > alfa
  cat("\n2. Normalidad de residuos (Shapiro-Wilk):")
  cat("\n   p-valor:", round(p_shapiro, 5))
  if(es_normal) {
    cat("\n   Resultado: ✅ NO SE RECHAZA Ho.")
    cat("\n   Conclusión: Los residuos siguen una distribución normal. Se cumple el supuesto.")
  } else {
    cat("\n   Resultado: ❌ SE RECHAZA Ho.")
    cat("\n   Conclusión: Los residuos NO son normales. Los resultados del ANOVA podrían estar sesgados.")
  }
  
  # C. Homocedasticidad (Bartlett / Fligner)
  if(es_normal) {
    test_var <- bartlett.test(variable ~ grupo, data = datos)
    nom_test_var <- "Bartlett"
  } else {
    test_var <- fligner.test(variable ~ grupo, data = datos)
    nom_test_var <- "Fligner-Killeen"
  }
  
  p_var <- test_var$p.value
  varianzas_iguales <- p_var > alfa
  cat("\n\n3. Homogeneidad de varianzas (", nom_test_var, "):", sep="")
  cat("\n   p-valor:", round(p_var, 5))
  if(varianzas_iguales) {
    cat("\n   Resultado: ✅ NO SE RECHAZA Ho.")
    cat("\n   Conclusión: Las varianzas son iguales (homocedasticidad). Se cumple el supuesto.")
  } else {
    cat("\n   Resultado: ❌ SE RECHAZA Ho.")
    cat("\n   Conclusión: Las varianzas son diferentes. Se recomienda usar ANOVA de Welch o transformaciones.")
  }
  
  # 4. RESULTADO ANOVA
  cat("\n\n============================================")
  cat("\n      RESULTADOS DEL TEST ANOVA")
  cat("\n============================================\n")
  
  res_anova <- summary(modelo)
  f_estadistico <- res_anova[[1]][["F value"]][1]
  p_anova <- res_anova[[1]][["Pr(>F)"]][1]
  
  cat("Estadístico F: ", round(f_estadistico, 4))
  cat("\np-value ANOVA: ", round(p_anova, 5))
  
  cat("\n\n--- CONCLUSIÓN CONTEXTUAL ---")
  if(p_anova < alfa) {
    cat("\n✅ RESULTADO: SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nCONCLUSIÓN: Existen diferencias significativas en", contexto)
    cat("\nen función de los grupos analizados.")
    
    # 5. ANÁLISIS DETALLADO DE TUKEY
    cat("\n\n--- ANÁLISIS POST-HOC (Tukey HSD) ---")
    tukey_res <- TukeyHSD(modelo)
    tabla_tukey <- as.data.frame(tukey_res[[1]])
    
    for(i in 1:nrow(tabla_tukey)) {
      pareja <- rownames(tabla_tukey)[i]
      p_adj <- tabla_tukey[i, "p adj"]
      dif_media <- tabla_tukey[i, "diff"]
      
      cat("\n\nComparación:", pareja)
      cat("\np-adj:", round(p_adj, 5))
      
      if(p_adj < alfa) {
        cat("\nResultado: DIFERENCIA SIGNIFICATIVA ✅")
        cat("\nConclusión: Hay evidencia para afirmar que los grupos son distintos.")
      } else {
        cat("\nResultado: Sin diferencias significativas ❌")
        cat("\nConclusión: No hay evidencia de diferencia entre estos dos grupos.")
      }
    }
    
    cat("\n\n⚠️ Riesgo Alfa: Hay un", alfa*100, "% de riesgo de falso positivo en", contexto)
    
  } else {
    cat("\n❌ RESULTADO: NO SE RECHAZA la Hipótesis Nula (Ho).")
    cat("\nCONCLUSIÓN: No hay evidencia suficiente en", contexto, "para separar los grupos.")
    cat("\n⚠️ Riesgo Beta: Existe riesgo de no haber detectado una diferencia real.")
  }
  cat("\n============================================\n")
}
