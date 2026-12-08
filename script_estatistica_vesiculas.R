# SET WORKING DIRECTORY
project_directory <- "C:/Users/lirie/belle"
tryCatch({ setwd(project_directory); cat("Working directory successfully set to:\n", getwd(), "\n\n")},
         error = function(e) { stop("ERROR: The specified directory was not found. Please check the path.") })

# ENVIRONMENT AND PACKAGES
cat("--- SECTION 0: SETTING UP THE ENVIRONMENT ---\n")
pacotes_necessarios <- c("lme4", "lmerTest", "glmmTMB", "car", "emmeans",
                         "performance", "DHARMa", "gtsummary", "dplyr", "tidyr", "correlation", "see")
for (pacote in pacotes_necessarios) {
  if (!require(pacote, character.only = TRUE)) {
    install.packages(pacote, dependencies = TRUE); library(pacote, character.only = TRUE)
  }
}
cat("Packages loaded and results directory is ready.\n\n")

options(warn = 1)

# Datasets de cada versão da análise. Cada rodada salva em analysis_results_<data_hora>/<versao>/
# principal = análise principal; with_outliers, dil_1_100 e no_med = análises de sensibilidade
# Todas as versões usam os mesmos modelos da análise principal (sem dispformula); só os dados mudam.
# Exceções (decididas pelos testes de dispersão, ver doc "Testes de dispersão ... versão final"):
#   with_outliers EV_PEQUENA cross porcentagem ~ coluna_traj + site; dil_1_100 EV_PEQUENA dep porcentagem ~ coluna_traj;
#   dil_1_100 P90 cross concentração ~ coluna_traj
versoes <- list(
  principal = list(
    list(arquivo = "nanosight_intersect_ev_pequena_cross_22_10_26.csv", coluna_trajetoria = "Trajetoria", tag_transtorno = "cross", coluna_perc = "EV_pequenas_porcentagem", tag_perc = "EV_PEQUENA"),
    list(arquivo = "nanosight_intersect_p90_cross_22_10_26.csv", coluna_trajetoria = "Trajetoria", tag_transtorno = "cross", coluna_perc = "p90_porcentagem", tag_perc = "P90"),
    list(arquivo = "nanosight_intersect_ev_pequena_dep.csv", coluna_trajetoria = "grupo_analise_dep", tag_transtorno = "dep", coluna_perc = "EV_pequenas_porcentagem", tag_perc = "EV_PEQUENA"),
    list(arquivo = "nanosight_intersect_p90_dep.csv", coluna_trajetoria = "grupo_analise_dep", tag_transtorno = "dep", coluna_perc = "p90_porcentagem", tag_perc = "P90")
  ),
  with_outliers = list(
    list(arquivo = "nanosight_plus_sampleinfo_all.csv", coluna_trajetoria = "Trajetoria", tag_transtorno = "cross", coluna_perc = "EV_pequenas_porcentagem", tag_perc = "EV_PEQUENA"),
    list(arquivo = "nanosight_plus_sampleinfo_all.csv", coluna_trajetoria = "Trajetoria", tag_transtorno = "cross", coluna_perc = "p90_porcentagem", tag_perc = "P90"),
    list(arquivo = "nanosight_plus_sampleinfo_dep.csv", coluna_trajetoria = "grupo_analise_dep", tag_transtorno = "dep", coluna_perc = "EV_pequenas_porcentagem", tag_perc = "EV_PEQUENA"),
    list(arquivo = "nanosight_plus_sampleinfo_dep.csv", coluna_trajetoria = "grupo_analise_dep", tag_transtorno = "dep", coluna_perc = "p90_porcentagem", tag_perc = "P90")
  ),
  dil_1_100 = list(
    list(arquivo = "nanosight_intersect_ev_pequena_cross_dil_1_100.csv", coluna_trajetoria = "Trajetoria", tag_transtorno = "cross", coluna_perc = "EV_pequenas_porcentagem", tag_perc = "EV_PEQUENA"),
    list(arquivo = "nanosight_intersect_p90_cross_dil_1_100.csv", coluna_trajetoria = "Trajetoria", tag_transtorno = "cross", coluna_perc = "p90_porcentagem", tag_perc = "P90"),
    list(arquivo = "nanosight_intersect_ev_pequena_dep_dil_1_100.csv", coluna_trajetoria = "grupo_analise_dep", tag_transtorno = "dep", coluna_perc = "EV_pequenas_porcentagem", tag_perc = "EV_PEQUENA"),
    list(arquivo = "nanosight_intersect_p90_dep_dil_1_100.csv", coluna_trajetoria = "grupo_analise_dep", tag_transtorno = "dep", coluna_perc = "p90_porcentagem", tag_perc = "P90")
  ),
  no_med = list(
    list(arquivo = "nanosight_intersect_ev_pequena_cross_no_med.csv", coluna_trajetoria = "Trajetoria", tag_transtorno = "cross", coluna_perc = "EV_pequenas_porcentagem", tag_perc = "EV_PEQUENA"),
    list(arquivo = "nanosight_intersect_p90_cross_no_med.csv", coluna_trajetoria = "Trajetoria", tag_transtorno = "cross", coluna_perc = "p90_porcentagem", tag_perc = "P90"),
    list(arquivo = "nanosight_intersect_ev_pequena_dep_no_med.csv", coluna_trajetoria = "grupo_analise_dep", tag_transtorno = "dep", coluna_perc = "EV_pequenas_porcentagem", tag_perc = "EV_PEQUENA"),
    list(arquivo = "nanosight_intersect_p90_dep_no_med.csv", coluna_trajetoria = "grupo_analise_dep", tag_transtorno = "dep", coluna_perc = "p90_porcentagem", tag_perc = "P90")
  )
)

# HELPER FUNCTIONS
# CREATE DHARMa diagonosis table
criar_tabela_diagnostico_dharma_qq <- function(simulationOutput) {
  alfa <- 0.05
  teste_uniformidade <- testUniformity(simulationOutput, plot = FALSE); teste_dispersao <- testDispersion(simulationOutput, plot = FALSE); teste_outliers <- testOutliers(simulationOutput, plot = FALSE)
  tabela <- data.frame(Diagnostic_Test = c("Overall Uniformity (KS)", "Dispersion", "Outliers"), p_value = c(round(teste_uniformidade$p.value, 3), round(teste_dispersao$p.value, 3), round(teste_outliers$p.value, 3)))
  tabela$Significance <- ifelse(tabela$p_value < alfa, "Significant Violation", "OK")
  return(tabela)
}

##Diagnostico para quando dharma nao consegue fazer reg quantilica

# Diagnóstico de heterocedasticidade para UM preditor
diag_dispersao <- function(res, preditor = NULL, nome = "preditos",
                           arquivo_png = NULL, alfa = 0.05) {
  usar_preditos <- is.null(preditor)
  x <- if (usar_preditos) res$fittedPredictedResponse else preditor
  dev_abs <- abs(residuals(res) - 0.5)
  
  if (!is.null(arquivo_png)) {
    png(arquivo_png, width = 1800, height = 1500, res = 300)
    on.exit(dev.off(), add = TRUE)
  }
  
  resultado <- tryCatch({
    if (is.factor(x) || is.character(x)) {
      x <- as.factor(x)
      tc <- testCategorical(res, catPred = x, plot = !is.null(arquivo_png))
      list(teste = "Levene", estat = tc$homogeneity$`F value`[1],
           p = tc$homogeneity$`Pr(>F)`[1])
    } else {
      if (!is.null(arquivo_png)) {
        if (usar_preditos) {
          plotResiduals(res, quantreg = FALSE, absoluteDeviation = TRUE,
                        main = ""); title("Desvio absoluto vs. Preditos", line = 2)
        } else {
          plotResiduals(res, form = x, quantreg = FALSE, absoluteDeviation = TRUE,
                        main = ""); title(paste("Desvio absoluto vs", nome))
        }
      }
      ct <- cor.test(dev_abs, x, method = "spearman", exact = FALSE)
      list(teste = "Spearman |res - 0.5|", estat = unname(ct$estimate), p = ct$p.value)
    }
  }, error = function(e) {
    cat("Falha no diagnóstico de", nome, ":", conditionMessage(e), "\n")
    list(teste = "ERRO", estat = NA, p = NA)
  })
  
  data.frame(Preditor = nome, Teste = resultado$teste,
             Estatistica = round(resultado$estat, 3),
             p_value = round(resultado$p, 3),
             Significance = ifelse(is.na(resultado$p), "Falhou",
                                   ifelse(resultado$p < alfa, "Significant Violation", "OK")))
}

# Roda para os preditos + uma lista de variáveis, e junta numa tabela
diag_dispersao_todos <- function(res, modelo, vars, prefixo_png = NULL, alfa = 0.05) {
  df_model <- model.frame(modelo)
  arq <- function(n) if (is.null(prefixo_png)) NULL else paste0(prefixo_png, "_", n, ".png")
  out <- diag_dispersao(res, nome = "preditos", arquivo_png = arq("preditos"), alfa = alfa)
  for (v in vars) {
    out <- rbind(out, diag_dispersao(res, df_model[[v]], nome = v,
                                     arquivo_png = arq(v), alfa = alfa))
  }
  out
}

# Diagnóstico completo de resíduos de UM modelo, salvo numa pasta própria
# (usado para comparar o modelo com e sem dispformula: pastas com_disp / sem_disp)
# Regra: usa os gráficos padrão do DHARMa (regressão quantílica). A alternativa
# (desvio absoluto + Spearman; Levene para fatores) é gerada para o gráfico em que o
# DHARMa der QUALQUER aviso ou erro. O texto do aviso vai para o log.
diagnostico_residuos <- function(modelo, pasta, prefixo,
                                 vars = c("coluna_traj", "wave", "sex", "site", "bage")) {
  if (!dir.exists(pasta)) dir.create(pasta, recursive = TRUE)
  res <- simulateResiduals(fittedModel = modelo)
  # Desenha um gráfico do DHARMa e devolve TRUE se houve qualquer aviso ou erro.
  # O aviso/erro é escrito no log (com o modelo e o gráfico) e conta como falha.
  dharma_falhou <- function(desenhar, grafico) {
    falhou <- FALSE
    tryCatch(withCallingHandlers(desenhar(),
                                 warning = function(w) {
                                   cat("AVISO DHARMa [", basename(pasta), "-", prefixo, "-", grafico, "]:", conditionMessage(w), "\n")
                                   falhou <<- TRUE; invokeRestart("muffleWarning") }),
             error = function(e) {
               cat("ERRO DHARMa [", basename(pasta), "-", prefixo, "-", grafico, "]:", conditionMessage(e), "\n")
               falhou <<- TRUE })
    falhou
  }
  # Tabela KS / dispersão / outliers
  tab <- criar_tabela_diagnostico_dharma_qq(res)
  write.csv(tab, file.path(pasta, paste0("table_diagnostics_dharma_", prefixo, ".csv")), row.names = FALSE)
  alternativa <- data.frame()
  # QQ plot + resíduos vs preditos
  png(file.path(pasta, paste0("plot_diagnostics_", prefixo, ".png")), width = 3000, height = 1200, res = 300)
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1) + 0.1, oma = c(0, 0, 1, 0), cex = 0.8)
  plotQQunif(res, main = "A) QQ Plot", testUniformity = FALSE, testDispersion = FALSE, testOutliers = FALSE)
  falhou <- dharma_falhou(function() plotResiduals(res, main = ""), "preditos")
  title("B) Residuals vs. Predicted", line = 2)
  dev.off()
  if (falhou) alternativa <- rbind(alternativa, diag_dispersao(res, nome = "preditos",
                                                               arquivo_png = file.path(pasta, paste0("plot_dispersao_", prefixo, "_preditos.png"))))
  # Um gráfico por variável (fatores: boxplot + Levene do próprio DHARMa, sem regressão quantílica)
  df_model <- model.frame(modelo)
  for (v in vars) {
    if (is.null(df_model[[v]])) { # nome errado: sem isto o DHARMa plotaria contra os preditos sem avisar
      cat("ATENÇÃO: variável", v, "não está no model.frame de", prefixo, "- gráfico não gerado\n"); next
    }
    png(file.path(pasta, paste0("plot_diagnostics_", prefixo, "_", v, ".png")))
    falhou <- dharma_falhou(function() plotResiduals(res, df_model[[v]], main = paste("Residuals vs", v)), v)
    dev.off()
    if (falhou) {
      alternativa <- rbind(alternativa, diag_dispersao(res, df_model[[v]], nome = v,
                                                       arquivo_png = file.path(pasta, paste0("plot_dispersao_", prefixo, "_", v, ".png"))))
    }
  }
  if (nrow(alternativa) > 0) {
    cat("\nDHARMa deu aviso/erro (", basename(pasta), "-", prefixo, "); alternativa usada em:", paste(alternativa$Preditor, collapse = ", "), "\n")
    print(alternativa)
    write.csv(alternativa, file.path(pasta, paste0("table_dispersao_alternativa_", prefixo, ".csv")), row.names = FALSE)
  }
  cat("\nDiagnóstico de resíduos salvo em:", pasta, "\n"); print(tab)
  invisible(list(dharma = tab, alternativa = alternativa))
}

vis <- c("coluna_traj", "wave", "sex", "bage", "site")

# Tabelas para o paper (Tabela 2 e diagnósticos): médias do modelo (EMM) por trajetória com IC 95%,
# contrastes entre trajetórias com IC e ICC. Escala da resposta: tamanho em nm (diferença),
# concentração (razão) e porcentagem (proporção e odds ratio).
# Sem interação trajetória x onda: médias na média das duas ondas (table_emm_*).
# Com interação (p < 0.05): médias de cada trajetória dentro de cada onda (table_emm_por_onda_*), porque a média das ondas esconderia a interação.
salvar_tabelas_paper <- function(modelo, nome, p_interacao) {
  arquivo <- function(tipo) file.path(paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno), paste0("table_", tipo, "_", nome, "_", tag_perc, "_", tag_transtorno, ".csv"))
  com_interacao <- !is.na(p_interacao) && p_interacao < 0.05
  sufixo <- if (com_interacao) "_por_onda" else ""
  tryCatch({
    emm <- if (com_interacao) emmeans(modelo, ~ coluna_traj | wave, type = "response") else emmeans(modelo, ~ coluna_traj, type = "response")
    write.csv(as.data.frame(summary(emm)), arquivo(paste0("emm", sufixo)), row.names = FALSE)
    write.csv(as.data.frame(summary(pairs(emm, adjust = "tukey"), infer = TRUE)), arquivo(paste0("emm_contrastes", sufixo)), row.names = FALSE)
  }, error = function(e) cat("Não foi possível salvar as EMM de", nome, ":", conditionMessage(e), "\n"))
  icc_modelo <- tryCatch(icc(modelo), error = function(e) NULL)
  if (is.null(icc_modelo)) {
    write.csv(data.frame(ICC_adjusted = NA, ICC_conditional = NA), arquivo("icc"), row.names = FALSE)
  } else {
    write.csv(data.frame(ICC_adjusted = icc_modelo$ICC_adjusted, ICC_conditional = icc_modelo$ICC_conditional), arquivo("icc"), row.names = FALSE)
  }
}

versoes_rodar <- c("principal", "with_outliers", "dil_1_100", "no_med") # principal primeiro: as sensibilidades são comparadas com ela
pasta_raiz <- paste0("analysis_results_", format(Sys.time(), "%Y_%m_%d_%H_%M_%S")) # uma pasta por rodada
# Resultados de cada modelo, para comparar as análises de sensibilidade com a principal (tabela_comparacao_principal.csv).
# Uma linha por efeito: os testes globais (interação Type III e trajetória Type II, sem direção) e os contrastes entre
# trajetórias (com direção), na média das ondas e dentro de cada onda.
# Estimativa (escala da resposta): size = diferença em nm; concentration = razão; percentage = odds ratio.
# Estimativa_link: mesma coisa na escala do modelo; o sinal dela dá a direção do efeito.
tabela_resultados <- data.frame()
resultados_modelo <- function(m, desfecho) {
  globais <- data.frame(Efeito = c("Interação wave:trajetória (Type III)", "Trajetória (Type II)"),
                        Estimativa_link = NA, Estimativa = NA,
                        p = c(as.data.frame(Anova(m, type = "III"))["wave:coluna_traj", "Pr(>Chisq)"],
                              as.data.frame(Anova(m, type = "II"))["coluna_traj", "Pr(>Chisq)"]))
  media <- as.data.frame(pairs(emmeans(m, ~ coluna_traj), adjust = "tukey"))
  onda <- as.data.frame(pairs(emmeans(m, ~ coluna_traj | wave), adjust = "tukey"))
  contrastes <- data.frame(Efeito = c(paste0(media$contrast, " (média das ondas)"), paste0(onda$contrast, " (wave ", onda$wave, ")")),
                           Estimativa_link = c(media$estimate, onda$estimate), p = c(media$p.value, onda$p.value))
  contrastes$Estimativa <- if (desfecho == "size") contrastes$Estimativa_link else exp(contrastes$Estimativa_link)
  saida <- rbind(globais, contrastes[, names(globais)])
  data.frame(Desfecho = desfecho, Ordem = seq_len(nrow(saida)), saida)
}
for (versao in versoes_rodar) {
  transtorno_tabela <- versoes[[versao]]
  pasta_saida <- file.path(pasta_raiz, versao)
  if (!dir.exists(pasta_saida)) { dir.create(pasta_saida, recursive = TRUE) }
  tabela_global_lrt <- data.frame() # uma tabela de LRT por versão
  cat("\n\n########## VERSÃO DA ANÁLISE:", versao, "##########\n")
  for (transtorno in transtorno_tabela) {
    
    arquivo_csv <- transtorno$arquivo
    tag_perc <- transtorno$tag_perc
    tag_transtorno <- transtorno$tag_transtorno
    coluna_perc <- transtorno$coluna_perc
    coluna_traj <- transtorno$coluna_trajetoria
    if (!dir.exists(paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno))) { dir.create(paste0(pasta_saida, "/", tag_perc,  "_", tag_transtorno)) }
    
    # LOG
    log_file_name <- paste0(pasta_saida, "/", tag_perc,"_", tag_transtorno, "/log_analise_", tag_perc, "_",  tag_transtorno, "_", Sys.Date(), ".txt")
    ## ABRINDO CONEXÃO DE LOG
    con <- file(log_file_name, open = "wt")
    sink(con, split = TRUE)            # Saída padrão (cat, print) vai para Console + Log
    sink(con, type = "message")        # Mensagens de Erro/Aviso vão APENAS para o Log (limpa o console)
    
    cat("### INÍCIO DO LOG DE ANÁLISE - GRUPO:", tag_transtorno, " ###\n")
    cat("Data e Hora:", as.character(Sys.time()), "\n")
    cat("Diretório de Trabalho:", getwd(), "\n\n")
    cat("Arquivo de Origem:", arquivo_csv, "\n")
    cat("Coluna de porcentagem Analisada:", coluna_perc, "\n\n")
    cat("Transtorno analisado:", tag_transtorno, "\n\n")
    cat("Versão da análise:", versao, "\n\n")
    
    
    tryCatch({
      
      # LOADING AND PREPARING DATA
      cat("--- SECTION 1: LOADING AND PREPARING DATA ---\n")
      tryCatch({
        nanosight_intersect <- read.csv(file.path(project_directory, arquivo_csv))
        cat("File ", arquivo_csv, " loaded successfully.\n")
        nanosight_intersect[[coluna_traj]] <- as.factor(nanosight_intersect[[coluna_traj]])
        nanosight_intersect$wave <- as.factor(nanosight_intersect$wave)
        nanosight_intersect$subjectid <- as.factor(nanosight_intersect$subjectid)
        nanosight_intersect$sex <- as.factor(nanosight_intersect$sex)
        nanosight_intersect$site <- as.factor(nanosight_intersect$site)
        nanosight_intersect$coluna_traj <- nanosight_intersect[[coluna_traj]]
        nanosight_intersect$bage <- as.numeric(nanosight_intersect$bage)
        tabela_desenho <- nanosight_intersect %>%
          mutate(grupo = interaction(wave, coluna_traj, drop = TRUE)) %>%
          select(grupo, sex, site, bage) %>%
          tbl_summary(
            by = grupo,
            statistic = all_continuous() ~ "{mean} ± {sd}",
            digits = all_continuous() ~ 2
          ) %>%
          add_ci() %>%
          add_n()
        tabela_desenho_print <- tabela_desenho
        tabela_desenho_print[is.na(tabela_desenho_print)] <- ""
        print(as.data.frame(as_tibble(tabela_desenho_print)))
        gtsummary::as_flex_table(tabela_desenho) |>
          flextable::save_as_docx(
            path = paste0(
              pasta_saida, "/", tag_perc, "_", tag_transtorno,
              "/tabela_desenho_", tag_transtorno, "_", tag_perc, ".docx"
            )
          )
        # write.csv(tabela_desenho, paste0(pasta_saida, "/", tag_transtorno, "_", tag_perc, "/tabela_desenho_", tag_transtorno, "_", tag_perc), row.names = F, quote = F)
        nanosight_intersect$bage <- as.numeric(scale(nanosight_intersect$bage))
      }, error = function(e) {
        message("ERRO: ", e$message)
        stop(e)
      })
      cat("Verifying and transforming the percentage variable...\n")
      nanosight_intersect$coluna_porcentagem_em_uso <- nanosight_intersect[[coluna_perc]]
      proporcao_pura <- nanosight_intersect$coluna_porcentagem_em_uso / 100
      if (any(nanosight_intersect$coluna_porcentagem_em_uso == 0, na.rm = TRUE) || any(nanosight_intersect$coluna_porcentagem_em_uso == 100, na.rm = TRUE)) {
        cat("Values of 0 or 100 detected. Applying transformation for the Beta model: (valor/100)*((n-1) + 0.5)/n.\n")
        n <- nrow(nanosight_intersect)
        nanosight_intersect$percentage_prop <- (proporcao_pura * (n - 1) + 0.5) / n
      } else {
        cat("No 0 or 100 values detected. Using simple division by 100.\n")
        nanosight_intersect$percentage_prop <- proporcao_pura
      }
      cat("Data preparation complete.\n\n")
      
      resultados_finais_aic_bic <- data.frame()
      alfa <- 0.05
      
      
      # MODEL 1: EV's Sizes
      cat("\n\n=========================================================\n"); cat("  ANALYSIS 1: EV MEAN SIZE (tamanho_mode_average)\n"); cat("=========================================================\n\n")
      cat("--- 1.1 Gaussian model ---\n")
      tem_disp_size <- FALSE
      equacao_gaussiano <- "glmmTMB(tamanho_mode_average ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = gaussian())"
      cat("Gaussiano: ", equacao_gaussiano,"\n"  )
      modelo_size_random <- tryCatch({glmmTMB(tamanho_mode_average ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = gaussian())}, warning = function(w) {cat("WARNING\n", conditionMessage(w), "\n"); return(NULL)}, error = function(e) {cat("ERROR:\n", conditionMessage(e), "\n"); return(NULL)})
      modelo_size_vif <- glmmTMB(tamanho_mode_average ~ wave + coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = gaussian())
      modelo_size <- modelo_size_random
      cat("\nVarrCorr:\n"); print(VarCorr(modelo_size))
      icc_size <- icc(modelo_size)
      cat("\nICC:\n"); print(icc_size)
      resultados_finais_aic_bic <- rbind(resultados_finais_aic_bic, data.frame(Variable = "Size", Model = "Gaussian", AIC = AIC(modelo_size), BIC = BIC(modelo_size)))
      cat("\n--- 1.3. ANOVA Table (Type III) for Size ---\n")
      anova_size <- Anova(modelo_size, type = "III"); df_anova_size <- as.data.frame(anova_size); df_anova_size$Significance <- ifelse(df_anova_size$`Pr(>Chisq)` < alfa, "Significant", "Not Significant"); print(df_anova_size); write.csv(df_anova_size, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_anova_typeIII_size_", tag_perc, "_", tag_transtorno, ".csv"))
      cat("\n--- 1.4. Conditional Pairwise Comparisons (Size) ---\n")
      p_interacao_size <- df_anova_size["wave:coluna_traj", "Pr(>Chisq)"]
      salvar_tabelas_paper(modelo_size, "size", p_interacao_size)
      if (p_interacao_size < 0.05) {
        cat("Interaction is significant. Performing contrasts for BOTH interaction perspectives.\n")
        emm_size_p1 <- emmeans(modelo_size, specs = pairwise ~ coluna_traj | wave, adjust = "tukey"); df_emm_size_p1 <- as.data.frame(emm_size_p1$contrasts); df_emm_size_p1$Significance <- ifelse(df_emm_size_p1$p.value < alfa, "Significant", "Not Significant"); print(df_emm_size_p1); write.csv(df_emm_size_p1, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_wave_size_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
        emm_size_p2 <- emmeans(modelo_size, specs = pairwise ~ wave | coluna_traj, adjust = "tukey"); df_emm_size_p2 <- as.data.frame(emm_size_p2$contrasts); df_emm_size_p2$Significance <- ifelse(df_emm_size_p2$p.value < alfa, "Significant", "Not Significant"); print(df_emm_size_p2); write.csv(df_emm_size_p2, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_coluna_traj_size_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
      } else {
        cat("Interaction is not significant. Proceeding to analyze main effects with a Type II ANOVA.\n")
        anova_size_type2 <- Anova(modelo_size, type = "II"); df_anova_size_type2 <- as.data.frame(anova_size_type2); df_anova_size_type2$Significance <- ifelse(df_anova_size_type2$`Pr(>Chisq)` < alfa, "Significant", "Not Significant"); print(df_anova_size_type2); write.csv(df_anova_size_type2, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_anova_typeII_size_", tag_perc, "_", tag_transtorno, ".csv"))
        if (anova_size_type2["wave", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'wave' is significant. Performing contrasts.\n\n"); emm_size_wave <- emmeans(modelo_size, specs = pairwise ~ wave, adjust = "tukey"); df_emm_size_wave <- as.data.frame(emm_size_wave$contrasts); df_emm_size_wave$Significance <- ifelse(df_emm_size_wave$p.value < alfa, "Significant", "Not Significant"); print(df_emm_size_wave); write.csv(df_emm_size_wave, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_wave_size_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
        if (anova_size_type2["coluna_traj", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'coluna_traj' is significant. Performing contrasts.\n\n"); emm_size <- emmeans(modelo_size, specs = pairwise ~ coluna_traj, adjust = "tukey"); df_emm_size <- as.data.frame(emm_size$contrasts); df_emm_size$Significance <- ifelse(df_emm_size$p.value < alfa, "Significant", "Not Significant"); print(df_emm_size); write.csv(df_emm_size, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_coluna_traj_size", tag_transtorno,".csv"), row.names = FALSE)}
        if (anova_size_type2["sex", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'sex' is significant. Performing contrasts.\n\n"); emm_size_sex <- emmeans(modelo_size, specs = pairwise ~ sex, adjust = "tukey"); df_emm_size_sex <- as.data.frame(emm_size_sex$contrasts); df_emm_size_sex$Significance <- ifelse(df_emm_size_sex$p.value < alfa, "Significant", "Not Significant"); print(df_emm_size_sex); write.csv(df_emm_size_sex, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_sex_size_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
        if (anova_size_type2["site", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'site' is significant. Performing contrasts.\n\n"); emm_size_site <- emmeans(modelo_size, specs = pairwise ~ site, adjust = "tukey"); df_emm_size_site <- as.data.frame(emm_size_site$contrasts); df_emm_size_site$Significance <- ifelse(df_emm_size_site$p.value < alfa, "Significant", "Not Significant"); print(df_emm_size_site); write.csv(df_emm_size_site, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_site_size_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
      }
      cat("\n--- 1.5. Model Diagnostics (Size) ---\n")
      cat("Assessing VIF:\n")
      vif_df_size <- as.data.frame(check_collinearity(modelo_size_vif)); vif_df_size$Interpretation <- ifelse(vif_df_size$VIF >= 10, "High", ifelse(vif_df_size$VIF >= 5, "Moderate", "Low"))
      cat("VIF:\n"); print(vif_df_size); write.csv(vif_df_size, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_vif_size_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
      
      # MODEL 2: EV's concentration
      cat("\n\n====================================================================\n"); cat("  ANALYSIS 2: EV CONCENTRATION (concentracao_real)\n"); cat("====================================================================\n\n")
      tem_disp_conc <- FALSE
      if (versao == "dil_1_100" && tag_perc == "P90" && tag_transtorno == "cross") { # exceção: dispformula ~ coluna_traj
        equacao_conc <- "glmmTMB(concentracao_real ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = Gamma(link = log), dispformula = ~ coluna_traj)"
        cat("Gamma GLMM...\n", "equacao: ", equacao_conc, "\n", "\n")
        modelo_conc_random <- tryCatch({glmmTMB(concentracao_real ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = Gamma(link = "log"), dispformula = ~ coluna_traj)}, warning = function(w) {cat("CONVERGENCE WARNING:\n", conditionMessage(w), "\n"); return(NULL)}, error = function(e) {cat("CONVERGENCE ERROR:\n", conditionMessage(e), "\n"); return(NULL)})
        modelo_conc_vif <- glmmTMB(concentracao_real ~ wave + coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = Gamma(link = "log"), dispformula = ~ coluna_traj)
        modelo_conc <- modelo_conc_random
        cat("\nVarrCorr:\n"); print(VarCorr(modelo_conc))
        conc_random_sem_disp <- glmmTMB(concentracao_real ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = Gamma(link = "log"))
        lrt_conc_disp <- anova(modelo_conc, conc_random_sem_disp)
        cat("\n LRT DISP \n"); print(lrt_conc_disp)
        tabela_global_lrt <- rbind(tabela_global_lrt, data.frame(
          Disorder = tag_transtorno, Percentage_threshold = tag_perc, Dependent_Variable = "Conc DISP", 
          LRT_p = round(lrt_conc_disp$`Pr(>Chisq)`[2], 4), 
          Decision = ifelse(lrt_conc_disp$`Pr(>Chisq)`[2] < 0.05, "Disp", "No disp")
        ))
        pasta_disp <- paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno)
        diagnostico_residuos(modelo_conc, file.path(pasta_disp, "com_disp"), paste0("conc_", tag_perc, "_", tag_transtorno))
        diagnostico_residuos(conc_random_sem_disp, file.path(pasta_disp, "sem_disp"), paste0("conc_", tag_perc, "_", tag_transtorno))
        write.csv(as.data.frame(lrt_conc_disp), file.path(pasta_disp, paste0("table_lrt_disp_conc_", tag_perc, "_", tag_transtorno, ".csv")))
        tem_disp_conc <- TRUE
      }
      else {
        equacao_conc <- "glmmTMB(concentracao_real ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = Gamma(link = log))"
        cat("Gamma GLMM...\n", "equacao: ", equacao_conc, "\n", "\n")
        modelo_conc_random <- tryCatch({glmmTMB(concentracao_real ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = Gamma(link = "log"))}, warning = function(w) {cat("CONVERGENCE WARNING:\n", conditionMessage(w), "\n"); return(NULL)}, error = function(e) {cat("CONVERGENCE ERROR:\n", conditionMessage(e), "\n"); return(NULL)})
        modelo_conc_vif <- glmmTMB(concentracao_real ~ wave + coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = Gamma(link = "log")) 
        modelo_conc <- modelo_conc_random
        cat("\nVarrCorr:\n"); print(VarCorr(modelo_conc))
        cat("\nICC:\n"); print(icc(modelo_conc))
      }
      resultados_finais_aic_bic <- rbind(resultados_finais_aic_bic, data.frame(Variable = "Concentration", Model = "Gamma", AIC =AIC(modelo_conc), BIC = BIC(modelo_conc)))
      cat("\n--- 1.3. ANOVA Table (Type III) for Concentration ---\n")
      anova_conc <- Anova(modelo_conc, type = "III"); df_anova_conc <- as.data.frame(anova_conc); df_anova_conc$Significance <- ifelse(df_anova_conc$`Pr(>Chisq)` < alfa, "Significant", "Not Significant"); print(df_anova_conc); write.csv(df_anova_conc, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_anova_typeIII_concentration_", tag_perc, "_", tag_transtorno, ".csv"))
      cat("\n--- 1.4. Conditional Pairwise Comparisons (Conc) ---\n")
      p_interacao_conc <- df_anova_conc["wave:coluna_traj", "Pr(>Chisq)"]
      salvar_tabelas_paper(modelo_conc, "concentration", p_interacao_conc)
      if (p_interacao_conc < 0.05) {
        cat("Interaction is significant. Performing contrasts for BOTH interaction perspectives.\n")
        emm_conc_p1 <- emmeans(modelo_conc, specs = pairwise ~ coluna_traj | wave, adjust = "tukey"); df_emm_conc_p1 <- as.data.frame(emm_conc_p1$contrasts); df_emm_conc_p1$Significance <- ifelse(df_emm_conc_p1$p.value < alfa, "Significant", "Not Significant"); print(df_emm_conc_p1); write.csv(df_emm_conc_p1, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_wave_conc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
        emm_conc_p2 <- emmeans(modelo_conc, specs = pairwise ~ wave | coluna_traj, adjust = "tukey"); df_emm_conc_p2 <- as.data.frame(emm_conc_p2$contrasts); df_emm_conc_p2$Significance <- ifelse(df_emm_conc_p2$p.value < alfa, "Significant", "Not Significant"); print(df_emm_conc_p2); write.csv(df_emm_conc_p2, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_coluna_traj_conc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
      } else {
        cat("Interaction is not significant. Proceeding to analyze main effects with a Type II ANOVA.\n")
        anova_conc_type2 <- Anova(modelo_conc, type = "II"); df_anova_conc <- as.data.frame(anova_conc_type2); df_anova_conc$Significance <- ifelse(df_anova_conc$`Pr(>Chisq)` < alfa, "Significant", "Not Significant"); print(df_anova_conc); write.csv(df_anova_conc, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_anova_typeII_concentration_", tag_perc, "_", tag_transtorno, ".csv"))
        if (anova_conc_type2["wave", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'wave' is significant. Performing contrasts.\n\n"); emm_conc_wave <- emmeans(modelo_conc, specs = pairwise ~ wave, adjust = "tukey"); df_emm_conc_wave <- as.data.frame(emm_conc_wave$contrasts); df_emm_conc_wave$Significance <- ifelse(df_emm_conc_wave$p.value < alfa, "Significant", "Not Significant"); print(df_emm_conc_wave); write.csv(df_emm_conc_wave, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_wave_conc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
        if (anova_conc_type2["coluna_traj", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'coluna_traj' is significant. Performing contrasts.\n\n"); emm_conc <- emmeans(modelo_conc, specs = pairwise ~ coluna_traj, adjust = "tukey"); df_emm_conc <- as.data.frame(emm_conc$contrasts); df_emm_conc$Significance <- ifelse(df_emm_conc$p.value < alfa, "Significant", "Not Significant"); print(df_emm_conc); write.csv(df_emm_conc, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_coluna_traj_conc", tag_transtorno,".csv"), row.names = FALSE)}
        if (anova_conc_type2["sex", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'sex' is significant. Performing contrasts.\n\n"); emm_conc_sex <- emmeans(modelo_conc, specs = pairwise ~ sex, adjust = "tukey"); df_emm_conc_sex <- as.data.frame(emm_conc_sex$contrasts); df_emm_conc_sex$Significance <- ifelse(df_emm_conc_sex$p.value < alfa, "Significant", "Not Significant"); print(df_emm_conc_sex); write.csv(df_emm_conc_sex, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_sex_conc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
        if (anova_conc_type2["site", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'site' is significant. Performing contrasts.\n\n"); emm_conc_site <- emmeans(modelo_conc, specs = pairwise ~ site, adjust = "tukey"); df_emm_conc_site <- as.data.frame(emm_conc_site$contrasts); df_emm_conc_site$Significance <- ifelse(df_emm_conc_site$p.value < alfa, "Significant", "Not Significant"); print(df_emm_conc_site); write.csv(df_emm_conc_site, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_site_conc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
      }  
      cat("\n--- 2.4. Model Diagnostics (Concentration) ---\n")
      vif_df_conc <- as.data.frame(check_collinearity(modelo_conc_vif)); vif_df_conc$Interpretation <- ifelse(vif_df_conc$VIF >= 10, "High", ifelse(vif_df_conc$VIF >= 5, "Moderate", "Low"));
      cat("VIF:\n"); print(vif_df_conc); write.csv(vif_df_conc, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_vif_concentration_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE);
      
      # MODEL 3: EVs percentages
      cat("\n\n======================================================================\n"); cat("  ANALYSIS 3: percentage OF SMALL EVs \n"); cat("======================================================================\n\n")
      tem_disp_perc <- FALSE
      if (versao == "with_outliers" && tag_perc == "EV_PEQUENA" && tag_transtorno == "cross") { # exceção: dispformula ~ coluna_traj + site
        equacao_perc <- "glmmTMB(percentage_prop ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = logit), dispformula = ~ coluna_traj + site)"
        cat("--- 3.1. Fitting the Beta GLMM for percentage ---\n", "equacao: ", equacao_perc, "\n")
        modelo_perc_random <- tryCatch({glmmTMB(percentage_prop ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = "logit"), dispformula = ~ coluna_traj + site)}, warning = function(w) {cat("WARNING:\n", conditionMessage(w), "\n"); return(NULL)}, error = function(e) {cat("ERROR:\n", conditionMessage(e), "\n"); return(NULL)})
        modelo_perc_vif <- glmmTMB(percentage_prop ~ wave + coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = "logit"), dispformula = ~ coluna_traj + site)
        modelo_perc <- modelo_perc_random
        cat("\nVarrCorr:\n"); print(VarCorr(modelo_perc))
        perc_random_sem_disp <- glmmTMB(percentage_prop ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = "logit"))
        lrt_perc_disp <- anova(modelo_perc, perc_random_sem_disp)
        cat("\n LRT DISP \n"); print(lrt_perc_disp)
        tabela_global_lrt <- rbind(tabela_global_lrt, data.frame(
          Disorder = tag_transtorno, Percentage_threshold = tag_perc, Dependent_Variable = "Perc DISP", 
          LRT_p = round(lrt_perc_disp$`Pr(>Chisq)`[2], 4), 
          Decision = ifelse(lrt_perc_disp$`Pr(>Chisq)`[2] < 0.05, "Disp", "No disp")
        ))
        pasta_disp <- paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno)
        diagnostico_residuos(modelo_perc, file.path(pasta_disp, "com_disp"), paste0("perc_", tag_perc, "_", tag_transtorno))
        diagnostico_residuos(perc_random_sem_disp, file.path(pasta_disp, "sem_disp"), paste0("perc_", tag_perc, "_", tag_transtorno))
        write.csv(as.data.frame(lrt_perc_disp), file.path(pasta_disp, paste0("table_lrt_disp_perc_", tag_perc, "_", tag_transtorno, ".csv")))
        tem_disp_perc <- TRUE
      } else if (versao == "dil_1_100" && tag_perc == "EV_PEQUENA" && tag_transtorno == "dep") { # exceção: dispformula ~ coluna_traj
        equacao_perc <- "glmmTMB(percentage_prop ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = logit), dispformula = ~ coluna_traj)"
        cat("--- 3.1. Fitting the Beta GLMM for percentage ---\n", "equacao: ", equacao_perc, "\n")
        modelo_perc_random <- tryCatch({glmmTMB(percentage_prop ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = "logit"), dispformula = ~ coluna_traj)}, warning = function(w) {cat("WARNING:\n", conditionMessage(w), "\n"); return(NULL)}, error = function(e) {cat("ERROR:\n", conditionMessage(e), "\n"); return(NULL)})
        modelo_perc_vif <- glmmTMB(percentage_prop ~ wave + coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = "logit"), dispformula = ~ coluna_traj)
        modelo_perc <- modelo_perc_random
        cat("\nVarrCorr:\n"); print(VarCorr(modelo_perc))
        perc_random_sem_disp <- glmmTMB(percentage_prop ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = "logit"))
        lrt_perc_disp <- anova(modelo_perc, perc_random_sem_disp)
        cat("\n LRT DISP \n"); print(lrt_perc_disp)
        tabela_global_lrt <- rbind(tabela_global_lrt, data.frame(
          Disorder = tag_transtorno, Percentage_threshold = tag_perc, Dependent_Variable = "Perc DISP", 
          LRT_p = round(lrt_perc_disp$`Pr(>Chisq)`[2], 4), 
          Decision = ifelse(lrt_perc_disp$`Pr(>Chisq)`[2] < 0.05, "Disp", "No disp")
        ))
        pasta_disp <- paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno)
        diagnostico_residuos(modelo_perc, file.path(pasta_disp, "com_disp"), paste0("perc_", tag_perc, "_", tag_transtorno))
        diagnostico_residuos(perc_random_sem_disp, file.path(pasta_disp, "sem_disp"), paste0("perc_", tag_perc, "_", tag_transtorno))
        write.csv(as.data.frame(lrt_perc_disp), file.path(pasta_disp, paste0("table_lrt_disp_perc_", tag_perc, "_", tag_transtorno, ".csv")))
        tem_disp_perc <- TRUE
      }
      else {
        equacao_perc <- "glmmTMB(percentage_prop ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = logit))"
        cat("--- 3.1. Fitting the Beta GLMM for percentage ---\n", "equacao: ", equacao_perc, "\n")
        modelo_perc_random <- tryCatch({glmmTMB(percentage_prop ~ wave * coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = "logit"))}, warning = function(w) {cat("WARNING:\n", conditionMessage(w), "\n"); return(NULL)}, error = function(e) {cat("ERROR:\n", conditionMessage(e), "\n"); return(NULL)})
        modelo_perc_vif <- glmmTMB(percentage_prop ~ wave + coluna_traj + sex + site + bage + (1 | subjectid), data = nanosight_intersect, family = beta_family(link = "logit")) 
        modelo_perc <- modelo_perc_random
        cat("\nVarrCorr:\n"); print(VarCorr(modelo_perc))
        icc_perc <- icc(modelo_perc)
        cat("\nICC:\n"); print(icc_perc)
      }
      resultados_finais_aic_bic <- rbind(resultados_finais_aic_bic, data.frame(Variable = "Percentage", Model = "Beta", AIC =AIC(modelo_perc), BIC = BIC(modelo_perc)))
      cat("\n--- 3.2. ANOVA Table (Type III) for percentage ---\n")
      anova_perc_type3 <- Anova(modelo_perc, type = "III"); df_anova_perc3 <- as.data.frame(anova_perc_type3); df_anova_perc3$Significance <- ifelse(df_anova_perc3$`Pr(>Chisq)` < alfa, "Significant", "Not Significant"); print(df_anova_perc3); write.csv(df_anova_perc3, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_anova_typeIII_percentage_", tag_perc, "_", tag_transtorno, ".csv"))
      cat("\n--- 3.3. Conditional Pairwise Comparisons (percentage) ---\n")
      p_interacao_perc <- df_anova_perc3["wave:coluna_traj", "Pr(>Chisq)"]
      salvar_tabelas_paper(modelo_perc, "percentage", p_interacao_perc)
      if (p_interacao_perc < 0.05) {
        cat("Interaction is significant. Analyzing both perspectives.\n")
        emm_perc1 <- emmeans(modelo_perc, specs = pairwise ~ coluna_traj | wave, adjust = "tukey"); df_emm_perc1 <- as.data.frame(emm_perc1$contrasts); df_emm_perc1$Significance <- ifelse(df_emm_perc1$p.value < alfa, "Significant", "Not Significant"); print(df_emm_perc1); write.csv(df_emm_perc1, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_wave_perc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
        emm_perc2 <- emmeans(modelo_perc, specs = pairwise ~ wave | coluna_traj, adjust = "tukey"); df_emm_perc2 <- as.data.frame(emm_perc2$contrasts); df_emm_perc2$Significance <- ifelse(df_emm_perc2$p.value < alfa, "Significant", "Not Significant"); print(df_emm_perc2); write.csv(df_emm_perc2, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_coluna_traj_perc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
      } else {
        cat("Interaction is not significant. Analyzing main effects with a Type II ANOVA.\n")
        anova_perc_type2 <- Anova(modelo_perc, type = "II"); df_anova_perc2 <- as.data.frame(anova_perc_type2); df_anova_perc2$Significance <- ifelse(df_anova_perc2$`Pr(>Chisq)` < alfa, "Significant", "Not Significant"); print(df_anova_perc2); write.csv(df_anova_perc2, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_anova_typeII_percentage_", tag_perc, "_", tag_transtorno, ".csv"))
        if (df_anova_perc2["wave", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'wave' is significant. Performing contrasts.\n\n"); emm_perc_wave <- emmeans(modelo_perc, specs = pairwise ~ wave, adjust = "tukey"); df_emm_perc_wave <- as.data.frame(emm_perc_wave$contrasts); df_emm_perc_wave$Significance <- ifelse(df_emm_perc_wave$p.value < alfa, "Significant", "Not Significant"); print(df_emm_perc_wave); write.csv(df_emm_perc_wave, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_wave_percentage_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
        if (df_anova_perc2["coluna_traj", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'coluna_traj' is significant. Performing contrasts.\n\n");emm_perc <- emmeans(modelo_perc, specs = pairwise ~ coluna_traj, adjust = "tukey"); df_emm_perc <- as.data.frame(emm_perc$contrasts); df_emm_perc$Significance <- ifelse(df_emm_perc$p.value < alfa, "Significant", "Not Significant"); print(df_emm_perc); write.csv(df_emm_perc, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_coluna_traj_percentage_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
        if (anova_perc_type2["sex", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'sex' is significant. Performing contrasts.\n\n"); emm_perc_sex <- emmeans(modelo_perc, specs = pairwise ~ sex, adjust = "tukey"); df_emm_perc_sex <- as.data.frame(emm_perc_sex$contrasts); df_emm_perc_sex$Significance <- ifelse(df_emm_perc_sex$p.value < alfa, "Significant", "Not Significant"); print(df_emm_perc_sex); write.csv(df_emm_perc_sex, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_sex_perc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
        if (anova_perc_type2["site", "Pr(>Chisq)"] < 0.05) {cat("\n Main effect of 'site' is significant. Performing contrasts.\n\n"); emm_perc_site <- emmeans(modelo_perc, specs = pairwise ~ site, adjust = "tukey"); df_emm_perc_site <- as.data.frame(emm_perc_site$contrasts); df_emm_perc_site$Significance <- ifelse(df_emm_perc_site$p.value < alfa, "Significant", "Not Significant"); print(df_emm_perc_site); write.csv(df_emm_perc_site, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_contrasts_site_perc_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE) }
      }
      cat("\n--- 3.4. Model Diagnostics (percentage) ---\n")
      cat("Assessing VIF on a model without the interaction term to prevent artificial inflation:\n")
      vif_df_perc <- as.data.frame(check_collinearity(modelo_perc_vif)); vif_df_perc$Interpretation <- ifelse(vif_df_perc$VIF >= 10, "High", ifelse(vif_df_perc$VIF >= 5, "Moderate", "Low"));
      cat("VIF:\n"); print(vif_df_perc); write.csv(vif_df_perc, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_vif_percentage_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
      # Diagnóstico de resíduos: fica sempre em com_disp/ e sem_disp/ (nunca na pasta principal).
      # Modelos com dispformula já geraram as duas versões junto do LRT; os sem dispformula vão para sem_disp/.
      pasta_combo <- paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno)
      if (!tem_disp_size) diagnostico_residuos(modelo_size, file.path(pasta_combo, "sem_disp"), paste0("size_", tag_perc, "_", tag_transtorno))
      if (!tem_disp_conc) diagnostico_residuos(modelo_conc, file.path(pasta_combo, "sem_disp"), paste0("conc_", tag_perc, "_", tag_transtorno))
      if (!tem_disp_perc) diagnostico_residuos(modelo_perc, file.path(pasta_combo, "sem_disp"), paste0("perc_", tag_perc, "_", tag_transtorno))
      # Guarda os resultados desta combinação para a comparação com a principal (tabela_comparacao_principal.csv)
      tabela_resultados <- rbind(tabela_resultados, data.frame(Versao = versao, Combinacao = paste(tag_perc, tag_transtorno),
                                                               rbind(resultados_modelo(modelo_size, "size"), resultados_modelo(modelo_conc, "concentration"), resultados_modelo(modelo_perc, "percentage"))))
      #AIC/BIC
      cat("\n\n=========================================================\n"); cat("  SUMMARY TABLE:AIC/BIC OF FINAL MODELS\n"); cat("=========================================================\n\n")
      print(resultados_finais_aic_bic)
      write.csv2(resultados_finais_aic_bic, paste0(pasta_saida, "/", tag_perc, "_", tag_transtorno, "/table_summary_aic_bic_final_", tag_perc, "_", tag_transtorno, ".csv"), row.names = FALSE)
      #LRT
      write.csv2(tabela_global_lrt, file.path(pasta_saida, "tabela_global_lrt.csv"), row.names = F, quote = F)
    }, finally = {
      # LOG
      cat("\n\n### FIM DO LOG DE ANÁLISE ###\n")
      cat("Todos os resultados foram salvos no diretório", pasta_saida, "\n")
      cat("O log completo desta sessão foi salvo em:", log_file_name, "\n")
      sink(type = "message")
      while(sink.number() > 0) sink()
      if(exists("con")) close(con)
    }
    )}
} # fim do loop de versões

# COMPARAÇÃO DAS ANÁLISES DE SENSIBILIDADE COM A PRINCIPAL
# Uma linha por versão de sensibilidade x combinação x desfecho x efeito, com estimativa e p das duas análises e:
#   Concorda_significancia            p < 0.05 nas duas, ou p >= 0.05 nas duas
#   Concorda_direcao                  estimativa com o mesmo sinal nas duas (testes globais não têm direção);
#                                     "Não, mas não é significativo" = sinal trocado, mas p >= 0.05 nas duas
#   Concorda_significancia_e_direcao  as duas coisas (nos testes globais, só a significância); mesmo
#                                     "Não, mas não é significativo" quando a única diferença é essa troca de sinal
# A tabela mostra todos os efeitos. Quais são interpretados segue o script: com interação significativa, os contrastes
# dentro de cada onda; sem interação, a trajetória (Type II) e os contrastes na média das ondas.
# NA = o modelo de uma das versões não rodou nessa combinação.
principal <- subset(tabela_resultados, Versao == "principal", select = -Versao)
comparacao <- merge(subset(tabela_resultados, Versao != "principal"), principal, by = c("Combinacao", "Desfecho", "Efeito"),
                    suffixes = c("_sensibilidade", "_principal"), all.x = TRUE)
global <- comparacao$Efeito %in% c("Interação wave:trajetória (Type III)", "Trajetória (Type II)")
ns_nas_duas <- comparacao$p_principal >= 0.05 & comparacao$p_sensibilidade >= 0.05
comparacao$Concorda_significancia <- ifelse((comparacao$p_principal < 0.05) == (comparacao$p_sensibilidade < 0.05), "Sim", "Não")
comparacao$Concorda_direcao <- ifelse(global, "Não se aplica (teste global)",
                                      ifelse(sign(comparacao$Estimativa_link_principal) == sign(comparacao$Estimativa_link_sensibilidade), "Sim",
                                             ifelse(ns_nas_duas, "Não, mas não é significativo", "Não")))
comparacao$Concorda_significancia_e_direcao <- ifelse(global, comparacao$Concorda_significancia,
                                                      ifelse(comparacao$Concorda_significancia == "Sim" & comparacao$Concorda_direcao == "Sim", "Sim",
                                                             ifelse(comparacao$Concorda_direcao == "Não, mas não é significativo", "Não, mas não é significativo", "Não")))
comparacao <- comparacao[order(comparacao$Versao, comparacao$Combinacao, comparacao$Desfecho, comparacao$Ordem_sensibilidade),
                         c("Versao", "Combinacao", "Desfecho", "Efeito", "Estimativa_principal", "Estimativa_sensibilidade",
                           "p_principal", "p_sensibilidade", "Concorda_significancia", "Concorda_direcao", "Concorda_significancia_e_direcao")]
colunas_num <- c("Estimativa_principal", "Estimativa_sensibilidade", "p_principal", "p_sensibilidade")
comparacao[, colunas_num] <- round(comparacao[, colunas_num], 4)
print(comparacao)
write.csv2(comparacao, file.path(pasta_raiz, "tabela_comparacao_principal.csv"), row.names = FALSE)
