setwd ("C:/Users/Belle/Documents/Belle - Nanosight/dados_raw")
bhrc_treatment_subjectid <- readRDS("bhrc_treatment_subjectid.rds")
nanosight_intersect_ev_pequena_dep <- read.csv("nanosight_intersect_ev_pequena_dep.csv")

##Selecionar as colunas da nanosight_intersect_dep que importam pq estava dando erro no join
nanosight_intersect_ev_pequena_dep_reduzido <- nanosight_intersect_dep %>%
  select(id_sample, concentracao_real, tamanho_mean_average, EV_pequenas_porcentagem, subjectid, wave, sex, bage, site, Trajetoria, dcany, dcmadep, dcgena, dcanyhk, grupo_analise_dep)

library(dplyr)

#Juntando as tabelas
bhrc_treatment_subjectid <- bhrc_treatment_subjectid %>%
  mutate(redcap_event_name = case_when(
    redcap_event_name == "wave0_arm_1" ~ "t0",
    redcap_event_name == "wave1_arm_1" ~ "t1",
    redcap_event_name == "wave2_arm_1" ~ "t2"
  ))
bhrc_treatment_subjectid <- bhrc_treatment_subjectid %>% rename(wave = redcap_event_name) # Renomear 'antigo' para 'novo'
nanosight_treatment_subjectid <- left_join(nanosight_intersect_ev_pequena_dep_reduzido, bhrc_treatment_subjectid, by = c("subjectid", "wave"))

#Filtrar somente os pacientes que fizeram uso de medicaçao
nanosight_treatment_filtrada_lifetime <- nanosight_treatment_subjectid %>% filter(med_lifetime == 1)
nanosight_treatment_filtrada_current <- nanosight_treatment_subjectid %>% filter(med_current == 1)

#WRITE CSV
write.csv(nanosight_treatment_filtrada_lifetime, "nanosight_treatment_filtrada_lifetime.csv", row.names = F, quote = F)
write.csv(nanosight_treatment_filtrada_current, "nanosight_treatment_filtrada_current.csv", row.names = F, quote = F)
