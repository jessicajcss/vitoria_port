library(readxl)
library(psych)

PCA_VIX_OUT <- read_excel("~/ISABELLE/MESTRADO PPGEA/Projeto/Dados do projeto/ANALISEPM/Julia/PCA_VIX_OUT.xlsx")
APCA_VIX_OUT <- read_excel("~/ISABELLE/MESTRADO PPGEA/Projeto/Dados do projeto/ANALISEPM/Julia/APCA_VIX_OUT.xlsx")

#PCA> Removendo o 085, 088, 238, 244
#outliers
boxplot(PCA_VIX_OUT [c(2:15)])
# put the data into a matrix of correlations
PCA_VIX_matrix <- cor(PCA_VIX_OUT [c(2:17)])

# print out the correlation matrix but ask for numbers to 2 decimal places
round(PCA_VIX_matrix,2)

View(PCA_VIX_OUT)

# bartlett test - want a small p value here to indicate correlation matrix not zeros
cortest.bartlett(PCA_VIX_OUT [c(2:17)])

# unable to calculate the kmo - see field 2012 p776
KMO(PCA_VIX_OUT [c(2:17)])

# the above output is slight more like that of SPSS
# to obtain factor scores
# the for PCA we just add scores = true
model_vix3a <- principal(PCA_VIX_OUT[c(2:17)], nfactors = 5, rotate = "varimax", scores = TRUE)
plot(model_vix3a$values, type = "b")
model_vix3a
print.psych(model_vix3a, cut = 0.3 , sort = TRUE)

###### to print out all the scores:
model_vix3a$scores

KMO(APCA_VIX_OUT[c(2:17)])

plot(model_vix3a$values, type = "b")

View(APCA_VIX_OUT)

# PCA
model_vix3APCA <- principal(APCA_VIX_OUT [c(2:17)], nfactors = 5, rotate = "varimax", scores = TRUE)
model_vix3APCA$scores
print.psych(model_vix3APCA, cut = 0.3 , sort = TRUE)

# Criar cópia do PCA
pca3 <- model_vix3APCA

# Arredondar loadings
pca3$loadings <- round(model_vix3APCA$loadings[,], 3)

# Arredondar demais elementos
pca3$values       <- round(model_vix3APCA$values, 3)
pca3$communality  <- round(model_vix3APCA$communality, 3)
pca3$uniqueness   <- round(model_vix3APCA$uniqueness, 3)
pca3$complexity   <- round(model_vix3APCA$complexity, 3)
pca3$scores       <- round(model_vix3APCA$scores, 3)

# IMPRIMIR O PCA COM 3 CASAS
print.psych(pca3, sort = TRUE, digits = 3)

FS <- model_vix3APCA$scores

AF <- apply(FS, 2, function(x) x - min(x))
AF <- as.data.frame(AF)

mass <- APCA_VIX_OUT$Massa

source_contrib <- sapply(AF, function(f) {
  model <- lm(mass ~ f)          # regressão simples
  coef(model)[2] * f             # contribuição da fonte em µg/m³
})

source_contrib <- as.data.frame(source_contrib)

mean_contrib <- colMeans(source_contrib)
mean_contrib

percent_contrib <- 100 * mean_contrib / mean(mass)
percent_contrib

# Massa explicada
massa_explicada <- sum(mean_contrib)

# Massa real média
massa_real <- mean(mass)

# Massa não explicada
massa_nao_explicada <- massa_real - massa_explicada

# Percentuais
percent_explicado <- 100 * massa_explicada / massa_real
percent_nao_explicado <- 100 * massa_nao_explicada / massa_real

Tabela4 <- data.frame(
  Fonte = names(mean_contrib),
  Contrib_ug_m3 = round(mean_contrib, 2),
  Percentual = round(percent_contrib, 1))

# Adicionar massa explicada
Tabela4 <- rbind(
  Tabela4,
  data.frame(
    Fonte = "Explained (sum of sources)",
    Contrib_ug_m3 = round(massa_explicada, 2),
    Percentual = round(percent_explicado, 1)))

# Adicionar massa não explicada
Tabela4 <- rbind(
  Tabela4,
  data.frame(
    Fonte = "Unexplained",
    Contrib_ug_m3 = round(massa_nao_explicada, 2),
    Percentual = round(percent_nao_explicado, 1)))

Tabela4


# VALIDAÇÃO DO MODELO (R²)
# modelo global com todos os fatores
model_global_out <- lm(mass ~ ., data = as.data.frame(FS))

# R²
R2_out <- summary(model_global_out)$r.squared
R2_adj_out <- summary(model_global_out)$adj.r.squared

# validação alternativa
pred_out <- predict(model_global_out)
R2_manual_out <- cor(mass, pred_out)^2

# adicionar na tabela
Tabela4 <- rbind(
  Tabela4,
  data.frame(
    Fonte = "R2",
    Contrib_ug_m3 = NA,
    Percentual = round(R2_out * 100, 1)))

# visualizar
Tabela4
R2_out
R2_adj_out
R2_manual_out

#####################################
#INDOOR

PCA_VIX_IN <- read_excel("~/ISABELLE/MESTRADO PPGEA/Projeto/Dados do projeto/ANALISEPM/Julia/PCA_VIX_IN.xlsx")
APCA_VIX_IN <- read_excel("~/ISABELLE/MESTRADO PPGEA/Projeto/Dados do projeto/ANALISEPM/Julia/APCA_VIX_IN.xlsx")

#PCA> REMOVENDO VIX-143, VIX-261 E VIX-271
#outliers
boxplot(PCA_VIX_IN [c(2:17)])

# put the data into a matrix of correlations
PCA_VIX_matrixIN <- cor(PCA_VIX_IN [c(2:17)])

# print out the correlation matrix but ask for numbers to 2 decimal places
round(PCA_VIX_matrix,2)

View(PCA_VIX_IN)

#(A) Outliers univariados por elemento
data_in <- PCA_VIX_IN[, 2:17]

# Função para marcar outliers
find_outliers <- function(x) {
  b <- boxplot.stats(x)$out
  which(x %in% b)
}

out_uni <- unique(unlist(apply(data_in, 2, find_outliers)))
out_uni

# quantos elementos cada amostra foi outlier
out_table <- apply(data_in, 2, find_outliers)

# transformar em vetor com repetições
out_all <- unlist(out_table)

# contagem por amostra
tab <- table(out_all)
tab

out_final <- as.numeric(names(tab[tab >= 3]))
out_final

# bartlett test - want a small p value here to indicate correlation matrix not zeros
cortest.bartlett(PCA_VIX_IN [c(2:17)])

# unable to calculate the kmo - see field 2012 p776
KMO(PCA_VIX_IN [c(2:17)])

#the above output is slight more like that of SPSS
# to obtain factor scores
# the for PCA we just add scores = true
model_vix3b <- principal(PCA_VIX_IN[c(2:5, 8:12, 14:17)], nfactors = 5, rotate = "varimax", scores = TRUE)
plot(model_vix3b$values, type = "b")
model_vix3b
print.psych(model_vix3b, cut = 0.3 , sort = TRUE)

###### to print out all the scores:
model_vix3a$scores

plot(model_vix3b$values, type = "b")

model_vix3bAPCA <- principal(APCA_VIX_IN [c(2:5, 8:12, 14:17)], nfactors = 5, rotate = "varimax", scores = TRUE)
model_vix3bAPCA$scores
model_vix3bAPCA

# Criar cópia arredondada
pca_in_apca_3 <- model_vix3bAPCA

pca_in_apca_3$loadings    <- round(model_vix3bAPCA$loadings[,], 3)
pca_in_apca_3$values      <- round(model_vix3bAPCA$values, 3)
pca_in_apca_3$communality <- round(model_vix3bAPCA$communality, 3)
pca_in_apca_3$uniqueness  <- round(model_vix3bAPCA$uniqueness, 3)
pca_in_apca_3$complexity  <- round(model_vix3bAPCA$complexity, 3)
pca_in_apca_3$scores      <- round(model_vix3bAPCA$scores, 3)

# imprimir com 3 casas
print.psych(pca_in_apca_3, cut = 0.3, sort = TRUE, digits = 3)
print.psych(pca_in_apca_3, sort = TRUE, digits = 3)

##### contribuições #####
FS_in <- model_vix3bAPCA$scores

AF_in <- apply(FS_in, 2, function(x) x - min(x))
AF_in <- as.data.frame(AF_in)

mass_in <- APCA_VIX_IN$`Massa`

source_contrib_in <- sapply(AF_in, function(f) {
  model <- lm(mass_in ~ f)
  coef(model)[2] * f    # gera contribuições em µg/m3 por amostra
})

source_contrib_in <- as.data.frame(source_contrib_in)

mean_contrib_in <- colMeans(source_contrib_in)
mean_contrib_in

percent_contrib_in <- 100 * mean_contrib_in / mean(mass_in)
percent_contrib_in

massa_explicada <- sum(mean_contrib_in)
massa_real <- mean(mass_in)
massa_nao_explicada <- massa_real - massa_explicada

percent_explicado <- 100 * massa_explicada / massa_real
percent_nao_explicado <- 100 * massa_nao_explicada / massa_real

Tabela_IN_final <- data.frame(
  Fonte = paste("Fator", 1:length(mean_contrib_in)),
  Contrib_ug_m3 = round(mean_contrib_in, 3),
  Percentual = round(percent_contrib_in, 1))

# Linha de massa explicada
Tabela_IN_final <- rbind(
  Tabela_IN_final,
  data.frame(
    Fonte = "Explained (somatório dos fatores)",
    Contrib_ug_m3 = round(massa_explicada, 3),
    Percentual = round(percent_explicado, 1)))

# Linha de massa não explicada
Tabela_IN_final <- rbind(
  Tabela_IN_final,
  data.frame(
    Fonte = "Unexplained",
    Contrib_ug_m3 = round(massa_nao_explicada, 3),
    Percentual = round(percent_nao_explicado, 1)))

Tabela_IN_final

#Regressão conjunta com restrição não-negativa (nnls)
# instalar pacote 
library(nnls)

# AF_in : data.frame ou matrix (n x k) com AF (valores >= 0)
# mass_in : vetor (n) com PM2.5 medido

# converter para matrix
AF_mat <- as.matrix(AF_in)
mass_vec <- as.numeric(mass_in)

# Ajuste NNLS: mass = AF %*% beta  (sem intercepto)
fit_nnls <- nnls(AF_mat, mass_vec)
beta_nnls <- coef(fit_nnls)   # coeficientes não-negativos (k)

# Contribuições por amostra (µg/m3)
contrib_nnls <- AF_mat %*% beta_nnls   # n x 1? -> se vários fatores, é n x 1? 
# Observação: nnls retorna betas para explicar mass como combinação linear das colunas de AF.
# Para obter contribuição por fonte: cada fonte_k contribui AF[,k] * beta_k
contrib_by_source <- sweep(AF_mat, 2, beta_nnls, FUN = "*")  # n x k matrix

# conferir: soma por linha deve aproximar mass_vec
row_sums <- rowSums(contrib_by_source)
cbind(mass = mass_vec, estimated_sum = row_sums)[1:6,]  # visualização

# médias por fonte e percentuais
mean_contrib_nnls <- colMeans(contrib_by_source)
percent_contrib_nnls <- 100 * mean_contrib_nnls / mean(mass_vec)

Tabela_IN_nnls <- data.frame(
  Fonte = paste0("Fator ", seq_along(mean_contrib_nnls)),
  Contrib_ug_m3 = round(mean_contrib_nnls, 2),
  Percentual = round(percent_contrib_nnls, 1),
  Beta = round(beta_nnls, 4))

Tabela_IN_nnls


# VALIDAÇÃO DO MODELO (R²)

# modelo global com todos os fatores
model_global_in <- lm(mass_in ~ ., data = as.data.frame(FS_in))

# R²
R2_in <- summary(model_global_in)$r.squared
R2_adj_in <- summary(model_global_in)$adj.r.squared

# validação alternativa
pred_in <- predict(model_global_in)
R2_manual_in <- cor(mass_in, pred_in)^2

# adicionar na tabela final
Tabela_IN_final <- rbind(
  Tabela_IN_final,
  data.frame(
    Fonte = "R2",
    Contrib_ug_m3 = NA,
    Percentual = round(R2_in * 100, 1)))

# visualizar
Tabela_IN_final
R2_in
R2_adj_in
R2_manual_in


### BOOTSTRAP – ESTABILIDADE DOS FATORES
library(psych)

boot_pca_corrected <- function(data, target_loadings, nfactors = 5, nboot = 1000, cutoff = 0.5) {
  
  retention_count <- matrix(0, nrow = ncol(data), ncol = nfactors)
  
  for (i in 1:nboot) {
    
    idx <- sample(1:nrow(data), replace = TRUE)
    boot_model <- principal(data[idx, ], nfactors = nfactors, rotate = "varimax")
    
    # matriz de congruência
    congr <- factor.congruence(target_loadings, boot_model$loadings)
    
    # alinhamento correto (colunas = bootstrap)
    reorder_idx <- apply(congr, 2, which.max)
    
    # reordenar fatores
    aligned_loadings <- boot_model$loadings[, reorder_idx]
    
    # corrigir sinal (flip de sinal)
    for (j in 1:nfactors) {
      if (cor(target_loadings[, j], aligned_loadings[, j]) < 0) {
        aligned_loadings[, j] <- -aligned_loadings[, j]}}
    
    # contagem
    retention_count <- retention_count + (abs(aligned_loadings) > cutoff)}
  
  retention <- (retention_count / nboot) * 100
  
  rownames(retention) <- colnames(data)
  colnames(retention) <- paste0("RC", 1:nfactors)
  
  return(round(retention, 1))
}

#OUTDOOR
data_out <- APCA_VIX_OUT[c(2:10,12:15)]
target_out <- model_vix3APCA$loadings

retention_out_corrected <- boot_pca_corrected(data_out, target_out)

retention_out_corrected

#INDOOR
data_in <- APCA_VIX_IN[c(2:5, 8:12, 14:17)]
target_in <- model_vix3bAPCA$loadings

retention_in_corrected <- boot_pca_corrected(data_in, target_in)

retention_in_corrected
