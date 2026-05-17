# Scripts Estatísticos — Paper Lana et al. (ENVPOL v5)

**Paper:** Indoor Accumulation of Port-Emitted PM2.5 in Tropical Residences Near the Tubarão Iron Ore Complex, Brazil: Source Apportionment and Health Risk Assessment

**Autores:** J.M. Lana, I.O. Silva, C.I. Yamamoto, J.C.Santos-Silva, L.R. Rover, A.F.L. Godoi, T. Pauliquevis, Y.S. Tadano, R.H.M. Godoi

**Versão:** v5 (maio 2026)

---

## Estrutura dos scripts (15 módulos)

| # | Script | Análise | Tabela/Figura |
|---|--------|---------|---------------|
| 00 | `00_setup.R` | Instalação de pacotes + paths | — |
| 01 | `01_data_load.R` | Carregamento e preparação | — |
| 02 | `02_descriptive_stats.R` | Estatísticas descritivas (n, mean, SD, mediana, IQR) | Table 1 |
| 03 | `03_paired_tests.R` | Shapiro-Wilk, Wilcoxon pareado, t-test, rank-biserial r, Spearman I/O | Sec 3.1 |
| 04 | `04_ear_analysis.R` | Elevated Accumulation Ratio (mediana, mean, geomean, %>1) | Sec 3.1, 3.4 |
| 05 | `05_enrichment_factor.R` | Enrichment Factor (Si reference, UCC normalization) | Table 2 |
| 06 | `06_apca_outdoor.R` | PCA Varimax + APCS regression (outdoor, n=43) | Table S3, Table 3 |
| 07 | `07_apca_indoor.R` | PCA Varimax + APCS regression (indoor, n=38) | Table S4, Table 3 |
| 08 | `08_apca_bootstrap.R` | Bootstrap Procrustes (1000 iter) — estabilidade de fatores | Sec 2.5 |
| 09 | `09_fe_si_decoupling.R` | Fe/Si: Mann-Whitney, Wilcoxon vs UCC, Spearman ρ | Table S5, Sec 3.3 |
| 10 | `10_health_risk_deterministic.R` | HQ, HI, ELCR (USEPA framework) | Table 4 |
| 11 | `11_health_risk_montecarlo.R` | Monte Carlo (10K iter): HQ, ELCR P5–P95 | Table S6, Sec 3.5 |
| 12 | `12_openair_plots.R` | windRose, polarPlot, percentileRose, polarFreq | Fig 1B, 4, 5, S1, S2, S4, S5 |
| 13 | `13_precipitation_analysis.R` | Spearman PM2.5 vs chuva, Kruskal-Wallis por classes | Sec 3.1, Fig 7 |
| 14 | `14_sensitivity_analysis.R` | HI sob normalização temporal 24h/24h | Sec 3.5 |

---

## Como executar

```bash
cd /Users/lucasrover/paper-julia-revisao/scripts_v5

# Instalar pacotes (uma vez)
Rscript 00_setup.R

# Rodar tudo em sequência
Rscript 01_data_load.R
Rscript 02_descriptive_stats.R
Rscript 03_paired_tests.R
Rscript 04_ear_analysis.R
Rscript 05_enrichment_factor.R
Rscript 06_apca_outdoor.R
Rscript 07_apca_indoor.R
Rscript 08_apca_bootstrap.R
Rscript 09_fe_si_decoupling.R
Rscript 10_health_risk_deterministic.R
Rscript 11_health_risk_montecarlo.R
Rscript 12_openair_plots.R
Rscript 13_precipitation_analysis.R
Rscript 14_sensitivity_analysis.R
```

Ou em batch:

```bash
for s in 0*_*.R 1*_*.R; do echo "=== $s ==="; Rscript "$s"; done
```

---

## Dados necessários

Os scripts esperam dois arquivos Excel em `/Users/lucasrover/Downloads/`:

1. `1. Dados Experimentais Organizados 24_03.xlsx`
   - Aba `Dados massa e BC`: PM2.5 + BC pareados (outdoor/indoor)
   - Aba `Elementos`: matriz EDXRF (concentrações elementares)

2. `DADOS DE METEOROLOGIA ELEMENTOS - para rosa e concentração.xlsx`
   - Aba `Meteorologia`: timestamp horário, ws (m/s), wd (°)

Outputs são gravados em `/Users/lucasrover/paper-julia-revisao/output_v5/`.

---

## Reprodutibilidade

- **R version:** 4.5.2 (R Core Team 2025)
- **Random seed:** 42 (Monte Carlo, bootstrap)
- **Pacotes-chave:** `openair` (Carslaw & Ropkins 2012), `psych` (Revelle), `vegan` (Procrustes), `EnvStats`, `mc2d`

Cada script salva resultados em JSON estruturado em `output_v5/json/` para auditabilidade e versionamento.
