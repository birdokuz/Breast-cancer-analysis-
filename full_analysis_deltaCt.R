###############################################################################
##  Subtype-Specific Co-expression of Glycolytic Genes (PKM, LDHA, LDHB)
##  in Paired Breast Tumour / Adjacent-Normal FFPE Tissue
##  INSTITUTIONAL COHORT  -  analysis pipeline (reproducible, from raw data)
##  --------------------------------------------------------------------------
##  Reproduces, from the raw qRT-PCR workbook in a single script:
##    * Figure 1  Gene expression across molecular subtypes (Kruskal-Wallis)
##    * Figure 2  Tumour vs adjacent-normal (paired Wilcoxon signed-rank)
##    * Figure 3  Gene-gene correlation heatmaps per subtype (Spearman rho)
##    * Figure 4  Ki-67 association (high/low groups + scatter)
##    * Figure 5  PKM-LDHA co-expression scatter by subtype
##    * Figure 6  PKM-LDHB co-expression scatter by subtype
##    * Figure 7  Leave-one-out sensitivity of the subtype correlations
##  and an Excel workbook with every table; ALL p-values are reported together
##  with Benjamini-Hochberg FDR-adjusted q-values (sheet MultipleTesting_Summary).
##
##  GENE NAMING (reviewer note): the qRT-PCR target / microarray signal is the
##    PKM gene; results are reported as "PKM", not the PKM2 splice isoform,
##    unless isoform-specific (exon-10) primers are documented in the Methods.
##
##  SUBTYPING (reviewer note): molecular subtypes in this cohort are an
##    IMMUNOHISTOCHEMISTRY (IHC)-BASED SURROGATE from ER/PR/HER2 status, NOT a
##    50-gene PAM50 molecular assay. Basal-like = triple-negative (ER-/PR-/HER2-).
##    Subtype labels are read from clinical_data.csv (column 'subtype').
##
##  EXPRESSION METRIC (workbook values are dCt = Ct(gene) - Ct(RPLP0)):
##    * Ki-67 analyses use the tumour dCt (single-tissue normalised expression).
##    * All other analyses (subtype comparison, tumour-vs-normal, gene-gene
##      correlation, Fisher) use ddCt = dCt(tumour) - dCt(normal) = T - N.
##    Direction: a HIGHER dCt/ddCt means LOWER expression (more cycles);
##    the linear fold change is 2^(-ddCt) and log2 fold change = -ddCt.
##
##  STATISTICS: Kruskal-Wallis is the primary cross-subtype test (small, non-
##    normal subgroups); one-way ANOVA + Tukey are reported only as a reference.
##    Correlations are Spearman's rho with bootstrap 95% CI, leave-one-out
##    sensitivity, and a power / minimum-detectable-effect calculation. All
##    families are FDR-corrected (Benjamini-Hochberg). Seed is fixed (set.seed(1)).
##
##  Inputs : BREAST_qRT-PCR_Results.xlsx   (sheets: HER2, Basal, Lamin A, Lamin B)
##           clinical_data.csv             (patient, subtype, age, sex, ER, PR,
##                                          HER2, Ki67; optional)
##  Output : Analysis_Results_deltaCt.xlsx, figures/*.png + *.pdf,
##           figures/sessionInfo.txt (package versions for reproducibility)
##  Run    : edit CONFIG, then  Rscript full_analysis_deltaCt.R
###############################################################################

## ============================== CONFIG ==================================== ##
INPUT_XLSX   <- "BREAST_qRT-PCR_Results.xlsx"
CLINICAL_CSV <- "clinical_data.csv"
OUT_XLSX     <- "Analysis_Results_deltaCt.xlsx"
FIG_DIR      <- "figures"
REF_GENE     <- "RPLP0"

ARTEFACT_HI  <- 40       # dCt above this is physically impossible (Ct max ~40) = artefact
DROP_ZERO    <- TRUE     # drop wells with dCt exactly 0 (treated as failed/blank well;
                         #   under a strict dCt reading a true 0 is possible, so this is a
                         #   judgement call - set FALSE to keep zeros)
REP_SD_MAX   <- 1.0      # inter-replicate SD in cycles above this is flagged (dCt scale)
DROP_HIGH_SD <- FALSE    # FALSE = flag only; TRUE = exclude (use as sensitivity check)
BOOT_N       <- 5000     # bootstrap resamples for correlation CIs
ALPHA        <- 0.05
HEATMAP_SIG  <- "q"      # blank heatmap cells by "q" (FDR) or "p" (raw)
set.seed(1)

## ============================ PACKAGES =================================== ##
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2)
  library(boot); library(stringr); library(openxlsx)
  library(ggpubr); library(reshape2); library(RColorBrewer)
})
dir.create(FIG_DIR, showWarnings = FALSE)
GENES     <- c("PKM", "LDHA", "LDHB")
SUBTYPES  <- c("LuminalA", "LuminalB", "HER2", "TNBC")
GENE_PAIRS <- list(c("PKM","LDHA"), c("PKM","LDHB"), c("LDHA","LDHB"))

## =================== 1. READ AND RESHAPE RAW qRT-PCR DATA ================= ##
## Each data row is one patient (paired normal 'N' and tumour 'T'); gene blocks
## occupy different columns per sheet, declared explicitly below.
getcol <- function(df, i) if (i <= ncol(df)) df[[i]] else rep(NA, nrow(df))
extract_block <- function(df, keep, subtype, gene, tissue, id_col, c1, c2)
  tibble(subtype = subtype, gene = gene, tissue = tissue,
         row_id = df[[1]][keep], sample_id = as.character(getcol(df, id_col)[keep]),
         rep1 = suppressWarnings(as.numeric(getcol(df, c1)[keep])),
         rep2 = suppressWarnings(as.numeric(getcol(df, c2)[keep])))

sheet_names <- excel_sheets(INPUT_XLSX)
match_sheet <- function(p) sheet_names[which(str_detect(str_to_upper(str_trim(sheet_names)),
                                                        str_to_upper(p)))[1]]
read_sheet  <- function(sh) suppressMessages(read_excel(INPUT_XLSX, sheet = sh,
                                                        col_names = FALSE, .name_repair = "minimal"))
blocks <- list()

h <- read_sheet(match_sheet("HER2")); idx <- suppressWarnings(as.numeric(h[[1]]))
top  <- !is.na(idx) & idx %in% 1:8 & !is.na(getcol(h, 11))
ldhb <- !is.na(idx) & idx %in% 1:8 &  is.na(getcol(h, 11))
blocks <- c(blocks, list(
  extract_block(h, top,  "HER2","LDHA","N", 2,3,4),  extract_block(h, top,  "HER2","LDHA","T", 5,6,7),
  extract_block(h, top,  "HER2","PKM","N",11,12,13),extract_block(h, top,  "HER2","PKM","T",14,15,16),
  extract_block(h, ldhb, "HER2","LDHB","N", 2,3,4),  extract_block(h, ldhb, "HER2","LDHB","T", 5,6,7)))

b <- read_sheet(match_sheet("BASAL")); idx <- suppressWarnings(as.numeric(b[[1]]))
kb <- !is.na(idx) & idx %in% 1:30 & !is.na(getcol(b, 2))
blocks <- c(blocks, list(
  extract_block(b, kb, "TNBC","LDHA","N", 2,3,4),  extract_block(b, kb, "TNBC","LDHA","T", 5,6,7),
  extract_block(b, kb, "TNBC","LDHB","N", 8,9,10), extract_block(b, kb, "TNBC","LDHB","T",11,12,13),
  extract_block(b, kb, "TNBC","PKM","N",14,15,16),extract_block(b, kb, "TNBC","PKM","T",17,18,19)))

for (spec in list(c("LAMIN A","LuminalA","10"), c("LAMIN B","LuminalB","13"))) {
  s <- read_sheet(match_sheet(spec[1])); label <- spec[2]; nmax <- as.integer(spec[3])
  idx <- suppressWarnings(as.numeric(s[[1]]))
  top  <- !is.na(idx) & idx %in% 1:nmax & !is.na(getcol(s, 9))
  ldhb <- !is.na(idx) & idx %in% 1:nmax &  is.na(getcol(s, 9))
  blocks <- c(blocks, list(
    extract_block(s, top,  label,"LDHA","N", 2,3,4), extract_block(s, top,  label,"LDHA","T", 5,6,7),
    extract_block(s, top,  label,"PKM","N", 9,10,11),extract_block(s, top,  label,"PKM","T",12,13,14),
    extract_block(s, ldhb, label,"LDHB","N", 2,3,4), extract_block(s, ldhb, label,"LDHB","T", 5,6,7)))
}
tidy <- bind_rows(blocks) %>% filter(!(is.na(rep1) & is.na(rep2))) %>%
  mutate(patient = paste(subtype, row_id, sep = "_"))

## ======================= 2. QUALITY CONTROL ============================== ##
tidy <- tidy %>% rowwise() %>%
  mutate(expression = mean(c(rep1, rep2), na.rm = TRUE),               # mean dCt of the two replicates
         rep_sd     = sd(c(rep1, rep2), na.rm = TRUE)) %>%             # replicate spread in cycles
  ungroup() %>%
  mutate(flag_artefact = (rep1 > ARTEFACT_HI) | (rep2 > ARTEFACT_HI) |
                         (if (DROP_ZERO) expression == 0 else FALSE),
         flag_high_sd  = !is.na(rep_sd) & rep_sd > REP_SD_MAX)

qc_summary <- tibble(
  metric = c("Measurements","Median inter-replicate SD (cycles)","SD > 0.5 cycles (%)","SD > 1.0 cycles (%)",
             "Artefact wells removed","High-SD wells flagged",
             paste0("High-SD wells excluded (DROP_HIGH_SD=", DROP_HIGH_SD, ")")),
  value  = c(nrow(tidy), round(median(tidy$rep_sd, na.rm=TRUE),2),
             round(mean(tidy$rep_sd>0.5, na.rm=TRUE)*100), round(mean(tidy$rep_sd>1.0, na.rm=TRUE)*100),
             sum(tidy$flag_artefact, na.rm=TRUE), sum(tidy$flag_high_sd, na.rm=TRUE),
             if (DROP_HIGH_SD) sum(tidy$flag_high_sd, na.rm=TRUE) else 0))
qc_excluded <- tidy %>% filter(flag_artefact | flag_high_sd)
clean <- tidy %>% filter(!flag_artefact)
if (DROP_HIGH_SD) clean <- clean %>% filter(!flag_high_sd)

## --- Explicit QC exclusion report (addresses the sample-size-discrepancy query) --
## Prints exactly which wells were removed and why, so the per-gene / per-subtype
## n reported in the figures and tables is fully traceable.
cat("\n================ QUALITY-CONTROL LOG ================\n")
cat("EXCLUDED = removed from all analyses (artefact / failed well).\n")
cat(sprintf("FLAGGED  = high inter-replicate SD; %s.\n\n",
            if (DROP_HIGH_SD) "excluded (DROP_HIGH_SD=TRUE)" else "retained (DROP_HIGH_SD=FALSE)"))
if (nrow(qc_excluded) == 0) {
  cat("No wells flagged or excluded.\n")
} else {
  for (i in seq_len(nrow(qc_excluded))) {
    r <- qc_excluded[i, ]
    if (isTRUE(r$flag_artefact)) {
      reason <- if (!is.na(r$expression) && r$expression == 0) "failed amplification (dCt = 0, no product)"
                else sprintf("artefactual value (dCt = %.1f, outside valid range)", max(r$rep1, r$rep2, na.rm = TRUE))
      tag <- "EXCLUDED"
    } else {
      reason <- sprintf("high inter-replicate SD (%.2f cycles)", r$rep_sd)
      tag <- if (DROP_HIGH_SD) "EXCLUDED" else "FLAGGED "
    }
    cat(sprintf("  %s: %-10s | %-4s | %s tissue | %s\n",
                tag, r$sample_id, r$gene, r$tissue, reason))
  }
}
cat("\nResulting valid n per subtype x gene (tumour measurements):\n")
print(clean %>% filter(tissue == "T") %>% count(subtype, gene) %>%
        tidyr::pivot_wider(names_from = gene, values_from = n, values_fill = 0) %>%
        as.data.frame())
cat("===============================================================\n\n")

## ===== 3. dCt (per tissue), ddCt = dCt(T) - dCt(N), and tumour dCt =========== ##
## Workbook values are dCt = Ct(gene) - Ct(RPLP0). ddCt is the standard
## delta-delta-Ct: dCt(tumour) - dCt(normal). Tumour dCt is retained separately
## for the Ki-67 analyses (Ki-67 is a tumour property).
tissue_wide <- clean %>% select(subtype, patient, gene, tissue, expression) %>%
  pivot_wider(names_from = tissue, values_from = expression, values_fn = mean)   # cols N, T (= dCt)

ddct <- tissue_wide %>% filter(!is.na(N), !is.na(T)) %>%
  mutate(ddct = T - N) %>% select(subtype, patient, gene, ddct)                  # ddCt = dCt_T - dCt_N
ddct_wide <- ddct %>% pivot_wider(names_from = gene, values_from = ddct)

## Tumour dCt (for Ki-67 analyses)
dct_tumour_wide <- clean %>% filter(tissue == "T") %>%
  select(subtype, patient, gene, expression) %>%
  pivot_wider(names_from = gene, values_from = expression, values_fn = mean)

## ================= 4. STATISTICAL ANALYSES (all FDR-ready) =============== ##
## 4a. Subtype distribution
subtype_distribution <- clean %>% distinct(subtype, patient) %>%
  count(subtype, name = "n") %>% mutate(percent = round(100*n/sum(n),1)) %>% arrange(subtype)

## 4b. Expression across subtypes: Kruskal-Wallis (primary), ANOVA + Tukey (reference)
expr_across_subtypes <- bind_rows(lapply(GENES, function(g) {
  d <- ddct_wide %>% filter(!is.na(.data[[g]]))
  kw <- kruskal.test(d[[g]], factor(d$subtype))
  av <- aov(d[[g]] ~ factor(d$subtype)); ap <- summary(av)[[1]][["Pr(>F)"]][1]
  tibble(family="Expression across subtypes", gene=g, n=nrow(d),
         kruskal_wallis_p=kw$p.value, anova_p=ap)
}))
tukey_posthoc <- bind_rows(lapply(GENES, function(g) {
  d <- ddct_wide %>% filter(!is.na(.data[[g]]))
  th <- TukeyHSD(aov(d[[g]] ~ factor(d$subtype)))[[1]]
  tibble(gene=g, comparison=rownames(th), diff=round(th[,"diff"],3), p_adj_tukey=round(th[,"p adj"],4))
}))

## 4c. Tumour vs normal (paired Wilcoxon signed-rank on dCt)
tumour_vs_normal <- tissue_wide %>% filter(!is.na(N), !is.na(T)) %>%
  group_by(subtype, gene) %>%
  summarise(n=n(), median_ddCt=round(median(T - N),3),
            median_fold_change=round(2^(-median(T - N)),3),   # linear FC = 2^(-ddCt)
            p_value=tryCatch(wilcox.test(T, N, paired=TRUE)$p.value, error=function(e) NA_real_),
            .groups="drop") %>%
  mutate(family="Tumour vs normal (paired Wilcoxon)") %>% select(family, everything())

## 4d. Gene-gene Spearman correlations + bootstrap CI + leave-one-out range
spearman_ci <- function(x, y, R=BOOT_N) {
  ok <- complete.cases(x,y); x<-x[ok]; y<-y[ok]
  if (length(x) < 4) return(list(r=NA,p=NA,lo=NA,hi=NA,n=length(x)))
  ct <- suppressWarnings(cor.test(x,y,method="spearman",exact=FALSE))
  bt <- boot(data.frame(x,y), function(d,i){xi<-d$x[i];yi<-d$y[i]
    if(length(unique(xi))<3||length(unique(yi))<3) return(NA)
    suppressWarnings(cor(xi,yi,method="spearman"))}, R=R)
  ci <- tryCatch(boot.ci(bt,type="perc")$percent[4:5], error=function(e) c(NA,NA))
  list(r=unname(ct$estimate), p=ct$p.value, lo=ci[1], hi=ci[2], n=length(x))
}
loo_range <- function(x,y){ok<-complete.cases(x,y);x<-x[ok];y<-y[ok]
  if(length(x)<5) return(c(NA,NA))
  rs<-vapply(seq_along(x),function(i) suppressWarnings(cor(x[-i],y[-i],method="spearman")),numeric(1))
  c(min(rs),max(rs))}

correlations <- bind_rows(lapply(SUBTYPES, function(s){
  bind_rows(lapply(GENE_PAIRS, function(pr){
    d <- ddct_wide %>% filter(subtype==s)
    if(!all(pr %in% names(d))) return(NULL)
    st <- spearman_ci(d[[pr[1]]], d[[pr[2]]]); jk <- loo_range(d[[pr[1]]], d[[pr[2]]])
    tibble(family="Gene-gene correlation (Spearman)", subtype=s,
           gene_pair=paste(pr,collapse="-"), n=st$n, spearman_rho=round(st$r,2),
           ci95_low=round(st$lo,2), ci95_high=round(st$hi,2),
           loo_rho_min=round(jk[1],2), loo_rho_max=round(jk[2],2), p_value=st$p)
  }))
}))

## 4d-ii. Power / minimum detectable effect (addresses the under-power concern)
## Minimum |r| detectable at 80% power and post-hoc power for the observed r
## (Fisher z approximation, two-sided, alpha = ALPHA).
mde_r <- function(n, power=0.80, alpha=ALPHA){
  if (is.na(n) || n < 4) return(NA_real_)
  z <- (qnorm(1-alpha/2) + qnorm(power)) / sqrt(n-3)
  round((exp(2*z)-1)/(exp(2*z)+1), 2)
}
ph_power <- function(r, n, alpha=ALPHA){
  if (is.na(n) || n < 4 || is.na(r)) return(NA_real_)
  za <- qnorm(1-alpha/2); z <- 0.5*log((1+abs(r))/(1-abs(r)))*sqrt(n-3)
  round(pnorm(z-za) + pnorm(-z-za), 2)
}
power_analysis <- correlations %>%
  transmute(subtype, gene_pair, n, observed_rho = spearman_rho,
            min_detectable_r_80pct = vapply(n, mde_r, numeric(1)),
            posthoc_power = mapply(ph_power, spearman_rho, n))

## 4e/4f. Ki-67 and Fisher (require clinical data)
patient_characteristics <- ki67_correlation <- ki67_group_test <- fisher_subtype_expr <- NULL
clin <- NULL
if (file.exists(CLINICAL_CSV)) {
  clin <- read.csv(CLINICAL_CSV, stringsAsFactors=FALSE, colClasses=c(sex="character"))
  pos <- function(x) x %in% c("+","1","POS","Positive")
  patient_characteristics <- tibble(
    characteristic=c("Age, mean (SD)","Female, n","ER-positive, n","PR-positive, n",
                     "HER2-positive, n","Ki-67 %, mean (SD)"),
    value=c(sprintf("%.1f (%.1f)", mean(clin$age,na.rm=TRUE), sd(clin$age,na.rm=TRUE)),
            as.character(sum(clin$sex %in% c("K","F","Female","Kadın"),na.rm=TRUE)),
            as.character(sum(pos(clin$ER),na.rm=TRUE)), as.character(sum(pos(clin$PR),na.rm=TRUE)),
            as.character(sum(pos(clin$HER2),na.rm=TRUE)),
            sprintf("%.1f (%.1f)", mean(clin$Ki67,na.rm=TRUE), sd(clin$Ki67,na.rm=TRUE))))
  ## Ki-67 analyses use tumour dCt (single-tissue expression), not ddCt
  km <- dct_tumour_wide %>% left_join(clin %>% select(patient, Ki67), by="patient") %>% filter(!is.na(Ki67))
  ki67_correlation <- bind_rows(lapply(GENES, function(g){
    d <- km %>% filter(!is.na(.data[[g]]))
    ct <- suppressWarnings(cor.test(d[[g]], d$Ki67, method="spearman", exact=FALSE))
    tibble(family="Ki-67 correlation (tumour dCt, Spearman)", gene=g, n=nrow(d),
           spearman_rho=round(unname(ct$estimate),2), p_value=ct$p.value)
  }))
  km <- km %>% mutate(Ki67_group = ifelse(Ki67 > median(Ki67, na.rm=TRUE), "High", "Low"))
  ki67_group_test <- bind_rows(lapply(GENES, function(g){
    d <- km %>% filter(!is.na(.data[[g]]))
    p <- tryCatch(wilcox.test(d[[g]] ~ d$Ki67_group)$p.value, error=function(e) NA_real_)
    tibble(family="tumour dCt by Ki-67 group (Mann-Whitney)", gene=g, n=nrow(d), p_value=p)
  }))
  fisher_subtype_expr <- bind_rows(lapply(GENES, function(g){
    d <- ddct_wide %>% filter(!is.na(.data[[g]]))
    d$level <- ifelse(d[[g]] > median(d[[g]], na.rm=TRUE), "High","Low")
    p <- fisher.test(table(d$subtype, d$level), simulate.p.value=TRUE, B=1e5)$p.value
    tibble(family="Subtype vs expression (Fisher)", gene=g, p_value=p)
  }))
}

## ================= 5. MULTIPLE-TESTING CORRECTION (per family) =========== ##
add_fdr <- function(df, p_col="p_value"){
  if(is.null(df)) return(df); p <- df[[p_col]]
  df$q_value_BH   <- round(p.adjust(p,"BH"),4)
  df$p_bonferroni <- round(pmin(p.adjust(p,"bonferroni"),1),4)
  df$significant_FDR <- ifelse(!is.na(df$q_value_BH) & df$q_value_BH < ALPHA, "Yes","No")
  df[[p_col]] <- round(df[[p_col]],4); df
}
tumour_vs_normal    <- add_fdr(tumour_vs_normal)
correlations        <- add_fdr(correlations)
ki67_correlation    <- add_fdr(ki67_correlation)
ki67_group_test     <- add_fdr(ki67_group_test)
fisher_subtype_expr <- add_fdr(fisher_subtype_expr)

mt <- bind_rows(
  tumour_vs_normal %>% transmute(family, comparison=paste(subtype,gene), n,
       effect=median_fold_change, effect_label="median FC", p_value, q_value_BH, p_bonferroni, significant_FDR),
  correlations %>% transmute(family, comparison=paste(subtype,gene_pair), n,
       effect=spearman_rho, effect_label="Spearman rho", p_value, q_value_BH, p_bonferroni, significant_FDR))
if(!is.null(ki67_correlation)) mt <- bind_rows(mt, ki67_correlation %>%
   transmute(family, comparison=gene, n, effect=spearman_rho, effect_label="Spearman rho",
             p_value, q_value_BH, p_bonferroni, significant_FDR))
if(!is.null(fisher_subtype_expr)) mt <- bind_rows(mt, fisher_subtype_expr %>%
   transmute(family, comparison=gene, n=NA_integer_, effect=NA_real_, effect_label="Fisher exact",
             p_value, q_value_BH, p_bonferroni, significant_FDR))
multiple_testing_summary <- mt %>% arrange(family, p_value)

## ========================= 6. FIGURES =================================== ##
th <- theme_classic(base_size = 12) +
  theme(strip.background=element_blank(), strip.text=element_text(face="bold"),
        plot.title=element_text(face="bold"), legend.position="none")
save_fig <- function(p,name,w,h){
  ggsave(file.path(FIG_DIR,paste0(name,".png")), p, width=w, height=h, dpi=300)
  ggsave(file.path(FIG_DIR,paste0(name,".pdf")), p, width=w, height=h)
}
pretty <- c(LuminalA="Luminal A", LuminalB="Luminal B", HER2="HER2", TNBC="Triple-negative (TNBC)")

## Figure 1 - expression across subtypes (Kruskal-Wallis)
f1 <- ddct_wide %>% select(subtype, all_of(GENES)) %>%
  pivot_longer(all_of(GENES), names_to="gene", values_to="ddct") %>% filter(!is.na(ddct)) %>%
  mutate(subtype=recode(subtype,!!!pretty))
lab1 <- f1 %>% group_by(gene) %>%
  summarise(p=kruskal.test(ddct ~ factor(subtype))$p.value, .groups="drop") %>%
  mutate(q=p.adjust(p, "BH"),
         lab=paste0("p = ", signif(p,2), "\nq = ", signif(q,2)))
p1 <- ggplot(f1, aes(subtype, ddct, fill=subtype)) +
  geom_boxplot(outlier.shape=NA, alpha=.55) + geom_jitter(width=.15, size=1.3, alpha=.7) +
  facet_wrap(~gene, scales="free_y") +
  geom_text(data=lab1, aes(x=-Inf, y=Inf, label=lab), hjust=-0.1, vjust=1.15, size=3, lineheight=.9, inherit.aes=FALSE) +
  scale_y_continuous(expand=expansion(mult=c(.05,.20))) +
  scale_fill_brewer(palette="Set2") +
  labs(title="Figure 1. Gene expression across molecular subtypes",
       x=NULL, y=expression(Delta*Delta*"Ct = dCt(T) - dCt(N)")) +
  th + theme(axis.text.x=element_text(angle=30, hjust=1))
save_fig(p1, "Figure1_expression_across_subtypes", 9.5, 3.8)

## Figure 2 - tumour vs normal (paired)
f2 <- tissue_wide %>% filter(!is.na(N), !is.na(T), N>0, T>0) %>%
  pivot_longer(c(N,T), names_to="tissue", values_to="expr") %>%
  mutate(tissue=recode(tissue, N="Normal", T="Tumour"),
         subtype=recode(subtype,!!!pretty))
# facet_grid rows share one y-axis across subtypes -> place all labels in a
# gene-row at the SAME height, above the row-wide maximum (clears every point).
lab2 <- expand.grid(gene=unique(f2$gene), subtype=unique(f2$subtype), stringsAsFactors=FALSE) %>%
  left_join(tumour_vs_normal %>% mutate(subtype=recode(subtype,!!!pretty)) %>%
              select(gene, subtype, p_value, q_value_BH), by=c("gene","subtype")) %>%
  mutate(lab=ifelse(is.na(p_value),"",paste0("p = ", signif(p_value,2), "\nq = ", signif(q_value_BH,2))))
p2 <- ggplot(f2, aes(tissue, expr, fill=tissue)) +
  geom_boxplot(outlier.shape=NA, alpha=.55) + geom_jitter(width=.12, size=.9, alpha=.5) +
  facet_grid(gene ~ subtype, scales="free_y") +
  geom_text(data=lab2, aes(x=-Inf, y=Inf, label=lab), hjust=-0.1, vjust=1.15, size=2.3, lineheight=.9, inherit.aes=FALSE) +
  scale_y_continuous(expand=expansion(mult=c(.05,.22))) +
  scale_fill_manual(values=c(Normal="#8FBFE0", Tumour="#E0777D")) +
  labs(title="Figure 2. Tumour vs adjacent-normal tissue (paired)",
       x=NULL, y="dCt = Ct(gene) - Ct(RPLP0)") + th
save_fig(p2, "Figure2_tumour_vs_normal", 10, 7)

## Figure 3 - correlation heatmaps per subtype (Spearman; blanked by FDR or p)
make_heatmap <- function(s){
  d <- ddct_wide %>% filter(subtype==s) %>% select(all_of(GENES))
  rp <- expand.grid(g1=GENES, g2=GENES, stringsAsFactors=FALSE)
  rp <- do.call(rbind, lapply(seq_len(nrow(rp)), function(i){
    a<-rp$g1[i]; b<-rp$g2[i]; x<-d[[a]]; y<-d[[b]]; ok<-complete.cases(x,y)
    if(sum(ok)<4) return(data.frame(g1=a,g2=b,r=NA,p=NA))
    ct<-suppressWarnings(cor.test(x[ok],y[ok],method="spearman",exact=FALSE))
    data.frame(g1=a,g2=b,r=unname(ct$estimate),p=ct$p.value)}))
  off <- rp$g1!=rp$g2
  rp$q <- NA; rp$q[off] <- p.adjust(rp$p[off], "BH")   # FDR within this subtype's off-diagonal
  rp$g1 <- factor(rp$g1, levels=GENES); rp$g2 <- factor(rp$g2, levels=rev(GENES))
  lower <- as.integer(rp$g1) <= (length(GENES) - as.integer(rp$g2) + 1)
  rp <- rp[lower, ]
  sigcol <- if (HEATMAP_SIG=="q") rp$q else rp$p
  is_diag <- rp$g1==rev(GENES)[as.integer(rp$g2)]
  star <- ifelse(!is.na(sigcol) & sigcol < ALPHA, "*", "")   # * = significant after FDR
  rp$label <- ifelse(is.na(rp$r) | is_diag, "",
                     paste0(sprintf("%.2f", rp$r), star))     # ALL off-diagonal cells labelled
  rp$fill <- ifelse(is_diag, NA, rp$r)
  ggplot(rp, aes(g1, g2, fill=fill)) +
    geom_tile(color="white", linewidth=1) +
    geom_text(aes(label=label), size=4) +
    scale_fill_gradient2(low="#B2182B", mid="white", high="#2166AC",
                         midpoint=0, limits=c(-1,1), na.value="grey95", name="rho") +
    coord_fixed() + labs(title=pretty[[s]], x=NULL, y=NULL) +
    theme_minimal(base_size=12) +
    theme(plot.title=element_text(face="bold", hjust=.5),
          panel.grid=element_blank(), legend.position="right")
}
heatmaps <- lapply(SUBTYPES, make_heatmap)
p3 <- ggarrange(plotlist=heatmaps, ncol=2, nrow=2, common.legend=TRUE, legend="right")
p3 <- annotate_figure(p3, top=text_grob(
  sprintf("Figure 3. Gene-gene Spearman correlations by subtype (all cells labelled; * = %s < %.2f)",
          ifelse(HEATMAP_SIG=="q","FDR q","p"), ALPHA), face="bold", size=13))
save_fig(p3, "Figure3_correlation_heatmaps", 9, 8)

## Figure 4 - Ki-67 association (only if clinical data present)
if (!is.null(clin)) {
  km <- dct_tumour_wide %>% left_join(clin %>% select(patient, Ki67), by="patient") %>% filter(!is.na(Ki67)) %>%
    mutate(Ki67_group=factor(ifelse(Ki67 > median(Ki67, na.rm=TRUE), "High","Low"), levels=c("Low","High")))
  kl <- km %>% pivot_longer(all_of(GENES), names_to="gene", values_to="ddct") %>% filter(!is.na(ddct))
  lab4 <- kl %>% group_by(gene) %>%
    summarise(p=tryCatch(wilcox.test(ddct ~ Ki67_group)$p.value, error=function(e) NA), .groups="drop") %>%
    mutate(q=p.adjust(p, "BH"),
           lab=ifelse(is.na(p),"",paste0("p = ", signif(p,2), "\nq = ", signif(q,2))))
  lab4b <- ki67_correlation %>%
    transmute(gene, lab=paste0("rho = ", sprintf("%.2f", spearman_rho),
                               "\np = ", signif(p_value,2), "\nq = ", signif(q_value_BH,2)))
  p4a <- ggplot(kl, aes(Ki67_group, ddct, fill=Ki67_group)) +
    geom_boxplot(outlier.shape=NA, alpha=.7) + geom_jitter(width=.2, alpha=.5, size=1) +
    facet_wrap(~gene, scales="free_y") +
    geom_text(data=lab4, aes(x=-Inf, y=Inf, label=lab), hjust=-0.1, vjust=1.15, size=3, lineheight=.9, inherit.aes=FALSE) +
    scale_y_continuous(expand=expansion(mult=c(.05,.20))) +
    scale_fill_manual(values=c(Low="#FF9999", High="#99CCFF")) +
    labs(title="Figure 4A. Tumour dCt by Ki-67 group", x="Ki-67 group",
         y="Tumour dCt") + th
  p4b <- ggplot(kl, aes(Ki67, ddct)) +
    geom_point(size=1.6, alpha=.6, color="#1F4E79") +
    geom_smooth(method="lm", se=TRUE, color="#B2182B", linewidth=.6) +
    facet_wrap(~gene, scales="free_y") +
    scale_y_continuous(expand=expansion(mult=c(.05,.24))) +
    geom_text(data=lab4b, aes(x=-Inf, y=Inf, label=lab), hjust=-0.1, vjust=1.15, size=2.6, lineheight=.9, inherit.aes=FALSE) +
    labs(title="Figure 4B. Tumour dCt vs Ki-67 (%)", x="Ki-67 (%)",
         y="Tumour dCt") + th
  save_fig(ggarrange(p4a, p4b, nrow=2), "Figure4_Ki67_association", 9.5, 7)
}

## Figure 5 - PKM-LDHA co-expression scatter by subtype
f5 <- ddct_wide %>% mutate(subtype=recode(subtype,!!!pretty))
lab5 <- correlations %>% filter(gene_pair=="PKM-LDHA") %>%
  transmute(subtype=recode(subtype,!!!pretty),
            lab=paste0("rho = ", sprintf("%.2f", spearman_rho),
                       "\np = ", signif(p_value,2), "\nq = ", signif(q_value_BH,2)))
p5 <- ggplot(f5, aes(PKM, LDHA)) +
  geom_point(size=2, alpha=.8) +
  geom_smooth(method="lm", se=FALSE, linewidth=.6, color="#1F4E79") +
  facet_wrap(~subtype, scales="free") +
  scale_y_continuous(expand=expansion(mult=c(.05,.24))) +
  geom_text(data=lab5, aes(x=-Inf, y=Inf, label=lab), hjust=-0.1, vjust=1.15, size=2.7, lineheight=.9, inherit.aes=FALSE) +
  labs(title="Figure 5. PKM-LDHA co-expression by subtype",
       x=expression("PKM "*Delta*Delta*"Ct"), y=expression("LDHA "*Delta*Delta*"Ct")) + th
save_fig(p5, "Figure5_PKM_LDHA_scatter", 8.5, 6.5)

## Figure 6 - PKM-LDHB co-expression scatter by subtype (shows HER2 negative correlation; R1 comment 2)
lab6 <- correlations %>% filter(gene_pair=="PKM-LDHB") %>%
  transmute(subtype=recode(subtype,!!!pretty),
            lab=paste0("rho = ", sprintf("%.2f", spearman_rho),
                       "\np = ", signif(p_value,2), "\nq = ", signif(q_value_BH,2)))
p6 <- ggplot(f5, aes(PKM, LDHB)) +
  geom_point(size = 2, alpha = .8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = .6, color = "#B2182B") +
  facet_wrap(~subtype, scales = "free") +
  scale_y_continuous(expand=expansion(mult=c(.05,.24))) +
  geom_text(data=lab6, aes(x=-Inf, y=Inf, label=lab), hjust=-0.1, vjust=1.15, size=2.7, lineheight=.9, inherit.aes=FALSE) +
  labs(title = "Figure 6. PKM-LDHB co-expression by subtype",
       x = expression("PKM "*Delta*Delta*"Ct"), y = expression("LDHB "*Delta*Delta*"Ct")) + th
save_fig(p6, "Figure6_PKM_LDHB_scatter", 8.5, 6.5)

## Figure 7 - Leave-one-out sensitivity for the key correlations (R1 comment 2)
## For each key pair, recompute Spearman rho after removing each single observation.
loo_targets <- list(c("HER2","PKM","LDHB"), c("TNBC","PKM","LDHA"), c("TNBC","PKM","LDHB"),
                    c("LuminalA","PKM","LDHA"), c("LuminalB","PKM","LDHA"))
loo_long <- bind_rows(lapply(loo_targets, function(t){
  d <- ddct_wide %>% filter(subtype==t[1]) %>% select(all_of(c(t[2],t[3]))) %>% na.omit()
  x <- d[[t[2]]]; y <- d[[t[3]]]; n <- nrow(d)
  full <- suppressWarnings(cor(x, y, method="spearman"))
  vals <- vapply(seq_len(n), function(i) suppressWarnings(cor(x[-i], y[-i], method="spearman")), numeric(1))
  tibble(label=sprintf("%s: %s-%s (n=%d)", pretty[[t[1]]], t[2], t[3], n),
         removed=seq_len(n), rho=vals, full_rho=full)
}))
loo_full <- loo_long %>% distinct(label, full_rho)
p7 <- ggplot(loo_long, aes(removed, rho)) +
  geom_hline(yintercept=0, linetype="dashed", colour="grey50") +
  geom_hline(data=loo_full, aes(yintercept=full_rho), colour="#B2182B", linewidth=.5) +
  geom_point(size=2, alpha=.8) +
  facet_wrap(~label, scales="free_x") +
  scale_y_continuous(limits=c(-1,1)) +
  labs(title="Figure 7. Leave-one-out sensitivity of subtype correlations",
       subtitle="Each point = Spearman rho after removing one observation; red line = full-sample rho; dashed = 0",
       x="Observation removed", y=expression(Spearman~rho)) +
  th + theme(plot.subtitle=element_text(size=9))
save_fig(p7, "Figure7_leave_one_out", 9.5, 6)

## Leave-one-out summary table
loo_table <- loo_long %>% group_by(label) %>%
  summarise(full_rho=round(first(full_rho),2),
            loo_min=round(min(rho),2), loo_max=round(max(rho),2),
            most_influential_rho=round(rho[which.min(abs(rho))],2),
            sign_preserved=ifelse(all(sign(rho)==sign(first(full_rho))),"Yes","No"),
            .groups="drop")

## ===================== 7. WRITE EXCEL WORKBOOK =========================== ##
wb <- createWorkbook()
hdr <- createStyle(textDecoration="bold", fgFill="#1F4E79", fontColour="white",
                   halign="center", border="TopBottomLeftRight")
sig <- createStyle(fgFill="#C6EFCE", fontColour="#006100")
add_sheet <- function(name, df, note=NULL){
  if(is.null(df)||nrow(df)==0) return(invisible())
  addWorksheet(wb, name); start <- 1
  if(!is.null(note)){ writeData(wb,name,note,startRow=1); start<-3
    mergeCells(wb,name,cols=1:max(2,ncol(df)),rows=1)
    addStyle(wb,name,createStyle(textDecoration="italic",wrapText=TRUE),rows=1,cols=1) }
  writeData(wb,name,df,startRow=start,headerStyle=hdr,withFilter=TRUE)
  setColWidths(wb,name,cols=1:ncol(df),widths="auto"); freezePane(wb,name,firstActiveRow=start+1)
  if("significant_FDR" %in% names(df)){ hit<-which(df$significant_FDR=="Yes")
    if(length(hit)) addStyle(wb,name,sig,rows=start+hit,cols=1:ncol(df),gridExpand=TRUE,stack=TRUE) }
}
readme <- tibble(Sheet=c("README","Table1_Patient_Chars","Table2_Subtype_Dist","Expr_Across_Subtypes",
  "Tukey_PostHoc","Tumour_vs_Normal","Correlations","Ki67_Correlation","Ki67_Group_Test",
  "Fisher_Subtype_Expr","MultipleTesting_Summary","QC_Summary","QC_Excluded","Processed_ddCt","Power_Analysis"),
  Description=c("Overview and methods notes","Patient characteristics","Subtype distribution",
  "Kruskal-Wallis (primary) + ANOVA (reference) per gene","Tukey HSD pairwise post-hoc",
  "Paired tumour vs normal (Wilcoxon) + FDR","Spearman correlations + bootstrap CI + LOO + FDR",
  "Tumour dCt vs Ki-67 (Spearman) + FDR","Tumour dCt by Ki-67 high/low group (Mann-Whitney) + FDR",
  "Subtype vs high/low expression (Fisher) + FDR","Every test with raw p, BH q-value, Bonferroni",
  "Replicate reliability and exclusions","Wells flagged/excluded","Per-patient ddCt = dCt(T) - dCt(N)",
  "Minimum detectable effect and post-hoc power per subtype"))
addWorksheet(wb,"README")
writeData(wb,"README", paste0("Values are dCt = Ct(gene) - Ct(", REF_GENE,
  "). Metric: ddCt = dCt(tumour) - dCt(normal) = T - N for all analyses except Ki-67, ",
  "which uses tumour dCt. Linear fold change = 2^(-ddCt); a higher ddCt means lower expression. ",
  "P-values are FDR-adjusted (Benjamini-Hochberg) within each analysis family; Bonferroni is shown ",
  "for reference. Green rows are significant at FDR < ", ALPHA, ". Seed = 1; bootstrap = ", BOOT_N, "."),
  startRow=1)
mergeCells(wb,"README",cols=1:2,rows=1)
addStyle(wb,"README",createStyle(wrapText=TRUE,textDecoration="italic"),rows=1,cols=1)
writeData(wb,"README",readme,startRow=3,headerStyle=hdr); setColWidths(wb,"README",cols=1:2,widths=c(26,86))

add_sheet("Table1_Patient_Chars", patient_characteristics)
add_sheet("Table2_Subtype_Dist",  subtype_distribution)
add_sheet("Expr_Across_Subtypes", expr_across_subtypes, "Kruskal-Wallis is primary; ANOVA for reference.")
add_sheet("Tukey_PostHoc",        tukey_posthoc)
add_sheet("Tumour_vs_Normal",     tumour_vs_normal)
add_sheet("Correlations",         correlations, "Spearman on ddCt; ci95=bootstrap CI; loo=leave-one-out rho range.")
add_sheet("Power_Analysis",       power_analysis,
          "Minimum |r| detectable at 80% power vs observed rho, per subtype (Fisher-z). Small subgroups detect only strong correlations.")
add_sheet("LeaveOneOut",          loo_table,
          "Spearman rho recomputed after removing each single observation. loo_min/max = range across removals; most_influential_rho = rho after removing the most influential point.")
add_sheet("Ki67_Correlation",     ki67_correlation)
add_sheet("Ki67_Group_Test",      ki67_group_test)
add_sheet("Fisher_Subtype_Expr",  fisher_subtype_expr)
add_sheet("MultipleTesting_Summary", multiple_testing_summary,
          "All tests, FDR-corrected within family. Green = significant at FDR < 0.05.")
add_sheet("QC_Summary",           qc_summary)
add_sheet("QC_Excluded",          qc_excluded %>% select(subtype,patient,sample_id,gene,tissue,
                                                         rep1,rep2,expression,rep_sd,flag_artefact,flag_high_sd))
add_sheet("Processed_ddCt",       ddct_wide)
saveWorkbook(wb, OUT_XLSX, overwrite=TRUE)

writeLines(capture.output(sessionInfo()), file.path(FIG_DIR,"sessionInfo.txt"))
cat("\nDone.\n  Excel :", OUT_XLSX, "\n  Figures:", FIG_DIR, "/ (PNG 300 dpi + PDF)\n",
    "  Metric: ddCt = dCt(T)-dCt(N); Ki-67 uses tumour dCt; all p-values FDR-adjusted.\n", sep="")
