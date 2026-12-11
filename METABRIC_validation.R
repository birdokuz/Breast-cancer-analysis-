################################################################################
##  METABRIC INDEPENDENT VALIDATION
##  PKM, LDHA, LDHB  -  breast cancer, ~1,900 primary tumours
##  --------------------------------------------------------------------------
##  Independent validation of the institutional-cohort findings, reported the
##  same way for a like-for-like comparison:
##    * Subtype-specific Spearman correlations (rho) + bootstrap 95% CI
##      + leave-one-out range, Benjamini-Hochberg FDR on every family of tests
##    * PARTIAL Spearman controlling for tumour CELLULARITY (Low/Moderate/High)
##    * Overall survival (Kaplan-Meier log-rank + univariable Cox), FDR-corrected
##
##  GENE NAMING: the microarray probe quantifies total PKM mRNA and cannot
##    distinguish the PKM1/PKM2 splice isoforms; results are reported as "PKM".
##
##  SUBTYPE ASSIGNMENT (reviewer note - procedure described explicitly):
##    PAM50 scheme  -> METABRIC CLAUDIN_SUBTYPE field, which holds the intrinsic
##      PAM50 subtypes together with the claudin-low group as assigned in the
##      original METABRIC study. Only the four intrinsic PAM50 groups are kept;
##      tumours labelled Normal-like, claudin-low or NC are EXCLUDED. The script
##      prints the category counts and the final n per subtype at run time
##      (see "SUBTYPE ASSIGNMENT REPORT" in the console log).
##    IHC-surrogate scheme -> ER/PR/HER2 status, run in parallel as a
##      sensitivity check against subtype misclassification. Both are reported.
##
##  Inputs (cBioPortal "brca_metabric" download; https://www.cbioportal.org/):
##    data_mrna_illumina_microarray.txt   (expression; already log-scale)
##    data_clinical_patient.txt           (CLAUDIN_SUBTYPE, CELLULARITY, OS_*)
##    data_clinical_sample.txt            (ER_STATUS, PR_STATUS, HER2_STATUS)
##
##  Output: METABRIC_Validation_Results.xlsx, metabric_figures/,
##          metabric_figures/sessionInfo.txt (package versions)
##  Run   : edit CONFIG, then  Rscript METABRIC_validation.R
##  Seed is fixed (set.seed(1)) for reproducible bootstrap CIs.
################################################################################

## ============================== CONFIG ==================================== ##
EXPR_FILE     <- "data_mrna_illumina_microarray.txt"
PATIENT_FILE  <- "data_clinical_patient.txt"
SAMPLE_FILE   <- "data_clinical_sample.txt"
OUT_XLSX      <- "METABRIC_Validation_Results.xlsx"
FIG_DIR       <- "metabric_figures"
GENES         <- c("PKM", "LDHA", "LDHB")
GENE_PAIRS    <- list(c("PKM","LDHA"), c("PKM","LDHB"), c("LDHA","LDHB"))
ALPHA         <- 0.05
BOOT_N        <- 5000
set.seed(1)

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr)
  library(ggplot2); library(survival); library(openxlsx)
})
dir.create(FIG_DIR, showWarnings = FALSE)

## ============================ HELPERS ==================================== ##
spearman_ci <- function(x, y, R = BOOT_N){
  ok <- complete.cases(x, y); x <- x[ok]; y <- y[ok]
  if (length(x) < 5) return(list(r=NA,p=NA,lo=NA,hi=NA,n=length(x)))
  ct <- suppressWarnings(cor.test(x, y, method="spearman", exact=FALSE))
  rs <- replicate(R, {
    i <- sample.int(length(x), replace=TRUE)
    if (length(unique(x[i]))<3 || length(unique(y[i]))<3) NA
    else suppressWarnings(cor(x[i], y[i], method="spearman"))
  })
  list(r=unname(ct$estimate), p=ct$p.value,
       lo=quantile(rs,.025,na.rm=TRUE), hi=quantile(rs,.975,na.rm=TRUE), n=length(x))
}
loo_range <- function(x, y){
  ok <- complete.cases(x, y); x <- x[ok]; y <- y[ok]; if (length(x) < 6) return(c(NA,NA))
  rs <- vapply(seq_along(x), function(i) suppressWarnings(cor(x[-i], y[-i], method="spearman")), numeric(1))
  c(min(rs), max(rs))
}
partial_spearman <- function(x, y, z){
  ok <- complete.cases(x, y, z); if (sum(ok) < 6) return(list(r=NA,p=NA,n=sum(ok)))
  rx <- rank(x[ok]); ry <- rank(y[ok]); rz <- rank(z[ok]); n <- sum(ok)
  rxy <- cor(rx, ry); rxz <- cor(rx, rz); ryz <- cor(ry, rz)
  pr  <- (rxy - rxz*ryz) / sqrt((1-rxz^2)*(1-ryz^2))
  tstat <- pr*sqrt((n-3)/(1-pr^2)); p <- 2*pt(-abs(tstat), df=n-3)
  list(r=pr, p=p, n=n)
}
add_fdr <- function(df, p_col="p_value"){
  if (is.null(df) || !nrow(df)) return(df)
  df$q_value_BH   <- round(p.adjust(df[[p_col]], "BH"), 4)
  df$p_bonferroni <- round(pmin(p.adjust(df[[p_col]], "bonferroni"), 1), 4)
  df$significant_FDR <- ifelse(!is.na(df$q_value_BH) & df$q_value_BH < ALPHA, "Yes", "No")
  df[[p_col]] <- round(df[[p_col]], 4); df
}

## ===================== 1. LOAD EXPRESSION (large file) =================== ##
## fread is memory-efficient; we immediately keep only the 3 genes.
rna <- fread(EXPR_FILE, header = TRUE, showProgress = FALSE)
gene_col <- names(rna)[1]                       # "Hugo_Symbol"
rna <- rna[get(gene_col) %in% GENES]
rna <- as.data.frame(rna)
drop_cols <- intersect(c("Entrez_Gene_Id"), names(rna))
mat <- rna[, setdiff(names(rna), c(gene_col, drop_cols))]
expr <- as.data.frame(t(mat)); colnames(expr) <- rna[[gene_col]]
expr <- expr[, GENES[GENES %in% colnames(expr)], drop = FALSE]
expr$SAMPLE_ID <- rownames(expr)
## METABRIC microarray is already log-scale/normalised - no log2 transform.
for (g in GENES) expr[[g]] <- suppressWarnings(as.numeric(expr[[g]]))

## ===================== 2. CLINICAL + SUBTYPES ============================ ##
patient <- read.delim(PATIENT_FILE, header=TRUE, stringsAsFactors=FALSE, comment.char="#", check.names=FALSE)
sample  <- read.delim(SAMPLE_FILE,  header=TRUE, stringsAsFactors=FALSE, comment.char="#", check.names=FALSE)
## (comment.char="#" skips the 4 metadata header lines in cBioPortal files)

dat <- expr %>% left_join(sample, by="SAMPLE_ID")
if (!"PATIENT_ID" %in% names(dat)) dat$PATIENT_ID <- dat$SAMPLE_ID
dat <- dat %>% left_join(patient, by="PATIENT_ID")

## 2a. PAM50 subtype from CLAUDIN_SUBTYPE (PAM50 + claudin-low) --------------
sub_col <- intersect(c("CLAUDIN_SUBTYPE","PAM50","Pam50...Claudin.low.subtype"), names(dat))[1]
harmonise <- function(v){
  v <- toupper(trimws(v))
  dplyr::recode(v, "LUMA"="Luminal A","LUMB"="Luminal B","HER2"="HER2-enriched",
                "BASAL"="Basal-like", .default=NA_character_)   # drops Normal / claudin-low / NC
}
dat$subtype_PAM50 <- if (!is.na(sub_col)) harmonise(dat[[sub_col]]) else NA_character_

## --- SUBTYPE ASSIGNMENT REPORT (addresses the CLAUDIN_SUBTYPE procedure query) --
## Prints every raw CLAUDIN_SUBTYPE category, how many were excluded (Normal-like,
## claudin-low, NC) and the final n kept per intrinsic PAM50 subtype, so the
## classification procedure is fully transparent and reproducible.
cat("\n================ SUBTYPE ASSIGNMENT REPORT (METABRIC) ================\n")
if (!is.na(sub_col)) {
  cat("Source field:", sub_col, "\n\nRaw category counts:\n")
  print(as.data.frame(table(toupper(trimws(dat[[sub_col]])), useNA = "ifany")))
  kept <- sum(!is.na(dat$subtype_PAM50)); excl <- sum(is.na(dat$subtype_PAM50))
  cat(sprintf("\nKept (4 intrinsic PAM50 groups): %d | Excluded (Normal/claudin-low/NC/NA): %d\n",
              kept, excl))
  cat("Final n per PAM50 subtype:\n")
  print(as.data.frame(table(dat$subtype_PAM50)))
} else {
  cat("No CLAUDIN_SUBTYPE / PAM50 field found in clinical data.\n")
}
cat("=====================================================================\n\n")

## 2b. IHC surrogate --------------------------------------------------------
er_col <- intersect(c("ER_STATUS","ER_IHC"), names(dat))[1]
pr_col <- intersect(c("PR_STATUS"), names(dat))[1]
her_col<- intersect(c("HER2_STATUS","HER2_SNP6"), names(dat))[1]
ihc <- function(er, pr, her2){
  er <- toupper(trimws(er)); pr <- toupper(trimws(pr)); her2 <- toupper(trimws(her2))
  pos <- function(v) v %in% c("POSITIVE","POS","1","GAIN","AMPLIFIED")
  neg <- function(v) v %in% c("NEGATIVE","NEG","0","NEUTRAL","LOSS")
  out <- rep(NA_character_, length(er))
  out[(er=="POSITIVE"|pr=="POSITIVE") & neg(her2)] <- "Luminal A"
  out[(er=="POSITIVE"|pr=="POSITIVE") & pos(her2)] <- "Luminal B"
  out[er=="NEGATIVE" & pr=="NEGATIVE" & pos(her2)] <- "HER2-enriched"
  out[er=="NEGATIVE" & pr=="NEGATIVE" & neg(her2)] <- "Triple-negative"   # IHC: ER-/PR-/HER2- = TNBC (not "Basal-like")
  out
}
dat$subtype_IHC <- if (!is.na(er_col) && !is.na(her_col))
  ihc(dat[[er_col]], if(!is.na(pr_col)) dat[[pr_col]] else NA, dat[[her_col]]) else NA_character_

## 2c. Cellularity as ordinal covariate (Low<Moderate<High) -----------------
dat$cellularity_num <- NA_real_
if ("CELLULARITY" %in% names(dat))
  dat$cellularity_num <- dplyr::recode(toupper(trimws(dat$CELLULARITY)),
    "LOW"=1, "MODERATE"=2, "HIGH"=3, .default=NA_real_)

cat("PAM50 subtypes available:", any(!is.na(dat$subtype_PAM50)),
    " | IHC surrogate:", any(!is.na(dat$subtype_IHC)),
    " | cellularity:", any(!is.na(dat$cellularity_num)), "\n")

## ===================== 3. ANALYSIS ENGINE ================================ ##
## Display order; the PAM50 scheme uses "Basal-like" (molecular), while the
## IHC-surrogate scheme uses "Triple-negative" (ER-/PR-/HER2-). run_scheme and
## the figures iterate over whichever of these are actually present in the data.
SUBTYPE_ORDER <- c("Luminal A","Luminal B","HER2-enriched","Basal-like","Triple-negative")
run_scheme <- function(df, scheme_label){
  df <- df[!is.na(df$subtype) & complete.cases(df[, GENES]), ]
  SUBTYPES <- intersect(SUBTYPE_ORDER, unique(df$subtype))
  expr_tab <- bind_rows(lapply(GENES, function(g){
    k <- kruskal.test(df[[g]] ~ factor(df$subtype))
    tibble(scheme=scheme_label, gene=g, n=nrow(df), p_value=k$p.value)
  })) %>% add_fdr()
  cor_tab <- bind_rows(lapply(SUBTYPES, function(s){
    d <- df[df$subtype==s, ]
    bind_rows(lapply(GENE_PAIRS, function(pr){
      st <- spearman_ci(d[[pr[1]]], d[[pr[2]]]); jk <- loo_range(d[[pr[1]]], d[[pr[2]]])
      tibble(scheme=scheme_label, subtype=s, gene_pair=paste(pr,collapse="-"),
             n=st$n, rho=round(st$r,2), ci95_low=round(st$lo,2), ci95_high=round(st$hi,2),
             loo_min=round(jk[1],2), loo_max=round(jk[2],2), p_value=st$p)
    }))
  })) %>% add_fdr()
  pcor_tab <- NULL
  if (any(!is.na(df$cellularity_num))) {
    pcor_tab <- bind_rows(lapply(SUBTYPES, function(s){
      d <- df[df$subtype==s, ]
      bind_rows(lapply(GENE_PAIRS, function(pr){
        ps <- partial_spearman(d[[pr[1]]], d[[pr[2]]], d$cellularity_num)
        tibble(scheme=scheme_label, subtype=s, gene_pair=paste(pr,collapse="-"),
               n=ps$n, partial_rho=round(ps$r,2), p_value=ps$p)
      }))
    })) %>% add_fdr()
  }
  list(expr=expr_tab, cor=cor_tab, pcor=pcor_tab, data=df)
}
schemes <- list()
if (any(!is.na(dat$subtype_PAM50))) schemes[["PAM50"]] <- run_scheme(transform(dat, subtype=subtype_PAM50), "PAM50")
if (any(!is.na(dat$subtype_IHC)))   schemes[["IHC"]]   <- run_scheme(transform(dat, subtype=subtype_IHC),   "IHC surrogate")

## ===================== 4. SURVIVAL (median split) + FDR ================== ##
surv_tab <- NULL
if (all(c("OS_MONTHS","OS_STATUS") %in% names(dat))) {
  sd <- dat
  sd$time   <- suppressWarnings(as.numeric(as.character(sd$OS_MONTHS)))
  sd$status <- ifelse(grepl("DECEASED|Dead|^1", sd$OS_STATUS), 1, 0)
  sd <- sd[!is.na(sd$time) & !is.na(sd$status) & complete.cases(sd[, GENES]), ]
  if (nrow(sd) > 50) {
    surv_tab <- bind_rows(lapply(GENES, function(g){
      hi  <- sd[[g]] > median(sd[[g]], na.rm=TRUE)
      lr  <- survdiff(Surv(sd$time, sd$status) ~ hi)
      p   <- 1 - pchisq(lr$chisq, length(lr$n)-1)
      cox <- summary(coxph(Surv(time, status) ~ hi, data=sd))
      tibble(gene=g, n=nrow(sd), HR=round(cox$conf.int[1],2),
             HR_low=round(cox$conf.int[3],2), HR_high=round(cox$conf.int[4],2), p_value=p)
    })) %>% add_fdr()
    pdf(file.path(FIG_DIR, "METABRIC_survival_KM.pdf"), width=12, height=4); par(mfrow=c(1,3))
    for (g in GENES){
      hi <- ifelse(sd[[g]] > median(sd[[g]], na.rm=TRUE), "High", "Low")
      plot(survfit(Surv(sd$time, sd$status) ~ hi), col=c("#E74C3C","#3498DB"), lwd=2,
           xlab="Months", ylab="Overall survival", main=paste(g, "(median split)"))
      legend("topright", c("High","Low"), col=c("#E74C3C","#3498DB"), lwd=2, bty="n")
    }
    dev.off()
  }
}

## ===================== 5. FIGURES (institutional-style) ================== ##
suppressPackageStartupMessages({ library(ggpubr); library(RColorBrewer) })
## compact p/q formatter for figure labels: tiny (already rounded to 0) -> "< 0.001"
fp <- function(v) ifelse(is.na(v), "NA",
                         ifelse(v < 0.001, "< 0.001", formatC(signif(v,2), format="g", digits=2)))
th <- theme_classic(base_size=12) +
  theme(strip.background=element_blank(), strip.text=element_text(face="bold"),
        plot.title=element_text(face="bold"), legend.position="none")
save_fig <- function(p,name,w,h){
  ggsave(file.path(FIG_DIR,paste0(name,".png")), p, width=w, height=h, dpi=300)
  ggsave(file.path(FIG_DIR,paste0(name,".pdf")), p, width=w, height=h)
}
GG <- GENES  # PKM, LDHA, LDHB

## heatmap from a correlation table (uses q_value_BH already computed)
make_heatmap_mb <- function(cor_df, s){
  d <- cor_df[cor_df$subtype==s, ]
  rp <- expand.grid(g1=GG, g2=GG, stringsAsFactors=FALSE)
  rp$r <- NA; rp$q <- NA
  for (i in seq_len(nrow(rp))){
    a<-rp$g1[i]; b<-rp$g2[i]; if (a==b){ rp$r[i]<-1; next }
    row <- d[d$gene_pair==paste(a,b,sep="-") | d$gene_pair==paste(b,a,sep="-"), ]
    if (nrow(row)){ rp$r[i]<-row$rho[1]; rp$q[i]<-row$q_value_BH[1] }
  }
  rp$g1 <- factor(rp$g1, levels=GG); rp$g2 <- factor(rp$g2, levels=rev(GG))
  lower <- as.integer(rp$g1) <= (length(GG) - as.integer(rp$g2) + 1)
  rp <- rp[lower, ]
  is_diag <- rp$g1==rev(GG)[as.integer(rp$g2)]
  star <- ifelse(!is.na(rp$q) & rp$q < ALPHA, "*", "")
  rp$label <- ifelse(is.na(rp$r) | is_diag, "", paste0(sprintf("%.2f", rp$r), star))
  rp$fill  <- ifelse(is_diag, NA, rp$r)
  ggplot(rp, aes(g1, g2, fill=fill)) +
    geom_tile(color="white", linewidth=1) + geom_text(aes(label=label), size=4) +
    scale_fill_gradient2(low="#B2182B", mid="white", high="#2166AC", midpoint=0,
                         limits=c(-1,1), na.value="grey95", name="rho") +
    coord_fixed() + labs(title=s, x=NULL, y=NULL) +
    theme_minimal(base_size=12) +
    theme(plot.title=element_text(face="bold", hjust=.5), panel.grid=element_blank(),
          legend.position="right")
}

for (nm in names(schemes)){
  df <- schemes[[nm]]$data; df <- df[!is.na(df$subtype), ]
  cor_df <- schemes[[nm]]$cor
  tag <- if (nm=="IHC") "IHC" else "PAM50"
  SUB4 <- intersect(SUBTYPE_ORDER, unique(df$subtype))   # subtypes present in this scheme

  ## (1) Expression across subtypes - boxplot + Kruskal-Wallis (aligned labels)
  el <- df %>% select(subtype, all_of(GG)) %>%
    pivot_longer(all_of(GG), names_to="gene", values_to="expr")
  labE <- el %>% group_by(gene) %>%
    summarise(p=kruskal.test(expr ~ factor(subtype))$p.value,
              y=max(expr,na.rm=TRUE)+0.12*diff(range(expr,na.rm=TRUE)), .groups="drop") %>%
    mutate(q=p.adjust(p, "BH"),
           lab=paste0("p = ", fp(p), "\nq = ", fp(q)))
  pE <- ggplot(el, aes(subtype, expr, fill=subtype)) +
    geom_boxplot(outlier.shape=NA, alpha=.55) +
    geom_jitter(width=.15, size=.5, alpha=.35) +
    facet_wrap(~gene, scales="free_y") +
    geom_text(data=labE, aes(x=1, y=y, label=lab), hjust=0, vjust=1, size=3, lineheight=.9, inherit.aes=FALSE) +
    scale_y_continuous(expand=expansion(mult=c(.05,.10))) +
    scale_fill_brewer(palette="Set2") +
    labs(title=sprintf("METABRIC (%s). Expression across subtypes", tag),
         x=NULL, y="log2 expression (microarray)") +
    th + theme(axis.text.x=element_text(angle=30, hjust=1))
  save_fig(pE, sprintf("METABRIC_%s_Fig1_expression_subtypes", tag), 9.5, 3.8)

  ## (2) Correlation heatmaps per subtype
  hm <- lapply(SUB4, function(s) make_heatmap_mb(cor_df, s))
  pH <- ggarrange(plotlist=hm, ncol=2, nrow=2, common.legend=TRUE, legend="right")
  pH <- annotate_figure(pH, top=text_grob(
    sprintf("METABRIC (%s). Spearman correlations (* = FDR q < %.2f)", tag, ALPHA),
    face="bold", size=12))
  save_fig(pH, sprintf("METABRIC_%s_Fig3_correlation_heatmaps", tag), 9, 8)

  ## (3,4) PKM-LDHA and PKM-LDHB scatters by subtype (aligned rho+p labels)
  for (pr in list(c("PKM","LDHA","#1F4E79","Fig5"), c("PKM","LDHB","#B2182B","Fig6"))){
    pair_lab <- paste(pr[1], pr[2], sep="-")
    labS <- cor_df %>%
      filter(gene_pair==pair_lab, subtype %in% SUB4) %>%
      transmute(subtype=factor(subtype, levels=SUB4),
                lab=paste0("rho = ", sprintf("%.2f", rho),
                           "\np = ", fp(p_value),
                           "\nq = ", fp(q_value_BH)))
    p <- ggplot(df, aes(.data[[pr[1]]], .data[[pr[2]]])) +
      geom_point(size=1, alpha=.45) +
      geom_smooth(method="lm", se=FALSE, linewidth=.6, color=pr[3]) +
      facet_wrap(~subtype, scales="free") +
      scale_y_continuous(expand=expansion(mult=c(.05,.22))) +
      geom_text(data=labS, aes(x=-Inf, y=Inf, label=lab),
                hjust=-0.08, vjust=1.15, size=3, lineheight=.9, inherit.aes=FALSE) +
      labs(title=sprintf("METABRIC (%s). %s-%s co-expression by subtype", tag, pr[1], pr[2]),
           x=paste(pr[1], "log2"), y=paste(pr[2], "log2")) + th
    save_fig(p, sprintf("METABRIC_%s_%s_%s_%s_scatter", tag, pr[4], pr[1], pr[2]), 8.5, 6.5)
  }
}

## ===================== 6. WRITE EXCEL ==================================== ##
wb <- createWorkbook()
hdr <- createStyle(textDecoration="bold", fgFill="#1F4E79", fontColour="white", halign="center")
sig <- createStyle(fgFill="#C6EFCE", fontColour="#006100")
put <- function(name, df){
  if (is.null(df) || !nrow(df)) return(invisible())
  addWorksheet(wb, name); writeData(wb, name, df, headerStyle=hdr, withFilter=TRUE)
  setColWidths(wb, name, cols=1:ncol(df), widths="auto"); freezePane(wb, name, firstActiveRow=2)
  if ("significant_FDR" %in% names(df)){ h <- which(df$significant_FDR=="Yes")
    if (length(h)) addStyle(wb, name, sig, rows=1+h, cols=1:ncol(df), gridExpand=TRUE, stack=TRUE) }
}
note <- tibble(Item=c("Cohort","Genes","Metric","Subtyping","Multiple testing","Cellularity","PKM note"),
  Detail=c("METABRIC (~1900 primary breast tumours), cBioPortal brca_metabric",
           "PKM (total pyruvate kinase M gene), LDHA, LDHB",
           "Illumina microarray expression (already log-scale; correlations are rank-based)",
           paste0(if(!is.null(schemes[["PAM50"]])) "PAM50 (CLAUDIN_SUBTYPE)" else "",
                  if(!is.null(schemes[["IHC"]])) " + IHC surrogate" else ""),
           "Benjamini-Hochberg FDR within each family; Bonferroni for reference",
           if(any(!is.na(dat$cellularity_num))) "Partial Spearman controls for tumour cellularity (Low/Moderate/High)" else "cellularity unavailable",
           "Microarray quantifies the PKM gene, not the PKM2 splice isoform specifically"))
addWorksheet(wb, "README"); writeData(wb, "README", note, headerStyle=hdr)
setColWidths(wb, "README", cols=1:2, widths=c(18, 95))
for (nm in names(schemes)){
  tag <- if (nm=="IHC") "IHC" else "PAM50"
  put(paste0(tag, "_Expr"),     schemes[[nm]]$expr)
  put(paste0(tag, "_Corr"),     schemes[[nm]]$cor)
  put(paste0(tag, "_PartCorr"), schemes[[nm]]$pcor)
}
put("Survival", surv_tab)
saveWorkbook(wb, OUT_XLSX, overwrite=TRUE)

## Reproducibility: record package versions
writeLines(capture.output(sessionInfo()), file.path(FIG_DIR, "sessionInfo.txt"))

cat("\nDone.\n  Excel  :", OUT_XLSX,
    "\n  Figures:", FIG_DIR, "/ (incl. sessionInfo.txt)",
    "\n  Schemes:", paste(names(schemes), collapse=", "), "\n")
