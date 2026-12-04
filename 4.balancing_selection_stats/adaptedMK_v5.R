library(SeqArray)
library(data.table)
library(doMC)
registerDoMC(16)
library(stringr)

dataset <- "poolseq"
spp <- "mel"

if (dataset == "inbred") {
    shared_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/classed/dsim3.signor.DGRP2.source_BCM-HGSC.11_2026.shared.bothMelSim.0.05MAFfilter.classed.fbgn.rds")
    maf_cols <- c("maf_mel", "maf_sim")
    results_dt <- "/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/geneLevel_analysis/MKish/asymptotic_adaptedMK_12_2026.newOR.rds"
} else if (dataset == "poolseq") {
    shared_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.12_2026.nlp.polyMAF5.shared.bothMelSim.classed.fbgn.rds")
    maf_cols <- c("poly_af_mel", "poly_af_sim")
    results_dt <- "/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/geneLevel_analysis/MKish/asymptotic_adaptedMK_12_2026.newOR.rds"


} else {
    stop(paste0("Invalid dataset: ", dataset))
}

if (spp == "mel") {
    effect_col <- "effect_mel"
    gene_col <- "geneID_fbgn"
    variant_col <- "variant.id_mel"
    other_var_col <- "variant.id_sim"
    maf_col <- maf_cols[1]

} else if (spp == "sim") {
    effect_col <- "effect_sim"
    gene_col <- "gene_sim"
    variant_col <- "variant.id_sim"
    other_var_col <- "variant.id_mel"
    maf_col <- maf_cols[2]


} else {
    stop(paste0("Invalid species: ", spp))
}

cand_classes <- c("A", "B", "F", "G", "O", "P", "X", "Y")
tsp_classes <- c("A", "B")
conv_classes <- c("F", "G", "O", "P", "X", "Y")



# let SPns = class A; SPs = class B; Ps/Pns = all mel variants that are not in SP
# OR = SPs/SPns * Pns/Ps
# alpha = 1 - OR 
# logOR
# expected counts = row total * column total 

get_PsPns_SPsSPns <- function(dt, maf = 0.05){
    within_spp <- dt[
        !is.na(get(gene_col)) & !is.na(get(variant_col)) &
        !is.na(get(maf_col)) &
        pmin(get(maf_col),1-get(maf_col)) >= maf &
        (is.na(classification) | !classification %in% c("A","B"))
    ]

    shared_dt <- dt[
        !is.na(get(gene_col)) &
        classification %in% c("A","B") &
        !is.na(get(maf_cols[1])) & !is.na(get(maf_cols[2])) &
        pmin(get(maf_cols[1]),1-get(maf_cols[1])) >= maf &
        pmin(get(maf_cols[2]),1-get(maf_cols[2])) >= maf
    ]

    P_counts <- within_spp[, .(
        Ps=sum(get(effect_col)=="synonymous_variant",na.rm=TRUE),
        Pns=sum(get(effect_col)=="missense_variant",na.rm=TRUE)
    ), by=gene_col]

    shared_counts <- shared_dt[, .(
        SPs=sum(classification=="B" & get(effect_col)=="synonymous_variant",na.rm=TRUE),
        SPns=sum(classification=="A" & get(effect_col)=="missense_variant",na.rm=TRUE)
    ), by=gene_col]

    out <- merge(P_counts,shared_counts,by=gene_col,all=TRUE)

    count_cols <- c("Ps","Pns","SPs","SPns")
    out[, (count_cols) := lapply(.SD,function(x) fifelse(is.na(x),0L,x)), .SDcols=count_cols]

    out[, `:=`(maf=maf, N=Ps+Pns+SPs+SPns)]
    out[, `:=`(
        exp_SPs=(SPs+SPns)*(Ps+SPs)/N,
        exp_SPns=(SPs+SPns)*(Pns+SPns)/N,
        exp_Ps=(Ps+Pns)*(Ps+SPs)/N,
        exp_Pns=(Ps+Pns)*(Pns+SPns)/N
    )]

    out[N==0, c("exp_SPs","exp_SPns","exp_Ps","exp_Pns"):=NA_real_]

    out[, `:=`(
        OE_SPs=SPs/exp_SPs,
        OE_SPns=SPns/exp_SPns,
        OE_Ps=Ps/exp_Ps,
        OE_Pns=Pns/exp_Pns
    )]



    out[, `:=`(
        OR=fifelse(Ps>0 & SPns>0, (SPs*Pns)/(SPns*Ps), NA_real_),
        alpha=fifelse(Ps>0 & SPns>0, 1-(SPs*Pns)/(SPns*Ps), NA_real_)
    )]

    out[, logOR:=log(OR)]

    out[, prop_shared_AB:=fifelse(N>0,(SPs+SPns)/N,NA_real_)]

    out[]
}

oe_cols <- c("OE_SPs","OE_SPns","OE_Ps","OE_Pns")

maf_inputs <- c(0.05,0.10,0.15,0.20,0.25,0.30,0.35,0.40,0.45,0.50)

gene_counts <- rbindlist(lapply(maf_inputs, function(maf)
    get_PsPns_SPsSPns(shared_dt,maf)
))
gene_counts[]
gene_counts[, .(
    n_genes=.N,
    mean_alpha=mean(alpha,na.rm=TRUE),
    median_alpha=median(alpha,na.rm=TRUE),
    mean_prop_shared=mean(prop_shared_AB,na.rm=TRUE),
    mean_OE_SPns=mean(OE_SPns,na.rm=TRUE)
), by=maf]


gene_counts[, most_enriched := oe_cols[
    max.col(as.matrix(.SD),ties.method="first")
], .SDcols=oe_cols]

gene_counts[, max_OE := do.call(pmax,c(.SD,list(na.rm=TRUE))),
    .SDcols=oe_cols]

gene_counts[, .N, by=.(maf,most_enriched)]


saveRDS(gene_counts, results_dt)


inbred_results <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/geneLevel_analysis/MKish/asymptotic_adaptedMK_12_2026.newOR.rds")
poolseq_results <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/geneLevel_analysis/MKish/asymptotic_adaptedMK_12_2026.newOR.rds")
combined_results <- rbindlist(list(
    inbred_results[, dataset := "Inbred"], 
    poolseq_results[, dataset := "PoolSeq"]
))

saveRDS(combined_results, "/project/berglandlab/anjali/drosophila_polymorphism/balancingSelection/asymptotic_adaptedMK_12_2026_combined.newOR.rds")

combined_results <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/balancingSelection/asymptotic_adaptedMK_12_2026_combined.newOR.rds")

library(data.table)
library(ggplot2)

count_cols <- c("SPns","SPs","Pns","Ps")

# Prepare data
plot_dt <- copy(as.data.table(combined_results))
plot_dt[, (count_cols) := lapply(.SD, as.numeric), .SDcols=count_cols]
plot_dt[, dataset := factor(as.character(dataset),
  levels=c("Inbred","PoolSeq"))]

# Original OR orientation
plot_dt[, logOR := log(SPs)+log(Pns)-log(SPns)-log(Ps)]

# Proportion of polymorphisms shared per gene
plot_dt[, N := SPns+SPs+Pns+Ps]
plot_dt[, prop_shared := (SPns+SPs)/N]
# --------------------------------------------------
# 1. Gene-level regression statistics
# --------------------------------------------------

gene_lm_stats <- gene_plot_dt[, {
  fit <- lm(logOR ~ prop_shared)
  co <- summary(fit)$coefficients
  list(
    intercept=unname(co[1,1]),
    slope=unname(co[2,1]),
    R2=summary(fit)$r.squared,
    p=co[2,4],
    n=.N
  )
},by=dataset]

gene_lm_stats[, label := sprintf(
  "log(OR) = %.3f %+.3f x prop. shared\nR² = %.3f\np = %.3g",
  intercept,slope,R2,p
)]

print(gene_lm_stats)

# --------------------------------------------------
# 2. Gene-level log(OR) vs. proportion shared
# --------------------------------------------------

p_gene_logOR <- ggplot(gene_plot_dt,aes(x=prop_shared,y=logOR))+
  geom_point(alpha=0.35,size=1)+
  geom_smooth(method="lm",se=TRUE,linewidth=0.9,color="steelblue",alpha=0.2)+
  geom_hline(yintercept=0,linetype="dashed",color="grey60")+
  geom_label(
    data=gene_lm_stats,
    aes(x=Inf,y=Inf,label=label),
    inherit.aes=FALSE,
    hjust=1.05,vjust=1.1,
    size=3,
    label.size=0,
    fill="white",
    alpha=0.9
  )+
  facet_wrap(~dataset,nrow=1)+
  scale_x_continuous(labels=scales::percent)+
  labs(title=NULL,x="Proportion of polymorphisms shared",y="log(OR)")+
  theme_classic()+
  theme(
    text=element_text(size=12),
    strip.background=element_blank(),
    strip.text=element_text(size=12,face="bold"),
    legend.position="none",
    panel.spacing.x=unit(3,"lines")
  )

p_gene_logOR

# --------------------------------------------------
# 3. Linear regression statistics by dataset
# --------------------------------------------------

lm_stats <- pooled_plot_dt[, {
  fit <- lm(logOR ~ maf)
  co <- summary(fit)$coefficients
  list(
    intercept=unname(co[1,1]),
    slope=unname(co[2,1]),
    R2=summary(fit)$r.squared,
    p=co[2,4],
    n=.N
  )
},by=dataset]

lm_stats[, equation := sprintf(
  "log(OR) = %.3f %+.3f x MAF",intercept,slope
)]

lm_stats[, label := sprintf(
  "%s\nR² = %.3f\np = %.3g",
  equation,R2,p
)]

print(lm_stats)

# --------------------------------------------------
# 4. Pooled log(OR) vs. MAF threshold
# --------------------------------------------------

p_pooled_logOR <- ggplot(pooled_plot_dt,aes(x=maf,y=logOR))+
  geom_point(size=2)+
  geom_line(linewidth=0.7)+
  geom_smooth(method="lm",se=TRUE,linewidth=0.9,color="steelblue",alpha=0.2) +
#   geom_smooth(method="lm",se=FALSE,linewidth=0.9,color="steelblue")+
  geom_hline(yintercept=0,linetype="dashed",color="grey60")+
  geom_label(
    data=lm_stats,
    aes(x=Inf,y=Inf,label=label),
    inherit.aes=FALSE,
    hjust=1.05,vjust=1.1,
    size=3,
    label.size=0,
    fill="white",
    alpha=0.9
  )+
  facet_wrap(~dataset,nrow=1)+
  scale_x_continuous(labels=scales::percent)+
  labs(title=NULL,x="MAF threshold",y="Pooled log(OR)")+
  theme_classic()+
  theme(
    text=element_text(size=12),
    strip.background=element_blank(),
    strip.text=element_text(size=12,face="bold"),
    legend.position="none",
    panel.spacing.x=unit(3,"lines")
  )

p_pooled_logOR


############################################################################
### COMBINED FIGURE
############################################################################

library(patchwork)

p_gene_logOR_top <- p_gene_logOR +
  theme(
    axis.text.x=element_blank(),
    axis.ticks.x=element_blank()
  )

p_pooled_logOR_bottom <- p_pooled_logOR +
  theme(strip.text=element_blank())

p_logOR_combined <-
  p_gene_logOR_top /
  p_pooled_logOR_bottom +
  plot_layout(heights=c(1,1))

p_logOR_combined

### no LR labels
p_gene_logOR_nolabel <- p_gene_logOR +
  theme(axis.text.x=element_blank(),axis.ticks.x=element_blank()) 
p_gene_logOR_nolabel$layers <- p_gene_logOR_nolabel$layers[-4]

p_pooled_logOR_nolabel <- p_pooled_logOR
p_pooled_logOR_nolabel$layers <- p_pooled_logOR_nolabel$layers[-5]
p_pooled_logOR_nolabel <- p_pooled_logOR_nolabel +
  theme(strip.text=element_blank())

p_logOR_combined_nolabel <-
  p_gene_logOR_nolabel /
  p_pooled_logOR_nolabel +
  plot_layout(heights=c(1,1))

p_logOR_combined_nolabel











logOR_OE_dt <- copy(as.data.table(combined_results))
count_cols <- c("SPns","SPs","Pns","Ps")
logOR_OE_dt[, (count_cols) := lapply(.SD, as.numeric), .SDcols=count_cols]

# Original OR orientation
logOR_OE_dt[, logOR := log(SPs)+log(Pns)-log(SPns)-log(Ps)]

# Expected counts under independence
logOR_OE_dt[, N := SPns+SPs+Pns+Ps]
logOR_OE_dt[, `:=`(
  exp_SPns=(SPns+SPs)*(SPns+Pns)/N,
  exp_SPs=(SPns+SPs)*(SPs+Ps)/N,
  exp_Pns=(Pns+Ps)*(SPns+Pns)/N,
  exp_Ps=(Pns+Ps)*(SPs+Ps)/N
)]

for (v in count_cols) {
  logOR_OE_dt[, (paste0("OE_",v)) := get(v)/get(paste0("exp_",v))]
}

# Normalize dataset labels before factoring
logOR_OE_dt[, dataset := as.character(dataset)]
logOR_OE_dt[dataset == "Poolseq", dataset := "PoolSeq"]
logOR_OE_dt[, dataset := factor(dataset,levels=c("Inbred","PoolSeq"))]

# Long format
logOR_OE_long <- melt(
  logOR_OE_dt,
  id.vars=c("dataset","logOR"),
  measure.vars=c("OE_SPns","OE_SPs","OE_Pns","OE_Ps"),
  variable.name="category",
  value.name="OE"
)

logOR_OE_long[, category := factor(
  category,
  levels=c("OE_SPns","OE_SPs","OE_Pns","OE_Ps"),
  labels=c("Shared NS","Shared Syn","Nonshared NS","Nonshared Syn")
)]

logOR_OE_long <- logOR_OE_long[
  !is.na(dataset) & !is.na(category) & is.finite(logOR) & is.finite(OE)
]

p_logOR_OE <- ggplot(logOR_OE_long,aes(x=OE,y=logOR))+
  geom_point(alpha=0.35,size=1)+
  geom_smooth(method="lm",se=FALSE,linewidth=0.9,color="black")+
  geom_hline(yintercept=0,linetype="dashed",color="grey60")+
  geom_vline(xintercept=1,linetype="dashed",color="grey60")+
  facet_grid(category~dataset)+
  labs(title=NULL,x="Observed/expected",y="log(OR)")+
  theme_classic()+
  theme(
    text=element_text(size=12),
    strip.background=element_blank(),
    strip.text=element_text(size=12,face="bold"),
    legend.position="none",
    panel.spacing.x=unit(3,"lines")
  )

p_logOR_OE












library(ggplot2)
library(data.table)

plot_dt <- combined_results[maf == 0.05 & SPs != 0 & SPns != 0 & !is.na(prop_shared_AB) & prop_shared_AB < 1
]

plot_dt[, dataset := factor(dataset, levels=c("Inbred","Poolseq"))]

# Alpha
p_alpha <- ggplot(plot_dt[is.finite(alpha)],
    aes(x=prop_shared_AB, y=alpha)) +
    geom_point(alpha=0.2, size=1) +
    geom_hline(yintercept=0, linetype="dashed", color="black") +
    geom_smooth(method="lm", se=TRUE, linewidth=0.8) +
    facet_wrap(~dataset, nrow=1) +
    labs(x="Proportion of shared A/B polymorphisms (A + B) / N",
         y=expression(alpha)) +
    theme_classic() +
    theme(strip.background=element_blank(),
          strip.text=element_text(size=12),
          axis.title=element_text(size=12))

# logOR
p_logOR <- ggplot(plot_dt[is.finite(logOR)],
    aes(x=prop_shared_AB, y=logOR)) +
    geom_point(alpha=0.2, size=1) +
    geom_hline(yintercept=0, linetype="dashed", color="black") +
    geom_smooth(method="lm", se=TRUE, linewidth=0.8) +
    facet_wrap(~dataset, nrow=1) +
    labs(x="Proportion of shared A/B polymorphisms (A + B) / N",
         y="log(OR)") +
    theme_classic() +
    theme(strip.background=element_blank(),
          strip.text=element_text(size=12),
          axis.title=element_text(size=12))

p_alpha
p_logOR



library(ggplot2)
library(data.table)

plot_dt <- combined_results[
    maf == 0.05 & SPs > 0 & SPns > 0 & Ps > 0 & Pns > 0
]
plot_dt[, dataset := factor(dataset, levels = c("Inbred", "Poolseq"))]

# Fisher exact test per gene; the layout gives OR = (SPs*Pns)/(SPns*Ps), matching your OR
plot_dt[, p := mapply(function(a, b, c, d) fisher.test(matrix(c(a, b, c, d), 2))$p.value,
                      SPs, SPns, Ps, Pns)]
plot_dt[, fdr := p.adjust(p, "BH"), by = dataset]
plot_dt[, neglog10p := -log10(p)]

# Optional: require a minimum SPns so a few shared variants can't drive significance
# plot_dt <- plot_dt[SPns >= 3]

plot_dt[, status := fcase(
    p < 0.05 & logOR < 0, "Excess SPns (p < 0.05)",
    p < 0.05 & logOR > 0, "Deficit of SPns (p < 0.05)",
    default = "Not significant"
)]

# Empirical baseline: pooled logOR per dataset (no simulation)
base <- plot_dt[, .(base = log(sum(SPs) * sum(Pns) / (sum(SPns) * sum(Ps)))), by = dataset]

p_volc <- ggplot(plot_dt, aes(x = neglog10p, y = logOR, color = status)) +
    geom_point(alpha = 0.4, size = 1) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_hline(data = base, aes(yintercept = base), color = "firebrick", linetype = "dotted") +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    scale_color_manual(values = c("Excess SPns (p < 0.05)" = "firebrick",
                                  "Deficit of SPns (p < 0.05)" = "steelblue",
                                  "Not significant" = "grey65")) +
    facet_wrap(~dataset, nrow = 1) +
    labs(x = expression(-log[10](p)~"(Fisher exact test, OR = 1)"),
         y = "log(OR) = log[(SPs * Pns) / (SPns * Ps)]",
         color = NULL) +
    theme_classic() +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 12),
          axis.title = element_text(size = 12),
          legend.position = "bottom")

p_volc

# Counts for the results text
plot_dt[, .(n_tested = .N,
            n_excess_p05 = sum(status == "Excess SPns (p < 0.05)"),
            n_excess_fdr05 = sum(fdr < 0.05 & logOR < 0)), by = dataset]




#############################################################################
### pooled balancing selection test vs MAF
library(data.table)
library(ggplot2)
library(patchwork)

setDT(combined_results)

# Confirm required columns
count_cols <- c("SPns", "SPs", "Pns", "Ps")
stopifnot(all(c("dataset", "maf", count_cols) %in% names(combined_results)))

# Sum counts across all genes at each MAF threshold
pooled_MAF <- combined_results[, lapply(.SD, function(x) sum(as.numeric(x), na.rm=TRUE)),
  by=.(dataset, maf), .SDcols=count_cols]

# Calculate pooled odds ratio and alpha
pooled_MAF[, logZ := log(SPns) + log(Ps) - log(SPs) - log(Pns)]
pooled_MAF[, Z := exp(logZ)]
pooled_MAF[, SE_logZ := sqrt(1/SPns + 1/Ps + 1/SPs + 1/Pns)]

# Asymptotic CI and two-sided test of logZ = 0
pooled_MAF[, `:=`(
  alpha_b=1-exp(-logZ),
  lower=1-exp(-(logZ-1.96*SE_logZ)),
  upper=1-exp(-(logZ+1.96*SE_logZ)),
  z_score=logZ/SE_logZ,
  log_p_value=log(2)+pnorm(-abs(logZ/SE_logZ), log.p=TRUE)
)]

pooled_MAF[, p_value := exp(log_p_value)]

# Exclude thresholds with zero cells from the estimates
pooled_MAF[SPns <= 0 | SPs <= 0 | Pns <= 0 | Ps <= 0,
  c("Z", "logZ", "SE_logZ", "alpha_b", "lower", "upper",
    "z_score", "log_p_value", "p_value") := NA_real_]

setorder(pooled_MAF, dataset, maf)

pooled_MAF[]

pooled_MAF <- pooled_MAF[maf< 0.45]

p_pooled_alpha <- ggplot(
  pooled_MAF[is.finite(alpha_b)],
  aes(x=maf, y=alpha_b, color=dataset, group=dataset)
) +
  geom_hline(yintercept=0, linetype="dashed", color="black") +
  geom_ribbon(
    aes(ymin=lower, ymax=upper, fill=dataset),
    alpha=0.15, color=NA
  ) +
  geom_line(linewidth=0.8) +
  geom_point(size=2.5) +
  scale_x_continuous(breaks=seq(0.05, 0.40, 0.05)) +
  labs(
    x="Minor allele frequency threshold",
    y=expression(alpha[b]),
    color=NULL, fill=NULL
  ) +
  theme_classic(base_size=12) +
  theme(
    legend.position="top",
    axis.title=element_text(size=12),
    axis.text=element_text(color="black")
  )

p_pooled_alpha


### individual gene-level
# Identify the gene ID column
gene_col <- intersect(
  c("geneID_fbgn", "gene_id_mel", "gene_id", "gene"),
  names(combined_results)
)[1]

if (is.na(gene_col)) stop("Could not identify gene ID column.")

test_genes <- function(d, dataset_name, maf_value=0.05) {

  # Aggregate counts by gene in case there are duplicate rows
  g <- d[maf == maf_value & !is.na(get(gene_col)),
    lapply(.SD, function(x) sum(as.numeric(x), na.rm=TRUE)),
    by=gene_col, .SDcols=count_cols]

  setnames(g, gene_col, "gene")

  # Total counts per gene
  g[, N := SPns + SPs + Pns + Ps]

  # Genome-wide Mantel-Haenszel baseline odds ratio
  baseline <- g[N > 0,
    sum(SPns*Ps/N) / sum(SPs*Pns/N)
  ]

  if (!is.finite(baseline) || baseline <= 0)
    stop("Invalid genome-wide baseline for ", dataset_name)

  # Retain genes with at least one shared polymorphism
  g <- g[N > 0 & (SPns + SPs) > 0]

  # Conditional noncentral hypergeometric test
  conditional_test <- function(SPns, SPs, Pns, Ps, baseline) {

    K <- SPns + Pns
    S <- SPs + Ps
    n <- SPns + SPs

    lo <- max(0, n-S)
    hi <- min(n, K)
    x <- seq.int(lo, hi)

    # Conditional distribution under common odds ratio
    lw <- dhyper(x, m=K, n=S, k=n, log=TRUE) +
      x*log(baseline)

    w <- exp(lw-max(lw))
    w <- w/sum(w)

    c(
      expected=sum(w*x),
      p_upper=sum(w[x >= SPns])
    )
  }

  test_results <- t(mapply(
    conditional_test,
    g$SPns, g$SPs, g$Pns, g$Ps,
    MoreArgs=list(baseline=baseline)
  ))

  g[, `:=`(
    expected_SPns=test_results[, "expected"],
    p_upper=test_results[, "p_upper"]
  )]

  # Observed excess and deviation from genome-wide expectation
  g[, excess := SPns-expected_SPns]

  g[, log2dev := log2(
    ((SPns+0.5)*(Ps+0.5)) /
    ((SPs+0.5)*(Pns+0.5)) / baseline
  )]

  # One-sided FDR correction within dataset
  g[, fdr := p.adjust(p_upper, method="BH")]

  g[, `:=`(
    dataset=dataset_name,
    maf=maf_value,
    baseline_Z=baseline
  )]

  setorder(g, p_upper)

  g[]
}

gene_results <- rbindlist(list(
  test_genes(combined_results[dataset == "Inbred"], "Inbred"),
  test_genes(combined_results[dataset == "Poolseq"], "Poolseq")
), use.names=TRUE, fill=TRUE)

gene_results[, significant := fdr < 0.05]

# Summary of gene-level results
gene_summary <- gene_results[, .(
  genes_tested=.N,
  nominal_p05=sum(p_upper < 0.05, na.rm=TRUE),
  FDR05=sum(fdr < 0.05, na.rm=TRUE),
  median_excess=median(excess, na.rm=TRUE),
  median_log2dev=median(log2dev, na.rm=TRUE)
), by=dataset]

gene_summary[]
# volcano plot 
p_gene_volcano <- ggplot(
  gene_results,
  aes(x=log2dev, y=-log10(pmax(p_upper, .Machine$double.xmin)))
) +
  geom_hline(
    yintercept=-log10(0.05),
    linetype="dashed", color="grey50"
  ) +
  geom_vline(xintercept=0, linetype="dashed", color="grey50") +
  geom_point(
    aes(color=significant),
    alpha=0.65, size=1.5
  ) +
  facet_wrap(~dataset) +
  scale_color_manual(
    values=c("FALSE"="grey65", "TRUE"="#F49892"),
    labels=c("FALSE"="Not FDR significant", "TRUE"="FDR < 0.05")
  ) +
  labs(
    x=expression(log[2]*" deviation from genome-wide expectation"),
    y=expression(-log[10]*"(upper-tail p-value)"),
    color=NULL
  ) +
  theme_classic(base_size=12) +
  theme(
    legend.position="top",
    axis.text=element_text(color="black")
  )

p_gene_volcano

# observed vs expected NS shared
p_gene_obsexp <- ggplot(
  gene_results,
  aes(x=expected_SPns, y=SPns)
) +
  geom_abline(
    slope=1, intercept=0,
    linetype="dashed", color="black"
  ) +
  geom_point(
    aes(color=significant),
    alpha=0.65, size=1.5
  ) +
  facet_wrap(~dataset, scales="free") +
  scale_color_manual(
    values=c("FALSE"="grey65", "TRUE"="#F49892"),
    labels=c("FALSE"="Not FDR significant", "TRUE"="FDR < 0.05")
  ) +
  labs(
    x="Expected shared nonsynonymous polymorphisms",
    y="Observed shared nonsynonymous polymorphisms",
    color=NULL
  ) +
  theme_classic(base_size=12) +
  theme(
    legend.position="top",
    axis.text=element_text(color="black")
  )

p_gene_obsexp

### Pooled log(OR) vs MAF
# negative log(OR)
# Sum counts across genes
pooled_MAF <- combined_results[, lapply(.SD, function(x) sum(as.numeric(x), na.rm=TRUE)),
  by=.(dataset, maf), .SDcols=c("SPns", "SPs", "Pns", "Ps")]

# Calculate pooled logOR and SE
pooled_MAF[, logOR := log(SPns) + log(Ps) - log(SPs) - log(Pns)]
pooled_MAF[, SE := sqrt(1/SPns + 1/Ps + 1/SPs + 1/Pns)]

pooled_MAF[, `:=`(
  lower=logOR-1.96*SE,
  upper=logOR+1.96*SE,
  z=logOR/SE,
  p_value=2*pnorm(-abs(logOR/SE))
)]

# Exclude zero-cell thresholds
pooled_MAF[SPns <= 0 | SPs <= 0 | Pns <= 0 | Ps <= 0,
  c("logOR", "SE", "lower", "upper", "z", "p_value") := NA_real_]

# Restrict to MAF < 0.45
pooled_plot_dt <- pooled_MAF[maf < 0.45 & is.finite(logOR)]

p_pooled_logOR <- ggplot(pooled_plot_dt,
  aes(x=maf, y=logOR, color=dataset, fill=dataset, group=dataset)) +
  geom_hline(yintercept=0, linetype="dashed", color="black") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=0.15, color=NA) +
  geom_line(linewidth=0.9) +
  geom_point(size=2.5) +
  scale_x_continuous(breaks=seq(0.05, 0.40, 0.05)) +
  labs(
    x="MAF threshold",
    y="Pooled log odds ratio",
    color=NULL, fill=NULL
  ) +
  theme_classic(base_size=12) +
  theme(legend.position="top")

p_pooled_logOR

# 
pooled_MAF <- combined_results[, lapply(.SD, function(x) sum(as.numeric(x), na.rm=TRUE)),
  by=.(dataset, maf), .SDcols=c("SPns", "SPs", "Pns", "Ps")]

pooled_MAF[, logOR := log(SPs) + log(Pns) - log(SPns) - log(Ps)]
pooled_MAF[, SE := sqrt(1/SPns + 1/Ps + 1/SPs + 1/Pns)]

pooled_MAF[, `:=`(
  lower=logOR-1.96*SE,
  upper=logOR+1.96*SE,
  p_value=2*pnorm(-abs(logOR/SE))
)]

pooled_MAF[SPns <= 0 | SPs <= 0 | Pns <= 0 | Ps <= 0,
  c("logOR", "SE", "lower", "upper", "p_value") := NA_real_]

p_pooled_logOR <- ggplot(pooled_MAF[maf < 0.45 & is.finite(logOR)],
  aes(x=maf, y=logOR, color=dataset, fill=dataset, group=dataset)) +
  geom_hline(yintercept=0, linetype="dashed", color="black") +
  geom_ribbon(aes(ymin=lower, ymax=upper), alpha=0.15, color=NA) +
  geom_line(linewidth=0.9) +
  geom_point(size=2.5) +
  scale_x_continuous(breaks=seq(0.05, 0.40, 0.05)) +
  labs(x="MAF threshold", y="Pooled log odds ratio", color=NULL, fill=NULL) +
  theme_classic(base_size=12) +
  theme(legend.position="top")

p_pooled_logOR