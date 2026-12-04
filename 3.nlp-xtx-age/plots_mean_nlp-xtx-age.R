library(data.table)
library(ggplot2)
library(foreach)


# load tables (including non-shared and shared variation, both TSP/conv and different)
# poolseq_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.12_2026.nlp.polyMAF5.shared.bothMelSim.classed.fbgn.rds")
poolseq_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.12_2026.nlp.polyMAF5.shared.bothMelSim.classed.rds")
inbred_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/classed/dsim3.signor.DGRP2.source_BCM-HGSC.11_2026.shared.bothMelSim.0.05MAFfilter.classed.fbgn.rds")

load("/project/berglandlab/anjali/drosophila_polymorphism/data_files/nlp/xtx_c2.Rdata")
xtx <- xc
rm(xc)

age <- fread("/project/berglandlab/anjali/drosophila_polymorphism/data_files/nlp/AlleleAges.VA.cm_GEVA.txt")
age[,chr:=tstrsplit(id, "\\.")[[1]]]
age[,pos:=position]

cand_classes <- c("A", "B", "F", "G", "O", "P", "X", "Y")
tsp_classes <- c("A", "B")
conv_classes <- c("F", "G", "O", "P", "X", "Y")


class_cols <- c(
  "TSP Candidates"="#FF8A80",
  "Convergent"="#66D9E0",
  "Other"="grey75"
)


inbred_dt <- merge(inbred_dt, poolseq_dt[, .(chr, pos, nLocales_poly_proj_round_mel, nLocales_poly_proj_round_sim)], by=c("chr", "pos"), all.x=T)

inbred_dt[classification%in%tsp_classes, class:="TSP Candidates"]
inbred_dt[classification%in%conv_classes, class:="Convergent"]
inbred_dt[!classification%in%cand_classes, class := "Other"]

poolseq_dt[classification%in%tsp_classes, class:="TSP Candidates"]
poolseq_dt[classification%in%conv_classes, class:="Convergent"]
poolseq_dt[!classification%in%cand_classes, class := "Other"]

shared_dt <- rbind(
  inbred_dt[class %in% c("TSP Candidates","Convergent", "Other"), dataset := "Inbred"],
  poolseq_dt[class %in% c("TSP Candidates","Convergent", "Other"), dataset := "PoolSeq"], 
  fill=T
)

# add XtXst
shared_dt <- merge(shared_dt, xtx[, .(chr, pos, XtXst)], by=c("chr", "pos"), all.x=T)
# poolseq_dt <- merge(poolseq_dt, xtx[, .(chr, pos, XtXst)], by=c("chr", "pos"), all.x=T)

# add age info
shared_dt <- merge(shared_dt, age[, .(chr, pos, PostMode, PostMean, PostMedian)], by=c("chr", "pos"), all.x=T)
# poolseq_dt <- merge(poolseq_dt, age[, .(chr, pos, PostMode, PostMean, PostMedian)], by=c("chr", "pos"), all.x=T)


### 1. Age - geva allele age mel (generations)
### AGE
age_dt <- shared_dt[!is.na(PostMean) & 
  (is.na(nLocales_poly_proj_round_mel) | nLocales_poly_proj_round_mel >= 20) 
  & (is.na(nLocales_poly_proj_round_sim) | nLocales_poly_proj_round_sim >= 5)
  &  (!is.na(nLocales_poly_proj_round_mel) | !is.na(nLocales_poly_proj_round_sim))
  # (nLocales_poly_proj_round_mel >= 20 | nLocales_poly_proj_round_sim >= 5)
  , .(
    mean_age=mean(PostMean),
    stderr=sd(PostMean)/sqrt(.N),
    n=.N
), by=.(class,dataset)]

# age_dt <- shared_dt[!is.na(PostMean) &
#     (is.na(nLocales_poly_proj_round_mel) | nLocales_poly_proj_round_mel >= 20) &
#     (is.na(nLocales_poly_proj_round_sim) | nLocales_poly_proj_round_sim >= 5) &
#     (!is.na(nLocales_poly_proj_round_mel) | !is.na(nLocales_poly_proj_round_sim)), .(
#     mean_age=mean(PostMean),
#     stderr=sd(PostMean)/sqrt(.N),
#     n=.N
# ), by=.(class,dataset)]
age_dt[, ci:=qt(0.975,n-1)*stderr]# make error bars 95% CI 
age_dt[, dataset:=factor(dataset,levels=c("Inbred","PoolSeq"))]
age_dt[, class:=factor(class,levels=c("TSP Candidates","Convergent","Other"))]


p_age <- ggplot(age_dt,aes(x=class,y=mean_age,color=class))+
    geom_point(size=3)+
    geom_errorbar(aes(ymin=(mean_age-(1*stderr)),ymax=(mean_age+(1*stderr))),width=0.3)+
    # geom_errorbar(aes(ymin=mean_age-ci,ymax=mean_age+ci),width=0.3) +
    facet_wrap(~dataset,nrow=1)+
    scale_color_manual(values=class_cols)+
    labs(title=NULL,x=NULL,y="Mean allele age (generations)",color=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="none",
        panel.spacing.x=unit(3,"lines")
    )

p_age

# 1b. ecdf
age_ecdf_dt <- shared_dt[!is.na(PostMean) 
  & (is.na(nLocales_poly_proj_round_mel) | nLocales_poly_proj_round_mel >= 20) 
  & (is.na(nLocales_poly_proj_round_sim) | nLocales_poly_proj_round_sim >= 5)
  &  (!is.na(nLocales_poly_proj_round_mel) | !is.na(nLocales_poly_proj_round_sim))]
age_ecdf_dt[, dataset:=factor(dataset,levels=c("Inbred","PoolSeq"))]
age_ecdf_dt[, class:=factor(class,levels=c("TSP Candidates","Convergent","Other"))]

p_age_ecdf <- ggplot(age_ecdf_dt[classification%in%cand_classes],aes(x=PostMean,color=class))+
    stat_ecdf(linewidth=0.9)+
    facet_wrap(~dataset,nrow=1)+
    scale_color_manual(values=class_cols)+
    labs(title=NULL,x="Allele age (generations)",y="Proportion",color=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="bottom",
        panel.spacing.x=unit(3,"lines")
    )

p_age_ecdf

# 1c. violin
### 1c. Age violin + boxplot

age_violin_dt <- shared_dt[
  !is.na(PostMean) & (PostMean > 0) & (!is.na(variant.id_mel)) &
  (is.na(nLocales_poly_proj_round_mel) | nLocales_poly_proj_round_mel >= 1) &
  (is.na(nLocales_poly_proj_round_sim) | nLocales_poly_proj_round_sim >= 1) &
  (!is.na(nLocales_poly_proj_round_mel) | !is.na(nLocales_poly_proj_round_sim))
]

age_violin_dt[, dataset:=factor(dataset,levels=c("Inbred","PoolSeq"))]
age_violin_dt[, class:=factor(class,levels=c("TSP Candidates","Convergent","Other"))]

p_age_violin <- ggplot(age_violin_dt[classification %in% cand_classes],aes(x=class,y=PostMean,fill=class))+
    geom_violin(trim=FALSE,scale="width",linewidth=0.3)+
    geom_boxplot(width=0.15,outlier.shape=NA,fill="white",linewidth=0.3)+
    facet_wrap(~dataset,nrow=1)+
    scale_fill_manual(values=class_cols)+
    labs(title=NULL,x=NULL,y="Allele age (generations)",fill=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="none",
        panel.spacing.x=unit(3,"lines")
    )

p_age_violin

### 2. mel NLP 
# 2a. mean 
nlp_mel_dt <- shared_dt[
  !is.na(nLocales_poly_proj_round_mel) & nLocales_poly_proj_round_mel >= 20
  & (is.na(nLocales_poly_proj_round_sim) | nLocales_poly_proj_round_sim >= 5), .(
    mean_nlp=mean(nLocales_poly_proj_round_mel),
    stderr=sd(nLocales_poly_proj_round_mel)/sqrt(.N),
    n=.N
), by=.(class,dataset)]

nlp_mel_dt[, ci:=qt(0.975,n-1)*stderr]
nlp_mel_dt[, dataset:=factor(dataset,levels=c("Inbred","PoolSeq"))]
nlp_mel_dt[, class:=factor(class,levels=c("TSP Candidates","Convergent","Other"))]

p_nlp_mel <- ggplot(nlp_mel_dt,aes(x=class,y=mean_nlp,color=class))+
    geom_point(size=3)+
    # geom_errorbar(aes(ymin=mean_nlp-ci,ymax=mean_nlp+ci),width=0.3)+
    geom_errorbar(aes(ymin=(mean_nlp-(3*stderr)),ymax=(mean_nlp+(3*stderr))),width=0.3)+
    facet_wrap(~dataset,nrow=1)+
    scale_color_manual(values=class_cols)+
    labs(title=NULL,x=NULL,y="Mean mel NLP",color=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="none",
        panel.spacing.x=unit(3,"lines")
    )

p_nlp_mel

# 2b. violin
nlp_mel_plot_dt <- shared_dt[
  !is.na(nLocales_poly_proj_round_mel) & nLocales_poly_proj_round_mel >= 20
  & (is.na(nLocales_poly_proj_round_sim) | nLocales_poly_proj_round_sim >= 5)]

nlp_mel_plot_dt[, dataset:=factor(dataset,levels=c("Inbred","PoolSeq"))]
nlp_mel_plot_dt[, class:=factor(class,levels=c("TSP Candidates","Convergent","Other"))]

p_nlp_mel <- ggplot(nlp_mel_plot_dt,aes(x=class,y=nLocales_poly_proj_round_mel,fill=class))+
    geom_violin(trim=FALSE,scale="width",linewidth=0.3)+
    geom_boxplot(width=0.15,outlier.shape=NA,fill="white",linewidth=0.3)+
    facet_wrap(~dataset,nrow=1)+
    scale_fill_manual(values=class_cols)+
    labs(title=NULL,x=NULL,y="mel NLP",fill=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="none",
        panel.spacing.x=unit(3,"lines")
    )

p_nlp_mel

p_nlp_mel <- ggplot(nlp_mel_plot_dt[classification%in%cand_classes], aes(x=class,y=nLocales_poly_proj_round_mel,fill=class)) +
  geom_violin(trim=FALSE,scale="width",adjust=1.2,linewidth=0.3) +
  geom_boxplot(width=0.13,outlier.shape=NA,fill="white",linewidth=0.3) +
  facet_wrap(~dataset,nrow=1) +
  scale_fill_manual(values=class_cols) +
  scale_y_continuous(breaks=seq(75,140,10)) +
  coord_cartesian(ylim=c(75,140)) +
  labs(x=NULL,y="NLP") +
  theme_classic() +
  theme(
    text=element_text(size=12),
    axis.text.x=element_text(angle=30,hjust=1),
    strip.background=element_blank(),
    strip.text=element_text(size=12,face="bold"),
    legend.position="none",
    panel.spacing.x=unit(3,"lines")
  )

p_nlp_mel

# 2c. density
p_nlp_mel_density <- ggplot(nlp_mel_plot_dt,aes(x=nLocales_poly_proj_round_mel,fill=class,color=class))+
    geom_density(alpha=0.3,linewidth=0.8)+
    facet_wrap(~dataset,nrow=1)+
    scale_fill_manual(values=class_cols)+
    scale_color_manual(values=class_cols)+
    labs(title=NULL,x="mel NLP",y="Density",fill=NULL,color=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="bottom",
        panel.spacing.x=unit(3,"lines")
    )

p_nlp_mel_density

# 2d. ecdf
p_nlp_mel_ecdf <- ggplot(nlp_mel_plot_dt[classification%in%cand_classes],aes(x=nLocales_poly_proj_round_mel,color=class))+
    stat_ecdf(linewidth=0.9)+
    facet_wrap(~dataset,nrow=1)+
    scale_color_manual(values=class_cols)+
    labs(title=NULL,x="mel NLP",y="Proportion",color=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="bottom",
        panel.spacing.x=unit(3,"lines")
    )

p_nlp_mel_ecdf

# 2e. boxplots
p_nlp_mel_box <- ggplot(nlp_mel_plot_dt,aes(x=class,y=nLocales_poly_proj_round_mel,fill=class))+
    geom_boxplot(width=0.6,outlier.shape=NA,linewidth=0.3)+
    facet_wrap(~dataset,nrow=1)+
    scale_fill_manual(values=class_cols)+
    labs(title=NULL,x=NULL,y="mel NLP",fill=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="none",
        panel.spacing.x=unit(3,"lines")
    )

p_nlp_mel_box

### 2.2 Sim NLP - diagnostic violin plot
# sim NLP violin plot
nlp_sim_plot_dt <- shared_dt[
  !is.na(nLocales_poly_proj_round_sim) & nLocales_poly_proj_round_sim >= 5 &
  (is.na(nLocales_poly_proj_round_mel) | nLocales_poly_proj_round_mel >= 20)
]
nlp_sim_plot_dt[, dataset := factor(dataset, levels=c("Inbred","PoolSeq"))]
nlp_sim_plot_dt[, class := factor(class, levels=c("TSP Candidates","Convergent","Other"))]

p_nlp_sim <- ggplot(nlp_sim_plot_dt, aes(x=class,y=nLocales_poly_proj_round_sim,fill=class)) +
  geom_violin(trim=FALSE,scale="width",linewidth=0.3) +
  geom_boxplot(width=0.15,outlier.shape=NA,fill="white",linewidth=0.3) +
  facet_wrap(~dataset,nrow=1) +
  scale_fill_manual(values=class_cols) +
  labs(title=NULL,x=NULL,y="sim NLP",fill=NULL) +
  theme_classic() +
  theme(
    text=element_text(size=12),
    axis.text.x=element_text(angle=30,hjust=1),
    strip.background=element_blank(),
    strip.text=element_text(size=12,face="bold"),
    legend.position="none",
    panel.spacing.x=unit(3,"lines")
  )

p_nlp_sim

### 3. XtXst
xtx_plot_dt <- shared_dt[nLocales_poly_proj_round_mel >= 20 & nLocales_poly_proj_round_sim >= 5]

xtx_plot_dt <- xtx_plot_dt[!is.na(XtXst) & !is.na(class), .(XtXst, classification, class, dataset)]

xtx_plot_dt[, dataset:=factor(dataset,levels=c("Inbred","PoolSeq"))]
xtx_plot_dt[, class:=factor(class,levels=c("TSP Candidates","Convergent", "Other"))]

### 3a. ECDF

p_xtx_ecdf <- ggplot(xtx_plot_dt[class%in%c("TSP Candidates", "Convergent")],aes(x=XtXst,color=class))+
    stat_ecdf(linewidth=0.9)+
    facet_wrap(~dataset,nrow=1)+
    scale_color_manual(values=class_cols)+
    labs(title=NULL, x="XtXst",y="Proportion",color=NULL)+
    theme_classic()+
    theme(
            text=element_text(size=12),
            axis.text.x=element_text(angle=30,hjust=1),
            strip.background=element_blank(),
            strip.text=element_text(size=12,face="bold"),
            legend.position="bottom",
            panel.spacing.x=unit(3,"lines")
        )
p_xtx_ecdf


### 3b. Violin + boxplot

p_xtx_violin <- ggplot(xtx_plot_dt[class%in%c("TSP Candidates", "Convergent")],aes(x=class,y=XtXst,fill=class))+
    geom_violin(trim=FALSE,scale="width", linewidth=0.3)+
    geom_boxplot(width=0.15,outlier.shape=NA,fill="white", linewidth=0.3)+
    facet_wrap(~dataset,nrow=1)+
    scale_fill_manual(values=class_cols)+
    labs(title=NULL, x=NULL,y="XtXst",fill=NULL)+
    theme_classic()+
    theme(
            text=element_text(size=12),
            axis.text.x=element_text(angle=30,hjust=1),
            strip.background=element_blank(),
            strip.text=element_text(size=12,face="bold"),
            legend.position="none",
            panel.spacing.x=unit(3,"lines")
        )
p_xtx_violin

### 3c. Density Plot
p_xtx_density <- ggplot(xtx_plot_dt[class%in%c("TSP Candidates", "Convergent")],aes(x=XtXst,fill=class,color=class))+
    geom_density(alpha=0.3,linewidth=0.8)+
    facet_wrap(~dataset,nrow=1)+
    scale_fill_manual(values=class_cols)+
    scale_color_manual(values=class_cols)+
    labs(
        title=NULL,
        x="XtXst",
        y="Density",
        fill=NULL,
        color=NULL
    )+
    theme_classic()+
    theme(
        text=element_text(size=12),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="bottom",
        panel.spacing.x=unit(3,"lines")
    )

p_xtx_density

### 3d. Tail enrichment

get_tail_enrichment <- function(data,dataset) {
    p_vals <- seq(.01,.50,.01)
    rbindlist(lapply(p_vals,function(p) {
        lower <- quantile(data$XtXst,p,na.rm=TRUE)
        upper <- quantile(data$XtXst,1-p,na.rm=TRUE)
        rbind(
            data.table(p=p,class="TSP Candidates",tail="Lower",enrichment=mean(data[class=="TSP Candidates",XtXst]<=lower)/p),
            data.table(p=p,class="TSP Candidates",tail="Upper",enrichment=mean(data[class=="TSP Candidates",XtXst]>=upper)/p),
            data.table(p=p,class="Convergent",tail="Lower",enrichment=mean(data[class=="Convergent",XtXst]<=lower)/p),
            data.table(p=p,class="Convergent",tail="Upper",enrichment=mean(data[class=="Convergent",XtXst]>=upper)/p)
        )
    }))[,dataset:=dataset]
}

tail_dt <- rbind(
    get_tail_enrichment(inbred_dt[class %in% c("TSP Candidates","Convergent") & !is.na(XtXst)],"Inbred"),
    get_tail_enrichment(poolseq_dt[class %in% c("TSP Candidates","Convergent") & !is.na(XtXst)],"PoolSeq")
)

tail_dt[,dataset:=factor(dataset,levels=c("Inbred","PoolSeq"))]
tail_dt[,tail:=factor(tail,levels=c("Lower","Upper"))]

p_xtx_tail <- ggplot(tail_dt,aes(x=p,y=enrichment,color=class,linetype=class,group=class))+
    geom_smooth(method="loess",se=FALSE,span=0.35,linewidth=0.9)+
    geom_hline(yintercept=1,linetype="dashed",color="grey60")+
    facet_grid(tail~dataset)+
    scale_color_manual(values=class_cols)+
    scale_x_continuous(labels=scales::percent,breaks=c(.01,.05,.10,.25,.50))+
    scale_linetype_manual(values=c("TSP Candidates"="solid","Convergent"="33"))+
    labs(x="Tail size",y="XtXst tail enrichment",color=NULL,linetype=NULL)+
    theme_classic(base_size=12)+
    theme(legend.position="top")

p_xtx_tail

############################################################################
### COMBINED FIGURE
############################################################################
p_population_panels <-
  (p_nlp_mel + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank())) /
  (p_age_violin + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
                        strip.text=element_blank())) /
  (p_xtx_violin + theme(strip.text=element_blank()))

p_population_panels

#############################################################################
### SUMMARY TABLE
# KW (Kruskal Wallis) test = non parametric t test 

# Combine distributions
dist_dt <- rbindlist(list(
  shared_dt[
    is.finite(PostMean) & PostMean > 0 & !is.na(variant.id_mel) &
    (is.na(nLocales_poly_proj_round_mel) | nLocales_poly_proj_round_mel >= 1) &
    (is.na(nLocales_poly_proj_round_sim) | nLocales_poly_proj_round_sim >= 1) &
    (!is.na(nLocales_poly_proj_round_mel) | !is.na(nLocales_poly_proj_round_sim)),
    .(dataset, class, metric="Age", value=PostMean)
  ],
  shared_dt[
    !is.na(nLocales_poly_proj_round_mel) & nLocales_poly_proj_round_mel >= 20 &
    (is.na(nLocales_poly_proj_round_sim) | nLocales_poly_proj_round_sim >= 5),
    .(dataset, class, metric="mel NLP", value=nLocales_poly_proj_round_mel)
  ],
  shared_dt[
    nLocales_poly_proj_round_mel >= 20 & nLocales_poly_proj_round_sim >= 5 &
    is.finite(XtXst),
    .(dataset, class, metric="XtXst", value=XtXst)
  ]
))

# Distribution summaries
summary_dt <- dist_dt[, .(
  n=.N,
  mean=mean(value),
  sd=sd(value),
  median=median(value),
  Q1=quantile(value,0.25,names=FALSE),
  Q3=quantile(value,0.75,names=FALSE),
  min=min(value),
  max=max(value)
), by=.(metric,dataset,class)]

# Kruskal-Wallis: TSP Candidates vs Convergent
kw_dt <- dist_dt[class %in% c("TSP Candidates","Convergent"),
  {
    test <- kruskal.test(value ~ factor(class,levels=c("TSP Candidates","Convergent")))
    .(
      KW_chisq=unname(test$statistic),
      df=unname(test$parameter),
      p_value=test$p.value
    )
  },
  by=.(metric,dataset)
]

# Correct for multiple testing (6 comparisons)
kw_dt[,p_adj_Bonferroni:=p.adjust(p_value,method="bonferroni")]
# kw_dt[, p_adj_BH:=p.adjust(p_value,method="BH")]

# Combine
summary_table <- merge(summary_dt,kw_dt,by=c("metric","dataset"),all.x=TRUE)

# Order and round
setorder(summary_table,metric,dataset,class)
summary_table[, `:=`(
  mean=round(mean,2),
  sd=round(sd,2),
  median=round(median,2),
  Q1=round(Q1,2),
  Q3=round(Q3,2),
  min=round(min,2),
  max=round(max,2),
  KW_chisq=round(KW_chisq,3),
  p_value=signif(p_value,3),
  p_adj_Bonferroni=signif(p_adj_Bonferroni,3)
  # p_adj_BH=signif(p_adj_BH,3)
)]

summary_table



### looking at overlap - OLD
pool_tsp <- poolseq_dt[classification%in%tsp_classes, .(chr, pos, classification, aa_ref_mel, aa_alt_mel, nLocales_poly_proj_round_mel, nLocales_poly_proj_round_sim, poly_af_mel, poly_af_sim)]
inbred_tsp <- inbred_dt[classification%in%tsp_classes, .(chr, pos, classification, aa_ref_mel, aa_alt_mel, maf_mel, maf_sim, n_samps_mel, n_samps_sim)]
tsp_overlap <- merge(pool_tsp, inbred_tsp, by = c("chr", "pos"), suffixes=c("_pool", "_inbred"))
hist(tsp_overlap$poly_af_mel)
hist(tsp_overlap$poly_af_sim)

plot_concordance <- function(dt, x, y, label, log = FALSE) {

  plot_dt <- dt[!is.na(get(x)) & !is.na(get(y))]

  if (log) {
    plot_dt[, x_plot := log10(get(x) + 1)]
    plot_dt[, y_plot := log10(get(y) + 1)]
    axis_lab <- paste0("log10(", label, " + 1)")
  } else {
    plot_dt[, x_plot := get(x)]
    plot_dt[, y_plot := get(y)]
    axis_lab <- label
  }

  rho <- cor(
    plot_dt[[x]],
    plot_dt[[y]],
    method = "spearman"
  )

  ggplot(plot_dt, aes(x = x_plot, y = y_plot)) +
    geom_point(alpha = 0.15, size = 0.7) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = "dashed"
    ) +
    coord_equal() +
    labs(
      x = paste("mel", axis_lab),
      y = paste("sim", axis_lab),
      title = label,
      subtitle = paste0(
        "Spearman rho = ", round(rho, 3),
        " | n = ", nrow(plot_dt)
      )
    ) +
    theme_classic()
}

# 1. NLP (PoolSeq)
p_nlp <- plot_concordance(
  tsp_overlap,
  x = "nLocales_poly_proj_round_mel",
  y = "nLocales_poly_proj_round_sim",
  label = "NLP",
  log = TRUE
)

# 2. poly_af (PoolSeq)
p_polyaf <- plot_concordance(
  tsp_overlap,
  x = "poly_af_mel",
  y = "poly_af_sim",
  label = "poly_af"
)

# 3. n_samps (Inbred)
p_nsamps <- plot_concordance(
  tsp_overlap,
  x = "n_samps_mel",
  y = "n_samps_sim",
  label = "n_samps"
)

p_nlp
p_polyaf
p_nsamps





load("/project/berglandlab/anjali/drosophila_polymorphism/data_files/nlp/xtx_c2.Rdata")
xtx <- xc
rm(xc)

# load("/project/berglandlab/anjali/drosophila_polymorphism/data_files/nlp/Drosophila_melanogaster.11_08_2026.nlpTable.paramask.genmap.busco.repeatmask.wmdust.Rdata")
# mel_nlp <- nlp  
# rm(nlp)
# load("/project/berglandlab/anjali/drosophila_polymorphism/data_files/nlp/Drosophila_simulans.17_06_2026.nlpTable.Rdata")
# sim_nlp <- nlp
# rm(nlp)


age <- fread("/project/berglandlab/anjali/drosophila_polymorphism/data_files/nlp/AlleleAges.VA.cm_GEVA.txt")
age[,chr:=tstrsplit(id, "\\.")[[1]]]
age[,pos:=position]

cand_classes <- c("A", "B", "F", "G", "O", "P", "X", "Y")


# rm(var)
cand_classes <- c("A", "B", "F", "G", "O", "P", "X", "Y")
var <- voi[classification%in%(cand_classes)]
var <- merge(var, xtx[, .(chr, pos, XtXst)], by.y=c("chr", "pos"), by.x=c("chr_dm6", "pos_dm6"), all.x=T)
var[classification%in%c("A", "B"), class:="tsp"]
var[classification%in%c("F", "G", "O", "P", "X", "Y"), class:="conv"]

# var <- merge(var, mel_nlp[, .(chr, pos, nLocales_poly)],
#     by.x=c("chr_dm6", "pos_dm6"), by.y=c("chr", "pos"), all.x=T)
# setnames(var, "nLocales_poly", "nLocales_poly_mel")

# var <- merge(var, sim_nlp[, .(chr, pos, nLocales_poly)], 
#     by.x=c("chr_dm6", "pos_dm6"), by.y=c("chr", "pos"),  all.x=T)
# setnames(var, "nLocales_poly", "nLocales_poly_sim")



var <- merge(var, age[, .(chr, pos, PostMode, PostMean, PostMedian)], by.y=c("chr", "pos"), by.x=c("chr_dm6", "pos_dm6"), all.x=T)


ggplot(data=var, aes(x=class, y=XtXst)) + geom_boxplot()
ggplot(data=var, aes(x=classification, y=XtXst)) + geom_boxplot()
# ggplot(data=var, aes(x=class, y=mean(XtXst))) + geom_point()

plot_dt <- var[!is.na(XtXst), 
    .(mean_XtXst = mean(XtXst),
    stderr = sd(XtXst)/sqrt(.N),
    n = .N),
    by = class]

ggplot(data = plot_dt, aes(x=class, y=mean_XtXst)) + geom_point(size=3) +
    geom_errorbar(aes(ymin = mean_XtXst - stderr, ymax = mean_XtXst + stderr), width = 0.2)

### ANOVA
anova(lm(XtXst ~ class, data=var[!is.na(XtXst)]))
summary(lm(XtXst ~ class, data = var[!is.na(XtXst)]))

### age from geva - mel-only age estimates 

anova(lm(PostMean ~ class, data = var[!is.na(PostMean)]))

plot_dt <- var[!is.na(PostMean), 
    .(mean_age = mean(PostMean),
    stderr = sd(PostMean)/sqrt(.N),
    n = .N),
    by = class]

ggplot(data = plot_dt, aes(x=class, y=mean_age)) + geom_point(size=3) +
    geom_errorbar(aes(ymin = mean_age - stderr, ymax = mean_age + stderr), width = 0.2)

# ### skip plot, too confusing
# ### age vs XtXst 
# plot_dt <- var[class=="conv" & !is.na(PostMean) & !is.na(XtXst)]

# plot_dt[, age_bin := cut(
#     PostMean,
#     breaks = seq(min(PostMean), max(PostMean), length.out = 20),
#     include.lowest = TRUE
# )]

# plot_dt <- plot_dt[, .(
#     mean_XtXst = mean(XtXst),
#     stderr = sd(XtXst)/sqrt(.N),
#     n = .N
# ), by = age_bin]

# ggplot(data = plot_dt, aes(x=age_bin, y=mean_XtXst)) + geom_point(size=2) +
#     geom_errorbar(aes(ymin = mean_XtXst - stderr, ymax = mean_XtXst + stderr), width = 0.2) + 
#     theme(axis.text.x = element_text(angle = 45, hjust = 1))


# ggplot(plot_dt, aes(x = PostMean, y = XtXst)) +
#   geom_point(alpha = 0.05, size = 0.3) +
#   geom_smooth(method = "loess", se = TRUE) +
#   theme_minimal()



########################################################3
# mean nlp vs class(ification)

spp = "mel"
# spp = "sim"

nlp <- paste0("nLocales_poly_", spp)

plot_dt <- var[!is.na(get(nlp)), 
    .(mean_nlp = mean(get(nlp)),
    stderr = sd(get(nlp))/sqrt(.N),
    n = .N),
    by = class]

ggplot(data = plot_dt, aes(x=class, y=mean_nlp)) + geom_point(size=3) +
    geom_errorbar(aes(ymin = mean_nlp - stderr, ymax = mean_nlp + stderr), width = 0.2)


# plot mel and sim mean nlp color-coded 
plot_dt <- rbindlist(list(
  var[!is.na(nLocales_poly_mel),
      .(mean_nlp = mean(nLocales_poly_mel),
        stderr = sd(nLocales_poly_mel)/sqrt(.N),
        n = .N,
        species = "mel"),
      by = class]
#       ,

#   var[!is.na(nLocales_poly_sim),
#       .(mean_nlp = mean(nLocales_poly_sim),
#         stderr = sd(nLocales_poly_sim)/sqrt(.N),
#         n = .N,
#         species = "sim"),
#       by = class]
))

ggplot(plot_dt, aes(x = class, y = mean_nlp, color = species, group = species)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = mean_nlp - stderr, ymax = mean_nlp + stderr),
    width = 0.2, position = position_dodge(width = 0.5))


################################################3
### XtXst - tails
# estimate proportion of conv/tsp in tails
# filter for MAF, global, or nlp frequency 

# what fraction of conv variants are in the lower vs upper tail? tsp variants? 
    # can't ask "in the tail, what fraction are conv vs tsp" because num tsp >> conv

get_tail_props <- function(data, p = 0.05) {

  lower <- quantile(data$XtXst, p, na.rm = TRUE)
  upper <- quantile(data$XtXst, 1 - p, na.rm = TRUE)

  data[, .(
    lower_tail  = mean(XtXst <= lower, na.rm = TRUE),
    upper_tail = mean(XtXst >= upper, na.rm = TRUE)
  ), by = class]
}

p_vals <- c(
    0.01,
    0.05,
    0.10,
    0.30
)

var_filt <- var[
    nLocales_poly_mel > 20 & !is.na(XtXst)
    # nLocales_poly_sim > 20
]

plot_dt <- rbindlist(lapply(p_vals, function(p) {

  tmp <- get_tail_props(var_filt, p)

  melt(tmp,
       id.vars = "class",
       measure.vars = c("lower_tail", "upper_tail"),
       variable.name = "tail",
       value.name = "prop")[, `:=`
       (p = p,
       prop_norm = prop / p
       )]
}))

ggplot(plot_dt, aes(x = class, y = prop_norm, fill = tail)) +
  geom_col(position = "dodge") +
  facet_wrap(~p, labeller = label_both) +
  geom_hline(
        yintercept = 1,
        linetype = "dashed"
    )




### XtXst: proportion of TSP / Conv variants in tail as a function of p
### mel NLP only

var_filt <- var[
  nLocales_poly_mel > 20 &
  !is.na(XtXst)
]

get_tail_props <- function(data, p) {

  lower <- quantile(data$XtXst, p, na.rm = TRUE)
  upper <- quantile(data$XtXst, 1 - p, na.rm = TRUE)

  data[, .(
    lower_tail = mean(XtXst <= lower),
    upper_tail = mean(XtXst >= upper)
  ), by = class]
}

p_vals <- seq(0.01, 0.50, by = 0.01)

plot_dt <- rbindlist(lapply(p_vals, function(p) {

  tmp <- get_tail_props(var_filt, p)

  melt(
    tmp,
    id.vars = "class",
    measure.vars = c("lower_tail", "upper_tail"),
    variable.name = "tail",
    value.name = "prop"
  )[, p := p]
}))

plot_dt[, tail := fifelse(
  tail == "lower_tail",
  "Lower",
  "Upper"
)]

ggplot(
  plot_dt,
  aes(
    x = p,
    y = prop,
    color = class,
    linetype = tail,
    group = interaction(class, tail)
  )
) +
  geom_line(linewidth = 1) +
  geom_hline(
    aes(yintercept = p),
    linetype = "dashed",
    color = "grey50"
  ) +
  scale_x_continuous(
    labels = scales::percent,
    breaks = c(.01, .05, .10, .25, .50)
  ) +
  scale_y_continuous(
    labels = scales::percent
  ) +
  labs(
    x = "Tail size (p)",
    y = "Proportion of variants in tail",
    color = NULL,
    linetype = NULL
  ) +
  theme_classic()

  ### y-axis = enrichment
plot_dt[, enrichment := prop / p]

ggplot(
  plot_dt,
  aes(
    x = p,
    y = enrichment,
    color = class,
    linetype = tail,
    group = interaction(class, tail)
  )
) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  scale_x_continuous(
    labels = scales::percent,
    breaks = c(.01, .05, .10, .25, .50)
  ) +
  labs(
    x = "Tail size (p)",
    y = "Tail enrichment",
    color = NULL,
    linetype = NULL
  ) +
  theme_classic()




### INBRED & POOLSEQ
prepare_var <- function(voi) {

  var <- voi[classification %in% cand_classes]

  # XtXst
  var <- merge(
    var,
    xtx[, .(chr, pos, XtXst)],
    by.y = c("chr", "pos"),
    by.x = c("chr_dm6", "pos_dm6"),
    all.x = TRUE
  )

  # TSP vs Conv
  var[
    classification %in% c("A", "B"),
    class := "TSP"
  ]

  var[
    classification %in% c("F", "G", "O", "P", "X", "Y"),
    class := "Conv"
  ]

  # # mel NLP ONLY
  # var <- merge(
  #   var,
  #   mel_nlp[, .(chr, pos, nLocales_poly)],
  #   by.x = c("chr_dm6", "pos_dm6"),
  #   by.y = c("chr", "pos"),
  #   all.x = TRUE
  # )

  setnames(var, "nLocales_poly", "nLocales_poly_mel")

  # GEVA age
  var <- merge(
    var,
    age[, .(chr, pos, PostMode, PostMean, PostMedian)],
    by.y = c("chr", "pos"),
    by.x = c("chr_dm6", "pos_dm6"),
    all.x = TRUE
  )

  var
}

inbred_var  <- prepare_var(inbred)
poolseq_var <- prepare_var(poolseq)

### AGE:
age_dt <- rbind(
  inbred_var[, .(
    mean_age = mean(PostMean, na.rm = TRUE),
    stderr = sd(PostMean, na.rm = TRUE) / sqrt(sum(!is.na(PostMean)))
  ), by = class][, dataset := "Inbred"],

  poolseq_var[, .(
    mean_age = mean(PostMean, na.rm = TRUE),
    stderr = sd(PostMean, na.rm = TRUE) / sqrt(sum(!is.na(PostMean)))
  ), by = class][, dataset := "PoolSeq"]
)
p_age <- ggplot(
  age_dt,
  aes(x = class, y = mean_age, color = dataset)
) +
  geom_point(
    position = position_dodge(width = 0.4),
    size = 3
  ) +
  geom_errorbar(
    aes(
      ymin = mean_age - stderr,
      ymax = mean_age + stderr
    ),
    position = position_dodge(width = 0.4),
    width = 0.2
  ) +
  labs(
    x = NULL,
    y = "Mean allele age",
    color = NULL
  ) +
  theme_classic()

### NLP
nlp_dt <- rbind(
  inbred_var[nLocales_poly_mel > 20, .(
    mean_nlp = mean(nLocales_poly_mel, na.rm = TRUE),
    stderr = sd(nLocales_poly_mel, na.rm = TRUE) /
      sqrt(sum(!is.na(nLocales_poly_mel)))
  ), by = class][, dataset := "Inbred"],

  poolseq_var[nLocales_poly_mel > 20, .(
    mean_nlp = mean(nLocales_poly_mel, na.rm = TRUE),
    stderr = sd(nLocales_poly_mel, na.rm = TRUE) /
      sqrt(sum(!is.na(nLocales_poly_mel)))
  ), by = class][, dataset := "PoolSeq"]
)
p_nlp <- ggplot(
  nlp_dt,
  aes(x = class, y = mean_nlp, color = dataset)
) +
  geom_point(
    position = position_dodge(width = 0.4),
    size = 3
  ) +
  geom_errorbar(
    aes(
      ymin = mean_nlp - stderr,
      ymax = mean_nlp + stderr
    ),
    position = position_dodge(width = 0.4),
    width = 0.2
  ) +
  labs(
    x = NULL,
    y = "Mean mel NLP",
    color = NULL
  ) +
  theme_classic()

### XTX
get_tail_enrichment <- function(data, dataset) {

  data <- data[
    nLocales_poly_mel > 20 &
    !is.na(XtXst)
  ]

  p_vals <- seq(.01, .50, .01)

  rbindlist(lapply(p_vals, function(p) {

    lower <- quantile(data$XtXst, p, na.rm = TRUE)
    upper <- quantile(data$XtXst, 1 - p, na.rm = TRUE)

    rbind(
      data.table(
        p = p,
        class = "TSP",
        tail = "Lower",
        enrichment = mean(data[class == "TSP", XtXst] <= lower) / p
      ),
      data.table(
        p = p,
        class = "TSP",
        tail = "Upper",
        enrichment = mean(data[class == "TSP", XtXst] >= upper) / p
      ),
      data.table(
        p = p,
        class = "Conv",
        tail = "Lower",
        enrichment = mean(data[class == "Conv", XtXst] <= lower) / p
      ),
      data.table(
        p = p,
        class = "Conv",
        tail = "Upper",
        enrichment = mean(data[class == "Conv", XtXst] >= upper) / p
      )
    )

  }))[, dataset := dataset]
}


tail_dt <- rbind(
  get_tail_enrichment(inbred_var, "Inbred"),
  get_tail_enrichment(poolseq_var, "PoolSeq")
)

p_xtx_tail <- ggplot(
  tail_dt,
  aes(
    x = p,
    y = enrichment,
    color = dataset,
    linetype = class,
    group = interaction(dataset, class)
  )
) +
  geom_line(linewidth = 1) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  scale_linetype_manual(
    values = c(
      "TSP" = "solid",
      "Conv" = "11"
    )) +
  facet_wrap(~tail) +
  scale_x_continuous(
    labels = scales::percent,
    breaks = c(.01, .05, .10, .25, .50)
  ) +
  labs(
    x = "Tail size",
    y = "XtXst tail enrichment",
    color = NULL,
    linetype = NULL
  ) +
  theme_classic()

# smoother
p_xtx_tail <- ggplot(
  tail_dt,
  aes(
    x = p,
    y = enrichment,
    color = dataset,
    linetype = class,
    group = interaction(dataset, class)
  )
) +
  geom_smooth(
    method = "loess",
    se = FALSE,
    span = 0.35,
    linewidth = 0.9
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey60"
  ) +
  facet_wrap(~tail, nrow = 1) +
  scale_x_continuous(
    labels = scales::percent,
    breaks = c(.01, .05, .10, .25, .50)
  ) +
  scale_linetype_manual(
    values = c(
      "TSP" = "solid",
      "Conv" = "dashed"
    )
  ) +
  labs(
    x = "Tail size",
    y = "XtXst tail enrichment",
    color = NULL,
    linetype = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

# move legend 
p_xtx_tail <- ggplot(
  tail_dt,
  aes(
    x = p,
    y = enrichment,
    color = dataset,
    linetype = class,
    group = interaction(dataset, class)
  )
) +
  geom_smooth(
    method = "loess",
    se = FALSE,
    span = 0.35,
    linewidth = 0.9
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey60"
  ) +
  facet_wrap(~tail, nrow = 1) +
  scale_x_continuous(
  limits = c(.01, .50),
  labels = scales::percent,
  breaks = c(.10, .25, .50)
) + 
  scale_linetype_manual(
    values = c(
      "TSP" = "solid",
      "Conv" = "33"
    )
  ) +
  labs(
    x = "Tail size",
    y = "XtXst tail enrichment",
    color = NULL,
    linetype = NULL
  ) +
  guides(
    color = guide_legend(order = 1),
    linetype = guide_legend(
      order = 2,
      override.aes = list(color = "grey20")
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text = element_text(color = "black")
  )

library(patchwork)
### 3 PANELS
# side by side by side
figure1 <- p_age + p_xtx_tail + p_nlp +
  plot_layout(widths = c(1, 3, 1))

# age and nlp side by side top
# xtx wide on bottom
p_age2 <- p_age +
  theme(legend.position = "none")

p_nlp2 <- p_nlp +
  theme(legend.position = "none")

p_xtx_tail2 <- p_xtx_tail +
  guides(
    color = guide_legend(order = 1),
    linetype = guide_legend(
      order = 2,
      override.aes = list(color = "grey20")
    )
  ) +
  theme(
    legend.position = "right",
    legend.box = "vertical"
  )

  figure1 <- (
  p_age2 + p_nlp2
) / p_xtx_tail2 +
  plot_layout(
    heights = c(1, 1.25)
  ) +
  plot_annotation(tag_levels = "A")