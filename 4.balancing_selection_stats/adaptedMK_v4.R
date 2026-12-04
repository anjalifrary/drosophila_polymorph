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
    results_dt <- "/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/geneLevel_analysis/MKish/asymptotic_adaptedMK_12_2026.rds"
} else if (dataset == "poolseq") {
    shared_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.11_2026.nlp.polyMAF5.shared.bothMelSim.classed.fbgn.rds")
    maf_cols <- c("poly_af_mel", "poly_af_sim")
    results_dt <- "/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/geneLevel_analysis/MKish/asymptotic_adaptedMK_12_2026.rds"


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

### alpha = 1 - (Ps * SPns)/(Pns * SPs)
### OR = 1 - alpha 
# positive alpha indicates balancing selection 
# Ps / Pns = within-species syn/ns polymorphism
# SPs / SPns = shared (both mel and sim) syn/ns polymorphism 

get_PsPns_SPsSPns <- function(dt, maf = 0.05){
    within_spp <- dt[!is.na(get(gene_col)) & !is.na(get(maf_col)) & 
        pmin(get(maf_col),1-get(maf_col)) >= maf]
    shared_dt <- dt[!is.na(get(gene_col)) & 
        classification%in%cand_classes & 
        !is.na(get(maf_cols[1])) & !is.na(get(maf_cols[2])) & 
        pmin(get(maf_cols[1]),1-get(maf_cols[1])) >= maf & 
        pmin(get(maf_cols[2]),1-get(maf_cols[2])) >= maf]

    # dt <- dt[!is.na(get(gene_col)) & !is.na(get(maf_col)) & pmin(get(maf_col), 1-get(maf_col)) >= maf]
    P_counts <- within_spp[is.na(get(other_var_col)), .(
        Ps=sum(get(effect_col)=="synonymous_variant",na.rm=TRUE),
        Pns=sum(get(effect_col)=="missense_variant",na.rm=TRUE)
    ), by=gene_col]

    shared_counts <- shared_dt[, .(
        SPs=sum(get(effect_col)=="synonymous_variant",na.rm=TRUE),
        SPns=sum(get(effect_col)=="missense_variant",na.rm=TRUE)
    ), by=gene_col]

    merge(P_counts,shared_counts,by=gene_col,all=TRUE)[
        , (c("Ps","Pns","SPs","SPns")) := 
            lapply(.SD,function(x) fifelse(is.na(x),0L,x)
        ), .SDcols=c("Ps","Pns","SPs","SPns")][, maf := maf]
    
}

maf_inputs <- c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50)

gene_counts <- rbindlist(lapply(maf_inputs, function(maf) get_PsPns_SPsSPns(shared_dt, maf)))
shared_class_counts <- rbindlist(lapply(maf_inputs, function(maf) {
    shared_dt[!is.na(get(gene_col)) & !is.na(classification) &
        !is.na(get(maf_cols[1])) & !is.na(get(maf_cols[2])) &
        pmin(get(maf_cols[1]),1-get(maf_cols[1])) >= maf &
        pmin(get(maf_cols[2]),1-get(maf_cols[2])) >= maf,
        .(
            n_TSP.NS=sum(classification %in% tsp_classes & get(effect_col)=="missense_variant",na.rm=TRUE),
            n_TSP.syn=sum(classification %in% tsp_classes & get(effect_col)=="synonymous_variant",na.rm=TRUE),
            n_conv.NS=sum(classification %in% conv_classes & get(effect_col)=="missense_variant",na.rm=TRUE),
            n_conv.syn=sum(classification %in% conv_classes & get(effect_col)=="synonymous_variant",na.rm=TRUE),
            n_sharedOther.NS=sum(!classification %in% c(tsp_classes,conv_classes) & get(effect_col)=="missense_variant",na.rm=TRUE),
            n_sharedOther.syn=sum(!classification %in% c(tsp_classes,conv_classes) & get(effect_col)=="synonymous_variant",na.rm=TRUE)
        ), by=gene_col][, maf:=maf]
}))

gene_counts <- merge(gene_counts,shared_class_counts,by=c(gene_col,"maf"),all.x=TRUE)

count_cols <- c("n_TSP.NS","n_TSP.syn","n_conv.NS","n_conv.syn","n_sharedOther.NS","n_sharedOther.syn")
gene_counts[, (count_cols):=lapply(.SD,function(x) fifelse(is.na(x),0L,x)),.SDcols=count_cols]

gene_counts[, `:=`(
    n_TSP=n_TSP.NS+n_TSP.syn,
    n_conv=n_conv.NS+n_conv.syn,
    n_sharedOther=n_sharedOther.NS+n_sharedOther.syn
)]

gene_counts[, n_sharedAll:=n_TSP+n_conv+n_sharedOther]
gene_counts[, prop_TSP_shared:=n_TSP/n_sharedAll]
gene_counts[n_sharedAll==0, prop_TSP_shared:=NA_real_]

gene_counts[, `:=`(
    # OR = (Ps * SPns) / (Pns * SPs),
    # alpha = 1 - (Ps * SPns) / (Pns * SPs)
    OR = (Pns * SPs) / (Ps * SPns),
    alpha = 1 - (Pns * SPs) / (Ps * SPns)
)]
gene_counts[, logOR := log(OR)]
gene_counts[Pns == 0 | SPs == 0, `:=`(OR=NA_real_, alpha=NA_real_, logOR=NA_real_)]

saveRDS(gene_counts, results_dt)

inbred_results <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/geneLevel_analysis/MKish/asymptotic_adaptedMK_12_2026.rds")
poolseq_results <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/geneLevel_analysis/MKish/asymptotic_adaptedMK_12_2026.rds")
combined_results <- rbindlist(list(
    inbred_results[, dataset := "Inbred"], 
    poolseq_results[, dataset := "Poolseq"]
))

saveRDS(combined_results, "/project/berglandlab/anjali/drosophila_polymorphism/balancingSelection/asymptotic_adaptedMK_12_2026_combined.rds")


cand_classes <- c("A", "B", "F", "G", "O", "P", "X", "Y")
tsp_classes <- c("A", "B")
conv_classes <- c("F", "G", "O", "P", "X", "Y")

# class_cols <- c(
#   "TSP Candidates"="#FF8A80",
#   "Convergent"="#66D9E0",
#   "Other"="grey75"
# )

library(ggplot2)
library(data.table)

# plot_dt <- combined_results[is.finite(alpha) & !is.na(prop_TSP_shared)]
plot_dt <- combined_results[is.finite(alpha) & !is.na(prop_TSP_shared) & prop_TSP_shared < 1]
plot_dt <- combined_results[is.finite(logOR) & !is.na(prop_TSP_shared) & prop_TSP_shared < 1]

plot_dt[, dataset := factor(dataset, levels=c("Inbred","Poolseq"))]

p_TSP_prop <- ggplot(plot_dt, aes(x=prop_TSP_shared, y=
logOR
# alpha
)) +
geom_point(alpha=0.2, size=1) +
geom_hline(yintercept=0, linetype="dashed", color="black") +
geom_smooth(method="lm", se=TRUE, linewidth=0.8) +
facet_wrap(~dataset, nrow=1) +
labs(x="Proportion of shared polymorphisms that are TSP candidates",
    y="log(OR)") +
    # y=expression(alpha)) +
theme_classic() +
theme(strip.background=element_blank(),
        strip.text=element_text(size=12),
        axis.title=element_text(size=12))

p_TSP_prop

# gene_counts[
#     ,
#     c("alpha", "OR", "logOR") :=
#         adaptedMK_balancingSelectionTest(Ps, Pns, SPs, SPns)
# ]

# gene_counts[]

# adaptedMK_balancingSelectionTest <- function(Ps, Pns, SPs, SPns, pseudo=0, min_count=0) {
#     Ps <- Ps + pseudo
#     Pns <- Pns + pseudo
#     SPs <- SPs + pseudo
#     SPns <- SPns + pseudo

#      if (Ps >= min_count && Pns >= min_count && SPs >= min_count && SPns >= min_count) {
#         alpha <- 1 - (Ps * SPns) / (Pns * SPs)
#         OR <- 1 - alpha 
#         data.table(
#             alpha = alpha, 
#             OR = OR,
#             logOR = log(OR)
#         )
#     } else {
#         data.table(
#             alpha = NA_real_,
#             OR = NA_real_,
#             logOR = NA_real_
#         )
#     }
# }


# dt[, .(
    #         Ps = sum(!is.na(get(variant_col)) & is.na(get(other_var_col)) &
    #             get(effect_col) == "synonymous_variant", na.rm = TRUE),

    #         Pns = sum(!is.na(get(variant_col)) & is.na(get(other_var_col)) &
    #             get(effect_col) == "missense_variant", na.rm = TRUE),

    #         SPs = sum(classification %in% cand_classes &
    #             get(effect_col) == "synonymous_variant",
    #             na.rm = TRUE),

    #         SPns = sum(classification %in% cand_classes &
    #             get(effect_col) == "missense_variant",
    #             na.rm = TRUE)
    #     ), by = gene_col
    # ][, maf := maf]