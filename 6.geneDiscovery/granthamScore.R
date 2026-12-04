# https://cran.r-project.org/web/packages/grantham/readme/README.html

# The Grantham distance attempts to provide a proxy for the evolutionary distance 
    # between two amino acids based on three key side chain chemical properties: 
    # composition, polarity and molecular volume. 
# In turn, evolutionary distance is used as a proxy for the impact of missense substitutions. 
# The higher the distance, the more deleterious the substitution is expected to be.


library(grantham)
library(ggplot2)
library(data.table)

# grantham_distance(x = "Ser", y = "Phe")
# grantham_distance(x = c("Ser", "Arg"), y = c("Phe", "Leu"))

# generates 20x20 AA pairs
aa_pairs <- amino_acid_pairs()
 
# removes Ser-Ser and Ser-Arg Arg-Ser are the same
# aa_pairs <- amino_acid_pairs(keep_self = FALSE, keep_reverses = FALSE)

grantham_lookup  <- grantham_distance(x = aa_pairs$x, y = aa_pairs$y)
# results format
#> # A tibble: 400 × 3
#>    x     y         d
#>    <chr> <chr> <dbl>
#>  1 Ser   Ser       0
#>  2 Ser   Arg     110
#>  3 Ser   Leu     145
#>  4 Ser   Pro      74
setnames(grantham_lookup , "d", "grantham_score")
setDT(grantham_lookup)
grantham_lookup[, pair := paste(x, y, sep = "_")]

grantham_lookup <- grantham_lookup[, .(pair, grantham_score)]


# Function to add Grantham scores to a SNP table
add_grantham <- function(dt) {
    dt <- copy(dt)

    # Mel substitution score
    mel_pair <- paste(dt$aa_ref_mel, dt$aa_alt_mel,sep = "_")

    # Sim substitution score
    sim_pair <- paste(dt$aa_ref_sim,dt$aa_alt_sim,sep = "_")

    score_lookup <- setNames(grantham_lookup$grantham_score,grantham_lookup$pair)

    dt[, grantham_score_mel := unname(score_lookup[mel_pair])]
    dt[, grantham_score_sim := unname(score_lookup[sim_pair])]
    # stopifnot(all(dt$grantham_score_mel == dt$grantham_score_sim, na.rm = TRUE))

    dt[, grantham_score := grantham_score_mel]

    # dt[, c("grantham_score_mel", "grantham_score_sim") := NULL]

    dt
}

gene_level_analysis <- function(dt, dataset_name) {

    gene_TSP <- dt[
        !is.na(gene_id_fbgn_fromGFF),
        .(
            total_TSP = sum(classification %in% c("A", "B")),
            A_snps = sum(classification == "A"),
            B_snps = sum(classification == "B")
        ),
        by = gene_id_fbgn_fromGFF
    ]

    gene_grantham <- dt[
        classification == "A" &
        !is.na(grantham_score) &
        grantham_score > 0 &
        !is.na(gene_id_fbgn_fromGFF),
        .(
            n_A_scored = .N,
            mean_grantham_A = mean(grantham_score),
            max_grantham_A = max(grantham_score)
        ),
        by = gene_id_fbgn_fromGFF
    ]

    gene_metrics <- merge(
        gene_TSP,
        gene_grantham,
        by = "gene_id_fbgn_fromGFF",
        all.x = TRUE
    )

    gene_metrics[
        is.na(n_A_scored),
        n_A_scored := 0L
    ]

    stopifnot(all(dt$A_snps == dt$n_A_scored, na.rm = TRUE))
    gene_metrics[, n_A_scored := NULL]

    gene_metrics[, dataset := dataset_name]

    setorder(gene_metrics, -total_TSP)

    gene_metrics
}


# load tables (including non-shared and shared variation, both TSP/conv and different)
poolseq_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.12_2026.nlp.polyMAF5.shared.bothMelSim.classed.rds")
inbred_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/classed/dsim3.signor.DGRP2.source_BCM-HGSC.11_2026.shared.bothMelSim.0.05MAFfilter.classed.rds")
gene_col <- "gene_id_fbgn_fromGFF"

cand_classes <- c("A", "B", "F", "G", "O", "P", "X", "Y")
tsp_classes <- c("A", "B")
conv_classes <- c("F", "G", "O", "P", "X", "Y")

NS_tsp_classes <- c("A")
NS_conv_classes <- c("F", "O", "X")
NS_shared_classes <- c("A", "C", "E", "F", "H", "J", "K", "N", "O", "Q", "S", "T", "W", "X")

NS_other_classes <- setdiff(NS_shared_classes, c(NS_tsp_classes, NS_conv_classes))

poolseq_dt <- add_grantham(poolseq_dt)
inbred_dt <- add_grantham(inbred_dt)

pooled_tsps <- poolseq_dt[classification%in%tsp_classes,]
inbred_tsps <- inbred_dt[classification%in%tsp_classes,]

poolseq_gene_metrics <- gene_level_analysis(pooled_tsps, "PoolSeq")
inbred_gene_metrics  <- gene_level_analysis(inbred_tsps, "Inbred")

gene_metrics_all <- rbindlist(list(poolseq_gene_metrics, inbred_gene_metrics))

enz <- fread("/scratch/ejy4bu/drosophila/Dmel_enzyme_data_fb_2026_03.tsv", skip=4)
enz.ag <- enz[,list(enz=.N),gene_id]
gene_metrics_all <- merge(gene_metrics_all, enz.ag, by.x="gene_id_fbgn_fromGFF", by.y="gene_id", all.x=T)

make_grantham_plot_dt <- function(dt, dataset_name) {

    rbindlist(list(
        dt[classification %in% NS_tsp_classes,
           .(grantham_score, class_group = "NS TSP Candidates")],

        dt[classification %in% NS_conv_classes,
           .(grantham_score, class_group = "NS Convergent Candidates")],

        # dt[classification %in% c(NS_tsp_classes, NS_conv_classes),
        #    .(grantham_score, class_group = "NS TSP & Conv")],

        dt[classification %in% NS_shared_classes,
           .(grantham_score, class_group = "NS Shared Variants")], 

        dt[classification %in% NS_other_classes,
           .(grantham_score, class_group = "NS Other")]
    ))[, dataset := dataset_name]
}

grantham_plot <- rbindlist(list(
    make_grantham_plot_dt(poolseq_dt, "PoolSeq"),
    make_grantham_plot_dt(inbred_dt, "Inbred")
))

grantham_plot <- grantham_plot[
    !is.na(grantham_score) & grantham_score > 0
]

grantham_plot[, class_group := factor(
    class_group,
    levels = c("NS TSP Candidates", "NS Convergent Candidates", "NS Other")
)]

class_cols <- c(
    "NS TSP Candidates" = "#FF8A80",
    "NS Convergent Candidates" = "#66D9E0",
    "NS Other" = "grey75"
)

p_grantham <- ggplot(grantham_plot[!is.na(class_group)],
                     aes(x=class_group,y=grantham_score,fill=class_group))+
    geom_violin(trim=FALSE,scale="width",linewidth=0.3)+
    geom_boxplot(width=0.15,outlier.shape=NA,fill="white",linewidth=0.3)+
    facet_wrap(~dataset,nrow=1)+
    scale_fill_manual(values=class_cols)+
    labs(title=NULL,x=NULL,y="Grantham score",fill=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="none",
        panel.spacing.x=unit(3,"lines")
    )

p_grantham

# Summary statistics
grantham_summary <- grantham_plot[
    !is.na(class_group),
    .(
        mean_grantham=mean(grantham_score),
        median_grantham=median(grantham_score),
        sd_grantham=sd(grantham_score),
        N=.N
    ),
    by=.(dataset,class_group)
]

# Pairwise tests
grantham_tests <- grantham_plot[
    !is.na(class_group),
    {
        tsp <- grantham_score[class_group=="NS TSP Candidates"]
        conv <- grantham_score[class_group=="NS Convergent Candidates"]
        other <- grantham_score[class_group=="NS Other"]

        list(
            mean_NS_tsp=mean(tsp),
            mean_NS_Conv=mean(conv),
            mean_NS_Other=mean(other),
            difference_TSP_Conv=mean(tsp)-mean(conv),
            p_TSP_Conv=t.test(tsp,conv)$p.value,
            difference_TSP_Other=mean(tsp)-mean(other),
            p_TSP_Other=t.test(tsp,other)$p.value,
            difference_Conv_Other=mean(conv)-mean(other),
            p_Conv_Other=t.test(conv,other)$p.value
        )
    },
    by=dataset
]

grantham_summary
grantham_tests




















# NS all other
grantham_plot[, class_group := factor(
    class_group,
    levels = c(
        "NS TSP Candidates", "NS Convergent Candidates", "NS Other"
    )
)]

class_cols <- c(
    "NS TSP Candidates" = "#FF8A80",
    "NS Convergent Candidates" = "#66D9E0",
    "NS Other" = "grey75"
)


# ### NS Shared other
# grantham_plot[, class_group := factor(class_group, levels=c(
#     "NS TSP Candidates", "NS Convergent Candidates", "NS Shared Variants"
# ))]

# class_cols <- c(
#     "NS TSP Candidates" = "#FF8A80",
#     "NS Convergent Candidates" = "#66D9E0",
#     "NS Shared Variants" = "grey75"
# )


p_grantham <- ggplot(grantham_plot[!is.na(class_group)],
    aes(x=class_group,y=grantham_score,fill=class_group))+
    geom_violin(trim=FALSE,scale="width",linewidth=0.3)+
    geom_boxplot(width=0.15,outlier.shape=NA,fill="white",linewidth=0.3)+
    facet_wrap(~dataset,nrow=1)+
    scale_fill_manual(values=class_cols)+
    labs(title=NULL,x=NULL,y="Grantham score",fill=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="none",
        panel.spacing.x=unit(3,"lines")
    )
p_grantham

p_grantham <- ggplot(grantham_plot[!is.na(class_group)],
    aes(x=class_group,y=grantham_score,color=class_group))+
    geom_boxplot(outlier.shape=NA)+
    facet_wrap(~dataset,nrow=1)+
    scale_color_manual(values=class_cols)+
    labs(title=NULL,x=NULL,y="Grantham score",color=NULL)+
    theme_classic()+
    theme(
        text=element_text(size=12),
        axis.text.x=element_text(angle=30,hjust=1),
        strip.background=element_blank(),
        strip.text=element_text(size=12,face="bold"),
        legend.position="none",
        panel.spacing.x=unit(3,"lines")
    )
p_grantham



### boxplots
ggplot(grantham_plot, aes(x = class_group, y = grantham_score)) +
    geom_boxplot(outlier.alpha = 0.1) +
    facet_wrap(~dataset) +
    labs(
        title = "Grantham Scores by Classification",
        x = "Classification",
        y = "Grantham score"
    ) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))

# Hists
ggplot(grantham_plot, aes(x = grantham_score)) +
    geom_histogram(bins = 50) +
    facet_grid(dataset ~ class_group) +
    labs(
        title = "Distribution of Grantham Scores",
        x = "Grantham score",
        y = "Number of SNPs"
    ) +
    theme_classic()

# summary stats
grantham_summary <- grantham_plot[
    ,
    .(
        mean_grantham = mean(grantham_score),
        median_grantham = median(grantham_score),
        sd_grantham = sd(grantham_score),
        N = .N
    ),
    by = .(dataset, class_group)
]

grantham_summary

# mean score
ggplot(grantham_summary, aes(x = class_group, y = mean_grantham)) +
    geom_col(fill = "steelblue") +
    facet_wrap(~dataset) +
    labs(
        title = "Mean Grantham Score by Classification",
        x = "Classification",
        y = "Mean Grantham score"
    ) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

# median
ggplot(grantham_summary, aes(x = class_group, y = median_grantham)) +
    geom_col(fill = "steelblue") +
    facet_wrap(~dataset) +
    labs(
        title = "Median Grantham Score by Classification",
        x = "Classification",
        y = "Median Grantham score"
    ) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

### significance tests

grantham_tests <- grantham_plot[
    ,
    {
        NS_TSPs<- grantham_score[class_group == "NS TSP Candidates"]
        NS_Conv <- grantham_score[class_group == "NS Convergent Candidates"]
        NS_Shared <- grantham_score[class_group == "NS Shared Variants"]

        list(
            mean_NS_tsp = mean(NS_TSPs),
            mean_NS_Conv = mean(NS_Conv),
            mean_NS_Shared = mean(NS_Shared),

            difference_TSP_Conv = mean(NS_TSPs) - mean(NS_Conv),
            p_TSP_Conv = t.test(NS_TSPs, NS_Conv)$p.value,

            difference_TSP_Shared = mean(NS_TSPs) - mean(NS_Shared),
            p_TSP_Shared = t.test(NS_TSPs, NS_Shared)$p.value,

            difference_Conv_Shared = mean(NS_Conv) - mean(NS_Shared),
            p_Conv_Shared = t.test(NS_Conv, NS_Shared)$p.value
        )
    },
    by = dataset
]

grantham_tests
### summary table

grantham_summary_table <- rbindlist(list(
    grantham_tests[, .(
        dataset,
        comparison = "NS TSPs vs NS Convergent",
        mean_group1 = mean_NS_tsp,
        mean_group2 = mean_NS_Conv,
        difference = difference_TSP_Conv,
        p_value = p_TSP_Conv
    )],

    grantham_tests[, .(
        dataset,
        comparison = "NS TSP vs NS Shared",
        mean_group1 = mean_NS_tsp,
        mean_group2 = mean_NS_Shared,
        difference = difference_TSP_Shared,
        p_value = p_TSP_Shared
    )],

    grantham_tests[, .(
        dataset,
        comparison = "NS Convergent vs NS Shared",
        mean_group1 = mean_NS_Conv,
        mean_group2 = mean_NS_Shared,
        difference = difference_Conv_Shared,
        p_value = p_Conv_Shared
    )]
))

grantham_summary_table[, `:=`(
    mean_group1 = round(mean_group1, 2),
    mean_group2 = round(mean_group2, 2),
    difference = round(difference, 2),
    p_value = signif(p_value, 3)
)]

grantham_summary_table

### plos difference in mean 

ggplot(grantham_summary_table, aes(x = difference, y = comparison)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
    geom_point(size = 3) +
    facet_wrap(~dataset) +
    labs(
        title = "Differences in Mean Grantham Scores",
        x = "Difference in mean Grantham score (Group - Convergent)",
        y = NULL
    ) +
    theme_classic()


genes <- unique(tsps[, gene_id_fbgn_fromGFF])
gene_snps <- tsps[
    ,
    .(
        total_snps = .N,
        A_snps = sum(classification == "A"),
        B_snps = sum(classification == "B")
    ),
    by = gene_id_fbgn_fromGFF
]

setorder(gene_snps, -total_snps)
gene_snps[, .(
     total = sum(total_snps),
     A = sum(A_snps),
     B = sum(B_snps)
)]

enz <- fread("/scratch/ejy4bu/drosophila/Dmel_enzyme_data_fb_2026_03.tsv", skip=4)
enz.ag <- enz[,list(enz=.N),gene_id]
tsps <- merge(tsps, enz.ag, by.x="gene_id_fbgn_fromGFF", by.y="gene_id", all.x=T)
enzymes <- tsps[enz > 0]
enzymes <- merge(enzymes, gene_snps, by = "gene_id_fbgn_fromGFF", all.x=T)
candidate_ns_enzymes <- enzymes[A_snps>0]
candidate_ns_enzymes <- candidate_ns_enzymes[af_mel>0.25 & af_sim>0.25]
candidate_ns_snps <- candidate_ns_enzymes[classification=="A"]

#### add grantham scores
snpDT <- snps_0.05

snpDT <- merge(snpDT, results, by.x=c("aa_ref_mel", "aa_alt_mel"), by.y=c("x", "y"), all.x=T)
setnames(snpDT, "grantham_score", "grantham_score_mel")
snpDT <- merge(snpDT, results, by.x=c("aa_ref_sim", "aa_alt_sim"), by.y=c("x", "y"), all.x=T)
setnames(snpDT, "grantham_score", "grantham_score_sim")

snpDT[, grantham_score := fifelse(!is.na(grantham_score_mel), grantham_score_mel, grantham_score_sim)]
snpDT[, grantham_score_mel := NULL]
snpDT[, grantham_score_sim := NULL]


hist(snpDT[classification=="A", ]$grantham_score, breaks=100, main="Distribution of Grantham Scores - Class A", xlab = "Grantham score")
candidate_ns_snps <- merge(candidate_ns_snps, snpDT[, .(chr, pos, grantham_score)], by=c("chr", "pos"), all.x=T)
hist(candidate_ns_snps$grantham_score, breaks=100, main="Distribution of Grantham Scores - Class A enzyme candidates", xlab = "Grantham score")


### define comparison classes
grantham_A <- snpDT[classification == "A", .(grantham_score, class_group = "Class A")]
grantham_tsp_conv <- snpDT[classification %in% c("B", "F", "G", "O", "P", "X", "Y"), 
    .(grantham_score, class_group = "TSP & Conv")
]

grantham_all_classed <- snpDT[
    !is.na(classification),
    .(grantham_score, class_group = "All classed")
]

grantham_mel_only <- snpDT[
    !is.na(variant.id_mel) & is.na(variant.id_sim),
    .(grantham_score, class_group = "Mel-only")
]
grantham_sim_only <- snpDT[
    is.na(variant.id_mel) & !is.na(variant.id_sim),
    .(grantham_score, class_group = "Sim-only")
]

grantham_plot <- rbindlist(list(
    grantham_A,
    grantham_tsp_conv,
    grantham_all_classed,
    grantham_mel_only,
    grantham_sim_only
))

grantham_plot <- grantham_plot[
    !is.na(grantham_score) &
    # is.finite(grantham_score) &
    grantham_score > 0
]

grantham_plot[, class_group := factor(
    class_group,
    levels = c(
        "Class A",
        "TSP & Conv",
        "All classed",
        "Mel-only",
        "Sim-only"
    )
)]

### boxplot
ggplot(
    grantham_plot,
    aes(x = class_group, y = grantham_score)
) +
    geom_boxplot(outlier.alpha = 0.1) +
    labs(
        title = "Grantham scores by classification",
        x = "Classification",
        y = "Grantham score"
    ) +
    theme_classic()

### hist, by group
ggplot(
    grantham_plot,
    aes(x = grantham_score)
) +
    geom_histogram(bins = 50) +
    facet_wrap(~class_group, nrow = 1) +
    labs(
        title = "Distribution of Grantham scores",
        x = "Grantham score",
        y = "Number of SNPs"
    ) +
    theme_classic()

### mean
grantham_summary <- grantham_plot[
    ,
    .(
        mean_grantham = mean(grantham_score),
        sd_grantham = sd(grantham_score),
        N = .N
    ),
    by = class_group
]

### mean
ggplot(
    grantham_summary,
    aes(x = class_group, y = mean_grantham)
) +
    geom_col(fill = "steelblue") +
    labs(
        title = "Mean Grantham score by classification",
        x = "Classification",
        y = "Mean Grantham score"
    ) +
    theme_classic()

### median
grantham_summary <- grantham_plot[
    ,
    .(
        mean_grantham = mean(grantham_score),
        median_grantham = median(grantham_score),
        N = .N
    ),
    by = class_group
]

ggplot(
    grantham_summary,
    aes(x = class_group, y = median_grantham)
) +
    geom_col(fill = "steelblue") +
    labs(
        title = "Median Grantham score by classification",
        x = "Classification",
        y = "Median Grantham score"
    ) +
    theme_classic()







    

ggplot(
    grantham_plot,
    aes(x = class_group, y = grantham_score)
) +
    geom_boxplot(outlier.alpha = 0.1) +
    labs(
        title = "Grantham scores by classification",
        x = "Classification group",
        y = "Grantham score"
    ) +
    theme_classic()