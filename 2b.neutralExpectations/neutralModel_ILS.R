library(data.table)

dataset <- "inbred"

if (dataset == "inbred"){
    snp.dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/classed/dsim3.signor.DGRP2.source_BCM-HGSC.11_2026.shared.bothMelSim.0.05MAFfilter.classed.fbgn.rds")
} else if (dataset == "poolseq") {
   snp.dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.11_2026.nlp.polyMAF5.shared.bothMelSim.classed.fbgn.rds")
} else {
    stop(paste0("Invalid dataset: ", dataset))
}

# calculated by adding avg-lineage-specific divergence via Langley, 2012, Genetics, where Dmel = avg(0.0384, 0.03017); Dsim = 0.02432
dMEL <- mean(c(0.0384, 0.03017)) 
dSIM <- 0.02432
dXY <- sum(c(dMEL, dSIM)) # between species Dxy (synonymous between-species nucleotide divergence)
# dXY <- 0.0483 # Nolte 2012; https://genome.cshlp.org/content/23/1/99
# dXY <- 0.1181 # Kern 2005; https://academic.oup.com/mbe/article/22/1/51/973833


# syn polymorphism within species; calculated by Nolte, 2008, Genetics, taking averages 
# note: expected psim > pmel 
pSIM <- mean(c(0.0107, 0.0131)) # within sim synonymous polymorphism
pMEL <- mean(c(0.0114, 0.0146)) # within mel synonymous polymorphism

e1 <- exp(-((dXY-max(pSIM, pMEL))/(pSIM)))
e2 <- exp(-((dXY-max(pSIM, pMEL))/(pMEL)))
prop.exp.tsp <- e1*e2
prop.exp.tsp

num.synTSP.obs <- nrow(snp.dt[classification%in%c("B")])
# num.synTSP.obs <- nrow(snp.dt[classification%in%c("A", "B")])


# what should this be? total number of shared snps? like anything classed same-site?

# all same-site shared snps (includes TSP candidates, conv, divergent)
# numEligibleSNPs<- nrow(snp.dt[classification%in%c("A", "B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "L", "M", "N", "O", "P")])
# numEligibleSNPs<- nrow(snp.dt[!is.na(classification)]) # all shared homologous snps
# numEligibleSNPs<- nrow(snp.dt[!is.na(classification) & !is.na(variant.id_mel) & !is.na(variant.id_sim)]) # all shared homologous snps

# numEligibleSNPs<- nrow(snp.dt) # all unique SNPs (including species-specific snps)



### get denominator (all eligible snps that a TSP could be found in )
mel_gff <- "/project/berglandlab/anjali/drosophila_polymorphism/data_files/fastas/dmel/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gff"
filter_bed="/scratch/ejy4bu/drosophila/inbred/combined_vcf/DGRP2/repeat/dm6.repeatMask_wmdust_combined.bed"

gff <- fread(
        cmd = paste("grep -v '^#'", shQuote(mel_gff)), 
        sep="\t", header=F, 
        col.names=c(
            "chr", "source", "feature", "start", "end", "score", "strand", "phase", "attributes"
    ))

# map chr names to dm6 normal names 
chr_map <- gff[ feature == "region" & grepl("genome=chromosome", attributes),
    .(chr_gff = chr, chr = sub(".*Name=([^;]+);.*", "\\1", attributes))]

gff[chr_map, chr_dm6 := i.chr, on = .(chr = chr_gff)]
unique(gff[!is.na(chr_dm6), .(chr, chr_dm6)]) # X, 2L, 2R, 3L, 3R, 4, Y
gff <- gff[feature == "CDS" & !is.na(chr_dm6), .(chr_dm6, start, end, strand, phase, feature, attributes)]

# Merge overlapping/adjacent intervals, separately by chromosome
merge.intervals <- function(dt) {
    setorder(dt, chr, start, end)
    dt[, cum.end := cummax(end), by=chr]
    dt[, prev.end := shift(cum.end, fill=0), by=chr]
    dt[, grp := cumsum(start > prev.end + 1), by=chr]
    dt <- dt[, .(start=min(start), end=max(end)), by=.(chr, grp)]
    dt[, grp := NULL]
    dt[]
}

# Unique CDS intervals (GFF coordinates: 1-based inclusive)
cds <- gff[, .(chr=chr_dm6, start, end)]
cds <- merge.intervals(cds)
# Combined WMDUST + RepeatMasker BED (0-based half-open -> 1-based inclusive)
mask <- fread(filter_bed, header=FALSE)[, .(chr=V1, start=V2+1L, end=V3)]
mask <- merge.intervals(mask)

# Check chromosome compatibility
missing.mask.chr <- setdiff(unique(cds$chr), unique(mask$chr))
if (length(missing.mask.chr)) stop("CDS chromosomes missing from mask: ", paste(missing.mask.chr, collapse=", "))
mask <- mask[start <= end]
# Intersect unique CDS with combined mask
setkey(mask, chr, start, end)
setkey(cds, chr, start, end)
overlaps <- foverlaps(cds, mask, nomatch=0L)

# Total unique CDS length and masked CDS length
num.unique.cds <- cds[, sum(end-start+1)]
num.masked.cds <- overlaps[, sum(pmin(end, i.end)-pmax(start, i.start)+1)]
numEligibleSNPs <- num.unique.cds-num.masked.cds

cat("Unique CDS length:", num.unique.cds, "\n")
cat("Masked CDS length:", num.masked.cds, "\n")
cat("Eligible unmasked CDS length:", numEligibleSNPs, "\n")
cat("Fraction masked:", num.masked.cds/num.unique.cds, "\n")

numEligibleSNPs


# numEligibleSNPs <- NA_integer_

prop.obs.tsp <- num.synTSP.obs/numEligibleSNPs
# Expected # TSPs
num.synTSP.exp <- prop.exp.tsp * numEligibleSNPs
enrichment <- log2(num.synTSP.obs/(num.synTSP.exp))

prop.exp.tsp 
prop.obs.tsp 
num.synTSP.exp 
num.synTSP.obs 
enrichment 

# summary:
list(
    prop.exp.tsp=prop.exp.tsp,
    num.unique.exonic=num.unique.cds,
    num.masked.exonic=num.masked.cds,
    num.eligible.sites=numEligibleSNPs,
    num.synTSP.obs=num.synTSP.obs,
    prop.obs.tsp=prop.obs.tsp,
    num.synTSP.exp=num.synTSP.exp,
    enrichment=enrichment
)