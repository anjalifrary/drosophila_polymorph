

library(data.table)

poolseq_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.11_2026.nlp.polyMAF5.shared.bothMelSim.classed.fbgn.rds")
inbred_dt <- readRDS("/project/berglandlab/anjali/drosophila_polymorphism/classification/inbred/classed/dsim3.signor.DGRP2.source_BCM-HGSC.11_2026.shared.bothMelSim.0.05MAFfilter.classed.fbgn.rds")


cand_classes <- c("A", "B", "F", "G", "O", "P", "X", "Y")
tsp_classes <- c("A", "B")
conv_classes <- c("F", "G", "O", "P", "X", "Y")


make_nt_pair_table <- function(dt) {
  dt <- copy(dt)

  dt[, nt1 := fifelse(!is.na(ref_mel), toupper(ref_mel), toupper(ref_sim_dm6))]
  dt[, nt2 := fifelse(!is.na(alt_mel), toupper(alt_mel), toupper(alt_sim_dm6))]
  dt[, effect := fifelse(!is.na(effect_mel), effect_mel, effect_sim)]

  dt <- dt[nt1 %chin% c("A", "C", "G", "T") &
           nt2 %chin% c("A", "C", "G", "T")]

  dt[, nt_pair := paste(pmin(nt1, nt2), pmax(nt1, nt2), sep = "-")]

  dt[, class_group := fcase(
    classification %chin% tsp_classes, "TSP",
    classification %chin% cand_classes, "Candidate",
    default = "Other"
  )]

  dt[, effect_group := fcase(
    effect == "synonymous_variant", "Syn",
    effect == "missense_variant", "NS",
    default = NA_character_
  )]

  all_pairs <- CJ(
    nt_pair = c("A-C", "A-G", "A-T", "C-G", "C-T", "G-T"),
    class_group = c("TSP", "Candidate", "Other"),
    effect_group = c("Syn", "NS")
  )

  counts <- dt[!is.na(effect_group),
    .N, by = .(nt_pair, class_group, effect_group)]

  out <- merge(all_pairs, counts,
               by = c("nt_pair", "class_group", "effect_group"),
               all.x = TRUE)

  out[is.na(N), N := 0L]
  out[, proportion := N / sum(N), by = .(class_group, effect_group)]

  setorder(out, effect_group, class_group, nt_pair)
  out[]
}

inbred_nt_pairs_synNS <- make_nt_pair_table(inbred_dt)
poolseq_nt_pairs_synNS <- make_nt_pair_table(poolseq_dt)



make_nt_pair_table <- function(dt) {
  dt <- copy(dt)

  # Use the mel reference/alternate alleles when available;
  # otherwise use sim alleles mapped to dm6.
  dt[, nt1 := fifelse(!is.na(ref_mel), toupper(ref_mel), toupper(ref_sim_dm6))]
  dt[, nt2 := fifelse(!is.na(alt_mel), toupper(alt_mel), toupper(alt_sim_dm6))]

  # Keep only valid nucleotide pairs
  dt <- dt[nt1 %chin% c("A", "C", "G", "T") &
           nt2 %chin% c("A", "C", "G", "T")]

  # Make pairs unordered
  dt[, nt_pair := paste(pmin(nt1, nt2), pmax(nt1, nt2), sep = "-")]

  # Classification groups
  dt[, class_group := fcase(
    classification %chin% tsp_classes, "TSP",
    classification %chin% cand_classes & !(classification %chin% tsp_classes), "Candidate",
    default = "Other"
  )]

  # All possible pairs
  all_pairs <- CJ(
    nt_pair = c("A-C", "A-G", "A-T", "C-G", "C-T", "G-T"),
    class_group = c("TSP", "Candidate", "Other")
  )

  # Count occurrences
  counts <- dt[, .N, by = .(nt_pair, class_group)]

  # Complete missing combinations and calculate proportions
  out <- merge(all_pairs, counts, by = c("nt_pair", "class_group"), all.x = TRUE)
  out[is.na(N), N := 0L]

  out[, proportion := N / sum(N), by = class_group]

  dcast(out, nt_pair ~ class_group,
        value.var = c("N", "proportion"))
}

# Generate tables
inbred_nt_pairs <- make_nt_pair_table(inbred_dt)
poolseq_nt_pairs <- make_nt_pair_table(poolseq_dt)

inbred_nt_pairs
poolseq_nt_pairs