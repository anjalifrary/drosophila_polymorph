
library(data.table)

### 12/2/2026: updating nlp poly proj round to group common localities

sim_file <- "/scratch/ejy4bu/drosophila/DEST_remake/snpDT/nlp/sim_nlp.02_12_2026.rds"
mel_file <- "/scratch/ejy4bu/drosophila/DEST_remake/snpDT/nlp/mel_nlp.02_12_2026.rds"
snp_file <- "/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.11_2026.nlp.polyMAF5.shared.bothMelSim.classed.fbgn.rds"
out_file <- "/project/berglandlab/anjali/drosophila_polymorphism/classification/poolseq/classed/dest.mel.sim.PoolSeq.SNAPE.001.50.SynMissense.12_2026.nlp.polyMAF5.shared.bothMelSim.classed.fbgn.rds"

sim_nlp <- readRDS(sim_file)
mel_nlp <- readRDS(mel_file)

snp_dt <- readRDS(snp_file)

#  Define NLP columns
nlp_cols <- c(
    "global_af",
    "poly_af",
    "nLocales_poly",
    "nLocales_total",
    "nLocales_missing",
    "nLocales_poly_proj_round",
    "nLocales_poly_proj_binomial"
)

# Temporarily preserve old NLP columns
for (sp in c("mel", "sim")) {

    old_cols <- paste0(nlp_cols, "_", sp)

    stopifnot(all(old_cols %in% names(snp_dt)))

    setnames(
        snp_dt,
        old = old_cols,
        new = paste0(old_cols, "_old")
    )
}

# Mel NLP update

stopifnot(!anyDuplicated(mel_nlp[, .(chr, pos)]))

# SNP-table rows containing mel variants
mel_update_rows <- which(!is.na(snp_dt$variant.id_mel))

# Match using chr + pos
mel_idx <- match(
    paste(snp_dt$chr[mel_update_rows], snp_dt$pos[mel_update_rows], sep = ":"),
    paste(mel_nlp$chr, mel_nlp$pos, sep = ":")
)

mel_matched <- !is.na(mel_idx)

# Separate SNP-table and NLP-table row indices
mel_update_rows <- mel_update_rows[mel_matched]
mel_nlp_rows <- mel_idx[mel_matched]
for (col in nlp_cols) {

    new_col <- paste0(col, "_mel")

    snp_dt[[new_col]] <- mel_nlp[[col]][rep(NA_integer_, nrow(snp_dt))]

    snp_dt[[new_col]][mel_update_rows] <-
        mel_nlp[[col]][mel_nlp_rows]
}


# Full-length mask for sanity checks
mel_match_mask <- rep(FALSE, nrow(snp_dt))
mel_match_mask[mel_update_rows] <- TRUE


# Sim NLP update

stopifnot(!anyDuplicated(sim_nlp[, .(chr, pos)]))

# SNP-table rows containing sim variants
sim_update_rows <- which(!is.na(snp_dt$variant.id_sim))

# Match using chr + pos
sim_idx <- match(
    paste(snp_dt$chr[sim_update_rows], snp_dt$pos[sim_update_rows], sep = ":"),
    paste(sim_nlp$chr, sim_nlp$pos, sep = ":")
)

sim_matched <- !is.na(sim_idx)

# Separate SNP-table and NLP-table row indices
sim_update_rows <- sim_update_rows[sim_matched]
sim_nlp_rows <- sim_idx[sim_matched]

# Update NLP columns
for (col in nlp_cols) {

    new_col <- paste0(col, "_sim")

    snp_dt[[new_col]] <- sim_nlp[[col]][rep(NA_integer_, nrow(snp_dt))]

    snp_dt[[new_col]][sim_update_rows] <-
        sim_nlp[[col]][sim_nlp_rows]
}

# Full-length mask for sanity checks
sim_match_mask <- rep(FALSE, nrow(snp_dt))
sim_match_mask[sim_update_rows] <- TRUE


# Sanity checks

cat("Mel variants matched:", length(mel_update_rows), "\n")
cat("Sim variants matched:", length(sim_update_rows), "\n")

cat("Mel variants unmatched:",
    sum(!is.na(snp_dt$variant.id_mel)) - length(mel_update_rows), "\n")

cat("Sim variants unmatched:",
    sum(!is.na(snp_dt$variant.id_sim)) - length(sim_update_rows), "\n")

# Confirm species-specific updates did not cross over
stopifnot(all(is.na(snp_dt$nLocales_poly_proj_round_mel[!mel_match_mask])))
stopifnot(all(is.na(snp_dt$nLocales_poly_proj_round_sim[!sim_match_mask])))

# Compare old and new proj round values
cat("\nMel projection-round differences:\n")

print(snp_dt[
    mel_match_mask,
    .(
        changed = sum(
            nLocales_poly_proj_round_mel !=
                nLocales_poly_proj_round_mel_old,
            na.rm = TRUE
        ),
        compared = sum(
            !is.na(nLocales_poly_proj_round_mel) &
            !is.na(nLocales_poly_proj_round_mel_old)
        )
    )
])

cat("\nSim projection-round differences:\n")

print(snp_dt[
    sim_match_mask,
    .(
        changed = sum(
            nLocales_poly_proj_round_sim !=
                nLocales_poly_proj_round_sim_old,
            na.rm = TRUE
        ),
        compared = sum(
            !is.na(nLocales_poly_proj_round_sim) &
            !is.na(nLocales_poly_proj_round_sim_old)
        )
    )
])


# Save

saveRDS(snp_dt, out_file)
