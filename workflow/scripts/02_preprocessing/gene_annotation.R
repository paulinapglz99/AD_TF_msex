# gene_annotation.R
# GC content and length of every human gene, from a FIXED Ensembl archive
# (Ensembl 106, Apr 2022), so the result does not change with new Ensembl
# releases. Used by gc_normalize (EDASeq correction and NOISeq diagnostics of
# the GC and length biases).
#   gc_content  percentage_gene_gc_content
#   length      end - start + 1 (genomic span of the gene, as in the old
#               2.pre-promRNA script)
# Reads the BioMart table saved in the repository
# (workflow/resources/ensembl106_biomart.tsv.gz), so it needs no internet: the
# Ensembl archives are often down. That table is the answer of
# https://apr2022.archive.ensembl.org/biomart/martservice to a query of the
# hsapiens_gene_ensembl dataset with the attributes below, in this order,
# without header (downloaded 2026-12-02).
# Run by Snakemake (rule gene_annotation).

log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con)
sink(log_con, type = "message")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

cat("BioMart table:", snakemake@input[["biomart"]], "\n")

attributes <- c("ensembl_gene_id", "external_gene_name", "gene_biotype", "chromosome_name",
                "start_position", "end_position", "percentage_gene_gc_content")

annotation <- read_tsv(snakemake@input[["biomart"]], col_names = attributes,
                       col_types = cols(.default = col_character(),
                                        start_position = col_double(),
                                        end_position = col_double(),
                                        percentage_gene_gc_content = col_double())) %>%
  transmute(gene_id = ensembl_gene_id,
            symbol = na_if(external_gene_name, ""),
            gene_biotype,
            chromosome = chromosome_name,
            gc_content = percentage_gene_gc_content,
            length = end_position - start_position + 1) %>%
  # Genes on patches/haplotypes have extra rows; keep the primary assembly one
  arrange(gene_id, nchar(chromosome)) %>%
  distinct(gene_id, .keep_all = TRUE)

cat("Genes annotated:", nrow(annotation),
    "| with GC and length:", sum(!is.na(annotation$gc_content) & !is.na(annotation$length)), "\n")

write_tsv(annotation, snakemake@output[[1]])

cat("\nDone\n")
