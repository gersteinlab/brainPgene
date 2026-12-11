#!/usr/bin/env Rscript

# Direction-specific three-disorder Euler/Venn panels for the pseudogene
# sensitivity model adjusted for sex, PMI, RIN, and the original five SVs.
suppressPackageStartupMessages({
  library(data.table)
  library(eulerr)
  library(grid)
})

indir <- "code/results/sex_pmi_rin_pseudogene_sensitivity"
outdir <- file.path(indir, "figures")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
diseases <- c("ASD", "BD", "SCZ")
colors <- c(ASD = "#9575B5", BD = "#E5AD58", SCZ = "#4DB596")

get_sets <- function(direction) {
  sign <- if (direction == "Upregulated") 1 else -1
  out <- lapply(diseases, function(dis) {
    d <- fread(file.path(indir, paste0(dis, "_sex_pmi_rin_DE.tsv.gz")))
    unique(d[is.finite(padj) & padj < 0.05 &
               is.finite(log2FoldChange) & sign * log2FoldChange > 0, gene])
  })
  names(out) <- diseases
  out
}

region_members <- function(sets) {
  a <- sets$ASD; b <- sets$BD; c <- sets$SCZ
  list(
    ASD = setdiff(a, union(b, c)),
    BD = setdiff(b, union(a, c)),
    SCZ = setdiff(c, union(a, b)),
    `ASD&BD` = setdiff(intersect(a, b), c),
    `ASD&SCZ` = setdiff(intersect(a, c), b),
    `BD&SCZ` = setdiff(intersect(b, c), a),
    `ASD&BD&SCZ` = Reduce(intersect, sets)
  )
}

panels <- list()
count_rows <- list()
member_rows <- list()
for (direction in c("Upregulated", "Downregulated")) {
  sets <- get_sets(direction)
  regions <- region_members(sets)
  n <- vapply(regions, length, integer(1))
  stopifnot(sum(n) == length(Reduce(union, sets)))
  for (dis in diseases) {
    stopifnot(sum(n[grepl(dis, names(n), fixed = TRUE)]) == length(sets[[dis]]))
  }
  count_rows[[direction]] <- data.table(
    direction = direction, region = names(n), n_genes = as.integer(n)
  )
  member_rows[[direction]] <- rbindlist(lapply(names(regions), function(region) {
    data.table(direction = direction, region = region, gene = regions[[region]])
  }))
  fit <- euler(n, shape = "circle")
  panels[[direction]] <- plot(
    fit,
    quantities = list(cex = 1.2, font = 2),
    labels = list(labels = diseases, cex = 1.3, font = 2),
    fills = list(fill = unname(colors), alpha = 0.72),
    edges = list(col = "#333333", lwd = 1.1),
    main = direction
  )
}

fwrite(rbindlist(count_rows), file.path(outdir, "venn_region_counts.tsv"), sep = "\t")
fwrite(rbindlist(member_rows), file.path(outdir, "venn_region_genes.tsv"), sep = "\t")

draw_figure <- function() {
  grid.newpage()
  grid.text("Pseudogenes after sex, PMI, and RIN adjustment",
            x = 0.5, y = 0.958,
            gp = gpar(fontfamily = "Helvetica", fontsize = 17, fontface = "bold"))
  for (i in seq_along(panels)) {
    pushViewport(viewport(x = c(0.25, 0.75)[i], y = 0.52,
                          width = 0.49, height = 0.82))
    grid.draw(panels[[i]])
    popViewport()
  }
  grid.text("FDR < 0.05 within pseudogenes; log2 fold change > 0 or < 0. Each disease model includes five SVs.",
            x = 0.5, y = 0.042,
            gp = gpar(fontfamily = "Helvetica", fontsize = 9.5, col = "#4A4A4A"))
}

pdf(file.path(outdir, "pseudogene_up_down_venn_sex_pmi_rin.pdf"),
    width = 11, height = 6.2, useDingbats = FALSE)
draw_figure()
dev.off()

png(file.path(outdir, "pseudogene_up_down_venn_sex_pmi_rin.png"),
    width = 3300, height = 1860, res = 300, type = "cairo", bg = "white")
draw_figure()
dev.off()

print(rbindlist(count_rows))
