# Joint monoculture + coculture integration: combines monoculture's fully
# QC'd/filtered microglia object (monocultures/06_qc2.R's output) with
# coculture's microglia-only subset (cocultures/07_annotation.R's
# cell_type == "Microglia" cells -- counts/data/harmony are still
# 06_qc2.R's, since 07_annotation.R only adds metadata columns, see that
# script's own saved-pieces comment), adds an `experiment` column
# (Monoculture/Coculture), and re-derives normalization/PCA/Harmony
# integration on the combined cell set -- same NormalizeData/
# FindVariableFeatures/ScaleData/RunPCA/IntegrateLayers steps each arm's
# own 04_norm_pca.R/05_integration_harmony.R already use.
#
# Scope, confirmed with the user rather than guessed (both real design
# forks with scientific stakes):
#   - Coculture is restricted to cell_type == "Microglia" only (Neuron/NPC
#     cells are dropped). Monoculture is microglia-only by design, so this
#     keeps the joint comparison an apples-to-apples microglia-vs-microglia
#     comparison across experimental context (alone vs. co-cultured with
#     neurons), rather than mixing in cell types monoculture has no
#     counterpart for (which would also make `genotype` ambiguous for
#     non-microglia cells -- neuron_genotype vs. microglia_genotype -- and
#     would likely dominate the Harmony/UMAP structure over the
#     experiment/genotype signal this analysis actually wants to compare).
#   - Harmony integration splits by each cell's full sample identity,
#     scoped per experiment (`integration_sample` below), NOT by the
#     coarse 2-level `experiment` variable itself. Matches the finest-
#     granularity choice each arm already made on its own
#     (05_integration_harmony.R in both arms splits by full sample
#     identity, not a coarser grouping) and deliberately does NOT ask
#     Harmony to remove the monoculture-vs-coculture difference, since
#     that's a real experimental/biological variable this joint analysis
#     exists to visualize, not a technical batch effect to correct away.
#
# Harmonized metadata for the joint object:
#   - `experiment`: new, "Monoculture"/"Coculture".
#   - `genotype`: harmonized across arms -- monoculture's own `genotype`
#     column for monoculture cells, coculture's `microglia_genotype` for
#     coculture cells (the microglia's own genotype; never "CN" after the
#     microglia-only filter, since CN wells have no microglia). Same
#     5-level KOLF/GALC/GBA/GRN/LRRK2 vocabulary in both arms.
#   - `cell_type`: set to "Microglia" uniformly for BOTH arms. Monoculture
#     has no cell_type column of its own, since it's microglia-only by
#     experimental design rather than by eyeballed cluster annotation --
#     this just makes that implicit fact explicit and consistent with
#     coculture's own (already-filtered) cell_type column.
#   - `integration_sample`: new, `paste0(experiment, "_", sample)` -- the
#     Harmony split-by variable (see above).
#   - `batch_label`: new, `paste0(experiment, " ", batch)`. Both arms'
#     own `batch` reuses the exact same label strings ("Batch 1",
#     "Batch 2", ...) for genuinely different things (monoculture's is a
#     4-level sequencing batch, coculture's a 3-level genotype-pair-
#     replicate number -- see CLAUDE.md's metadata-schema tables), so
#     plotting raw `batch` jointly would silently collide the two arms'
#     "Batch 1" under one color/legend entry. Prefixing with `experiment`
#     (confirmed with the user as the one extra UMAP panel wanted here,
#     out of batch/treatment/condition/neuron_genotype) keeps all 7
#     resulting levels (4 monoculture + 3 coculture) genuinely distinct.
#   - Every other column (`treatment`, `batch`, `condition`, `pool_dir`,
#     `neuron_genotype`/`microglia_genotype`, `qc_cluster`,
#     `annotation_cluster`, `DF.unadj`/`DF.adj`, `date`) carries over
#     as-is from whichever arm has it, NA for the arm that doesn't, and is
#     NOT plotted below (not asked for, and `condition` has the same
#     cross-arm label-collision risk `batch` did). `treatment` is
#     genuinely NA for every coculture cell (no treatment axis in that
#     arm at all), not missing data. Every factor column from both arms'
#     metadata is coerced to character before merging (and only
#     `experiment`/`genotype`/`cell_type` are re-factored afterward) so
#     that same-named-but-different-level-set columns (`batch`,
#     `condition`, `qc_cluster`, ...) don't hit a factor-level mismatch
#     when the two objects' metadata is combined.
#
# Loads raw counts (not already-normalized data/harmony) from each arm and
# rebuilds normalization/PCA/Harmony fresh on the combined cell set, same
# reasoning 06_qc2.R uses for not reusing a pre-filter gene-selection
# basis: the combined cohort's own variable features/PCA/Harmony need to
# reflect the actual joint cell set, not either arm's independent
# within-experiment run.

suppressMessages({
  library(Seurat)
  library(tidyverse)
  library(scCustomize)
  library(patchwork)
  library(BPCells)
})

message2 <- function(text){
  v1 <- paste(rep("~", 15), collapse = "")
  message(paste0(v1, text, v1))
}

setwd("/projects/b1169/boles/img_scfrp/experiment_integration")

options(future.globals.maxSize = 64000 * (1024^2))

results_dir <- "results/01_full_integration/"
dir.create(results_dir, showWarnings = F, recursive = T)

data_out_dir <- "data/01_full_integration/"
dir.create(data_out_dir, showWarnings = F, recursive = T)

# Read in monoculture's upstream object --------------------------------------

message2("Reading in monoculture's 06_qc2.R output")

mono_counts <- open_matrix_dir("../monocultures/data/06_qc2/bpcells_counts")
mono_meta <- readRDS("../monocultures/data/06_qc2/metadata.rds")

mono_obj <- CreateSeuratObject(counts = mono_counts, meta.data = mono_meta, assay = "RNA")

# Coerced to character so same-named columns with different level sets
# (batch, condition, qc_cluster, ...) don't hit a factor-level mismatch
# when merged with coculture's metadata below.
mono_obj@meta.data <- mono_obj@meta.data %>%
  mutate(across(where(is.factor), as.character))

mono_obj$experiment <- "Monoculture"
# Microglia-only by experimental design, not by eyeballed cluster
# annotation -- see header comment.
mono_obj$cell_type <- "Microglia"

# Read in coculture's upstream object -----------------------------------------

message2("Reading in coculture's 06_qc2.R counts + 07_annotation.R metadata")

# 07_annotation.R only adds annotation_cluster/cell_type columns on top of
# 06_qc2.R's metadata -- counts/data/harmony are unchanged from 06_qc2.R,
# so counts come from there, metadata from 07_annotation.R.
coculture_counts <- open_matrix_dir("../cocultures/data/06_qc2/bpcells_counts")
coculture_meta <- readRDS("../cocultures/data/07_annotation/metadata.rds")

coculture_obj <- CreateSeuratObject(counts = coculture_counts, meta.data = coculture_meta, assay = "RNA")

coculture_obj@meta.data <- coculture_obj@meta.data %>%
  mutate(across(where(is.factor), as.character))

coculture_obj$experiment <- "Coculture"

# Restrict coculture to microglia only ----------------------------------------

message2("Restricting coculture cells to cell_type == 'Microglia'")

n_before <- ncol(coculture_obj)
n_na <- sum(is.na(coculture_obj$cell_type))
if (n_na > 0) {
  message2(paste0("Note: ", n_na, " coculture cells have no cell_type label (NA) ",
                  "and will be excluded along with the Neuron/NPC cells"))
}

coculture_obj <- subset(coculture_obj, subset = cell_type == "Microglia")

message2(paste0(ncol(coculture_obj), " of ", n_before, " coculture cells are microglia"))

# The microglia's own genotype is the directly comparable quantity to
# monoculture's `genotype` (also the microglia's genotype, trivially,
# since that arm has no other cell type) -- never "CN" after the filter
# above, since CN wells have no microglia to begin with.
coculture_obj$genotype <- coculture_obj$microglia_genotype

# Check gene sets match between arms ------------------------------------------

message2("Checking gene sets match between arms")

# Both arms use the same probe-set panel
# (Chromium_Human_Transcriptome_Probe_Set_v1.1.0_GRCh38-2024-A.csv), so
# this is expected to already hold. A hard stop() here rather than letting
# Seurat's own merge() silently zero-fill any mismatch -- a real mismatch
# would mean something upstream diverged and is worth investigating, not
# quietly working around.
if (!setequal(rownames(mono_obj), rownames(coculture_obj))) {
  stop("Gene sets differ between monoculture's and coculture's 06_qc2.R objects. ",
       "Both arms are supposed to use the same probe-set panel -- investigate before ",
       "combining. In monoculture only: ",
       length(setdiff(rownames(mono_obj), rownames(coculture_obj))),
       " genes. In coculture only: ",
       length(setdiff(rownames(coculture_obj), rownames(mono_obj))), " genes.")
}

# Merge the two arms -----------------------------------------------------

message2("Merging monoculture and coculture objects")

# Same Merge_Seurat_List()+JoinLayers() pattern 01_obj_creation.R (both
# arms) uses to combine many per-sample BPCells-backed objects into one.
# add.cell.ids prefixes every barcode with its experiment -- not strictly
# needed (each arm's own 01_obj_creation.R already prefixes barcodes with
# its own sample/capture id, using non-overlapping naming conventions in
# each arm), but costs nothing and removes any doubt about cross-arm
# barcode collisions.
obj <- Merge_Seurat_List(list(Monoculture = mono_obj, Coculture = coculture_obj),
                         add.cell.ids = c("Monoculture", "Coculture"))

message2("Joining layers")
obj <- JoinLayers(obj)

obj$experiment <- factor(obj$experiment, levels = c("Monoculture", "Coculture"))
obj$genotype <- factor(obj$genotype, levels = c("KOLF", "GALC", "GBA", "GRN", "LRRK2"))
obj$cell_type <- factor(obj$cell_type, levels = "Microglia")
obj$integration_sample <- paste0(obj$experiment, "_", obj$sample)

# `batch` means something different in each arm (mono: 4-level sequencing
# batch; coculture: 3-level genotype-pair-replicate number -- see
# CLAUDE.md's metadata-schema tables) but both arms happen to reuse the
# exact same label strings ("Batch 1", "Batch 2", ...), so plotting the
# raw `batch` column jointly would silently collide mono's "Batch 1" with
# coculture's "Batch 1" under one color/legend entry. `batch_label`
# prefixes every value with its experiment so the two arms' batches are
# never conflated, without needing to facet the plot to keep them apart.
obj$batch_label <- paste0(obj$experiment, " ", obj$batch)

# Normalize, scale, run PCA --------------------------------------------------

message2("Normalizing data")
obj <- NormalizeData(obj)

message2("Finding variable features")
obj <- FindVariableFeatures(obj)

message2("Scaling data")
obj <- ScaleData(obj)

message2("Running PCA")
obj <- RunPCA(obj, npcs = 50)

# Plot helper, reused for the pre- and post-integration UMAPs ----------------

# Same genotype palette as both arms' own plots, for visual consistency.
# No treatment/condition panel here -- treatment doesn't apply to
# coculture cells, and condition isn't jointly comparable (see header
# comment) -- so `experiment`/`genotype`/`batch_label` are the three
# plotted variables (confirmed with the user: of batch/treatment/
# condition/neuron_genotype, only batch was asked for here).
genotype_pal <- c("red", "yellow", "green", "blue", "purple")
experiment_pal <- c(Monoculture = "#1B9E77", Coculture = "#D95F02")
batch_pal <- DiscretePalette_scCustomize(num_colors = n_distinct(obj$batch_label),
                                         palette = "varibow")

make_umaps <- function(reduction, type){

  p1 <- DimPlot_scCustom(obj,
                         reduction = reduction,
                         group.by = "experiment",
                         colors_use = experiment_pal,
                         raster = F) +
    theme(axis.text = element_text(size = 8),
          axis.title = element_text(size = 10),
          legend.justification = "left")

  p2 <- DimPlot_scCustom(obj,
                         reduction = reduction,
                         group.by = "genotype",
                         colors_use = genotype_pal,
                         raster = F) +
    theme(axis.text = element_text(size = 8),
          axis.title = element_text(size = 10),
          legend.justification = "left")

  p3 <- DimPlot_scCustom(obj,
                         reduction = reduction,
                         group.by = "batch_label",
                         colors_use = batch_pal,
                         raster = F) +
    theme(axis.text = element_text(size = 8),
          axis.title = element_text(size = 10),
          legend.justification = "left")

  p <- p1 + p2 + p3 +
    plot_layout(ncol = 2)

  ggsave(p,
         filename = paste0(results_dir, type, "_umaps.png"),
         units = "in", dpi = 600,
         height = 8,
         width = 10)
}

# Pre-integration UMAP, for before/after comparison --------------------------

message2("Computing pre-integration UMAP")

obj <- obj %>%
  FindNeighbors(reduction = "pca",
                dims = 1:10,
                k.param = 15,
                nn.method = "annoy",
                annoy.metric = "euclidean",
                return.neighbor = T) %>%
  FindNeighbors(reduction = "pca",
                dims = 1:10,
                k.param = 15,
                nn.method = "annoy",
                annoy.metric = "euclidean",
                compute.SNN = T) %>%
  RunUMAP(umap.method = "uwot",
          nn.name = "RNA.nn",
          metric = "euclidean",
          min.dist = 0.5,
          n_neighbors = 15L,
          reduction.name = "raw_umap",
          return.model = T)

make_umaps("raw_umap", "raw")

# Integrate with Harmony -------------------------------------------------

message2("Splitting layers by sample (scoped per experiment) for integration")

# Deliberately splits at the full per-sample level, scoped per experiment
# (not at the coarser 2-level `experiment` variable) -- see header
# comment. Matches the finest-granularity choice each arm's own
# 05_integration_harmony.R already made for itself.
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$integration_sample)

message2("Integrating samples using Harmony")

obj <- IntegrateLayers(obj,
                       method = "HarmonyIntegration",
                       orig.reduction = "pca",
                       new.reduction = "harmony",
                       dims = 1:10)

# IntegrateLayers() only adds the new reduction -- it doesn't touch/join
# the assay's existing layers, so counts/data are still split by
# integration_sample here.
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])

message2("Computing post-integration UMAP")

obj <- obj %>%
  FindNeighbors(reduction = "harmony",
                dims = 1:10,
                k.param = 15,
                nn.method = "annoy",
                annoy.metric = "euclidean",
                return.neighbor = T) %>%
  FindNeighbors(reduction = "harmony",
                dims = 1:10,
                k.param = 15,
                nn.method = "annoy",
                annoy.metric = "euclidean",
                compute.SNN = T) %>%
  RunUMAP(umap.method = "uwot",
          nn.name = "RNA.nn",
          metric = "euclidean",
          min.dist = 0.5,
          n_neighbors = 15L,
          reduction.name = "harmony_umap",
          return.model = T)

make_umaps("harmony_umap", "harmony")

# Split-by-experiment view of the post-integration UMAP, colored by
# genotype -- a quick by-eye check of whether microglia from the two
# experiments occupy the same transcriptional space once integrated, or
# still separate out by experiment within each genotype.
p <- DimPlot_scCustom(obj,
                      reduction = "harmony_umap",
                      split.by = "experiment",
                      group.by = "genotype",
                      colors_use = genotype_pal,
                      raster = F)
ggsave(p,
       filename = paste0(results_dir, "harmony_umap_split_by_experiment.png"),
       units = "in", dpi = 600,
       height = 5, width = 10)

# Save ----------------------------------------------------------------------

message2("Saving counts matrix as BPCells on-disk matrix")

counts_dir <- paste0(data_out_dir, "bpcells_counts")
if (dir.exists(counts_dir)) {
  unlink(counts_dir, recursive = T)
}

counts_out <- convert_matrix_type(obj[["RNA"]]$counts, type = "uint32_t")
write_matrix_dir(mat = counts_out, dir = counts_dir)

message2("Saving normalized data matrix as BPCells on-disk matrix")

data_dir <- paste0(data_out_dir, "bpcells_data")
if (dir.exists(data_dir)) {
  unlink(data_dir, recursive = T)
}

write_matrix_dir(mat = obj[["RNA"]]$data, dir = data_dir)

message2("Saving metadata as RDS")

saveRDS(obj@meta.data, file = paste0(data_out_dir, "metadata.rds"))

message2("Saving Harmony reduction as RDS")

saveRDS(obj[["harmony"]], file = paste0(data_out_dir, "harmony.rds"))

message2("Saving Harmony UMAP as RDS")

saveRDS(obj[["harmony_umap"]], file = paste0(data_out_dir, "harmony_umap.rds"))

message2("Saving variable features as RDS")

saveRDS(VariableFeatures(obj), file = paste0(data_out_dir, "variable_features.rds"))

# Downstream scripts should reconstruct the object from these on-disk pieces:
#   counts_mat <- open_matrix_dir("data/01_full_integration/bpcells_counts")
#   data_mat <- open_matrix_dir("data/01_full_integration/bpcells_data")
#   meta <- readRDS("data/01_full_integration/metadata.rds")
#   harmony <- readRDS("data/01_full_integration/harmony.rds")
#   harmony_umap <- readRDS("data/01_full_integration/harmony_umap.rds")
#   var_features <- readRDS("data/01_full_integration/variable_features.rds")
#   obj <- CreateSeuratObject(counts = counts_mat, meta.data = meta, assay = "RNA")
#   obj[["RNA"]]$data <- data_mat
#   obj[["harmony"]] <- harmony
#   obj[["harmony_umap"]] <- harmony_umap
#   VariableFeatures(obj) <- var_features
