###############################################################################
###############################################################################
##
##  FEMS MICROBIOLOGY ECOLOGY — MAJOR REVISION: COMPLETE ANALYSIS CODE
##  Multi-kingdom (bacteria + fungi) microbiomes across a soybean (2018) /
##  wheat (2019) / maize (2020) rotation under conventional, no-till and
##  organic management, KBS LTER. Aboveground (leaf, stem) and belowground
##  (root, soil), three growth stages per crop.
##
###############################################################################
###############################################################################
# One file, top to bottom. Each PART loads what it needs from the rds
#   checkpoints (~/Desktop/Paper/NEW_R_Code/rds) or from tables written by an
#   earlier PART (~/Desktop/Paper/NEW_R_Code/tables). Figures print to the
#   device only (no ggsave / pdf). Each PART keeps its own header: what it
#   does, what changed from the submitted code and why, and its findings.
#
# =============================================================================
# FILE LAYOUT
# =============================================================================
#   SECTION 1  DATA: raw ASV tables -> verified, cleaned, rarefied objects
#     PART 0   Pipeline: count verification, label checks, decontam, sample
#              flow, rarefaction sensitivity, 3,000 + 100 iterations,
#              classification depth                       -> rds checkpoints
#     PART QC  Sequencing QC metrics, controls, decontam, sample flow tables
#   SECTION 2  MAIN PAPER (analyses run in dependency order)
#     PART A   ISA + DESeq2 tables (feed Figure 3 / Table 2; Datasets 1-3)
#     PART C   Alpha + beta diversity: Table 1, Figure 1, Figure 2, Supp
#              alpha figure, Supp within-year PERMANOVA / PERMDISP
#     PART D   db-RDA + random forest: Figure 4, Supp RF tables / figure
#     PART E   Bridge (original object names) + composition table (Supp)
#     PART F   Cross-kingdom networks (Figure 5 data; Supp table; Dataset 4)
#     PART I   Figure 5: network summary
#     PART N   Consensus taxa: Figure 3, Table 2, Dataset 6
#   SECTION 3  SUPPLEMENT
#     PART M   Sample accounting and loss bias on the final set
#     PART B   ISA heatmaps (moved from main Figure 3) + DESeq2 volcano grids
#     PART J   Soil covariates (R2 Major 5) + plot-level / NMDS checks
#     PART L   CAP tests (management, growth stage)
#     PART O   Aboveground vs belowground overlap (with Figure 1); tissue
#              PCoAs (equal panels, shared axes); PCoA vs CAP side by side
#   SECTION 4  REVIEWER CHECKS (letter; one sentence each in the paper)
#     PART K   Buchnera / Ralstonia / Zymoseptoria / "control" labels /
#              2020 root carry-over, with sensitivity reruns
#     PART G   Four-way method overlap (submitted Table S13 logic, rebuilt)
#   SECTION 5  PART H (runs last)
#     PART H   Management / stage DA UpSets = Supp Figs 8 and 10 (its PCoAs
#              print for checking; Supp Figs 7 and 9 come from PART O)
#
# =============================================================================
# PAPER MAP (item -> PART)
# =============================================================================
#   Numbering follows the submitted paper; revision-only items come after.
#   MAIN FIGURES
#   Fig 1     PCoA by year + year Euler (PART C, section B)  R1 Major 2
#   Fig 2     Pairwise PERMANOVA heatmap, management + stage (PART C)
#   Fig 3     ISA heatmaps (PART B)
#   Fig 4     Random forest (PART D)                          R2 3c
#   MAIN TABLES
#   Table 1   Cross-kingdom network summary (PART I, from PART F) R2 3c
#   Table 2   Multi-factor PERMANOVA, all years per kingdom (PART C, E)  NEW
#   Table 3   Consensus ASVs by management pattern (PART N)    NEW, R2 3c
#   SUPPLEMENTARY FIGURES
#   S Fig 1   Sequencing quality + rarefaction (PART 0, section 4)
#   S Fig 2   Alpha diversity (PART C)
#   S Fig 3-4 Tissue PCoAs, fungi / bacteria (PART O, O3)     R2 L288
#   S Fig 5   Aboveground vs belowground overlap (PART O, O1)
#   S Fig 6   Management with cultivar held constant (PART O, O2)  R1 Major 1
#   S Fig 7   Management: PCoA | CAP (PART O, O4)              R2 3b
#   S Fig 8   Management DA UpSets (PART H)
#   S Fig 9   Growth stage: PCoA | CAP (PART O, O4)            R2 3b
#   S Fig 10  Growth stage DA UpSets (PART H)
#   S Fig 11  RF performance, OOB vs CV / blocked CV (PART D)
#   S Fig 12  Soil covariates, panels A-F in one figure (PART J)  NEW, R2 Major 5
#   SUPPLEMENTARY TABLES
#   S Table 1-2   Management practices; PCR conditions (not from code)
#   S Table 3     Community composition (PART E2)
#   S Table 4     Between-crop-year PERMANOVA + dispersion (PART C)
#   S Table 5     Within-crop-year PERMANOVA + dispersion (PART C)
#   S Table 6-8   = Datasets 1-3 (ISA, fungal DA, bacterial DA)
#   S Table 9     db-RDA (PART D)
#   S Table 10    RF model performance (PART D)
#   S Table 11-12 = Datasets 4-5 (hubs, RF classifier taxa)
#   S Table 13    Agreement among approaches (PART G)
#   S Table 14    Sample accounting + loss tests (PART M)     NEW
#   S Table 15    Sequencing QC per run (PART QC)              NEW
#   S Table 16    Alpha mixed models (PART J)                  NEW
#   S Table 17    Soil covariates, varpart, envfit (PART J)    NEW
#   S Table 18    CAP tests (PART L)                           NEW
#   S Table 19    Multi-factor PERMANOVA within each year (PART C, E) NEW
#   DATASETS (NEW_FIGURES/Datasets_GitHub, end of PART N, phylum fix applied)
#   1 ISA, 2 fungal DA, 3 bacterial DA, 4 hubs, 5 RF taxa, 6 consensus (NEW)
#
# =============================================================================
# EVERY FIX vs THE SUBMITTED ANALYSIS (details in each PART header)
# =============================================================================
#   DATA (PART 0)
#   - Bacteria 2019 main run re-keyed (mapping SampleID offset +2).
#   - Management checked against plot code (2 swapped 2018 leaf samples).
#   - decontam per sequencing run on blanks (previously never ran).
#   - Prevalence filter fixed (rowSums(m > 0) >= 3; was a no-op).
#   - Duplicate libraries collapsed; 2019 C2 roots merged from separate root
#     runs by exact sequence (SeqRun kept); fungal 2018 stems restored;
#     fungal 2019 stem/leaf supplement not used; size-factor screen within run;
#     fungi restricted to Kingdom == "Fungi".
#   - Rarefaction 3,000 for both kingdoms + 100-iteration subsampling (was a
#     single rarefaction at 5,000 16S / 7,500 ITS); depth sensitivity
#     1,000-15,000. Final n: bacteria 1,029, fungi 1,033 (87% of 1,188).
#   ANALYSIS
#   - DESeq2 within year x compartment (submitted run pooled compartments).
#   - ISA on rarefied counts within year x compartment (as run; Methods text
#     corrected); multipatt combinations allowed (IndVal.g default).
#   - Multi-factor PERMANOVA added (Table 1).
#   - Random forest with nested, plot-blocked cross-validation.
#   - Networks pooled by compartment; sample pairing fixed (2020 belowground).
#   - Method overlap keyed by sequence (first 180 bp), not ASV ID.
#   - CAP ordinations added; PCoA vs CAP shown side by side.
#   - Soil covariates, variance partitioning, plot-level tests with complete
#     enumeration, NMDS/Procrustes (PART J).
#   - Consensus taxa with DA-based direction (higher / lower in a system);
#     Buchnera and 2018/2019 Ralstonia excluded; fungal phylum set from class.
#   - Cultivar confound: own heatmap, management with cultivar held constant
#     (2018 / 2020 conventional vs no-till; 2019 all three systems) (PART O, O2).
#   - Tissue PCoAs redrawn with equal panels and shared axes.
#   - Sample-loss tests rerun on the final rarefied set (PART M).
#
# =============================================================================
# LIMITATIONS / FLAGS TO CARRY INTO THE TEXT
# =============================================================================
#   - Crop and year are confounded (one crop per year); weather is confounded
#     with year and stage at one site (stated, not modelled).
#   - 2019 belowground vegetative (C2) roots are a separate sequencing run in
#     both kingdoms: stage contrasts with them are run-confounded; excluded
#     from networks. Zymoseptoria (15-25% of reads in those roots) is a run
#     artefact; removing it changes nothing (PART K).
#   - Bacteria 2019 aboveground (n = 29) descriptive only everywhere.
#   - Organic plots sampled later within a stage (2018: 14 / 10 / 1 d;
#     2020: 17 d at every stage); the largest management effects fall on the
#     14-day offset (PART J flag 1).
#   - 2020 aboveground bacteria: 16% of samples have a root sample as nearest
#     neighbour; excluding them changes nothing (PART K, K7).
#   - Sample loss differed by management in 3 of 12 strata from design to
#     final set, none at the rarefaction step (PART M).
#   - Management affects alpha diversity in some strata (PART J, J11);
#     belowground bacterial alpha is depth-sensitive.
#   - Management fraction shared with soil: median 63% (not 67%).
#   - 16S data include archaea (ammonia oxidizers); say "bacteria and archaea"
#     once in Methods.
#   - Deposited metadata: 34 bacterial 2020 soils say V4 where fungal records
#     say V5 (both vegetative; no analysis affected). Fix before Zenodo.
###############################################################################
###############################################################################


###############################################################################
###############################################################################
###############################################################################
##
##  SECTION 1 — DATA: RAW ASV TABLES -> VERIFIED, CLEANED, RAREFIED OBJECTS
##
###############################################################################
###############################################################################
###############################################################################


###############################################################################
##  SAVING FIGURES + TABLES (used by every PART; run this block first if
##  running a PART alone). Everything goes into FINAL_OUTPUTS, sorted by name:
##    Main_Figures/            Figure1a, Figure1b, Figure2 ... Figure4 (PDF + 300 dpi PNG)
##    Supplementary_Figures/   SupplementalFigure1 ... SupplementalFigure9
##    Main_Tables/             Table1 ... Table3 (.xlsx + Word .docx)
##    Supplementary_Tables/    SupplementalTable3 ... SupplementalTable10
##    Datasets_GitHub/         Dataset1 ... Dataset6 (.csv, phylum fix applied; PART N)
##    Extra/                   made by the code, not numbered in the paper
##  Masked functions are written with their package (dplyr::filter, dplyr::select,
##  dplyr::mutate, dplyr::summarise, dplyr::arrange, dplyr::desc, dplyr::count,
##  cowplot::get_legend, igraph::degree / betweenness, stats::cor / dist,
##  base::scale) because rstatix, ggpubr, IRanges/S4Vectors (DESeq2), circlize,
##  sna and compositions define functions with the same names.
##  Figures use png()/pdf() devices (no ggsave). Width / height (inches) are
##  set at each save_fig() call; change them there.
###############################################################################
FIG_ROOT <- "/Users/ashlynnmorin/Desktop/FINAL CODE FOR PAPER/REVISEDFIGS/FINAL_OUTPUTS"   # fresh folder: only the current outputs
dir.create(FIG_ROOT, recursive = TRUE, showWarnings = FALSE)

# folder for a file, from its name
out_dir_for <- function(name) {
  sub <- if (grepl("^SupplementalFigure", name)) "Supplementary_Figures"
    else if (grepl("^SupplementalTable", name)) "Supplementary_Tables"
    else if (grepl("^Figure", name))            "Main_Figures"
    else if (grepl("^Table", name))             "Main_Tables"
    else if (grepl("^Dataset", name))           "Datasets_GitHub"
    else                                        "Extra"
  d <- file.path(FIG_ROOT, sub); dir.create(d, recursive = TRUE, showWarnings = FALSE); d
}

save_fig <- function(obj, name, w, h) {
  draw <- function() {
    if (inherits(obj, c("gg", "ggplot", "patchwork"))) print(obj)
    else { grid::grid.newpage(); grid::grid.draw(obj) }      # grobs / gtables
  }
  # PDF (cairo keeps special characters like the up-arrow; falls back to pdf())
  od <- out_dir_for(name)
  f_pdf <- file.path(od, paste0(name, ".pdf"))
  if (capabilities("cairo")) grDevices::cairo_pdf(f_pdf, width = w, height = h)
  else grDevices::pdf(f_pdf, width = w, height = h, useDingbats = FALSE)
  draw(); grDevices::dev.off()
  # PNG, 300 dpi
  grDevices::png(file.path(od, paste0(name, ".png")), width = w, height = h,
                 units = "in", res = 300)
  draw(); grDevices::dev.off()
  cat("saved:", file.path(basename(od), name), "(.pdf + .png)\n")
  invisible(NULL)
}

# blank repeated labels down the table (Year, then Compartment within Year, ...)
blank_repeats <- function(df, cols) {
  df <- as.data.frame(df, check.names = FALSE); key <- rep("", nrow(df))
  for (cl in cols) {
    key <- paste(key, df[[cl]], sep = "|")
    rep_row <- c(FALSE, key[-1] == key[-length(key)])
    df[[cl]] <- as.character(df[[cl]]); df[[cl]][rep_row] <- ""
  }
  df
}

# x = one data frame, or a named list of data frames (one sheet each)
# Writes <name>.xlsx (every part, full labels) and, if flextable + officer are
# installed, <name>.docx (first part, Word table, landscape, title + note,
# repeated labels in `blank_cols` blanked like the submitted tables).
save_tab <- function(x, name, title = NULL, note = NULL, blank_cols = NULL) {
  if (is.data.frame(x)) x <- list(Table = x)
  x <- x[!vapply(x, function(d) is.null(d) || !NROW(d) || !NCOL(d), logical(1))]   # skip empty parts
  # .xlsx
  wb <- openxlsx::createWorkbook()
  bold <- openxlsx::createStyle(textDecoration = "bold")
  for (nm in names(x)) {
    sh <- substr(nm, 1, 31)                                   # Excel sheet-name limit
    df <- as.data.frame(x[[nm]], check.names = FALSE)
    openxlsx::addWorksheet(wb, sh)
    openxlsx::writeData(wb, sh, df, headerStyle = bold)
    openxlsx::setColWidths(wb, sh, cols = seq_len(ncol(df)), widths = "auto")
    openxlsx::freezePane(wb, sh, firstRow = TRUE)
  }
  od <- out_dir_for(name)
  openxlsx::saveWorkbook(wb, file.path(od, paste0(name, ".xlsx")), overwrite = TRUE)
  # .docx (Word table)
  if (requireNamespace("flextable", quietly = TRUE) && requireNamespace("officer", quietly = TRUE)) {
    df <- as.data.frame(x[[1]], check.names = FALSE)
    if (length(blank_cols)) df <- blank_repeats(df, blank_cols)
    ft <- flextable::flextable(df)
    ft <- flextable::theme_booktabs(ft)
    ft <- flextable::font(ft, fontname = "Times New Roman", part = "all")
    ft <- flextable::fontsize(ft, size = 9, part = "all")
    ft <- flextable::bold(ft, part = "header")
    ft <- flextable::valign(ft, valign = "top", part = "body")
    if (!is.null(title)) ft <- flextable::set_caption(ft, caption = title)
    if (!is.null(note))  ft <- flextable::add_footer_lines(ft, values = note)
    ft <- flextable::fontsize(ft, size = 8, part = "footer")
    ft <- flextable::autofit(ft)
    sect <- officer::prop_section(page_size = officer::page_size(orient = "landscape"))
    flextable::save_as_docx(ft, path = file.path(od, paste0(name, ".docx")), pr_section = sect)
    cat("saved:", file.path(basename(od), name), "(.xlsx + .docx)\n")
  } else cat("saved:", file.path(basename(od), paste0(name, ".xlsx")), "(install flextable + officer for the .docx)\n")
  invisible(NULL)
}


###############################################################################
##  PART 0 — PIPELINE: COUNT VERIFICATION -> CLEANED -> RAREFIED (3,000)
###############################################################################
# =============================================================================
# FEMS REVISION: FULL PIPELINE — RAW DATA -> CLEANED -> RAREFIED (3,000)
#                BACTERIA + FUNGI, 2018 (soybean) / 2019 (wheat) / 2020 (maize)
# -----------------------------------------------------------------------------
# PURPOSE
#   One script from raw ASV tables to analysis-ready objects, with every
#   sample-level decision logged (Reviewer 2, Major 2 / L268), a rarefaction
#   depth sensitivity analysis, and iterative subsampling (L268).
#
# SECTIONS
#   1.  Cleaning pipeline -> rds/<bac|fun><yr>_ps_prerare.rds (unrarefied)
#   2.  Rarefaction depth sensitivity (1,000-15,000) -> tables/
#   3.  Final rarefaction at 3,000 + 100-iteration subsampling -> rds/
#   4.  Supplementary rarefaction figure, panels A-E (printed)
#   4b. Rarefaction curves, vegan::rarecurve, kingdom x compartment (printed)
#   4c. Check plot: Shannon by management vs depth (printed, not for paper)
#   4d. Classification depth by rank (QC for R1-only, L144) -> tables/
#   5.  Report to paste back
#
# OUTPUTS AND WHAT TO USE THEM FOR
#   rds/<set><yr>_ps_prerare.rds  unrarefied; DESeq2
#   rds/<set><yr>_ps_rare.rds     single rarefaction (3,000); ISA, RF,
#                                 networks, composition plots
#   rds/<set><yr>_alpha_iter.rds  per-sample mean observed / Shannon /
#                                 Good's over 100 rarefactions; alpha stats
#   rds/<set><yr>_bray_iter.rds   mean Bray-Curtis over 100 rarefactions;
#                                 PERMANOVA, PERMDISP, PCoA
#   rds/sample_accounting.rds / sample_accounting_rare.rds   flow logs
#   tables/ sample_flow_rare.csv, rarefaction_sensitivity.csv,
#           rarefaction_sensitivity_alpha_per_sample.csv,
#           rarefaction_coverage_3000.csv, classification_depth.csv
#
# WHAT CHANGED vs THE SUBMITTED PIPELINE (and why)
#   1. BACTERIA 2019 MAIN RUN RE-KEYED. Mapping SampleID offset +2 from
#      library names (all 460 rows); metadata matched on
#      CorrespondingOriginalSampleName. Evidence: blanks low-read with ~0%
#      plant reads, 230k-read mock, sharper tissue separation; main-run
#      C3/C4 roots show a clear management signal.
#   2. MANAGEMENT LABEL CHECKED AGAINST PLOT CODE (T1-T4 = truth): 2 swapped
#      2018 bacterial leaf samples corrected (sample148 T1R1, sample304 T2R1).
#   3. DECONTAM PER SEQUENCING RUN, BLANKS ONLY (previously never ran).
#      Positives (PO/Po, PC, mock) and 2020 bacterial "Control" libraries
#      (soil-like) excluded from the negative set. RESOLVED (PART K, K5): they
#      are the 34 2020 vegetative field soils, labelled "<system> CONTROL" in
#      Label_12; real samples, kept.
#   4. PREVALENCE FILTER FIXED: rowSums(m > 0) >= 3 (was m >= 0, a no-op).
#   5. DUPLICATE LIBRARIES COLLAPSED (keep higher read depth).
#   6. 2019 C2 ROOTS FROM SEPARATE ROOT RUNS (both kingdoms), MERGED BY EXACT
#      ASV SEQUENCE (fungal 200bp trimmed to 180bp); main-run taxonomy
#      priority; SeqRun kept. Reads on shared sequences: 89.7% bac, 97.5% fungi.
#   7. FUNGAL 2018 STEMS RESTORED (submitted pipeline deleted 30 as false
#      "200bp duplicates"; IDs collide but are different samples).
#   8. FUNGAL 2019 STEM/LEAF SUPPLEMENT NOT USED (run check failed); organic
#      C2 aboveground empty in both kingdoms.
#   9. SIZE FACTOR SCREEN WITHIN EACH SEQUENCING RUN.
#  10. FUNGI: Kingdom == "Fungi" only before rarefying (trace non-fungal
#      labels from the 200bp run; 5 ASVs, 0.003% of 2019 reads).
#  11. RAREFACTION 3,000 (both kingdoms) + ITERATIVE SUBSAMPLING (was a
#      single rarefaction at 5,000 16S / 7,500 ITS).
#
# RUN CHECKS (2026-11-18; Bray-Curtis; descriptive)
#   Supplement (conventional C2 plants in both runs): same plant across runs
#     0.593 vs different plants within main run 0.202 -> NOT USED.
#   2019 roots, C3/C4 plants in both runs: same plant no closer than
#     unrelated plants (bac 0.834 vs 0.820; fungi 0.929 vs 0.940); depth
#     ruled out; closest-match ranks at chance.
#   Management signal (rarefied 2,000; chance ceiling from shuffled labels):
#     main run C3 bac 0.089 (0.021), fungi 0.043 (0.012) -> labels verified;
#     root run C3 bac 0.000 (0.007), fungi -0.013 (0.034) -> no structure;
#     root run C2 bac 0.044 (0.053), fungi 0.036 (0.032) -> borderline.
#   Offset scan (-4..+4): no offset restores matching -> labels not shifted;
#     root-run libraries homogeneous.
#   DECISION: keep 2019 C2 roots (31 bac, 33 fungi), flagged by SeqRun.
#
# QC FINDINGS (QC script, 2026-11-18)
#   Flow balances; final libraries 100% target kingdom; reads retained
#   94-99.6% except bacteria 2019 aboveground (5.9%; 93% chloroplast/mito).
#   Fungal main-run table already 100% Fungi (filtered upstream).
#   Blanks 1.4-3.7% of sample median read depth in every run EXCEPT the
#   fungal 200bp root run (5 blanks, median 91,368 = 124%) -> possible
#   cross-contamination. decontam 0.04-0.90% of reads per run.
#   Loss bias (pre-rarefaction QC losses only): no management effect (all
#   p_BH >= 0.23). SUPERSEDED for the paper by PART M (final rarefied set):
#   management-related loss in 3 of 12 strata design -> final, none at the
#   rarefaction step.
#   losses track compartment/stage in low-biomass, plant-dominated tissue.
#
# RAREFACTION SENSITIVITY (2026-11-19, depths 1,000-15,000)
#   Beta: management significant at every depth in every kingdom x year x
#     compartment (except bacteria 2019 aboveground, n.s. at every depth);
#     R2 shifts ~0.01-0.04. Stage R2 rising with depth = sample loss.
#   Alpha: fungi stable; belowground bacterial Shannon depth-dependent
#     (conventional vs no-till order flips; 2020 KW n.s. <= 5,000, sig.
#     >= 7,500). Organic highest at every depth in 2019/2020 belowground.
#   Coverage: belowground bacteria < 0.90 even at 15,000; fungi >= 0.92 at
#     1,000.
#   3,000 CHOSEN: close to submitted depths; conclusions depth-independent;
#     vs 2,000 costs bac 2019 aboveground 37 -> 29, fungi 2018 aboveground
#     166 -> 148; deeper depths cost more and still do not reach full
#     belowground bacterial coverage.
#
# FINDINGS (combined run, 2026-11-19)
#   - Before rarefaction (all balance): bacteria 419 / 248 / 413;
#     fungi 388 / 300 / 406.
#   - After rarefaction at 3,000 (all balance): bacteria 414 / 221 / 394;
#     fungi 340 / 294 / 399. Below depth: bac 5 / 27 / 19; fungi 48 / 6 / 7.
#   - Good's coverage at 3,000 (median of 100-iteration means):
#     fungi 0.96-0.995, 100% of samples >= 0.90 in every kingdom-year x
#     compartment; aboveground bacteria 0.95-0.99; belowground bacteria
#     0.864 (2018) / 0.697 (2019) / 0.761 (2020).
#   - Management PERMANOVA at 3,000: significant in every kingdom x year x
#     compartment except bacteria 2019 aboveground (p = 0.44).
#   - Bacteria 2019 aboveground at 3,000: n = 29; conventional and organic
#     vegetative empty, no-till inflorescence n = 1 -> DESCRIPTIVE ONLY.
#   - Fungi 2018 aboveground organic: 12 / 16 / 15 across stages (thinnest
#     fungal cells).
#
# SEQUENCING QC (HPCC workflow fems_hpcc_qc, 2026-11-20; FastQC 0.12.1, ITSx 1.1.3)
#   R1 vs R2: median R1 quality >= Q30 to base 219-294 in fungal runs; R2
#     fell below Q30 by base 157-242 and below Q20 by base 200-285. R1 median
#     >= Q35 at base 180 (fungal truncation length) in every run.
#   ITSx (check only): ITS1 detected in 99.8-99.9% of fungal reads in every
#     year and compartment; ~98% of ASVs begin ITS1 after an identical 46 bp
#     of SSU; each 180 bp read holds the first 134 bp of ITS1.
#
# CLASSIFICATION DEPTH (Section 4d, unrarefied, 2026-11-20; % of reads)
#   Fungi:    phylum 91-96%, family 62-71%, genus 50-65%, species 13-22%.
#   Bacteria: phylum 96-99%, family 81-92%, genus 50-77%.
#   R1-only fungal genus-level resolution is comparable to bacterial 16S.
#   Fungi 2020 class/order (58-59%) < family (64%): UNITE "Incertae sedis"
#   placements at class/order are counted as unclassified, not an error.
#
# LIMITATIONS TO REPORT
#   - 2019 C2 roots on separate runs (run confounded with C2 roots); stage /
#     compartment contrasts with 2019 C2 roots reported with caution.
#   - Bacterial 2019 root run has no controls; fungal 200bp blanks deep.
#   - 2019 organic C2 aboveground empty (both kingdoms); bacteria 2019
#     aboveground descriptive only.
#   - Belowground bacterial alpha incompletely sampled and depth-sensitive;
#     belowground bacterial conclusions rest on beta diversity.
#
# DRAFT RESPONSE (L268, rarefaction depth)
#   We evaluated rarefaction depths from 1,000 to 15,000 reads for both
#   kingdoms (Supplementary Figure SX; Supplementary Table SX). Management
#   effects on community composition were significant at every depth in
#   every kingdom, year and compartment, and effect sizes changed little.
#   Deeper thresholds did not reach full coverage for belowground bacteria.
#   Deeper thresholds did remove samples, mainly aboveground tissues
#   dominated by plant organelle reads. Because sample loss was itself a
#   concern, we rarefied both kingdoms to 3,000 reads. Following the
#   reviewer's suggestion, we applied iterative subsampling (100
#   rarefactions) for alpha and beta diversity. Belowground bacterial alpha
#   diversity was depth-sensitive, so we interpret it cautiously.
#
# DRAFT CAPTION (Section 4 figure)
#   (now panels B-F of Supplementary Figure 1; full caption in Section 4)
#   Supplementary Figure SX. Rarefaction depth sensitivity. (A) Reads per
#   sample before rarefaction by tissue, year and kingdom. (B) Rarefaction
#   curves; thin lines are samples and thick lines are tissue medians.
#   (C) Good's coverage (median and interquartile range); the dashed line
#   marks 0.90. (D) Percentage of samples retained. (E) PERMANOVA R2 for
#   management (Bray-Curtis, marginal terms, management + growth stage);
#   filled points are p < 0.05. Bacterial 2019 aboveground tissue was not
#   significant at any depth and its sample size fell from 46 to 15 between
#   1,000 and 10,000 reads. The red line marks the depth used (3,000 reads).
# =============================================================================


# ---- Packages ---------------------------------------------------------------
library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(scales)
library(vegan)
library(decontam)
library(DESeq2)
library(Biostrings)

# Other packages (matrixStats via DESeq2, etc.) mask some dplyr verbs.
count     <- dplyr::count
filter    <- dplyr::filter
summarise <- dplyr::summarise
distinct  <- dplyr::distinct
group_by  <- dplyr::group_by
mutate    <- dplyr::mutate
left_join <- dplyr::left_join
select    <- dplyr::select


# ---- Paths --------------------------------------------------------------------
base_dir <- "~/Desktop/Paper/NEW_R_Code"
bac_dir  <- file.path(base_dir, "combined_working")   # bacterial ASV tables + mapping files
fun_dir  <- file.path(base_dir, "fungi_working")      # fungal ASV tables + metadata
rds_dir  <- file.path(base_dir, "rds")                # checkpoint output
tab_dir  <- file.path(base_dir, "tables")             # supplementary tables
dir.create(rds_dir, showWarnings = FALSE)
dir.create(tab_dir, showWarnings = FALSE)


# ---- Design constants ---------------------------------------------------------
mgmt_order <- c("Conventional", "No-Till", "Organic")  # the three systems analysed (T3 excluded)
stage_lv   <- c("Vegetative", "Inflorescence", "Reproductive")
yrs        <- c("2018", "2019", "2020")

# Expected samples per kingdom per year (3 mgmt x 3 stages x 4 plots x 3 reps x tissues)
#   2018 soybean: 4 tissues = 432 | 2019 wheat: 3 tissues (stem_leaf pooled) = 324 | 2020 maize: 4 = 432
design_n <- c("2018" = 432, "2019" = 324, "2020" = 432)

# Stage codes that belong to the design (2020: soil V4 and plant parts V5 = same sampling)
keep_stages <- list("2018" = c("V2", "R2", "R6"),
                    "2019" = c("C2", "C3", "C4"),
                    "2020" = c("V4", "V5", "VT", "R4"))

stage_map <- list("2018" = c(V2 = "Vegetative", R2 = "Inflorescence", R6 = "Reproductive"),
                  "2019" = c(C2 = "Vegetative", C3 = "Inflorescence", C4 = "Reproductive"),
                  "2020" = c(V4 = "Vegetative", V5 = "Vegetative", VT = "Inflorescence", R4 = "Reproductive"))

keep_origin <- c("leaf", "stem", "root", "soil", "stem_leaf")  # node etc. excluded

# Plot code -> management (plot code = physical plot = reference)
trt_map <- c(T1 = "Conventional", T2 = "No-Till", T3 = "Low-Input", T4 = "Organic")

named_outliers_bac <- c("Sample1435", "Sample1534")

# Control libraries that are NOT blanks (stage codes compared in UPPER CASE)
positive_stages  <- c("PO", "PC")    # positive / mock controls ("Po" in the 200bp run)
not_blank_stages <- c("Control")     # 2020 bacterial "Control": soil-like reads; identity unconfirmed

amf_orders <- c("Glomerales", "Diversisporales", "Paraglomerales", "Archaeosporales")
seq_len_common <- 180                # all runs merged on the first 180 bp of each ASV
ranks_7 <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

# ---- Rarefaction settings ----------------------------------------------------------
sens_depths <- c(1000, 2000, 3000, 4000, 5000, 7500, 10000, 15000)  # sensitivity grid
depth_final <- 3000                                                 # chosen depth, both kingdoms
seed        <- 123
n_perm      <- 499                                                  # PERMANOVA perms in sensitivity
n_iter      <- 100                                                  # iterative subsampling
step_reads  <- 50                                                   # rarecurve step (raise to 200 if slow)
set_code    <- c(Bacteria = "bac", Fungi = "fun")
mgmt_cols   <- c(Conventional = "#bd461d", "No-Till" = "#0d3660", Organic = "#005b40")  # organic = green

# Kingdom x compartment colours (rarecurve figure)
fungi_colors    <- c("aboveground" = "#84BA5B", "belowground" = "#8B4513")
bacteria_colors <- c("aboveground" = "#6A9BD1", "belowground" = "#4A2C7A")


# ##############################################################################
# SECTION 1: CLEANING PIPELINE
# ##############################################################################

# ---- Accounting objects ---------------------------------------------------------
universe     <- data.frame()   # every study sample (unit of analysis) found in the metadata
rec          <- list()         # one row per removed sample, with the step that removed it
mgmt_fixes   <- data.frame()   # management labels corrected from the plot code
decontam_log <- data.frame()   # one row per sequencing run
sf_log       <- data.frame()   # every size-factor removal, with its run
pool_log     <- data.frame()   # supplement pooling (run-effect check only)
merge_log    <- data.frame()   # sequence-merge summary per merged year
runfx        <- NULL           # supplement run-effect check result

log_ids <- function(ids, kingdom, yr, step) {
  if (length(ids)) rec[[length(rec) + 1]] <<- data.frame(SampleID = ids, kingdom = kingdom,
                                                         year = yr, step = step,
                                                         stringsAsFactors = FALSE)
  cat(sprintf("  [%s %s] %-46s -%d\n", kingdom, yr, step, length(ids)))
}

col_or_na <- function(df, col) {
  if (col %in% names(df)) { x <- as.character(df[[col]]); x[x == ""] <- NA; x } else rep(NA_character_, nrow(df))
}

register_universe <- function(meta, kingdom, yr) {
  universe <<- rbind(universe, data.frame(
    SampleID = meta$SampleID, kingdom = kingdom, year = yr,
    Management = col_or_na(meta, "Management"), Growth_stage = col_or_na(meta, "Growth_stage"),
    Origin = tolower(col_or_na(meta, "Origin")), stringsAsFactors = FALSE))
}


# ---- Management-from-plot correction ---------------------------------------------
fix_mgmt <- function(map, label) {
  plot_trt  <- sub(".*?(T[1-4])R[0-9]+.*", "\\1", as.character(map$Plots))  # e.g. "T_C1T1R5" -> "T1"
  from_plot <- unname(trt_map[plot_trt])
  mg        <- as.character(map$Management)
  is_true   <- map$Sample_or_Control %in% "True_Sample"
  relevant  <- from_plot %in% mgmt_order | mg %in% mgmt_order
  differs   <- is.na(mg) | mg != from_plot          # row-by-row (NOT %in%)
  bad <- is_true & relevant & !is.na(from_plot) & differs
  bad[is.na(bad)] <- FALSE
  if (any(bad)) {
    mgmt_fixes <<- rbind(mgmt_fixes, data.frame(
      run = label, SampleID = map$SampleID[bad], Plots = map$Plots[bad],
      OldName = col_or_na(map, "OldName")[bad],
      Management_was = mg[bad], Management_now = from_plot[bad], stringsAsFactors = FALSE))
    map$Management[bad] <- from_plot[bad]
  }
  cat(sprintf("  [%s] management corrected from plot code: %d\n", label, sum(bad)))
  map
}


# ---- Design classification -----------------------------------------------------
design_reason <- function(md, yr, root_run = FALSE) {
  st <- as.character(md$Growth_stage); mg <- as.character(md$Management)
  og <- tolower(as.character(md$Origin))
  r <- rep(NA_character_, nrow(md))
  r[is.na(r) & !mg %in% mgmt_order]               <- "Off-design management (low-input/other)"
  r[is.na(r) & yr == "2019" & st %in% "C1"]       <- "Early-vegetative sampling (C1), not analysed"
  r[is.na(r) & !st %in% keep_stages[[yr]]]        <- "Non-design stage code"
  r[is.na(r) & !og %in% keep_origin]              <- "Non-design tissue (node etc.)"
  if (root_run) r[is.na(r) & !(st %in% "C2" & og %in% "root")] <- "Root run, non-C2 (main-run library used)"
  r
}

start_design <- function(meta, kingdom, yr, root_run = FALSE) {
  meta$reason <- design_reason(meta, yr, root_run)
  register_universe(meta, kingdom, yr)
  for (s in unique(na.omit(meta$reason))) log_ids(meta$SampleID[meta$reason %in% s], kingdom, yr, s)
  meta$SampleID[is.na(meta$reason)]
}

step_order <- c("Off-design management (low-input/other)",
                "Early-vegetative sampling (C1), not analysed",
                "Non-design stage code",
                "Non-design tissue (node etc.)",
                "Root run, non-C2 (main-run library used)",
                "Not in sequencing data",
                "Duplicate library (lower read depth)",
                "< 1,000 reads",
                "Named outlier",
                "Size factor > 10")


# ---- Shared helpers ---------------------------------------------------------------
load_taxonomy <- function(path, ranks = ranks_7) {
  tx <- read.delim(path, header = TRUE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  stopifnot("ASV_ID" %in% names(tx), "Sequence" %in% names(tx), all(ranks %in% names(tx)))
  tax <- tx[, ranks, drop = FALSE]; rownames(tax) <- tx$ASV_ID
  seq <- Biostrings::DNAStringSet(tx$Sequence); names(seq) <- tx$ASV_ID
  list(tax = tax, seq = seq)
}

load_constax_consensus <- function(tax_file) {
  tx <- read.delim(tax_file, stringsAsFactors = FALSE, row.names = 1)
  data.frame(Kingdom = tx$Kingdom_Consensus, Phylum = tx$Phylum_Consensus,
             Class   = tx$Class_Consensus,   Order  = tx$Order_Consensus,
             Family  = tx$Family_Consensus,  Genus  = tx$Genus_Consensus,
             Species = tx$Species_Consensus, row.names = rownames(tx), stringsAsFactors = FALSE)
}

amf_pct <- function(ps) {
  tt  <- data.frame(tax_table(ps))
  amf <- taxa_names(ps)[tt$Class %in% "Glomeromycetes" | tt$Order %in% amf_orders]
  m   <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
  round(100 * colSums(m[amf, , drop = FALSE]) / pmax(colSums(m), 1), 2)
}

# ---- Sequence-keyed merging ------------------------------------------------------
# Collapse one run to sequence keys: each ASV is keyed by its first 180 bp;
# ASVs that become identical are summed; taxonomy from the most abundant one.
seq_collapse <- function(ps, trunc = seq_len_common) {
  m  <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
  s  <- toupper(substr(as.character(refseq(ps))[rownames(m)], 1, trunc))
  tt <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)[rownames(m), , drop = FALSE]
  for (r in setdiff(ranks_7, names(tt))) tt[[r]] <- NA
  tt <- tt[, ranks_7, drop = FALSE]
  o  <- order(s, -rowSums(m))
  first <- !duplicated(s[o])
  tax <- tt[o, , drop = FALSE][first, , drop = FALSE]; rownames(tax) <- s[o][first]
  mm  <- rowsum(m, group = s)
  sd  <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  sd[] <- lapply(sd, function(v) if (is.factor(v)) as.character(v) else v)
  list(otu = mm, tax = tax[rownames(mm), , drop = FALSE], sd = sd)
}

# Merge several runs by sequence. The FIRST object in the list has taxonomy
# priority (pass the main run first).
merge_by_seq <- function(ps_list, label) {
  parts   <- lapply(ps_list, seq_collapse)
  all_seq <- unique(unlist(lapply(parts, function(p) rownames(p$otu))))
  samp    <- unlist(lapply(parts, function(p) colnames(p$otu)))
  stopifnot(!any(duplicated(samp)))
  otu <- matrix(0, nrow = length(all_seq), ncol = length(samp), dimnames = list(all_seq, samp))
  for (p in parts) otu[rownames(p$otu), colnames(p$otu)] <- p$otu
  tax <- parts[[1]]$tax
  for (p in parts[-1]) { new <- setdiff(rownames(p$tax), rownames(tax)); tax <- rbind(tax, p$tax[new, , drop = FALSE]) }
  tax  <- tax[all_seq, , drop = FALSE]
  cols <- unique(unlist(lapply(parts, function(p) names(p$sd))))
  sd   <- do.call(rbind, lapply(parts, function(p) { x <- p$sd; for (c in setdiff(cols, names(x))) x[[c]] <- NA; x[, cols, drop = FALSE] }))
  # summary: how much of each non-main run's reads fall on sequences also in the main run
  main_seq <- rownames(parts[[1]]$otu)
  for (i in seq_along(parts)[-1]) {
    p <- parts[[i]]
    merge_log <<- rbind(merge_log, data.frame(
      merge = label, run = unique(p$sd$SeqRun)[1],
      ASVs = nrow(p$otu), ASVs_shared_with_main = sum(rownames(p$otu) %in% main_seq),
      pct_reads_on_shared = round(100 * sum(p$otu[rownames(p$otu) %in% main_seq, ]) / sum(p$otu), 1),
      stringsAsFactors = FALSE))
  }
  ids <- sprintf("seq%06d", seq_along(all_seq))
  rs  <- DNAStringSet(all_seq); names(rs) <- ids
  rownames(otu) <- ids; rownames(tax) <- ids
  phyloseq(otu_table(otu, taxa_are_rows = TRUE), tax_table(as.matrix(tax)), sample_data(sd), rs)
}

# ---- Pool leaf + stem into one stem_leaf profile per plant (check only) -------
# Each tissue subsampled to the smaller of the two depths, then summed.
pool_leaf_stem <- function(ps, mgmt, label, seed = 123) {
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  sd$Origin <- tolower(as.character(sd$Origin))
  sd <- sd[sd$Management %in% mgmt & sd$Growth_stage %in% "C2" & sd$Origin %in% c("leaf", "stem"), , drop = FALSE]
  rep_id   <- dplyr::coalesce(col_or_na(sd, "Sample_replicate"), col_or_na(sd, "Sample_replicates"))
  sd$plant <- paste(sd$Plots, rep_id, sep = "_")
  reads    <- sample_sums(ps)[rownames(sd)]
  o  <- order(sd$plant, sd$Origin, -reads); sd <- sd[o, , drop = FALSE]
  sd <- sd[!duplicated(paste(sd$plant, sd$Origin)), , drop = FALSE]
  m  <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
  set.seed(seed)
  cols <- list(); meta <- list(); unpaired <- character(0)
  for (pl in unique(sd$plant)) {
    nm <- paste0("sl_", pl)
    lf <- rownames(sd)[sd$plant == pl & sd$Origin == "leaf"]
    st <- rownames(sd)[sd$plant == pl & sd$Origin == "stem"]
    d  <- if (length(lf) && length(st)) min(sum(m[, lf]), sum(m[, st])) else 0
    pool_log <<- rbind(pool_log, data.frame(run = label, plant = pl, Management = sd$Management[sd$plant == pl][1],
                                            leaf_lib = if (length(lf)) lf else NA, stem_lib = if (length(st)) st else NA,
                                            depth_each = d, pooled = length(lf) && length(st) && d > 0,
                                            stringsAsFactors = FALSE))
    if (!(length(lf) && length(st)) || d < 1) { unpaired <- c(unpaired, nm); next }
    cols[[nm]] <- as.numeric(vegan::rrarefy(t(m[, lf, drop = FALSE]), d)) +
      as.numeric(vegan::rrarefy(t(m[, st, drop = FALSE]), d))
    row <- sd[lf, , drop = FALSE]
    row$Origin <- "stem_leaf"; row$SampleID <- nm; row$PooledFrom <- paste(lf, st, sep = "+")
    row$SeqRun <- label; row$plant <- NULL; rownames(row) <- nm
    meta[[nm]] <- row
  }
  ps_out <- NULL
  if (length(cols)) {
    om <- do.call(cbind, cols); rownames(om) <- rownames(m)
    ps_out <- phyloseq(otu_table(om, taxa_are_rows = TRUE), sample_data(do.call(rbind, meta)),
                       tax_table(ps), refseq(ps))
    ps_out <- prune_taxa(taxa_sums(ps_out) > 0, ps_out)
  }
  list(ps = ps_out, pooled = names(cols), unpaired = unpaired)
}


# ---- decontam -----------------------------------------------------------------------
run_decontam <- function(ps, label) {
  sd   <- data.frame(sample_data(ps), check.names = FALSE)
  ctrl <- sd$Sample_or_Control %in% "Control_Sample"
  lab  <- paste(sd$Growth_stage, sd$Management)
  pos  <- ctrl & (grepl("pos|mock", lab, ignore.case = TRUE) | toupper(sd$Growth_stage) %in% positive_stages)
  nonb <- ctrl & !pos & sd$Growth_stage %in% not_blank_stages
  neg  <- ctrl & !pos & !nonb
  cat(sprintf("\n  decontam [%s]: %d blanks used | excluded: %d positive, %d non-blank controls\n",
              label, sum(neg), sum(pos), sum(nonb)))
  if (sum(neg) > 0) { cat("  blanks used (stage x management):\n")
    print(table(Stage = sd$Growth_stage[neg], Mgmt = sd$Management[neg], useNA = "ifany")) }
  n_cont <- NA; pct <- NA
  ps <- prune_samples(sample_names(ps)[!(pos | nonb)], ps)
  if (sum(neg) == 0) {
    cat("  no blanks in this run — decontam not possible\n")
  } else {
    sample_data(ps)$is.neg <- sample_data(ps)$Sample_or_Control %in% "Control_Sample"
    cd   <- isContaminant(ps, method = "prevalence", neg = "is.neg", threshold = 0.1)
    m    <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
    true <- sample_names(ps)[get_variable(ps, "Sample_or_Control") %in% "True_Sample"]
    n_cont <- sum(cd$contaminant)
    pct    <- round(100 * sum(m[cd$contaminant, true]) / sum(m[, true]), 2)
    cat(sprintf("  contaminant ASVs removed: %d of %d (%.2f%% of sample reads)\n", n_cont, nrow(cd), pct))
    ps <- prune_taxa(!cd$contaminant, ps)
  }
  decontam_log <<- rbind(decontam_log, data.frame(run = label, blanks = sum(neg), positives_excluded = sum(pos),
                                                  nonblank_excluded = sum(nonb), contaminant_ASVs = n_cont,
                                                  pct_sample_reads = pct, stringsAsFactors = FALSE))
  ps <- prune_samples(sample_names(ps)[get_variable(ps, "Sample_or_Control") %in% "True_Sample"], ps)
  prune_taxa(taxa_sums(ps) > 0, ps)
}


# ---- Per-year cleaning (identical for bacteria and fungi) ---------------------------
clean_year <- function(ps, kingdom, yr, ok_ids, named_outliers = character(0)) {
  cat("\n#####", kingdom, yr, "#####\n")
  log_ids(setdiff(ok_ids, sample_names(ps)), kingdom, yr, "Not in sequencing data")
  ps <- prune_samples(intersect(ok_ids, sample_names(ps)), ps)
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  
  sd <- data.frame(sample_data(ps), check.names = FALSE)
  sd$Origin <- tolower(as.character(sd$Origin))
  sd$Growth_Stage_Description <- factor(unname(stage_map[[yr]][as.character(sd$Growth_stage)]),
                                        levels = stage_lv)
  sd$Compartment <- factor(ifelse(sd$Origin %in% c("root", "soil"), "belowground", "aboveground"),
                           levels = c("aboveground", "belowground"))
  sd$Management  <- factor(sd$Management, levels = mgmt_order)
  sd$Year        <- factor(yr, levels = yrs)
  sample_data(ps) <- sd
  
  rep_id <- dplyr::coalesce(col_or_na(sd, "Sample_replicate"), col_or_na(sd, "Sample_replicates"))
  key    <- paste(yr, sd$Plots, rep_id, sd$Growth_stage, sd$Origin)
  can    <- !is.na(sd$Plots) & !is.na(rep_id)
  reads  <- sample_sums(ps)[rownames(sd)]
  ord    <- order(key, -reads)
  drop   <- rownames(sd)[ord][duplicated(key[ord]) & can[ord]]
  log_ids(drop, kingdom, yr, "Duplicate library (lower read depth)")
  ps <- prune_samples(setdiff(sample_names(ps), drop), ps)
  
  low <- sample_names(ps)[sample_sums(ps) < 1000]
  log_ids(low, kingdom, yr, "< 1,000 reads")
  ps <- prune_samples(setdiff(sample_names(ps), low), ps)
  
  m <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
  keep_asv <- rowSums(m > 0) >= 3 & rowSums(m) >= 10
  cat(sprintf("  ASV filter (prev>=3 & reads>=10): kept %d, removed %d (%.1f%%)\n",
              sum(keep_asv), sum(!keep_asv), 100 * mean(!keep_asv)))
  ps <- prune_taxa(keep_asv, ps)
  
  no <- intersect(named_outliers, sample_names(ps))
  log_ids(no, kingdom, yr, "Named outlier")
  ps <- prune_samples(setdiff(sample_names(ps), no), ps)
  
  # Size factor > 10, within each sequencing run (design-independent, so ~1)
  sd_now <- data.frame(sample_data(ps), check.names = FALSE)
  runs   <- if ("SeqRun" %in% names(sd_now)) unique(sd_now$SeqRun) else NA
  bad    <- character(0)
  for (rn in runs) {
    ids <- if (is.na(rn)) rownames(sd_now) else rownames(sd_now)[sd_now$SeqRun %in% rn]
    if (length(ids) < 2) next
    sub <- prune_samples(ids, ps); sub <- prune_taxa(taxa_sums(sub) > 0, sub)
    sf  <- tryCatch(suppressMessages(
      sizeFactors(estimateSizeFactors(phyloseq_to_deseq2(sub, ~ 1), type = "poscounts"))),
      error = function(e) { cat("  SF skipped for", rn, ":", conditionMessage(e), "\n"); NULL })
    if (is.null(sf)) next
    b <- names(sf)[sf > 10]
    if (length(b)) {
      info <- sd_now[b, c("Management", "Compartment", "Growth_Stage_Description")]
      info$SeqRun <- rn; info$SizeFactor <- round(sf[b], 2); print(info)
      sf_log <<- rbind(sf_log, data.frame(kingdom = kingdom, year = yr, SampleID = b, info,
                                          row.names = NULL, stringsAsFactors = FALSE))
    }
    bad <- c(bad, b)
  }
  log_ids(bad, kingdom, yr, "Size factor > 10")
  ps <- prune_samples(setdiff(sample_names(ps), bad), ps)
  
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  cat(sprintf("  RETAINED before rarefaction: %d samples, %d ASVs\n", nsamples(ps), ntaxa(ps)))
  ps
}


# ---- BACTERIA ---------------------------------------------------------------------
load_bac_run <- function(otu_file, map_file, tax_file, label, has_experiment = TRUE, key_col = "SampleID") {
  otu <- read.delim(file.path(bac_dir, otu_file), row.names = 1)
  map <- read.delim(file.path(bac_dir, map_file), stringsAsFactors = FALSE)
  tx  <- load_taxonomy(file.path(bac_dir, tax_file))
  map$MetaSampleID <- map$SampleID
  map$SampleID     <- map[[key_col]]
  map$SeqRun       <- label
  map <- map[!is.na(map$SampleID) & map$SampleID != "", ]
  map <- map[!duplicated(map$SampleID), ]
  map <- fix_mgmt(map, label)
  study <- map$Sample_or_Control %in% "True_Sample" &
    (if (has_experiment) map$Experiment %in% "obj_1" else TRUE)
  ctrl  <- map$Sample_or_Control %in% "Control_Sample"
  keep  <- map[study | ctrl, ]; rownames(keep) <- keep$SampleID
  common <- intersect(colnames(otu), keep$SampleID)
  ps <- phyloseq(otu_table(as.matrix(otu[, common]), taxa_are_rows = TRUE),
                 sample_data(keep[common, ]), tax_table(as.matrix(tx$tax)), tx$seq)
  list(ps = ps, study_meta = map[study, ])
}

rm_nontarget_bac <- function(ps) {
  subset_taxa(ps,
              !(Order  %in% c("Chloroplast", "Mitochondria")) &
                !(Family %in% c("Chloroplast", "Mitochondria")) &
                !(Phylum %in% c("Chloroplast", "Mitochondria")) &
                !(Kingdom %in% c("Anthophyta", "Alveolata", "Ichthyosporia", "Protista",
                                 "Metazoa", "Rhizaria", "Viridiplantae")) &
                Kingdom %in% c("Bacteria", "Archaea"))
}

bac_pre <- list()

cat("\n========== BACTERIA 2018 ==========\n")
b18  <- load_bac_run("otutable_18_UNOISE_180bp.txt", "Bac_18_Mapping.txt", "asv18_180bp_taxonomy.tsv",
                     label = "Bacteria 2018")
ok18 <- start_design(b18$study_meta, "Bacteria", "2018")
ps   <- run_decontam(rm_nontarget_bac(b18$ps), "Bacteria 2018")
bac_pre[["2018"]] <- clean_year(ps, "Bacteria", "2018", ok18, named_outliers_bac)

cat("\n========== BACTERIA 2019 ==========\n")
b19a <- load_bac_run("otutable_19_UNOISE_180bp.txt", "bac_19_mapping_2.txt", "asv19_180bp_taxonomy.tsv",
                     label = "Bacteria 2019 main run", key_col = "CorrespondingOriginalSampleName")
b19r <- load_bac_run("root_19_otutable_UNOISE_180bp.txt", "root_bac_19_mapping.txt",
                     "asv_180bp_19root_taxonomy.tsv", label = "Bacteria 2019 root run", has_experiment = FALSE)
ok19 <- c(start_design(b19a$study_meta, "Bacteria", "2019"),
          start_design(b19r$study_meta, "Bacteria", "2019", root_run = TRUE))
ps_a <- run_decontam(rm_nontarget_bac(b19a$ps), "Bacteria 2019 main run")
ps_r <- run_decontam(rm_nontarget_bac(b19r$ps), "Bacteria 2019 root run")
ps_r <- prune_samples(intersect(sample_names(ps_r), ok19), ps_r)         # keep C2 roots only
ps_r <- prune_taxa(taxa_sums(ps_r) > 0, ps_r)
ps   <- merge_by_seq(list(ps_a, ps_r), "Bacteria 2019")                   # merged by exact sequence
bac_pre[["2019"]] <- clean_year(ps, "Bacteria", "2019", ok19, named_outliers_bac)

cat("\n========== BACTERIA 2020 ==========\n")
b20  <- load_bac_run("otutable_20_UNOISE_180bp.txt", "bac_20_mapping_2.txt", "asv20_180bp_taxonomy.tsv",
                     label = "Bacteria 2020")
ok20 <- start_design(b20$study_meta, "Bacteria", "2020")
ps   <- run_decontam(rm_nontarget_bac(b20$ps), "Bacteria 2020")
bac_pre[["2020"]] <- clean_year(ps, "Bacteria", "2020", ok20, named_outliers_bac)


# ---- FUNGI: main run + 2019 200bp root run (C2 roots) ------------------------------
#      (+ 2019 stem/leaf supplement, run-effect check only)
cat("\n========== FUNGI (main run) ==========\n")
ASV_fungi   <- read.delim(file.path(fun_dir, "Fungi_ASVtable_180bp.txt"), row.names = 1)
Meta_fungi  <- read.delim(file.path(fun_dir, "fungi_metadata.txt"), row.names = 1, stringsAsFactors = FALSE)
Tax_fungi   <- read.delim(file.path(fun_dir, "fungi_constax_taxonomy_180.txt"), header = TRUE, row.names = 1)
fasta_fungi <- readDNAStringSet(file.path(fun_dir, "asv_180bp.fasta"), format = "fasta",
                                seek.first.rec = TRUE, use.names = TRUE)

Meta_fungi$SampleID <- rownames(Meta_fungi)
Meta_fungi$SeqRun   <- "Fungi main run"
Meta_fungi <- fix_mgmt(Meta_fungi, "Fungi main run")

yr_f    <- as.character(Meta_fungi$Year)
study_f <- Meta_fungi$Sample_or_Control %in% "True_Sample" & Meta_fungi$Experiment %in% "obj_1" &
  yr_f %in% yrs
ctrl_f  <- Meta_fungi$Sample_or_Control %in% "Control_Sample"
meta_f  <- Meta_fungi[study_f | ctrl_f, ]

ps_main <- phyloseq(otu_table(as.matrix(ASV_fungi), taxa_are_rows = TRUE),
                    sample_data(meta_f), tax_table(as.matrix(Tax_fungi)), fasta_fungi)
ps_main <- prune_taxa(taxa_sums(ps_main) > 0, ps_main)
cat("Main run loaded (study + controls):", nsamples(ps_main), "samples,", ntaxa(ps_main), "ASVs\n")

# LCA gap-fill (unchanged): blank ranks only; main-run Zotu names, so before any merge
lca_csv <- file.path(fun_dir, "updating_tax/lca_majority70_toGenus.csv")
if (file.exists(lca_csv)) {
  lca_df <- read.csv(lca_csv, stringsAsFactors = FALSE, check.names = FALSE)
  tax <- as.data.frame(tax_table(ps_main), stringsAsFactors = FALSE)
  tax[] <- lapply(tax, function(x) { x <- as.character(x); x[is.na(x)] <- ""; trimws(x) })
  filled <- 0L
  for (i in seq_len(nrow(lca_df))) {
    asv <- lca_df$ASV[i]; if (!asv %in% rownames(tax)) next
    changed <- FALSE
    for (rk in setdiff(ranks_7, "Species")) {
      val <- lca_df[[rk]][i]
      if (!is.null(val) && nzchar(val) && tax[asv, rk] == "") { tax[asv, rk] <- val; changed <- TRUE }
    }
    if (changed) filled <- filled + 1L
  }
  tax_table(ps_main) <- as.matrix(tax)
  cat("LCA filled", filled, "ASVs\n")
} else cat("No LCA file found — skipping fill\n")

consolidate_phyla <- function(ps) {
  phyla_mapping <- list(
    Mucoromycota    = c("Glomeromycota","Mortierellomycota","Diversisporales","Entrophosporales","Calcarisporiellomycota"),
    Basidiomycota   = c("Tremellomycetes","Agaricomycetes","Thelephorales"),
    Ascomycota      = c("Dothideomycetes","Pleosporales","Archaeorhizomycetes"),
    Zoopagomycota   = c("Kickxellomycota","Zoopagales","Entomophthoromycota","Zoopagomycetes","Basidiobolomycota"),
    Chytridiomycota = c("Monoblepharomycota","Olpidiomycota"),
    Cryptomycota    = c("Rozellomycota"))
  tax_mat <- tax_table(ps)
  for (target in names(phyla_mapping)) for (source in phyla_mapping[[target]])
    tax_mat[tax_mat[, "Phylum"] == source, "Phylum"] <- target
  low_count <- c("Aphelidiomycota","Sanchytriomycota","Neocallimastigomycota","Endogonomycetes","Entorrhizomycota")
  tax_mat[tax_mat[, "Phylum"] %in% low_count, "Phylum"] <- ""
  tax_table(ps) <- tax_mat
  ps
}

rm_nontarget_fun <- function(ps) {
  ps <- subset_taxa(ps, !Phylum %in% c("Chloroplast", "Mitochondria") &
                      !Kingdom %in% c("Anthophyta","Alveolata","Ichthyosporia",
                                      "Protista","Metazoa","Rhizaria","Viridiplantae"))
  consolidate_phyla(ps)
}

ps_main <- run_decontam(rm_nontarget_fun(ps_main), "Fungi main run")

# Generic loader for the two fungal 2019 supplementary runs
load_fun_supp <- function(meta_file, otu_file, tax_file, fasta_file, tag, label) {
  meta <- read.delim(file.path(fun_dir, meta_file), stringsAsFactors = FALSE, na.strings = c("NA", "#N/A", ""))
  meta <- meta[!is.na(meta$SampleID) & !duplicated(meta$SampleID), ]
  meta$OrigSampleID <- meta$SampleID
  meta$SampleID     <- paste0(meta$SampleID, tag)          # run-tagged sample names (IDs collide across runs)
  meta$SeqRun       <- label
  meta <- fix_mgmt(meta, label)
  otu  <- read.delim(file.path(fun_dir, otu_file), row.names = 1, check.names = FALSE)
  colnames(otu) <- paste0(colnames(otu), tag)
  tax  <- load_constax_consensus(file.path(fun_dir, tax_file))
  fa   <- readDNAStringSet(file.path(fun_dir, fasta_file), format = "fasta")
  study <- meta$Sample_or_Control %in% "True_Sample"
  ctrl  <- meta$Sample_or_Control %in% "Control_Sample"
  keep  <- meta[study | ctrl, ]; rownames(keep) <- keep$SampleID
  common <- intersect(colnames(otu), keep$SampleID)
  ps <- phyloseq(otu_table(as.matrix(otu[, common, drop = FALSE]), taxa_are_rows = TRUE),
                 sample_data(keep[common, ]), tax_table(as.matrix(tax)), fa)
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  cat(label, "loaded (study + controls):", nsamples(ps), "samples,", ntaxa(ps), "ASVs\n")
  list(ps = run_decontam(rm_nontarget_fun(ps), label), meta = meta, study = study)
}

cat("\n========== FUNGI 2019 ROOT RUN (200bp) ==========\n")
r200 <- load_fun_supp("2019_root_meta.txt", "otutable_UNOISE_200bp (1).txt", "asv_200bp_taxonomy.txt",
                      "asv_200bp.fasta", "_r200", "Fungi 2019 root run (200bp)")
ps_r200 <- r200$ps; r_meta <- r200$meta; r_study <- r200$study

cat("\n========== FUNGI 2019 STEM/LEAF SUPPLEMENT (180bp, run-effect check only) ==========\n")
sl <- load_fun_supp("leafstem_fun_map_wheat_2019_finished.txt", "2019_Stemleafadd_otutable_UNOISE_180bp.txt",
                    "2019_Stemleafadd_taxonomy_180bp_new.txt", "2019_Stemleafadd_asv_180bp.fasta",
                    "_sl", "Fungi 2019 stem/leaf run")
ps_sl <- sl$ps

# CROSS-CHECK (guard): main-run libraries sharing an ID with a 200bp C2 root
xc <- NULL
c2_orig <- r_meta$OrigSampleID[r_study & r_meta$Growth_stage %in% "C2" & tolower(r_meta$Origin) %in% "root"]
shared  <- intersect(c2_orig, sample_names(ps_main))
if (length(shared)) {
  mm <- Meta_fungi[shared, , drop = FALSE]
  xc <- data.frame(SampleID = shared, main_year = col_or_na(mm, "Year"),
                   main_tissue = col_or_na(mm, "Origin"), stringsAsFactors = FALSE)
}

# RUN-EFFECT CHECK (supplement): conventional C2 plants in BOTH runs.
# Evidence for excluding the supplement. Nothing here enters the dataset.
conv_pool <- pool_leaf_stem(ps_sl, "Conventional", "Fungi 2019 stem/leaf run (pooled, check only)")
sdm  <- data.frame(sample_data(ps_main), check.names = FALSE, stringsAsFactors = FALSE)
main_conv_ids <- rownames(sdm)[sdm$Year %in% c(2019, "2019") & sdm$Growth_stage %in% "C2" &
                                 tolower(sdm$Origin) %in% "stem_leaf" & sdm$Management %in% "Conventional"]
if (!is.null(conv_pool$ps) && length(main_conv_ids) >= 2) {
  mc  <- prune_samples(main_conv_ids, ps_main); mc <- prune_taxa(taxa_sums(mc) > 0, mc)
  keep_log <- merge_log
  chk <- merge_by_seq(list(mc, conv_pool$ps), "run-effect check (not used in analysis)")
  merge_log <- keep_log                                                    # keep log clean
  rel <- transform_sample_counts(chk, function(x) x / sum(x))
  d   <- as.matrix(vegdist(t(as(otu_table(rel), "matrix")), method = "bray"))
  cs  <- data.frame(sample_data(chk), check.names = FALSE)
  repc <- dplyr::coalesce(col_or_na(cs, "Sample_replicate"), col_or_na(cs, "Sample_replicates"))
  plant <- paste(cs$Plots, repc, sep = "_"); runl <- cs$SeqRun
  pr <- which(upper.tri(d), arr.ind = TRUE)
  typ <- ifelse(plant[pr[, 1]] == plant[pr[, 2]] & runl[pr[, 1]] != runl[pr[, 2]], "same plant, across runs",
                ifelse(runl[pr[, 1]] == runl[pr[, 2]] & runl[pr[, 1]] == "Fungi main run", "different plants, within main run",
                       ifelse(runl[pr[, 1]] != runl[pr[, 2]], "different plants, across runs", "different plants, within supplement")))
  runfx <- data.frame(type = typ, bray = d[pr]) %>% group_by(type) %>%
    dplyr::summarise(n_pairs = n(), median_bray = round(median(bray), 3),
              q25 = round(quantile(bray, .25), 3), q75 = round(quantile(bray, .75), 3), .groups = "drop")
  cat("\n========== SUPPLEMENT RUN-EFFECT CHECK (conventional C2 stem_leaf, Bray-Curtis) ==========\n")
  print(as.data.frame(runfx), row.names = FALSE)
}

# Split by year and clean (same function as bacteria)
fun_pre <- list()
for (yr in yrs) {
  meta_y <- Meta_fungi[study_f & yr_f == yr, ]
  ok_y   <- start_design(meta_y, "Fungi", yr)
  ps_y   <- prune_samples(intersect(sample_names(ps_main), meta_y$SampleID), ps_main)
  ps_y   <- prune_taxa(taxa_sums(ps_y) > 0, ps_y)
  
  if (yr == "2019") {
    # 200bp root run: C2 roots only, merged with main run by exact sequence
    ok_r   <- start_design(r_meta[r_study, ], "Fungi", "2019", root_run = TRUE)
    ps_rc2 <- prune_samples(intersect(sample_names(ps_r200), ok_r), ps_r200)
    ps_rc2 <- prune_taxa(taxa_sums(ps_rc2) > 0, ps_rc2)
    ps_y   <- merge_by_seq(list(ps_y, ps_rc2), "Fungi 2019")             # main first = taxonomy priority
    ok_y   <- c(ok_y, ok_r)
  }
  fun_pre[[yr]] <- clean_year(ps_y, "Fungi", yr, ok_y)
}


# ---- Logs, flow, cells ---------------------------------------------------------------
drop_log <- do.call(rbind, rec)

make_flow <- function(kingdom, pre_list) {
  out <- sapply(yrs, function(y) {
    u <- sum(universe$kingdom == kingdom & universe$year == y)
    d <- sapply(step_order, function(s) sum(drop_log$kingdom == kingdom & drop_log$year == y & drop_log$step == s))
    r <- nsamples(pre_list[[y]])
    if (u - sum(d) != r) warning(kingdom, " ", y, ": flow does not balance (", u - sum(d), " vs ", r, ")")
    c(design_n[[y]], u, -d, r)
  })
  data.frame(Step = c("Expected by design", "Study samples in metadata",
                      step_order, "Retained before rarefaction"), out, check.names = FALSE)
}
flow_bac <- make_flow("Bacteria", bac_pre)
flow_fun <- make_flow("Fungi", fun_pre)

cell_table <- function(ps) {
  md <- data.frame(sample_data(ps))
  ftable(table(md$Management, md$Growth_Stage_Description, md$Compartment))
}

acct <- do.call(rbind, lapply(c("Bacteria", "Fungi"), function(k) {
  pl <- if (k == "Bacteria") bac_pre else fun_pre
  do.call(rbind, lapply(yrs, function(y) {
    u <- sum(universe$kingdom == k & universe$year == y)
    d <- sum(drop_log$kingdom == k & drop_log$year == y)
    r <- nsamples(pl[[y]])
    data.frame(kingdom = k, year = y, in_metadata = u, removed = d, retained = r, balances = (u - d) == r)
  }))
}))

# ---- Save unrarefied checkpoints -----------------------------------------------------
for (y in yrs) saveRDS(bac_pre[[y]], file.path(rds_dir, paste0("bac", y, "_ps_prerare.rds")))
for (y in yrs) saveRDS(fun_pre[[y]], file.path(rds_dir, paste0("fun", y, "_ps_prerare.rds")))
saveRDS(list(universe = universe, drop_log = drop_log, mgmt_fixes = mgmt_fixes, decontam_log = decontam_log,
             sf_log = sf_log, pool_log = pool_log, merge_log = merge_log, runfx = runfx),
        file.path(rds_dir, "sample_accounting.rds"))
cat("\nSaved: rds/bac<yr>_ps_prerare.rds, rds/fun<yr>_ps_prerare.rds, rds/sample_accounting.rds\n")


# ##############################################################################
# SECTION 2: RAREFACTION DEPTH SENSITIVITY (1,000-15,000)
# ##############################################################################
# Analysis-ready unrarefied objects; fungi restricted to Kingdom == "Fungi".
taxa_log <- data.frame()
pre <- list(Bacteria = bac_pre, Fungi = fun_pre)
for (y in yrs) {
  ps <- pre$Fungi[[y]]
  m  <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
  K  <- as.character(tax_table(ps)[rownames(m), "Kingdom"])
  keep <- !is.na(K) & K == "Fungi"
  taxa_log <- rbind(taxa_log, data.frame(year = y, ASVs_removed = sum(!keep),
                                         pct_reads_removed = round(100 * sum(m[!keep, ]) / sum(m), 4)))
  pre$Fungi[[y]] <- prune_taxa(rownames(m)[keep], ps)
}

depth_df <- list(); sens_alpha <- list(); sens <- list()
for (k in names(set_code)) for (y in yrs) {
  ps    <- pre[[k]][[y]]
  sd0   <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  reads <- sample_sums(ps)[rownames(sd0)]
  depth_df[[paste(k, y)]] <- data.frame(kingdom = k, year = y, SampleID = rownames(sd0),
                                        Origin = as.character(sd0$Origin),
                                        Compartment = as.character(sd0$Compartment), reads = reads)
  n_pre <- table(as.character(sd0$Compartment))
  
  for (dp in sens_depths) {
    if (sum(reads >= dp) < 10) next
    r  <- rarefy_even_depth(ps, sample.size = dp, rngseed = seed, replace = FALSE,
                            trimOTUs = TRUE, verbose = FALSE)
    m  <- as(otu_table(r), "matrix"); if (!taxa_are_rows(r)) m <- t(m)
    sd <- data.frame(sample_data(r), check.names = FALSE, stringsAsFactors = FALSE)[colnames(m), ]
    sd$Management <- factor(as.character(sd$Management), levels = mgmt_order)
    sd$Stage      <- factor(as.character(sd$Growth_Stage_Description), levels = stage_lv)
    
    al <- data.frame(kingdom = k, year = y, depth = dp, SampleID = colnames(m),
                     Management = sd$Management, Stage = sd$Stage,
                     Compartment = as.character(sd$Compartment), Origin = as.character(sd$Origin),
                     observed = colSums(m > 0), shannon = vegan::diversity(t(m), index = "shannon"),
                     goods = 1 - colSums(m == 1) / dp, stringsAsFactors = FALSE)
    sens_alpha[[paste(k, y, dp)]] <- al
    
    for (cp in c("aboveground", "belowground")) {
      sel  <- which(sd$Compartment == cp)
      cell <- table(sd$Management[sel], sd$Stage[sel])          # full 3 x 3, zeros kept
      row  <- data.frame(kingdom = k, year = y, depth = dp, Compartment = cp,
                         n = length(sel), pct_kept = round(100 * length(sel) / n_pre[[cp]], 1),
                         min_cell = min(cell), empty_cells = sum(cell == 0),
                         goods_median = round(median(al$goods[sel]), 3),
                         R2_mgmt = NA, p_mgmt = NA, R2_stage = NA, p_stage = NA,
                         kw_shannon_mgmt_p = NA, kw_rich_mgmt_p = NA)
      if (length(sel) >= 10) {
        sub <- droplevels(sd[sel, ])
        bc  <- vegdist(t(m[, sel]), method = "bray")
        ad  <- tryCatch({
          set.seed(seed)
          adonis2(bc ~ Management + Stage, data = sub, by = "margin", permutations = n_perm)
        }, error = function(e) NULL)
        if (!is.null(ad)) {
          row$R2_mgmt  <- round(ad["Management", "R2"], 3); row$p_mgmt  <- ad["Management", "Pr(>F)"]
          row$R2_stage <- round(ad["Stage", "R2"], 3);      row$p_stage <- ad["Stage", "Pr(>F)"]
        }
        if (nlevels(sub$Management) > 1) {
          row$kw_shannon_mgmt_p <- round(kruskal.test(al$shannon[sel] ~ sub$Management)$p.value, 3)
          row$kw_rich_mgmt_p    <- round(kruskal.test(al$observed[sel] ~ sub$Management)$p.value, 3)
        }
      }
      sens[[paste(k, y, dp, cp)]] <- row
    }
    cat(sprintf("sensitivity: %s %s depth %s (%d samples)\n", k, y, format(dp, big.mark = ","), nsamples(r)))
  }
}
depth_df <- bind_rows(depth_df); sens_alpha <- bind_rows(sens_alpha); sens <- bind_rows(sens)
sens$year <- as.character(sens$year); sens_alpha$year <- as.character(sens_alpha$year)
write.csv(sens,       file.path(tab_dir, "rarefaction_sensitivity.csv"), row.names = FALSE)
write.csv(sens_alpha, file.path(tab_dir, "rarefaction_sensitivity_alpha_per_sample.csv"), row.names = FALSE)


# ##############################################################################
# SECTION 3: FINAL RAREFACTION (3,000) + ITERATIVE SUBSAMPLING (100)
# ##############################################################################
step_rare  <- paste0("Below rarefaction depth (", format(depth_final, big.mark = ","), ")")
step_order_rare <- c(step_order, step_rare)

rare <- list(Bacteria = list(), Fungi = list())
rare_drop <- list(); alpha_all <- list()

for (k in names(set_code)) for (y in yrs) {
  ps <- pre[[k]][[y]]
  
  below <- sample_names(ps)[sample_sums(ps) < depth_final]
  if (length(below)) rare_drop[[paste(k, y)]] <- data.frame(SampleID = below, kingdom = k, year = y,
                                                            step = step_rare, stringsAsFactors = FALSE)
  ps <- prune_samples(sample_sums(ps) >= depth_final, ps)
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  
  # (a) single rarefied object
  r1 <- rarefy_even_depth(ps, sample.size = depth_final, rngseed = seed, replace = FALSE,
                          trimOTUs = TRUE, verbose = FALSE)
  rare[[k]][[y]] <- r1
  saveRDS(r1, file.path(rds_dir, paste0(set_code[[k]], y, "_ps_rare.rds")))
  
  # (b) iterative subsampling: mean alpha + mean Bray-Curtis
  m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m)     # samples in rows
  set.seed(seed)
  obs <- sh <- gd <- matrix(NA_real_, nrow(m), n_iter, dimnames = list(rownames(m), NULL))
  d_sum <- NULL
  for (i in seq_len(n_iter)) {
    x <- vegan::rrarefy(m, depth_final)
    obs[, i] <- rowSums(x > 0)
    sh[, i]  <- vegan::diversity(x, index = "shannon")
    gd[, i]  <- 1 - rowSums(x == 1) / depth_final
    dd <- vegdist(x, method = "bray")
    if (is.null(d_sum)) { d_tmpl <- dd; d_sum <- as.vector(dd) } else d_sum <- d_sum + as.vector(dd)
  }
  bray_mean <- d_tmpl; bray_mean[] <- d_sum / n_iter                     # keeps dist labels
  saveRDS(bray_mean, file.path(rds_dir, paste0(set_code[[k]], y, "_bray_iter.rds")))
  
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)[rownames(m), ]
  al <- data.frame(kingdom = k, year = y, SampleID = rownames(m),
                   Management = as.character(sd$Management),
                   Stage = as.character(sd$Growth_Stage_Description),
                   Compartment = as.character(sd$Compartment), Origin = as.character(sd$Origin),
                   SeqRun = as.character(sd$SeqRun),
                   observed_mean = rowMeans(obs), observed_sd = apply(obs, 1, sd),
                   shannon_mean = rowMeans(sh), shannon_sd = apply(sh, 1, sd),
                   goods_mean = rowMeans(gd), stringsAsFactors = FALSE)
  saveRDS(al, file.path(rds_dir, paste0(set_code[[k]], y, "_alpha_iter.rds")))
  alpha_all[[paste(k, y)]] <- al
  cat(sprintf("final: %s %s kept %d (%d below %s) | %d iterations\n",
              k, y, nrow(m), length(below), format(depth_final, big.mark = ","), n_iter))
}
rare_drop <- bind_rows(rare_drop); alpha_all <- bind_rows(alpha_all)

# Flow through rarefaction (must balance)
dl_rare <- bind_rows(drop_log, rare_drop)
flow_rare <- data.frame(Step = c("Expected by design", "Study samples in metadata", step_order_rare,
                                 "Retained after rarefaction"))
for (k in names(set_code)) for (y in yrs) {
  dd <- sapply(step_order_rare, function(s) sum(dl_rare$kingdom == k & dl_rare$year == y & dl_rare$step == s))
  flow_rare[[paste(k, y)]] <- c(design_n[[y]], sum(universe$kingdom == k & universe$year == y), -dd,
                                nsamples(rare[[k]][[y]]))
}
bal_rare <- sapply(names(flow_rare)[-1], function(cn) {
  x <- flow_rare[[cn]]; x[2] + sum(x[3:(2 + length(step_order_rare))]) == tail(x, 1)
})

# Coverage / alpha summary at the final depth (iteration means)
cov_sum <- alpha_all %>% group_by(kingdom, year, Compartment) %>%
  dplyr::summarise(samples = n(), goods_median = round(median(goods_mean), 3),
            goods_min = round(min(goods_mean), 3),
            pct_ge_0.90 = round(100 * mean(goods_mean >= 0.90), 1),
            observed_median = round(median(observed_mean)),
            shannon_median = round(median(shannon_mean), 2), .groups = "drop") %>% as.data.frame()

# Save accounting through rarefaction
saveRDS(list(universe = universe, drop_log = dl_rare, mgmt_fixes = mgmt_fixes, decontam_log = decontam_log,
             sf_log = sf_log, pool_log = pool_log, merge_log = merge_log, runfx = runfx,
             rarefaction = list(depth = depth_final, seed = seed, iterations = n_iter,
                                fungal_kingdom_filter = taxa_log)),
        file.path(rds_dir, "sample_accounting_rare.rds"))
write.csv(flow_rare, file.path(tab_dir, "sample_flow_rare.csv"), row.names = FALSE)
write.csv(alpha_all, file.path(tab_dir, "rarefaction_coverage_3000.csv"), row.names = FALSE)


# ##############################################################################
# SECTION 4: SUPPLEMENTARY FIGURE 1, SEQUENCING QUALITY AND RAREFACTION (A-F)
#   A  per-base quality of raw MiSeq runs (FastQC 0.12.1 via MultiQC 1.35)
#   B  reads per sample before rarefaction
#   C  rarefaction curves (observed ASVs vs depth)
#   D  Good's coverage vs depth
#   E  % samples kept vs depth
#   F  management PERMANOVA R2 vs depth
#   Red line in B-F = depth used (3,000 reads).
# Panel A input: MultiQC table copied from the HPCC
#   ~/fems_multiqc/fems_multiqc_data/fastqc_per_base_sequence_quality_plot.txt
#   (each cell is "(position, quality)"; first row is an index row)
# ##############################################################################
theme_set(theme_bw(base_size = 12))
vmark <- geom_vline(xintercept = depth_final, colour = "red3", linewidth = 0.5)
xlog  <- scale_x_log10(breaks = sens_depths, labels = label_comma())
rot   <- theme(axis.text.x = element_text(angle = 30, hjust = 1))

# ---- A: per-base sequence quality ------------------------------------------------
qc_file <- "/Users/ashlynnmorin/Desktop/FINAL CODE FOR PAPER/REVISEDFIGS/fastqc_per_base_sequence_quality_plot.txt"

# year for the 4 runs marked [confirm] in run_map.csv; assumed 2019
# (second 2019 batch per kingdom). CONFIRM before submission.
UNSURE_YEAR <- "2019"

# run -> kingdom / year (from ~/fems_qc_results/run_map.csv on the HPCC)
run_map <- read.csv(text = "
run,kingdom,year
KBS_Soy_Bac1_S1_L001,Bacteria,2018
Soy_bac_leaves_2_S1_L001,Bacteria,2018
Soy_Bac_Roots_2_S1_L001,Bacteria,2018
Stems_Bacteria_S1_L001,Bacteria,2018
KBS_Soy_Fungi1_S1_L001,Fungi,2018
KBS_Soy_roots_fungi_c_S1_L001,Fungi,2018
Soy_Stems_and_Leaves_Fungi_b_S1_L001,Fungi,2018
Bacteria_Soils_S1_L001,Bacteria,UNSURE
Bacteria_Stems_Leaves_Roots_S1_L001,Bacteria,UNSURE
Fungi_Soil_S1_L001,Fungi,UNSURE
Fungi_Stems_Leaves_Roots_S1_L001,Fungi,UNSURE
W1_S1_L001,Bacteria,2019
W2_S1_L001,Fungi,2019
W3_S1_L001,Bacteria,2019
W4_S1_L001,Fungi,2019
W5_S1_L001,Fungi,2019
CornBacteria_KBS2020_S1_L001,Bacteria,2020
KBS_Bac_20_Final_S1_L001,Bacteria,2020
CornFungi_KBS2020_S1_L001,Fungi,2020
KBS_Fungi_20_Final_S1_L001,Fungi,2020
", colClasses = "character", strip.white = TRUE)
run_map$year[run_map$year == "UNSURE"] <- UNSURE_YEAR

# read MultiQC 1.35 table (base R + tidyr, so data.table is not needed here)
qc_raw <- read.delim(qc_file, header = FALSE, colClasses = "character",
                     check.names = FALSE, fill = TRUE)
names(qc_raw)[1] <- "sample"
qc_raw <- qc_raw[qc_raw$sample != "Sample", ]                    # drop index row

qual <- qc_raw %>%
  pivot_longer(-sample, names_to = "col", values_to = "cell") %>%
  dplyr::filter(grepl("^\\(", cell)) %>%                                # keep "(pos, q)" cells
  dplyr::mutate(pos_num = as.numeric(sub("^\\(\\s*([^,]+),.*$", "\\1", cell)),
         q       = as.numeric(sub("^.*,\\s*([^)]+)\\)$", "\\1", cell)),
         read    = ifelse(grepl("_R1_001$", sample), "R1", "R2"),
         run     = sub("_R[12]_001$", "", sample)) %>%
  dplyr::filter(!is.na(pos_num), !is.na(q)) %>%
  left_join(run_map, by = "run")

# check: every run mapped; runs per panel (expect 2018 4/3, 2019 4/4, 2020 2/2)
print(unique(qual$run[is.na(qual$kingdom)]))                     # should be empty
stopifnot(!anyNA(qual$kingdom))
print(qual %>% distinct(kingdom, year, run) %>% dplyr::count(kingdom, year))

pA <- ggplot(qual, aes(pos_num, q, group = sample, colour = read)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 28, ymax = Inf,
           fill = "grey93") +                                    # FastQC "good" zone
  geom_line(linewidth = 0.5, alpha = 0.85) +
  geom_hline(yintercept = 30, linetype = "dashed") +
  facet_grid(kingdom ~ year) +
  # purple / gold: kept clear of the management colours
  scale_colour_manual(values = c(R1 = "#5e3c99", R2 = "#d4a017"), name = "Read") +
  scale_y_continuous(limits = c(0, 42), breaks = seq(0, 40, 10)) +
  labs(x = "Position in read (bp)", y = "Mean Phred quality")

# ---- B: read depth per tissue before rarefying -----------------------------------
pB <- ggplot(depth_df, aes(Origin, reads)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.2, size = 0.4, alpha = 0.35) +
  geom_hline(yintercept = depth_final, colour = "red3", linewidth = 0.5) +
  scale_y_log10(labels = label_comma()) +
  facet_grid(kingdom ~ year, scales = "free_x") +
  labs(x = NULL, y = "Reads per sample (log10)") + rot

# ---- C: rarefaction curves (observed ASVs vs depth) ------------------------------
curve_med <- sens_alpha %>% group_by(kingdom, year, depth, Origin) %>%
  dplyr::summarise(observed = median(observed), .groups = "drop")
pC <- ggplot(sens_alpha, aes(depth, observed, colour = Origin)) +
  geom_line(aes(group = SampleID), alpha = 0.08) +
  geom_line(data = curve_med, linewidth = 1) +
  vmark + xlog +
  facet_grid(kingdom ~ year, scales = "free_y") +
  labs(x = "Depth (reads, log10)", y = "Observed ASVs", colour = "Tissue") + rot

# ---- D: Good's coverage vs depth (median, IQR; dashed = 0.90) --------------------
cov_grid <- sens_alpha %>% group_by(kingdom, year, depth, Compartment) %>%
  dplyr::summarise(med = median(goods), lo = quantile(goods, .25), hi = quantile(goods, .75), .groups = "drop")
pD <- ggplot(cov_grid, aes(depth, med, colour = year, fill = year)) +
  geom_hline(yintercept = 0.90, linetype = "dashed", colour = "grey50") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line() + geom_point(size = 0.9) +
  vmark + xlog +
  facet_grid(kingdom ~ Compartment) +
  labs(x = "Depth (reads, log10)", y = "Good's coverage", colour = "Year", fill = "Year") + rot

# ---- E: % samples kept vs depth ---------------------------------------------------
pE <- ggplot(sens, aes(depth, pct_kept, colour = year, linetype = Compartment)) +
  geom_line() + geom_point(size = 0.9) +
  vmark + xlog +
  facet_grid(kingdom ~ .) +
  labs(x = "Depth (reads, log10)", y = "% samples kept", colour = "Year") + rot

# ---- F: management PERMANOVA R2 vs depth (filled = p < 0.05) ---------------------
sens$sig <- !is.na(sens$p_mgmt) & sens$p_mgmt < 0.05
pF <- ggplot(sens, aes(depth, R2_mgmt, colour = year, linetype = Compartment)) +
  geom_line() + geom_point(aes(shape = sig), size = 1.4) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), name = "p < 0.05") +
  vmark + xlog +
  facet_grid(kingdom ~ .) +
  labs(x = "Depth (reads, log10)", y = expression("Management " * R^2), colour = "Year") + rot

# ---- Combined Supplementary Figure 1 ---------------------------------------------
# row 1: A (quality) + B (reads); row 2: C (curves) full width; row 3: D, E, F
fig_s1 <- ggarrange(
  ggarrange(pA, pB, ncol = 2, labels = c("A", "B"), widths = c(1.15, 1)),
  ggarrange(pC, labels = "C"),
  ggarrange(pD, pE, pF, ncol = 3, labels = c("D", "E", "F"), widths = c(1.3, 1, 1)),
  nrow = 3, heights = c(1, 1, 1))
print(fig_s1)
save_fig(fig_s1, "SupplementalFigure1", w = 14, h = 16)

# DRAFT CAPTION
#   Supplementary Figure 1. Sequencing quality and rarefaction. (A) Mean
#   per-base quality of raw reads for each sequencing run (FastQC v0.12.1,
#   summarised with MultiQC v1.35); forward (R1) and reverse (R2) reads shown
#   separately; the dashed line marks Q30. (B) Reads per sample before
#   rarefaction by tissue, year and kingdom. (C) Rarefaction curves; thin
#   lines are samples and thick lines are tissue medians. (D) Good's coverage
#   (median and interquartile range); the dashed line marks 0.90.
#   (E) Percentage of samples retained. (F) PERMANOVA R2 for management
#   (Bray-Curtis, marginal terms, management + growth stage); filled points
#   are p < 0.05. Bacterial 2019 aboveground tissue was not significant at
#   any depth and its sample size fell from 46 to 15 between 1,000 and
#   10,000 reads. The red line in B-F marks the depth used (3,000 reads).


# ##############################################################################
# SECTION 4b: RAREFACTION CURVES (vegan::rarecurve), KINGDOM x COMPARTMENT
# Unrarefied objects (pre; fungi = Kingdom "Fungi" only). Dashed line = 3,000.
# Row 1 = fungi 2018/2019/2020; row 2 = bacteria 2018/2019/2020.
# ##############################################################################
plot_rarefaction <- function(physeq_obj, year, kingdom_name, color_palette, depth_line = NA) {
  cat("Plotting rarecurve:", kingdom_name, year, "\n")
  phy_year <- prune_taxa(taxa_sums(physeq_obj) > 0, physeq_obj)
  otu <- as(otu_table(phy_year), "matrix"); if (taxa_are_rows(phy_year)) otu <- t(otu)
  metadata <- as.data.frame(sample_data(phy_year))[rownames(otu), , drop = FALSE]
  curve_colors <- color_palette[as.character(metadata$Compartment)]
  rarecurve(otu, col = curve_colors, label = FALSE, step = step_reads,
            main = paste(kingdom_name, "Rarefaction -", year),
            xlab = "Number of DNA Reads", ylab = "Number of ASVs")
  if (!is.na(depth_line)) {
    abline(v = depth_line, lty = 2, col = "grey40")
    text(depth_line, par("usr")[4], paste0("rarefied to ", format(depth_line, big.mark = ",")),
         pos = 4, offset = 0.3, cex = 0.7, col = "grey40", xpd = TRUE)
  }
}

# Layout: top legend strip + 2 x 3 panel grid
layout(matrix(c(1, 1, 1,
                2, 3, 4,
                5, 6, 7), nrow = 3, byrow = TRUE),
       heights = c(0.18, 1, 1))

# shared legend across the top
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", horiz = TRUE, bty = "n", cex = 1.1, lwd = 4, seg.len = 2.5,
       legend = c("Fungi aboveground", "Fungi belowground",
                  "Bacteria aboveground", "Bacteria belowground"),
       col    = c(fungi_colors["aboveground"], fungi_colors["belowground"],
                  bacteria_colors["aboveground"], bacteria_colors["belowground"]))

# panels
par(mar = c(4, 4, 3, 1))
for (y in yrs) plot_rarefaction(pre$Fungi[[y]],    y, "Fungi",    fungi_colors,    depth_final)
for (y in yrs) plot_rarefaction(pre$Bacteria[[y]], y, "Bacteria", bacteria_colors, depth_final)

layout(1); par(mfrow = c(1, 1), mar = c(5.1, 4.1, 4.1, 2.1))
cat("Rarefaction curves complete.\n")


# ##############################################################################
# SECTION 4c: CHECK PLOT (not for the paper) — Shannon by management vs depth
# Evidence for the belowground bacterial alpha caveat.
# ##############################################################################
sh <- sens_alpha %>% group_by(kingdom, year, depth, Compartment, Management) %>%
  dplyr::summarise(shannon = median(shannon), .groups = "drop")
p_shannon <- ggplot(sh, aes(depth, shannon, colour = Management)) +
  geom_line() + geom_point(size = 1.2) +
  scale_colour_manual(values = mgmt_cols) +
  vmark + xlog +
  facet_grid(kingdom + Compartment ~ year, scales = "free_y") +
  labs(title = "Check: median Shannon by management vs depth",
       x = "Depth (reads, log10)", y = "Shannon") + rot
print(p_shannon)


# ##############################################################################
# SECTION 4d: CLASSIFICATION DEPTH BY RANK (QC for R1-only fungi, L144)
# Unrarefied objects (pre; fungi = Kingdom "Fungi" only). Share of ASVs and
# reads assigned at each rank, overall and by compartment. Unclassified =
# NA, "", or labels matching unidentified / unknown / incertae sedis.
# ##############################################################################
cls_ranks <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
unclass   <- "unidentified|unknown|incertae|^unclassified|^NA$"
is_class  <- function(x) { x <- trimws(as.character(x)); !is.na(x) & x != "" & !grepl(unclass, x, ignore.case = TRUE) }

depth_one <- function(ps, kingdom, yr) {
  tt <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
  m  <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
  tt <- tt[rownames(m), ]
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)[colnames(m), ]
  reads_all  <- rowSums(m)
  reads_comp <- sapply(c("aboveground", "belowground"),
                       function(cp) rowSums(m[, sd$Compartment == cp, drop = FALSE]))
  bind_rows(lapply(intersect(cls_ranks, names(tt)), function(rk) {
    ok <- is_class(tt[[rk]])
    data.frame(kingdom = kingdom, year = yr, rank = rk,
               pct_ASVs  = round(100 * mean(ok), 1),
               pct_reads = round(100 * sum(reads_all[ok]) / sum(reads_all), 1),
               pct_reads_aboveground = round(100 * sum(reads_comp[ok, "aboveground"]) / sum(reads_comp[, "aboveground"]), 1),
               pct_reads_belowground = round(100 * sum(reads_comp[ok, "belowground"]) / sum(reads_comp[, "belowground"]), 1))
  }))
}

cls_depth <- bind_rows(lapply(names(set_code), function(k)
  bind_rows(lapply(yrs, function(y) depth_one(pre[[k]][[y]], k, y)))))
cls_depth$rank <- factor(cls_depth$rank, levels = cls_ranks)
cls_depth <- dplyr::arrange(cls_depth, kingdom, year, rank)
write.csv(cls_depth, file.path(tab_dir, "classification_depth.csv"), row.names = FALSE)


# ##############################################################################
# SECTION 5: REPORT TO PASTE BACK
# ##############################################################################
cat("\n\n#################### REPORT TO PASTE BACK ####################\n")

cat("\n[1] CROSS-CHECK (guard): fungal main-run IDs shared with 200bp C2 roots\n")
if (is.null(xc)) cat("no shared IDs\n") else
  cat("shared IDs:", nrow(xc), "| main-run years:", paste(names(table(xc$main_year)), table(xc$main_year), sep = "=", collapse = " "),
      "| main-run tissues:", paste(names(table(xc$main_tissue)), table(xc$main_tissue), sep = "=", collapse = " "), "\n")

cat("\n[2] DECONTAM PER RUN\n"); print(decontam_log, row.names = FALSE)
cat("\n[2b] SIZE FACTOR > 10 REMOVALS (within run)\n")
if (nrow(sf_log)) print(sf_log, row.names = FALSE) else cat("none\n")
cat("\n[3] MANAGEMENT LABELS CORRECTED FROM PLOT CODE\n")
if (nrow(mgmt_fixes)) print(mgmt_fixes, row.names = FALSE) else cat("none\n")

cat("\n[4] SUPPLEMENT RUN-EFFECT CHECK (evidence for exclusion)\n")
if (is.null(runfx)) cat("not computed (no overlapping plants)\n") else print(as.data.frame(runfx), row.names = FALSE)
cat("\n[5] SEQUENCE MERGE (separate root runs)\n"); print(merge_log, row.names = FALSE)
cat("\n[6] 2019 SAMPLES BY SEQUENCING RUN\n")
for (k in c("Bacteria", "Fungi")) {
  md <- data.frame(sample_data(if (k == "Bacteria") bac_pre[["2019"]] else fun_pre[["2019"]]))
  cat(k, "\n"); print(table(md$SeqRun, paste(md$Origin, md$Growth_stage)))
}

cat("\n[7] ACCOUNTING BEFORE RAREFACTION\n"); print(acct, row.names = FALSE)
cat(if (all(acct$balances)) "ALL KINGDOM-YEARS BALANCE\n" else "WARNING: at least one kingdom-year does NOT balance\n")

cat("\n[8] FUNGAL Kingdom == Fungi FILTER\n"); print(taxa_log, row.names = FALSE)

cat("\n[S1] SENSITIVITY: SAMPLES KEPT BY DEPTH (total per kingdom-year)\n")
print(sens %>% group_by(kingdom, year, depth) %>% dplyr::summarise(n = sum(n), .groups = "drop") %>%
        pivot_wider(names_from = depth, values_from = n) %>% as.data.frame(), row.names = FALSE)
cat("\n[S2] SENSITIVITY: COMPACT TABLE (full table in tables/rarefaction_sensitivity.csv)\n")
print(sens %>% dplyr::select(kingdom, year, depth, Compartment, n, empty_cells, goods_median,
                      R2_mgmt, p_mgmt, R2_stage, p_stage, kw_shannon_mgmt_p) %>% as.data.frame(),
      row.names = FALSE, max = 1e5)

cat("\n[R1] SAMPLE FLOW THROUGH RAREFACTION (", depth_final, "reads )\n"); print(flow_rare, row.names = FALSE)
cat("balances:", paste(names(bal_rare), bal_rare, collapse = " | "), "\n")
cat("\n[R2] COVERAGE / ALPHA AT", depth_final, "READS (means over", n_iter, "iterations)\n")
print(cov_sum, row.names = FALSE)
cat("\n[R3] CELL COUNTS AFTER RAREFACTION\n")
for (k in names(set_code)) for (y in yrs) { cat("\n", k, y, "\n"); print(cell_table(rare[[k]][[y]])) }

cat("\n[C1] CLASSIFICATION DEPTH: % ASVs and % reads classified at each rank (unrarefied)\n")
print(cls_depth, row.names = FALSE)
cat("\n[C2] CLASSIFICATION DEPTH: % READS classified (rank x kingdom-year)\n")
print(cls_depth %>% dplyr::mutate(ky = paste(kingdom, year)) %>% dplyr::select(ky, rank, pct_reads) %>%
        pivot_wider(names_from = ky, values_from = pct_reads) %>% as.data.frame(), row.names = FALSE)

cat("\nSaved: rds/<bac|fun><yr>_ps_prerare.rds, _ps_rare.rds, _alpha_iter.rds, _bray_iter.rds;",
    "rds/sample_accounting.rds, rds/sample_accounting_rare.rds;",
    "tables/sample_flow_rare.csv, rarefaction_sensitivity*.csv, rarefaction_coverage_3000.csv,",
    "classification_depth.csv\n")
cat("\n#################### END OF REPORT ####################\n")

###############################################################################
##  PART QC — SEQUENCING QC METRICS, CONTROLS, DECONTAM, SAMPLE FLOW
###############################################################################
# =============================================================================
# FEMS REVISION — QC METRICS + SAMPLE-LOSS BIAS (Reviewer 2, Major 2 / L268)
# Standalone: loads rds checkpoints + raw ASV tables (read counts only).
# Writes supplementary tables to tables/ (csv). No figures.
# -----------------------------------------------------------------------------
# WHAT EACH TABLE ANSWERS
#   Q1 qc_per_sample.csv     reads per retained sample: raw, final, % retained,
#                            % removed as non-target, % plant (bacteria),
#                            final % target kingdom / unassigned.
#   Q2 qc_reads_summary.csv  Q1 summarised by kingdom x year x compartment.
#   Q3 qc_kingdom_labels.csv what the fungal (and bacterial) reads are:
#                            % reads by Kingdom label, raw vs final.
#                            Resolves the "fungal non-target removed = 0%" flag.
#   Q4 qc_controls.csv       per run: blanks, positives and samples - read depth.
#   Q5 qc_decontam.csv       per run: blanks used, contaminant ASVs, % reads.
#   Q6 sample_flow.csv       step-by-step flow, both kingdoms, all years.
#   Q7 loss_bias_fisher.csv  [pre-rarefaction; SUPERSEDED by PART M for the paper]
#                            lost vs retained (QC losses only) by management
#                            and stage within compartment, and by compartment;
#                            Fisher exact, BH-adjusted across rows.
#
# DEFINITIONS
#   Design exclusions (not losses): off-design management, C1, non-design
#     stage/tissue. Redundant libraries (not losses): duplicate libraries,
#     root-run non-C2 roots (main-run library used).
#   QC losses: not in sequencing data, < 1,000 reads, named outlier,
#     size factor > 10.
#   Fungal stem/leaf supplement is NOT in the dataset (run check failed);
#     it is excluded from Q4/Q5.
#
# FINDINGS: (fill after running)
# =============================================================================

library(phyloseq)
library(dplyr)

count     <- dplyr::count
filter    <- dplyr::filter
summarise <- dplyr::summarise
group_by  <- dplyr::group_by
mutate    <- dplyr::mutate

# ---- Paths ----------------------------------------------------------------------
base_dir <- "~/Desktop/Paper/NEW_R_Code"
bac_dir  <- file.path(base_dir, "combined_working")
fun_dir  <- file.path(base_dir, "fungi_working")
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")
dir.create(tab_dir, showWarnings = FALSE)

yrs        <- c("2018", "2019", "2020")
mgmt_order <- c("Conventional", "No-Till", "Organic")
stage_map  <- list("2018" = c(V2 = "Vegetative", R2 = "Inflorescence", R6 = "Reproductive"),
                   "2019" = c(C2 = "Vegetative", C3 = "Inflorescence", C4 = "Reproductive"),
                   "2020" = c(V4 = "Vegetative", V5 = "Vegetative", VT = "Inflorescence", R4 = "Reproductive"))
ranks_7    <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
plant_lab  <- c("Chloroplast", "Mitochondria")
fun_drop_k <- c("Anthophyta", "Alveolata", "Ichthyosporia", "Protista", "Metazoa", "Rhizaria", "Viridiplantae")

# ---- Final objects + accounting (checkpoints) --------------------------------------
pre <- list(
    Bacteria = setNames(lapply(yrs, function(y) readRDS(file.path(rds_dir, paste0("bac", y, "_ps_prerare.rds")))), yrs),
    Fungi    = setNames(lapply(yrs, function(y) readRDS(file.path(rds_dir, paste0("fun", y, "_ps_prerare.rds")))), yrs))
acc <- readRDS(file.path(rds_dir, "sample_accounting.rds"))

# ---- Helpers ------------------------------------------------------------------------
fmt  <- function(x) formatC(round(x), format = "d", big.mark = ",")
miqr <- function(x, pct = FALSE) {
    q <- quantile(x, c(.5, .25, .75), na.rm = TRUE)
    if (pct) sprintf("%.1f [%.1f-%.1f]", q[1], q[2], q[3]) else sprintf("%s [%s-%s]", fmt(q[1]), fmt(q[2]), fmt(q[3]))
}
col_or_na <- function(df, col) if (col %in% names(df)) as.character(df[[col]]) else rep(NA_character_, nrow(df))
pct_rows  <- function(m, rows, tot) if (any(rows)) 100 * colSums(m[rows, , drop = FALSE]) / tot else rep(0, ncol(m))

# ---- Raw per-library read counts and non-target fractions ----------------------------
# Bacteria: pipeline keeps Kingdom Bacteria/Archaea and drops chloroplast/mito.
raw_bac <- function(otu_file, tax_file, run, year) {
    otu <- as.matrix(read.delim(file.path(bac_dir, otu_file), row.names = 1))   # read as in pipeline
    tx  <- read.delim(file.path(bac_dir, tax_file), stringsAsFactors = FALSE, na.strings = c("NA", ""))
    tax <- tx[match(rownames(otu), tx$ASV_ID), ranks_7]
    K   <- as.character(tax$Kingdom); K[is.na(K)] <- ""
    plant  <- tax$Order %in% plant_lab | tax$Family %in% plant_lab | tax$Phylum %in% plant_lab
    target <- K %in% c("Bacteria", "Archaea") & !plant
    unas   <- K == "" & !plant
    tot    <- colSums(otu)
    list(qc = data.frame(kingdom = "Bacteria", year = year, run = run, lib = colnames(otu), raw_reads = tot,
                         pct_removed = 100 - pct_rows(otu, target, tot),
                         pct_plant = pct_rows(otu, plant, tot),
                         pct_unassigned = pct_rows(otu, unas, tot), stringsAsFactors = FALSE),
         klab = tapply(rowSums(otu), ifelse(plant, "Chloroplast/Mitochondria", ifelse(K == "", "(unassigned)", K)), sum))
}

# Fungi: pipeline drops listed non-fungal kingdoms and chloroplast/mito phyla only;
# unassigned Kingdom is KEPT (this is why "non-target removed" was ~0%).
raw_fun <- function(otu, tax, run, tag = "") {
    colnames(otu) <- paste0(colnames(otu), tag)
    tax <- tax[rownames(otu), , drop = FALSE]
    K   <- as.character(tax$Kingdom); K[is.na(K)] <- ""
    removed <- tax$Phylum %in% plant_lab | K %in% fun_drop_k
    fungal  <- grepl("fungi", K, ignore.case = TRUE)
    unas    <- K == ""
    tot     <- colSums(otu)
    list(qc = data.frame(kingdom = "Fungi", year = NA, run = run, lib = colnames(otu), raw_reads = tot,
                         pct_removed = pct_rows(otu, removed, tot),
                         pct_plant = NA,
                         pct_unassigned = pct_rows(otu, unas, tot),
                         pct_nonfungal_assigned = pct_rows(otu, !fungal & !unas, tot), stringsAsFactors = FALSE),
         klab = tapply(rowSums(otu), ifelse(K == "", "(unassigned)", K), sum))
}

cat("Reading raw tables (read counts only)...\n")
rb <- list(
    raw_bac("otutable_18_UNOISE_180bp.txt",      "asv18_180bp_taxonomy.tsv",      "Bacteria 2018",          "2018"),
    raw_bac("otutable_19_UNOISE_180bp.txt",      "asv19_180bp_taxonomy.tsv",      "Bacteria 2019 main run", "2019"),
    raw_bac("root_19_otutable_UNOISE_180bp.txt", "asv_180bp_19root_taxonomy.tsv", "Bacteria 2019 root run", "2019"),
    raw_bac("otutable_20_UNOISE_180bp.txt",      "asv20_180bp_taxonomy.tsv",      "Bacteria 2020",          "2020"))

f_otu_main <- as.matrix(read.delim(file.path(fun_dir, "Fungi_ASVtable_180bp.txt"), row.names = 1))
f_tax_main <- read.delim(file.path(fun_dir, "fungi_constax_taxonomy_180.txt"), row.names = 1, stringsAsFactors = FALSE)
f_otu_r200 <- as.matrix(read.delim(file.path(fun_dir, "otutable_UNOISE_200bp (1).txt"), row.names = 1, check.names = FALSE))
tx200      <- read.delim(file.path(fun_dir, "asv_200bp_taxonomy.txt"), row.names = 1, stringsAsFactors = FALSE)
f_tax_r200 <- data.frame(Kingdom = tx200$Kingdom_Consensus, Phylum = tx200$Phylum_Consensus,
                         row.names = rownames(tx200), stringsAsFactors = FALSE)
rf <- list(raw_fun(f_otu_main, f_tax_main, "Fungi main run"),
           raw_fun(f_otu_r200, f_tax_r200, "Fungi 2019 root run (200bp)", tag = "_r200"))

raw_all <- bind_rows(lapply(c(rb, rf), `[[`, "qc"))

# ---- Final composition per sample ----------------------------------------------------
final_comp <- function(ps, k) {
    m  <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
    K  <- as.character(tax_table(ps)[rownames(m), "Kingdom"]); K[is.na(K)] <- ""
    tg <- if (k == "Bacteria") K %in% c("Bacteria", "Archaea") else grepl("fungi", K, ignore.case = TRUE)
    tot <- colSums(m)
    list(pct_target = pct_rows(m, tg, tot), pct_unassigned = pct_rows(m, K == "", tot),
         klab = tapply(rowSums(m), ifelse(K == "", "(unassigned)", K), sum))
}

# ##############################################################################
# Q1 / Q2: per-sample QC and summary
# ##############################################################################
q1 <- list(); klab_final <- list()
for (k in c("Bacteria", "Fungi")) for (y in yrs) {
    ps  <- pre[[k]][[y]]; ids <- sample_names(ps)
    sd  <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)[ids, ]
    fc  <- final_comp(ps, k)
    rw  <- raw_all[raw_all$kingdom == k, ]
    ix  <- match(ids, rw$lib)
    q1[[paste(k, y)]] <- data.frame(
        kingdom = k, year = y, SampleID = ids, SeqRun = col_or_na(sd, "SeqRun"),
        Management = as.character(sd$Management), Stage = as.character(sd$Growth_Stage_Description),
        Compartment = as.character(sd$Compartment), Origin = as.character(sd$Origin),
        raw_reads = rw$raw_reads[ix], final_reads = sample_sums(ps)[ids],
        pct_retained = round(100 * sample_sums(ps)[ids] / rw$raw_reads[ix], 1),
        pct_removed_nontarget = round(rw$pct_removed[ix], 2), pct_plant = round(rw$pct_plant[ix], 2),
        final_pct_target = round(fc$pct_target, 2), final_pct_unassigned = round(fc$pct_unassigned, 2),
        stringsAsFactors = FALSE)
    klab_final[[paste(k, y)]] <- data.frame(kingdom = k, year = y, label = names(fc$klab),
                                            pct_reads = round(100 * as.numeric(fc$klab) / sum(fc$klab), 2))
}
q1 <- bind_rows(q1)
n_unmatched <- sum(is.na(q1$raw_reads))

q2 <- q1 %>% group_by(kingdom, year, Compartment) %>%
    dplyr::summarise(samples = n(),
              raw_reads = miqr(raw_reads), final_reads = miqr(final_reads),
              pct_retained = miqr(pct_retained, TRUE),
              pct_removed_nontarget = miqr(pct_removed_nontarget, TRUE),
              pct_plant = if (all(is.na(pct_plant))) "n/a (ITS)" else miqr(pct_plant, TRUE),
              final_pct_target = miqr(final_pct_target, TRUE),
              final_pct_unassigned = miqr(final_pct_unassigned, TRUE), .groups = "drop") %>%
    as.data.frame()

# ##############################################################################
# Q3: what the reads are (Kingdom labels), raw run vs final object
# ##############################################################################
klab_raw <- bind_rows(lapply(c(rb, rf), function(x) {
    data.frame(run = x$qc$run[1], label = names(x$klab), pct_reads = round(100 * as.numeric(x$klab) / sum(x$klab), 2))
})) %>% dplyr::arrange(run, dplyr::desc(pct_reads))
klab_final <- bind_rows(klab_final) %>% dplyr::arrange(kingdom, year, dplyr::desc(pct_reads))

# ##############################################################################
# Q4: controls vs samples per run (blank rule identical to the pipeline)
# ##############################################################################
ctrl_qc <- function(map, lib, run) {
    rw    <- raw_all[raw_all$run == run, ]
    stage <- col_or_na(map, "Growth_stage"); mg <- col_or_na(map, "Management")
    ctrl  <- map$Sample_or_Control %in% "Control_Sample"
    pos   <- ctrl & (grepl("pos|mock", paste(stage, mg), ignore.case = TRUE) | toupper(stage) %in% c("PO", "PC"))
    nonb  <- ctrl & !pos & stage %in% "Control"
    neg   <- ctrl & !pos & !nonb
    true  <- map$Sample_or_Control %in% "True_Sample"
    r     <- rw$raw_reads[match(lib, rw$lib)]
    one   <- function(sel, what) {
        x <- r[sel & !is.na(r)]
        data.frame(run = run, type = what, libraries = length(x),
                   median_reads = if (length(x)) fmt(median(x)) else NA,
                   min_reads = if (length(x)) fmt(min(x)) else NA,
                   max_reads = if (length(x)) fmt(max(x)) else NA)
    }
    out <- rbind(one(neg, "blank (used in decontam)"), one(pos, "positive / mock"),
                 one(nonb, "non-blank control (excluded)"), one(true, "true samples (all, pre-filter)"))
    bm <- median(r[neg & !is.na(r)]); sm <- median(r[true & !is.na(r)])
    out$blank_median_pct_of_sample_median <- c(round(100 * bm / sm, 1), NA, NA, NA)
    out
}
bac_maps <- list(
    list("Bac_18_Mapping.txt",      "SampleID",                        "Bacteria 2018"),
    list("bac_19_mapping_2.txt",    "CorrespondingOriginalSampleName", "Bacteria 2019 main run"),
    list("root_bac_19_mapping.txt", "SampleID",                        "Bacteria 2019 root run"),
    list("bac_20_mapping_2.txt",    "SampleID",                        "Bacteria 2020"))
q4 <- bind_rows(lapply(bac_maps, function(b) {
    mp <- read.delim(file.path(bac_dir, b[[1]]), stringsAsFactors = FALSE)
    mp <- mp[!is.na(mp[[b[[2]]]]) & mp[[b[[2]]]] != "" & !duplicated(mp[[b[[2]]]]), ]
    ctrl_qc(mp, mp[[b[[2]]]], b[[3]])
}))
fm <- read.delim(file.path(fun_dir, "fungi_metadata.txt"), row.names = 1, stringsAsFactors = FALSE)
rm200 <- read.delim(file.path(fun_dir, "2019_root_meta.txt"), stringsAsFactors = FALSE, na.strings = c("NA", "#N/A", ""))
rm200 <- rm200[!is.na(rm200$SampleID) & !duplicated(rm200$SampleID), ]
q4 <- bind_rows(q4,
                ctrl_qc(fm, rownames(fm), "Fungi main run"),
                ctrl_qc(rm200, paste0(rm200$SampleID, "_r200"), "Fungi 2019 root run (200bp)"))

# ##############################################################################
# Q5: decontam (from pipeline log; supplement excluded)
# ##############################################################################
q5 <- acc$decontam_log[!grepl("stem/leaf", acc$decontam_log$run), ]

# ##############################################################################
# Q6: sample flow, both kingdoms
# ##############################################################################
step_order <- c("Off-design management (low-input/other)", "Early-vegetative sampling (C1), not analysed",
                "Non-design stage code", "Non-design tissue (node etc.)",
                "Root run, non-C2 (main-run library used)", "Not in sequencing data",
                "Duplicate library (lower read depth)", "< 1,000 reads", "Named outlier", "Size factor > 10")
design_n <- c("2018" = 432, "2019" = 324, "2020" = 432)
u  <- acc$universe; dl <- acc$drop_log
q6 <- data.frame(Step = c("Expected by design", "Study samples in metadata", step_order, "Retained before rarefaction"))
for (k in c("Bacteria", "Fungi")) for (y in yrs) {
    d <- sapply(step_order, function(s) sum(dl$kingdom == k & dl$year == y & dl$step == s))
    q6[[paste(k, y)]] <- c(design_n[[y]], sum(u$kingdom == k & u$year == y), -d, nsamples(pre[[k]][[y]]))
}
bal <- sapply(names(q6)[-1], function(cn) q6[[cn]][2] + sum(q6[[cn]][3:(2 + length(step_order))]) == tail(q6[[cn]], 1))

# ##############################################################################
# Q7: loss bias (QC losses only)
# ##############################################################################
design_steps    <- step_order[1:4]
redundant_steps <- c("Root run, non-C2 (main-run library used)", "Duplicate library (lower read depth)")
loss_steps      <- c("Not in sequencing data", "< 1,000 reads", "Named outlier", "Size factor > 10")

u$step <- dl$step[match(paste(u$kingdom, u$year, u$SampleID), paste(dl$kingdom, dl$year, dl$SampleID))]
unknown_steps <- setdiff(na.omit(unique(u$step)), c(design_steps, redundant_steps, loss_steps))
el <- u[!(u$step %in% c(design_steps, redundant_steps)), ]
el$lost        <- factor(el$step %in% loss_steps, levels = c(FALSE, TRUE))
el$Compartment <- ifelse(el$Origin %in% c("root", "soil"), "belowground", "aboveground")
el$Stage       <- mapply(function(y, s) unname(stage_map[[y]][s]), el$year, el$Growth_stage)

# eligible - lost must equal retained
loss_check <- el %>% group_by(kingdom, year) %>%
    dplyr::summarise(eligible = n(), lost = sum(lost == "TRUE"), .groups = "drop") %>%
    dplyr::mutate(retained_rds = mapply(function(k, y) nsamples(pre[[k]][[y]]), kingdom, year),
           balances = eligible - lost == retained_rds) %>% as.data.frame()

fish <- function(df, fac, scope) {
    tab <- table(df[[fac]], df$lost)
    p   <- if (sum(tab[, "TRUE"]) > 0 && sum(tab[, "FALSE"]) > 0 && nrow(tab) > 1) fisher.test(tab)$p.value else NA
    data.frame(scope = scope, factor = fac, eligible = sum(tab), lost = sum(tab[, "TRUE"]),
               pct_lost_by_level = paste0(rownames(tab), " ", round(100 * tab[, "TRUE"] / rowSums(tab)), "% (",
                                          tab[, "TRUE"], "/", rowSums(tab), ")", collapse = "; "),
               p = p, stringsAsFactors = FALSE)
}
q7 <- list()
for (k in c("Bacteria", "Fungi")) for (y in yrs) {
    sub <- el[el$kingdom == k & el$year == y, ]
    q7[[length(q7) + 1]] <- fish(sub, "Compartment", paste(k, y, "all"))
    for (cp in c("aboveground", "belowground")) {
        s2 <- sub[sub$Compartment == cp, ]
        q7[[length(q7) + 1]] <- fish(s2, "Management", paste(k, y, cp))
        q7[[length(q7) + 1]] <- fish(s2, "Stage",      paste(k, y, cp))
    }
}
q7 <- bind_rows(q7)
q7$p_BH <- round(p.adjust(q7$p, method = "BH"), 3)
q7$p    <- round(q7$p, 3)

# ---- Write supplementary tables ----------------------------------------------------
write.csv(q1, file.path(tab_dir, "qc_per_sample.csv"), row.names = FALSE)
write.csv(q2, file.path(tab_dir, "qc_reads_summary.csv"), row.names = FALSE)
write.csv(rbind(cbind(source = "raw run", kingdom = NA, year = NA, klab_raw),
                cbind(source = "final object", run = NA, klab_final)[, c("source", "kingdom", "year", "run", "label", "pct_reads")]),
          file.path(tab_dir, "qc_kingdom_labels.csv"), row.names = FALSE)
write.csv(q4, file.path(tab_dir, "qc_controls.csv"), row.names = FALSE)
write.csv(q5, file.path(tab_dir, "qc_decontam.csv"), row.names = FALSE)
write.csv(q6, file.path(tab_dir, "sample_flow.csv"), row.names = FALSE)
write.csv(q7, file.path(tab_dir, "loss_bias_fisher.csv"), row.names = FALSE)
save_tab(list(Reads_per_run = q2, Controls = q4, Decontam = q5,
              Classification_depth = if (exists("cls_depth")) cls_depth else NULL),
         "SupplementalTable15")


# ##############################################################################
# REPORT TO PASTE BACK
# ##############################################################################
cat("\n#################### REPORT TO PASTE BACK ####################\n")
cat("\n[Q0] CHECKS\n")
cat("retained samples without a raw-read match:", n_unmatched, "(should be 0)\n")
cat("flow balances:", paste(names(bal), bal, collapse = " | "), "\n")
cat("unknown drop steps:", if (length(unknown_steps)) paste(unknown_steps, collapse = "; ") else "none", "\n")
print(loss_check, row.names = FALSE)

cat("\n[Q2] READS SUMMARY (median [IQR])\n");                print(q2, row.names = FALSE)
cat("\n[Q3a] KINGDOM LABELS, RAW RUNS (top 6 per run, % reads)\n")
print(klab_raw %>% group_by(run) %>% slice_head(n = 6) %>% as.data.frame(), row.names = FALSE)
cat("\n[Q3b] KINGDOM LABELS, FINAL OBJECTS (top 4, % reads)\n")
print(klab_final %>% group_by(kingdom, year) %>% slice_head(n = 4) %>% as.data.frame(), row.names = FALSE)
cat("\n[Q4] CONTROLS vs SAMPLES (raw reads)\n");             print(q4, row.names = FALSE)
cat("\n[Q5] DECONTAM\n");                                     print(q5, row.names = FALSE)
cat("\n[Q6] SAMPLE FLOW\n");                                  print(q6, row.names = FALSE)
cat("\n[Q7] LOSS BIAS (Fisher exact; BH across rows)\n");      print(q7, row.names = FALSE)
cat("\nTables written to tables/: qc_per_sample, qc_reads_summary, qc_kingdom_labels,",
    "qc_controls, qc_decontam, sample_flow, loss_bias_fisher (.csv)\n")
cat("\n#################### END OF REPORT ####################\n")



###############################################################################
###############################################################################
###############################################################################
##
##  SECTION 2 — MAIN PAPER (Table 1, Figures 1-5, Table 2; dependency order)
##
###############################################################################
###############################################################################
###############################################################################

###############################################################################
###############################################################################
##  PART A — ISA + DESeq2 TABLES
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — INDICATOR SPECIES (ISA) + DESeq2 DIFFERENTIAL ABUNDANCE
# Bacteria + fungi, 2018-2020, within year x compartment. Tables only.
# Loads rds/<bac|fun><yr>_ps_rare.rds (ISA) and _ps_prerare.rds (DESeq2).
# -----------------------------------------------------------------------------
# ISA: original run_isa() unchanged — taxa kept if present (>0) in >= 2
#   samples of at least one management group; multipatt defaults (IndVal.g,
#   site-group combinations allowed), 999 permutations, seeds 2018=123,
#   2019=456, 2020=789; BH-FDR <= 0.05, falling back to unadjusted p < 0.05
#   when nothing survives FDR (labelled in Threshold). Rarefied counts
#   (3,000 reads), split by compartment (= former psr_<yr>_a / _b slices).
# DESeq2: original settings — pairwise two-level models (design ~ factor),
#   Wald, poscounts, fitType local -> parametric -> mean fallback, BH within
#   comparison, significant = padj < 0.05 & |log2FC| > 1. NOW RUN WITHIN
#   YEAR x COMPARTMENT (submitted run_all_deseq pooled compartments).
#   Comparisons with < 3 samples in a group are skipped and logged.
#   2019 belowground stage contrasts with Vegetative flagged run_confounded
#   (C2 roots = separate sequencing run).
# Fungi restricted to Kingdom == "Fungi" in both.
# OUTPUTS (tables/): isa_ALL_long.csv, isa_full_long.csv (top 15 per stratum),
#   isa_group_summary.csv, DESeq2_all_results_by_compartment.csv,
#   DESeq2_<Fungi|Bacteria>_SignificantASVs_by_compartment.csv, DESeq2_run_log.csv
#   rds/isa_cache.rds (for the ISA heatmap figure)
#
# FINDINGS (run 2026-11-20; all 12 ISA strata and 72 DESeq2 comparisons ran,
#   none skipped)
#   ISA: FDR-significant in 10 of 12 strata. Unadjusted-p fallback in bacteria
#     2019 aboveground (n = 29, 76 indicators; descriptive only) and fungi
#     2020 aboveground (n = 185, 113 indicators) -> label in figure/table.
#     Belowground 255-940 indicators per stratum; aboveground 32-570.
#     Bacteria 2020 aboveground: 68% of indicators are organic.
#   DESeq2 management: more DA ASVs belowground than aboveground in both
#     kingdoms (bacteria 633-3,818 vs 175-1,600, excluding 2019 aboveground;
#     fungi 238-616 vs 1-117). Weakest: fungi 2020 aboveground (1 / 22 / 29),
#     bacteria 2019 aboveground (1 / 30 / 0).
#   DESeq2 run effect: 2019 belowground stage contrasts involving Vegetative
#     far exceed Inflorescence vs Reproductive (bacteria 799 / 606 vs 30;
#     fungi 68 / 69 vs 1) -> C2 roots on a separate run; flagged
#     run_confounded; NOT interpreted as stage effects.
#   Bacteria 2019 aboveground stage contrasts: Vegetative n = 7 -> descriptive
#     only (as for the rest of this stratum).
#   ASVs with >= 1 significant comparison: fungi 2,928; bacteria 15,291.
# =============================================================================
library(phyloseq)
library(indicspecies)
library(permute)
library(DESeq2)
library(dplyr)
library(tidyr)
library(tibble)

# Bioconductor packages mask some dplyr verbs
count     <- dplyr::count
filter    <- dplyr::filter
select    <- dplyr::select
summarise <- dplyr::summarise
mutate    <- dplyr::mutate

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")
dir.create(tab_dir, showWarnings = FALSE)

yrs        <- c("2018", "2019", "2020")
comps      <- c("aboveground", "belowground")
set_code   <- c(Bacteria = "bac", Fungi = "fun")
mgmt_order <- c("Conventional", "No-Till", "Organic")
isa_seeds  <- c("2018" = 123, "2019" = 456, "2020" = 789)
ISA_TOP_N  <- 15
PADJ_CUTOFF   <- 0.05
LOG2FC_CUTOFF <- 1
mgmt_comparisons <- list(c("Conventional", "No-Till"), c("Conventional", "Organic"), c("No-Till", "Organic"))
gs_comparisons   <- list(c("Vegetative", "Inflorescence"), c("Vegetative", "Reproductive"),
                         c("Inflorescence", "Reproductive"))

# ---- load + split helpers -----------------------------------------------------------
load_ps <- function(k, y, stage = c("rare", "prerare")) {
  stage <- match.arg(stage)
  ps <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_ps_", stage, ".rds")))
  if (k == "Fungi") {
    K  <- as.character(tax_table(ps)[, "Kingdom"])
    ps <- prune_taxa(taxa_names(ps)[!is.na(K) & K == "Fungi"], ps)
  }
  ps
}
split_comp <- function(ps, cp) {
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  ps <- prune_samples(rownames(sd)[as.character(sd$Compartment) == cp], ps)
  prune_taxa(taxa_sums(ps) > 0, ps)
}


# ##############################################################################
# PART 1 — INDICATOR SPECIES ANALYSIS (original run_isa, unchanged logic)
# ##############################################################################
uninformative_labels <- c("uncultured_bacterium", "uncultured_fungus", "metagenome",
                          "uncultured", "uncultured_organism", "ambiguous_taxa",
                          "unidentified", "unknown", "")

pick_tax_name <- function(tax_row, kingdom) {
  tax_cols <- c("Genus", "Family", "Order", "Class", "Phylum")
  x <- na.omit(unlist(tax_row[tax_cols]))
  x <- x[!x %in% uninformative_labels]
  x <- x[x != kingdom]
  x <- x[!grepl("^uncultured|^metagenome|^unidentified|^unknown", x, ignore.case = TRUE)]
  if (length(x) == 0) "Unclassified" else x[1]
}

run_isa <- function(ps_obj, kingdom, seed = 123) {
  otu <- as(otu_table(ps_obj), "matrix")
  if (!taxa_are_rows(ps_obj)) otu <- t(otu)
  storage.mode(otu) <- "numeric"; otu[is.na(otu)] <- 0
  meta        <- data.frame(sample_data(ps_obj), stringsAsFactors = FALSE)
  mgmt_levels <- mgmt_order
  
  # keep taxa present in >= 2 samples of at least one management group
  keep <- sapply(rownames(otu), function(taxon) {
    any(sapply(mgmt_levels, function(g) {
      samps <- rownames(meta)[meta$Management == g]
      samps <- samps[samps %in% colnames(otu)]
      sum(otu[taxon, samps] > 0) >= 2
    }))
  })
  otu <- otu[keep, , drop = FALSE]
  otu <- otu[rowSums(otu) > 0, , drop = FALSE]
  if (nrow(otu) == 0) return(NULL)
  cat("    Filtered to", nrow(otu), "taxa\n")
  
  mgmt_factor <- factor(meta[colnames(otu), "Management"], levels = mgmt_levels)
  set.seed(seed)
  isa_res <- tryCatch(multipatt(t(otu), mgmt_factor, control = how(nperm = 999)),
                      error = function(e) NULL)
  if (is.null(isa_res)) return(NULL)
  
  sig <- isa_res$sign
  sig <- sig[!is.na(sig$p.value), , drop = FALSE]
  sig$p.value.adj <- p.adjust(sig$p.value, "fdr")
  sig_fdr <- sig[sig$p.value.adj <= 0.05, , drop = FALSE]
  if (nrow(sig_fdr) > 0) {
    sig <- sig_fdr; threshold <- "FDR < 0.05"
  } else {
    cat("    No FDR-significant indicators — falling back to unadjusted p < 0.05\n")
    sig <- sig[sig$p.value < 0.05, , drop = FALSE]; threshold <- "unadjusted p < 0.05"
  }
  if (nrow(sig) == 0) { cat("    No significant indicators\n"); return(NULL) }
  cat("   ", nrow(sig), "significant indicators (", threshold, ")\n")
  
  sig$abund <- rowSums(otu[rownames(sig), , drop = FALSE])
  sig <- sig[order(-sig$abund), ]
  
  mgmt_cols <- c("s.Conventional", "s.No-Till", "s.Organic")
  mgmt_cols <- mgmt_cols[mgmt_cols %in% colnames(sig)]
  sig$indicator_group <- apply(sig[, mgmt_cols, drop = FALSE], 1, function(row) {
    hit <- mgmt_cols[which(row == 1)]
    if (length(hit) == 1) gsub("s\\.", "", hit) else "Multiple"
  })
  
  # mean relative abundance per management group
  col_sums <- colSums(otu); col_sums[col_sums == 0] <- 1
  otu_rel  <- sweep(otu, 2, col_sums, "/")
  mat <- do.call(cbind, lapply(mgmt_levels, function(g) {
    samps <- colnames(otu)[meta[colnames(otu), "Management"] == g]
    samps <- samps[!is.na(samps)]
    if (length(samps) == 0) return(rep(NA, nrow(sig)))
    rowMeans(otu_rel[rownames(sig), samps, drop = FALSE], na.rm = TRUE)
  }))
  colnames(mat) <- mgmt_levels; rownames(mat) <- rownames(sig)
  
  tax <- as.data.frame(tax_table(ps_obj))
  base_names <- sapply(rownames(sig), function(asv) {
    if (asv %in% rownames(tax)) pick_tax_name(tax[asv, ], kingdom) else asv
  })
  
  list(matrix = mat, labels_plain = unname(base_names),
       labels_with_id = unname(paste0(base_names, " (", rownames(sig), ")")),
       asv_id = rownames(sig), indicator_group = sig$indicator_group,
       abund = sig$abund, threshold = threshold, n_total = nrow(sig),
       p_value = sig$p.value, p_adj = sig$p.value.adj, stat = sig$stat)
}

isa_result_to_df <- function(res, kingdom, year, tissue, cap = Inf) {
  if (is.null(res)) {
    return(data.frame(Kingdom = kingdom, Year = year, Tissue = tissue, ASV = NA, ASV_label = NA,
                      Indicator_group = NA, Abundance = NA, IndVal_stat = NA, p_value = NA, p_adj = NA,
                      Threshold = "none (no indicators)", Conventional = NA, `No-Till` = NA, Organic = NA,
                      check.names = FALSE, stringsAsFactors = FALSE))
  }
  k <- min(cap, length(res$asv_id)); i <- seq_len(k); m <- res$matrix
  data.frame(Kingdom = kingdom, Year = year, Tissue = tissue,
             ASV = res$asv_id[i], ASV_label = res$labels_with_id[i],
             Indicator_group = res$indicator_group[i], Abundance = res$abund[i],
             IndVal_stat = res$stat[i], p_value = res$p_value[i], p_adj = res$p_adj[i],
             Threshold = res$threshold,
             Conventional = m[i, "Conventional"], `No-Till` = m[i, "No-Till"], Organic = m[i, "Organic"],
             check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
}

cat("\n########## ISA: 2 kingdoms x 2 compartments x 3 years ##########\n")
isa_cache <- list(); isa_n <- list()
for (k in names(set_code)) for (cp in comps) for (y in yrs) {
  key <- paste(k, cp, y, sep = "|"); cat("ISA:", key, "\n")
  ps  <- split_comp(load_ps(k, y, "rare"), cp)
  isa_cache[[key]] <- run_isa(ps, kingdom = k, seed = isa_seeds[[y]])
  isa_n[[key]] <- data.frame(Kingdom = k, Tissue = cp, Year = y, samples = nsamples(ps),
                             indicators = if (is.null(isa_cache[[key]])) 0 else isa_cache[[key]]$n_total,
                             threshold = if (is.null(isa_cache[[key]])) "none" else isa_cache[[key]]$threshold)
}
isa_n <- bind_rows(isa_n)

collect_isa <- function(cap) bind_rows(lapply(names(isa_cache), function(key) {
  p <- strsplit(key, "\\|")[[1]]
  isa_result_to_df(isa_cache[[key]], p[1], p[3], p[2], cap)
}))
isa_all    <- collect_isa(Inf)
isa_capped <- collect_isa(ISA_TOP_N)

valid <- isa_all[!is.na(isa_all$Indicator_group), , drop = FALSE]
isa_summ <- valid %>% dplyr::count(Kingdom, Year, Tissue, Threshold, Indicator_group, name = "n") %>%
  group_by(Kingdom, Year, Tissue) %>% dplyr::mutate(stratum_total = sum(n), pct = round(100 * n / stratum_total, 1)) %>%
  ungroup() %>% dplyr::arrange(Kingdom, Year, Tissue, dplyr::desc(n)) %>% as.data.frame()

write.csv(isa_all,    file.path(tab_dir, "isa_ALL_long.csv"),      row.names = FALSE)
write.csv(isa_capped, file.path(tab_dir, "isa_full_long.csv"),     row.names = FALSE)
write.csv(isa_summ,   file.path(tab_dir, "isa_group_summary.csv"), row.names = FALSE)
saveRDS(isa_cache, file.path(rds_dir, "isa_cache.rds"))     # for the heatmap figure code


# ##############################################################################
# PART 2 — DESeq2 (original settings, now within year x compartment)
# ##############################################################################
run_deseq2 <- function(ps, factor_col, level1, level2) {
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  f  <- as.character(sd[[factor_col]])
  if (sum(f == level1) < 3 || sum(f == level2) < 3) return(NULL)        # need >= 3 per group
  ps_sub <- prune_samples(rownames(sd)[f %in% c(level1, level2)], ps)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  sd_sub <- data.frame(sample_data(ps_sub), check.names = FALSE, stringsAsFactors = FALSE)
  sd_sub[[factor_col]] <- factor(as.character(sd_sub[[factor_col]]), levels = c(level1, level2))
  sample_data(ps_sub) <- sample_data(sd_sub)
  dds <- phyloseq_to_deseq2(ps_sub, as.formula(paste("~", factor_col)))
  dds <- estimateSizeFactors(dds, type = "poscounts")
  dds <- tryCatch(DESeq(dds, test = "Wald", fitType = "local", sfType = "poscounts", quiet = TRUE),
                  error = function(e) tryCatch(DESeq(dds, test = "Wald", fitType = "parametric", sfType = "poscounts", quiet = TRUE),
                                               error = function(e2) DESeq(dds, test = "Wald", fitType = "mean", sfType = "poscounts", quiet = TRUE)))
  res <- results(dds, contrast = c(factor_col, level2, level1), alpha = PADJ_CUTOFF)
  as.data.frame(res) %>% rownames_to_column("ASV") %>%
    dplyr::mutate(comparison = paste0(level1, "_vs_", level2), factor_type = factor_col,
           n_level1 = sum(sd_sub[[factor_col]] == level1), n_level2 = sum(sd_sub[[factor_col]] == level2),
           significant = !is.na(padj) & padj < PADJ_CUTOFF & abs(log2FoldChange) > LOG2FC_CUTOFF,
           enriched_in = case_when(!significant ~ "NS", log2FoldChange > 0 ~ level2,
                                   log2FoldChange < 0 ~ level1, TRUE ~ "NS"))
}

cat("\n########## DESeq2: 2 kingdoms x 3 years x 2 compartments x 6 comparisons ##########\n")
da_res <- list(); da_log <- list()
for (k in names(set_code)) for (y in yrs) {
  ps_yr <- load_ps(k, y, "prerare")
  for (cp in comps) {
    ps_c <- split_comp(ps_yr, cp)                                   # SPLIT BY COMPARTMENT
    for (cmp in c(lapply(mgmt_comparisons, function(x) list("Management", x)),
                  lapply(gs_comparisons,   function(x) list("Growth_Stage_Description", x)))) {
      fac <- cmp[[1]]; lv <- cmp[[2]]
      key <- paste(k, y, cp, fac, paste(lv, collapse = "_vs_"))
      res <- tryCatch(run_deseq2(ps_c, fac, lv[1], lv[2]),
                      error = function(e) { cat("ERROR", key, conditionMessage(e), "\n"); NULL })
      conf <- y == "2019" & cp == "belowground" & fac == "Growth_Stage_Description" & "Vegetative" %in% lv
      if (is.null(res)) {
        da_log[[key]] <- data.frame(Kingdom = k, Year = y, Compartment = cp, factor = fac,
                                    comparison = paste(lv, collapse = "_vs_"), n1 = NA, n2 = NA,
                                    significant = NA, note = "skipped (<3 samples in a group or error)")
        next
      }
      res$Kingdom <- k; res$Year <- y; res$Compartment <- cp; res$run_confounded <- conf
      da_res[[key]] <- res
      da_log[[key]] <- data.frame(Kingdom = k, Year = y, Compartment = cp, factor = fac,
                                  comparison = paste(lv, collapse = "_vs_"),
                                  n1 = res$n_level1[1], n2 = res$n_level2[1], significant = sum(res$significant),
                                  note = if (conf) "2019 C2 roots = separate run" else "")
      cat(sprintf("%-62s n=%s/%s sig=%d\n", key, res$n_level1[1], res$n_level2[1], sum(res$significant)))
    }
  }
}
da_res <- bind_rows(da_res); da_log <- bind_rows(da_log)

tax_lookup <- function(k) bind_rows(lapply(yrs, function(y) {
  tt <- as.data.frame(as(tax_table(load_ps(k, y, "prerare")), "matrix"), stringsAsFactors = FALSE)
  tt$ASV <- rownames(tt); tt$Year <- y
  tt[, intersect(c("ASV", "Year", "Phylum", "Class", "Order", "Family", "Genus"), names(tt))]
}))
da_summary_table <- function(k) {
  sig <- da_res %>% dplyr::filter(Kingdom == k, significant) %>%
    dplyr::mutate(col_name = paste0(Year, "_", Compartment, "_", gsub("_vs_", "/", comparison)),
           value = paste0("\u2191", enriched_in)) %>%
    dplyr::select(ASV, Year, col_name, value) %>% distinct()
  if (!nrow(sig)) return(NULL)
  wide <- sig %>% pivot_wider(id_cols = c(ASV, Year), names_from = col_name,
                              values_from = value, values_fill = "-")
  tax_lookup(k) %>% inner_join(wide, by = c("ASV", "Year")) %>%
    dplyr::arrange(Year, Phylum, Class, Order, Family, Genus)
}
fungi_da    <- da_summary_table("Fungi")
bacteria_da <- da_summary_table("Bacteria")

write.csv(da_res,      file.path(tab_dir, "DESeq2_all_results_by_compartment.csv"), row.names = FALSE)
write.csv(fungi_da,    file.path(tab_dir, "DESeq2_Fungi_SignificantASVs_by_compartment.csv"), row.names = FALSE)
write.csv(bacteria_da, file.path(tab_dir, "DESeq2_Bacteria_SignificantASVs_by_compartment.csv"), row.names = FALSE)
write.csv(da_log,      file.path(tab_dir, "DESeq2_run_log.csv"), row.names = FALSE)


# ##############################################################################
# REPORT TO PASTE BACK
# ##############################################################################
cat("\n#################### REPORT TO PASTE BACK ####################\n")
cat("\n[A1] ISA: indicators per stratum (rarefied 3,000)\n"); print(isa_n, row.names = FALSE)
cat("\n[A2] ISA: indicator groups (% of stratum)\n")
print(isa_summ %>% dplyr::select(Kingdom, Year, Tissue, Indicator_group, n, pct, Threshold), row.names = FALSE)
cat("\n[D1] DESeq2: significant ASVs per comparison\n"); print(da_log, row.names = FALSE)
cat("\n[D2] DESeq2: ASVs with >= 1 significant comparison: Fungi",
    if (is.null(fungi_da)) 0 else nrow(fungi_da), "| Bacteria",
    if (is.null(bacteria_da)) 0 else nrow(bacteria_da), "\n")
cat("\nTables in tables/: isa_ALL_long, isa_full_long, isa_group_summary, DESeq2_*_by_compartment, DESeq2_run_log\n")
cat("rds/isa_cache.rds saved for the ISA heatmap figure\n")
cat("#################### END ####################\n")


###############################################################################
###############################################################################
##  PART C — ALPHA + BETA DIVERSITY (SUPP FIG 2, FIGURE 1, SUPP TABLES 4/5, FIGURE 2, MULTI-FACTOR PERMANOVA)
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — RERUN: ALPHA DIVERSITY, FIGURE 1, PERMANOVA / PERMDISP,
#                PAIRWISE PERMANOVA HEATMAP, + MULTI-FACTOR PERMANOVA TABLE
# Bacteria + fungi equally, 2018-2020. Loads the new rds checkpoints only.
# -----------------------------------------------------------------------------
# INPUTS (rds/)
#   <bac|fun><yr>_ps_prerare.rds  unrarefied -> 100-iteration Hill numbers
#   <bac|fun><yr>_ps_rare.rds     single rarefaction (3,000) -> cross-year
#                                 (sequence-keyed) PCoA, Euler, crop-year test
#   <bac|fun><yr>_bray_iter.rds   mean Bray-Curtis over 100 rarefactions ->
#                                 every within-year test
# METHODS = ORIGINAL KBS_combined_analysis.R (sections 4, 5, 6, 7), except
#   where the data source changed:
#   SECTION A (alpha, Supp Fig 2 + KW table): Hill q = 0/1/2 now the MEAN over
#     100 rarefactions to 3,000 reads (q0 = richness, q1 = exp(Shannon),
#     q2 = inverse Simpson = hillR::hill_taxa). Seed 123, same subsampling
#     sequence as the pipeline's _alpha_iter.rds. Kruskal-Wallis + pairwise
#     Wilcoxon (BH) unchanged.
#   SECTION B (Figure 1): PCoA + Euler on the sequence-keyed single
#     rarefaction, unchanged. Cross-year iterative distances would need a
#     1,000+ sample distance 100 times; crop-year effects are large
#     (R2 >> subsampling noise), so the single rarefaction is used here.
#   SECTION C (PERMANOVA + PERMDISP, Supp Tables 4/5): crop-year test on the
#     sequence-keyed single rarefaction (as original); all within-year tests
#     on the 100-iteration mean Bray-Curtis. adonis2 by = "terms", 999 perms,
#     seed 42; betadisper + permutest 999 — unchanged.
#   SECTION D (Figure 2, pairwise heatmap): unchanged logic (pairwise
#     adonis2 + betadisper, BH across all contrasts, min 3 per group,
#     seed 517) on the 100-iteration mean Bray-Curtis.
#   SECTION E (NEW, Reviewer 2 Major 3a + Reviewer 1 Major 2): multi-factor
#     PERMANOVA to lead the Results.
#     E1 cross-year, per kingdom (single rarefaction, sequence-keyed):
#        bc ~ Year + Compartment + Management + Growth stage, by = "margin".
#     E2 within each kingdom x year (100-iteration mean Bray-Curtis):
#        bc ~ Compartment * Management * Growth stage, by = "terms"
#        (Compartment term = aboveground vs belowground, R1 Major 2).
# CAVEATS CARRIED FORWARD: 2019 C2 roots on a separate run (stage /
#   compartment terms involving 2019 belowground Vegetative are run-
#   confounded); bacteria 2019 aboveground (n = 29) descriptive only.
# OUTPUTS: printed figures (no files); tables/ alpha_kruskal_wallis_results.csv,
#   PERMANOVA_COMPLETE_TABLE_NEW.csv, pairwise_permanova.csv,
#   PERMANOVA_multifactor_crossyear.csv, PERMANOVA_multifactor_withinyear.csv
#
# FINDINGS (run 2026-11-22; n = 1,029 bacteria / 1,033 fungi = pipeline)
#   MULTI-FACTOR, cross-year (E1, by margin; all p = 0.001):
#     fungi    Compartment R2 0.148, Year 0.082, Management 0.022, Stage 0.010
#     bacteria Year 0.107, Compartment 0.073, Stage 0.009, Management 0.006
#   MULTI-FACTOR, within year (E2, by terms):
#     Compartment R2 fungi 0.25 / 0.18 / 0.27; bacteria 0.36 / 0.10 / 0.04
#     (2018 / 2019 / 2020). Management R2 fungi 0.033-0.034, bacteria
#     0.012-0.033, all p = 0.001. Compartment x Management and Compartment x
#     Stage significant in every kingdom-year -> report management within
#     compartment (R1 Major 2).
#   FLAG (unchecked): bacteria 2020 compartment R2 0.04 vs 0.25-0.36 in other
#     strata; maize aboveground bacteria soil-like (q0 up to ~1,500; 10,633
#     aboveground sequences found only in 2020). 2020 bacterial "Control"
#     libraries were also soil-like -> possible soil carry-over in that run.
#   CROP-YEAR (C1): R2 aboveground fungi 0.36 / bacteria 0.35; belowground
#     0.07 / 0.10; PERMDISP significant in all except fungi aboveground
#     (bacteria aboveground F = 966) -> part of crop-year R2 is dispersion.
#   MANAGEMENT (C2): significant in every kingdom x year x compartment;
#     fungi aboveground R2 0.105 / 0.064 / 0.029, belowground 0.065 / 0.063 /
#     0.106; bacteria 2018 above 0.051, below 0.029; 2019 above 0.114
#     (p = 0.016, n = 29, descriptive), below 0.044; 2020 in CSV.
#   PAIRWISE (D, Figure 2): belowground every management pair significant,
#     both kingdoms, every year. Aboveground conventional vs no-till n.s.
#     except fungi 2018. 2019 belowground Inflorescence vs Reproductive n.s.
#     in both kingdoms while both Vegetative contrasts significant -> C2 root
#     run; caveat in caption.
#   ALPHA (A, KW on 100-iteration Hill means): management effects only in
#     fungi 2018 aboveground (q0-q2), bacteria 2020 aboveground (q0-q2),
#     bacteria 2019 belowground (q0, q1), bacteria 2018 aboveground (q0);
#     none in belowground fungi. Year: belowground fungi n.s. (p >= 0.64),
#     every other compartment p < 0.001.
#   FIGURE 1: Euler panels B / F / H collapsed on screen (counts correct,
#     [B1]); check print(venn_fb) in a large zoom window.
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(grid)
  library(gridExtra)
  library(cowplot)
  library(ggh4x)
  library(eulerr)
  library(ggplotify)
  library(scales)
})

filter    <- dplyr::filter
select    <- dplyr::select
summarise <- dplyr::summarise
mutate    <- dplyr::mutate
count     <- dplyr::count

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")
dir.create(tab_dir, showWarnings = FALSE)

# ---- original palettes / labels ------------------------------------------------------
management_colors   <- c("Conventional" = "#bd461d", "No-Till" = "#0d3660", "Organic" = "#005b40")
growth_stage_colors <- c("Vegetative" = "#7c2529", "Inflorescence" = "#5d325d", "Reproductive" = "#ee8868")
year_colors         <- c("2018" = "#6f8740", "2019" = "#bc8400", "2020" = "#ffba2c")
crop_labels <- c("2018" = "2018\nSoybean", "2019" = "2019\nWheat", "2020" = "2020\nMaize")
kc_colors <- c("Fungi aboveground"    = "#84BA5B", "Fungi belowground"    = "#8B4513",
               "Bacteria aboveground" = "#6A9BD1", "Bacteria belowground" = "#4A2C7A")
kc_order  <- names(kc_colors)

years         <- c("2018", "2019", "2020")
compartments  <- c("aboveground", "belowground")
managements   <- c("Conventional", "No-Till", "Organic")
growth_stages <- c("Vegetative", "Inflorescence", "Reproductive")
crop_map      <- c("2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
set_code      <- c(Fungi = "fun", Bacteria = "bac")
DEPTH  <- 3000
N_ITER <- 100

# ---- load ---------------------------------------------------------------------------
fungi_only <- function(ps) {
  K <- as.character(tax_table(ps)[, "Kingdom"])
  prune_taxa(taxa_names(ps)[!is.na(K) & K == "Fungi"], ps)
}
load_rds <- function(k, y, stage) {
  x <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_", stage, ".rds")))
  if (k == "Fungi" && inherits(x, "phyloseq")) x <- fungi_only(x)
  x
}
get_meta <- function(ps) {
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  sd$Year        <- factor(as.character(sd$Year), levels = years)
  sd$Compartment <- factor(as.character(sd$Compartment), levels = compartments)
  sd$Management  <- factor(as.character(sd$Management), levels = managements)
  sd$Growth_Stage_Description <- factor(as.character(sd$Growth_Stage_Description), levels = growth_stages)
  sd
}

pre <- rare <- bray <- meta <- list()
for (k in names(set_code)) for (y in years) {
  key <- paste(k, y)
  pre[[key]]  <- load_rds(k, y, "ps_prerare")
  rare[[key]] <- load_rds(k, y, "ps_rare")
  bray[[key]] <- as.matrix(load_rds(k, y, "bray_iter"))
  meta[[key]] <- get_meta(rare[[key]])
  stopifnot(setequal(rownames(bray[[key]]), rownames(meta[[key]])))
  cat(sprintf("loaded %-14s rare n=%d | bray_iter n=%d\n", key, nsamples(rare[[key]]), nrow(bray[[key]])))
}
dsub <- function(D, ids) as.dist(D[ids, ids, drop = FALSE])


# ##############################################################################
# SECTION A — ALPHA DIVERSITY (Hill numbers, 100-iteration means)
# ##############################################################################
hill_iter <- function(ps) {
  ps <- prune_samples(sample_sums(ps) >= DEPTH, ps)
  ps <- prune_taxa(taxa_sums(ps) > 0, ps)
  m  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m)      # samples in rows
  set.seed(123)
  q0 <- q1 <- q2 <- numeric(nrow(m))
  for (i in seq_len(N_ITER)) {
    x  <- vegan::rrarefy(m, DEPTH)
    q0 <- q0 + rowSums(x > 0)
    q1 <- q1 + exp(vegan::diversity(x, index = "shannon"))
    q2 <- q2 + vegan::diversity(x, index = "invsimpson")
  }
  md <- get_meta(ps)[rownames(m), ]; md$SampleID <- rownames(m)
  bind_rows(lapply(list(q0, q1, q2), function(v) data.frame(SampleID = rownames(m), Hill = v / N_ITER)),
            .id = "qi") %>%
    dplyr::mutate(q = c(0, 1, 2)[as.integer(qi)]) %>% dplyr::select(-qi) %>%
    left_join(md, by = "SampleID")
}
build_hill_df <- function(k) {
  bind_rows(lapply(years, function(y) { cat("Hill iterations:", k, y, "\n"); hill_iter(pre[[paste(k, y)]]) })) %>%
    dplyr::mutate(Year = factor(as.character(Year), levels = years),
           q = factor(q, labels = c("Richness (q=0)", "Shannon (q=1)", "Simpson (q=2)")))
}
hill_df_fungi <- build_hill_df("Fungi")
hill_df_bac   <- build_hill_df("Bacteria")
hill_df_above_fungi <- hill_df_fungi %>% dplyr::filter(Compartment == "aboveground")
hill_df_below_fungi <- hill_df_fungi %>% dplyr::filter(Compartment == "belowground")
hill_df_above_bac   <- hill_df_bac   %>% dplyr::filter(Compartment == "aboveground")
hill_df_below_bac   <- hill_df_bac   %>% dplyr::filter(Compartment == "belowground")

cat("\n=== ALPHA DIVERSITY DATA CHECK ===\n")
for (k in names(set_code)) {
  df <- if (k == "Bacteria") hill_df_bac else hill_df_fungi
  for (y in years) cat(sprintf("%-8s %s: rarefied object n=%d | alpha frame n=%d\n", k, y,
                               nsamples(rare[[paste(k, y)]]), n_distinct(df$SampleID[df$Year == y])))
}

# ---- original plotting helpers (unchanged) ----
make_year_plot <- function(data, compartment_label, panel_tag = NULL) {
  kw_labels <- data %>% group_by(q) %>%
    dplyr::summarise(p = kruskal.test(Hill ~ Year)$p.value, .groups = "drop") %>%
    dplyr::mutate(label = case_when(p < 0.0001 ~ "Kruskal-Wallis, p < 0.0001",
                             TRUE ~ paste0("Kruskal-Wallis, p = ", signif(p, 2))))
  p <- ggplot(data, aes(x = Year, y = Hill, color = Year, fill = Year)) +
    geom_hline(yintercept = 0, color = "grey90", size = 0.3) +
    geom_violin(alpha = 0.3, scale = "width", width = 0.9, trim = FALSE, linewidth = 0.5) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.6, width = 0.1, alpha = 0, color = "black") +
    geom_point(position = position_jitter(width = 0.08), size = 1.2, alpha = 0.5, shape = 16) +
    geom_text(data = kw_labels, aes(x = -Inf, y = -Inf, label = label), inherit.aes = FALSE,
              vjust = -0.5, hjust = -0.05, size = 2.8, color = "grey10", fontface = "bold") +
    facet_wrap(~ q, scales = "free_y", nrow = 1) +
    scale_color_manual(values = year_colors, labels = c("2018 (Soy)", "2019 (Wheat)", "2020 (Maize)")) +
    scale_fill_manual(values = year_colors, labels = c("2018 (Soy)", "2019 (Wheat)", "2020 (Maize)")) +
    scale_y_continuous(expand = expansion(mult = c(0.12, 0.15)), labels = comma) +
    labs(y = "Hill Number", x = NULL, title = compartment_label, color = "Year (Crop)", fill = "Year (Crop)") +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "grey95", size = 0.2),
      panel.border = element_rect(color = "grey80", fill = NA, size = 0.5),
      strip.text = element_text(face = "bold", size = 14.3, color = "grey20"),
      strip.background = element_rect(fill = "grey96", color = "grey80"),
      axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14.3, face = "bold", color = "black"),
      axis.text.y = element_text(size = 11.7, color = "grey30"),
      axis.title.y = element_text(size = 15.6, face = "bold", color = "grey20", margin = ggplot2::margin(r = 10)),
      axis.ticks = element_line(color = "grey80", size = 0.3),
      legend.position = "top", legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 11.7), legend.key.size = unit(0.4, "cm"),
      panel.spacing = unit(0.8, "lines"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18.2, color = "grey20", margin = ggplot2::margin(b = 2)),
      plot.margin = ggplot2::margin(t = 5, r = 10, b = 5, l = 10),
      plot.background = element_rect(fill = "white", color = NA)) +
    coord_cartesian(clip = "off") +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 3)))
  year_comparisons <- list(c("2018", "2019"), c("2018", "2020"), c("2019", "2020"))
  p <- p + stat_compare_means(comparisons = year_comparisons, method = "wilcox.test",
                              p.adjust.method = "BH", label = "p.signif", hide.ns = TRUE,
                              size = 2.8, step.increase = 0.12, color = "grey30")
  if (!is.null(panel_tag)) p <- p + labs(tag = paste0("(", panel_tag, ")")) +
    theme(plot.tag = element_text(face = "bold", size = 18.2), plot.tag.position = c(0, 1))
  p
}

make_hill_plot_violin <- function(data, x_var, color_palette, panel_tag = NULL) {
  comparisons <- combn(levels(factor(data[[x_var]])), 2, simplify = FALSE)
  kw_labels <- data %>% group_by(q, Year) %>%
    dplyr::summarise(p = kruskal.test(Hill ~ .data[[x_var]])$p.value, .groups = "drop") %>%
    dplyr::mutate(label = case_when(p < 0.0001 ~ "Kruskal-Wallis, p < 0.0001",
                             TRUE ~ paste0("Kruskal-Wallis, p = ", signif(p, 2))))
  p <- ggplot(data, aes(x = .data[[x_var]], y = Hill, color = .data[[x_var]], fill = .data[[x_var]])) +
    geom_hline(yintercept = 0, color = "grey90", size = 0.3) +
    geom_violin(alpha = 0.3, scale = "width", width = 0.9, linewidth = 0.5, trim = FALSE) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.6, width = 0.15, alpha = 0, color = "black") +
    geom_point(position = position_jitter(width = 0.08), size = 1.2, alpha = 0.5, shape = 16) +
    geom_text(data = kw_labels, aes(x = -Inf, y = -Inf, label = label), inherit.aes = FALSE,
              vjust = -0.5, hjust = -0.05, size = 2.8, color = "grey10", fontface = "bold") +
    facet_grid(q ~ Year, scales = "free_y", switch = "y") +
    scale_color_manual(values = color_palette) +
    scale_fill_manual(values = color_palette) +
    scale_y_continuous(expand = expansion(mult = c(0.12, 0.15)), labels = comma) +
    labs(y = "Hill Number", x = NULL) +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "grey95", size = 0.2),
      panel.border = element_rect(color = "grey80", fill = NA, size = 0.5),
      strip.text.x = element_text(face = "bold", size = 14.3, color = "grey20"),
      strip.text.y = element_text(face = "bold", size = 13, angle = 0, color = "grey20"),
      strip.background = element_rect(fill = "grey96", color = "grey80"),
      axis.text.x = element_text(angle = 30, hjust = 1, size = 13, face = "bold", color = "black"),
      axis.text.y = element_text(size = 11.7, color = "grey30"),
      axis.title.y = element_text(size = 15.6, face = "bold", color = "grey20", margin = ggplot2::margin(r = 10)),
      axis.ticks = element_line(color = "grey80", size = 0.3),
      legend.position = "top", legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 11.7), legend.key.size = unit(0.4, "cm"),
      panel.spacing.x = unit(0.5, "lines"), panel.spacing.y = unit(0.4, "lines"),
      plot.margin = ggplot2::margin(t = 5, r = 5, b = 10, l = 10),
      plot.background = element_rect(fill = "white", color = NA)) +
    coord_cartesian(clip = "off") +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 3)))
  p <- p + stat_compare_means(comparisons = comparisons, method = "wilcox.test",
                              p.adjust.method = "BH", label = "p.signif", hide.ns = TRUE,
                              size = 3.2, step.increase = 0.12, tip.length = 0.02, color = "grey30")
  if (!is.null(panel_tag)) p <- p + labs(tag = paste0("(", panel_tag, ")")) +
    theme(plot.tag = element_text(face = "bold", size = 18.2), plot.tag.position = c(0, 1))
  p
}

p_year_above_fungi <- make_year_plot(hill_df_above_fungi, "Aboveground", "A")
p_year_below_fungi <- make_year_plot(hill_df_below_fungi, "Belowground", "B")
p_mgmt_above_fungi <- make_hill_plot_violin(hill_df_above_fungi, "Management", management_colors, "C")
p_mgmt_below_fungi <- make_hill_plot_violin(hill_df_below_fungi, "Management", management_colors, "D")
p_gs_above_fungi   <- make_hill_plot_violin(hill_df_above_fungi, "Growth_Stage_Description", growth_stage_colors, "E")
p_gs_below_fungi   <- make_hill_plot_violin(hill_df_below_fungi, "Growth_Stage_Description", growth_stage_colors, "F")
p_year_above_bac   <- make_year_plot(hill_df_above_bac, "Aboveground", "G")
p_year_below_bac   <- make_year_plot(hill_df_below_bac, "Belowground", "H")
p_mgmt_above_bac   <- make_hill_plot_violin(hill_df_above_bac, "Management", management_colors, "I")
p_mgmt_below_bac   <- make_hill_plot_violin(hill_df_below_bac, "Management", management_colors, "J")
p_gs_above_bac     <- make_hill_plot_violin(hill_df_above_bac, "Growth_Stage_Description", growth_stage_colors, "K")
p_gs_below_bac     <- make_hill_plot_violin(hill_df_below_bac, "Growth_Stage_Description", growth_stage_colors, "L")

fungi_title    <- textGrob("Fungi", gp = gpar(fontsize = 21.6, fontface = "bold", col = "grey20"),
                           just = "left", x = unit(0.02, "npc"))
bacteria_title <- textGrob("Bacteria", gp = gpar(fontsize = 21.6, fontface = "bold", col = "grey20"),
                           just = "left", x = unit(0.02, "npc"))
fungi_combined <- wrap_elements(full = fungi_title) /
  (p_year_above_fungi | p_year_below_fungi) /
  (p_mgmt_above_fungi | p_mgmt_below_fungi) /
  (p_gs_above_fungi   | p_gs_below_fungi) +
  plot_layout(heights = c(0.3, 1, 2.5, 2.5))
bacteria_combined <- wrap_elements(full = bacteria_title) /
  (p_year_above_bac | p_year_below_bac) /
  (p_mgmt_above_bac | p_mgmt_below_bac) /
  (p_gs_above_bac   | p_gs_below_bac) +
  plot_layout(heights = c(0.3, 1, 2.5, 2.5))
print(fungi_combined | bacteria_combined)        # Supplementary Figure 2
save_fig(fungi_combined | bacteria_combined, "SupplementalFigure2", w = 24, h = 24)

# ---- Kruskal-Wallis table (unchanged) ----
kw_table <- function(data, factor_var, kingdom, compartment, scope = "overall") {
  g <- if (scope == "overall") group_by(data, q) else group_by(data, q, Year)
  g %>% dplyr::summarise(
    chi_sq = kruskal.test(Hill ~ .data[[factor_var]])$statistic,
    df     = kruskal.test(Hill ~ .data[[factor_var]])$parameter,
    p      = kruskal.test(Hill ~ .data[[factor_var]])$p.value,
    n      = sum(!is.na(Hill)), .groups = "drop") %>%
    dplyr::mutate(Kingdom = kingdom, Compartment = compartment, Factor = factor_var,
           Year = if (scope == "overall") "All" else as.character(Year))
}
frames <- list(list(hill_df_above_fungi, "Fungi", "Aboveground"), list(hill_df_below_fungi, "Fungi", "Belowground"),
               list(hill_df_above_bac, "Bacteria", "Aboveground"), list(hill_df_below_bac, "Bacteria", "Belowground"))
all_kw <- bind_rows(
  lapply(frames, function(f) kw_table(f[[1]], "Year", f[[2]], f[[3]], "overall")),
  lapply(frames, function(f) kw_table(f[[1]], "Management", f[[2]], f[[3]], "by_year")),
  lapply(frames, function(f) kw_table(f[[1]], "Growth_Stage_Description", f[[2]], f[[3]], "by_year"))) %>%
  dplyr::mutate(Hill_number = as.character(q),
         p_signif = case_when(p < 0.0001 ~ "****", p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"),
         p_formatted = ifelse(p < 0.0001, "<0.0001", as.character(signif(p, 3)))) %>%
  dplyr::select(Kingdom, Compartment, Factor, Year, Hill_number, chi_sq, df, n, p, p_formatted, p_signif) %>%
  dplyr::arrange(Kingdom, Compartment, Factor, Year, Hill_number)
write.csv(all_kw, file.path(tab_dir, "alpha_kruskal_wallis_results.csv"), row.names = FALSE)


# ##############################################################################
# SECTION B — FIGURE 1: sequence-keyed PCoA + Euler (single rarefaction)
# ##############################################################################
seq_merge <- function(k) {
  parts <- lapply(years, function(y) {
    ps <- rare[[paste(k, y)]]
    m  <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
    s  <- toupper(substr(as.character(refseq(ps))[rownames(m)], 1, 180))   # all runs keyed on 180 bp
    list(m = rowsum(m, group = s), sd = get_meta(ps)[colnames(m), ])
  })
  all_seq <- unique(unlist(lapply(parts, function(p) rownames(p$m))))
  samp    <- unlist(lapply(parts, function(p) colnames(p$m)))
  otu <- matrix(0, length(all_seq), length(samp), dimnames = list(all_seq, samp))
  for (p in parts) otu[rownames(p$m), colnames(p$m)] <- p$m
  cols <- Reduce(intersect, lapply(parts, function(p) names(p$sd)))
  sd <- do.call(rbind, lapply(parts, function(p) { x <- p$sd[, cols]; x[] <- lapply(x, function(v) if (is.factor(v)) as.character(v) else v); x }))
  sd <- get_meta(sample_data(sd))
  phyloseq(otu_table(otu, taxa_are_rows = TRUE), sample_data(sd))
}
seq_fungi <- seq_merge("Fungi")
seq_bac   <- seq_merge("Bacteria")
cat("seq_bac:", ntaxa(seq_bac), "seqs |", nsamples(seq_bac), "samples\n")
cat("seq_fungi:", ntaxa(seq_fungi), "seqs |", nsamples(seq_fungi), "samples\n")

run_pcoa_plot <- function(ps, compartment, color_palette) {
  keep <- as.character(sample_data(ps)$Compartment) == compartment
  ps   <- prune_samples(sample_names(ps)[keep], ps)
  ps   <- prune_taxa(taxa_sums(ps) > 0, ps)
  otu  <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) otu <- t(otu)
  bc   <- vegdist(otu, method = "bray")
  pcoa <- cmdscale(bc, eig = TRUE, k = 2)
  pos  <- pcoa$eig[pcoa$eig > 0]
  plot_df <- data.frame(PCo1 = pcoa$points[, 1], PCo2 = pcoa$points[, 2],
                        Group = factor(as.character(sample_data(ps)$Year), levels = names(color_palette)))
  ggplot(plot_df, aes(x = PCo1, y = PCo2, color = Group)) +
    geom_point(alpha = 0.85, size = 1.5) +
    stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = color_palette) +
    labs(x = sprintf("PCo1 (%.1f%%)", 100 * pos[1] / sum(pos)),
         y = sprintf("PCo2 (%.1f%%)", 100 * pos[2] / sum(pos))) +
    theme_bw(base_size = 14) +
    theme(legend.position = "none", panel.grid = element_blank(),
          axis.title = element_text(face = "bold", colour = "black", size = 16.9),
          axis.text  = element_text(face = "bold", colour = "black", size = 14.3),
          axis.ticks = element_line(colour = "black", linewidth = 0.6))
}
make_euler <- function(only_a, only_b, only_c, ab, ac, bc, abc, yr_colors) {
  fit <- euler(c(
    "Soybean\n(2018)" = only_a, "Wheat\n(2019)" = only_b, "Maize\n(2020)" = only_c,
    "Soybean\n(2018)&Wheat\n(2019)" = ab, "Soybean\n(2018)&Maize\n(2020)" = ac,
    "Wheat\n(2019)&Maize\n(2020)" = bc,
    "Soybean\n(2018)&Wheat\n(2019)&Maize\n(2020)" = abc))
  fill_cols <- unname(c(yr_colors["2018"], yr_colors["2019"], yr_colors["2020"]))
  as.ggplot(plot(fit, fills = list(fill = fill_cols, alpha = 0.8),
                 labels = list(fontsize = 15.6, fontface = "bold", col = "black"),
                 quantities = list(fontsize = 13.2, fontface = "bold", col = "black")))
}
euler_counts_seq <- function(seq_obj, compartment) {
  keep <- as.character(sample_data(seq_obj)$Compartment) == compartment
  ps   <- prune_samples(sample_names(seq_obj)[keep], seq_obj)
  ps   <- prune_taxa(taxa_sums(ps) > 0, ps)
  otu  <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) otu <- t(otu)
  yr   <- as.character(sample_data(ps)$Year)
  pres <- function(y) { cols <- colnames(otu)[yr == y]; if (!length(cols)) return(character(0))
                        rownames(otu)[rowSums(otu[, cols, drop = FALSE]) > 0] }
  A <- pres("2018"); B <- pres("2019"); C <- pres("2020")
  list(only_a = length(setdiff(A, union(B, C))), only_b = length(setdiff(B, union(A, C))),
       only_c = length(setdiff(C, union(A, B))), ab = length(setdiff(intersect(A, B), C)),
       ac = length(setdiff(intersect(A, C), B)), bc = length(setdiff(intersect(B, C), A)),
       abc = length(Reduce(intersect, list(A, B, C))))
}
euler_log <- list()
mk_euler_from_seq <- function(seq_obj, compartment, yr_colors, label) {
  e <- euler_counts_seq(seq_obj, compartment)
  euler_log[[label]] <<- data.frame(set = label, as.data.frame(e))
  make_euler(e$only_a, e$only_b, e$only_c, e$ab, e$ac, e$bc, e$abc, yr_colors)
}

pcoa_fa <- run_pcoa_plot(seq_fungi, "aboveground", year_colors)
pcoa_ba <- run_pcoa_plot(seq_bac,   "aboveground", year_colors)
pcoa_fb <- run_pcoa_plot(seq_fungi, "belowground", year_colors)
pcoa_bb <- run_pcoa_plot(seq_bac,   "belowground", year_colors)
venn_fa <- mk_euler_from_seq(seq_fungi, "aboveground", year_colors, "Fungi aboveground")
venn_fb <- mk_euler_from_seq(seq_fungi, "belowground", year_colors, "Fungi belowground")
venn_ba <- mk_euler_from_seq(seq_bac,   "aboveground", year_colors, "Bacteria aboveground")
venn_bb <- mk_euler_from_seq(seq_bac,   "belowground", year_colors, "Bacteria belowground")
euler_log <- bind_rows(euler_log)

legend_plot <- pcoa_fa +
  scale_color_manual(values = year_colors, labels = c("Soybean (2018)", "Wheat (2019)", "Maize (2020)")) +
  guides(color = guide_legend(title = NULL, override.aes = list(size = 8),
                              keywidth = unit(2.0, "cm"), keyheight = unit(1.1, "cm"), direction = "horizontal")) +
  theme(legend.position = "bottom", legend.text = element_text(size = 26, face = "bold", colour = "black"),
        legend.spacing.x = unit(1.2, "cm"), legend.key = element_blank())
shared_legend   <- cowplot::get_legend(legend_plot)
centered_legend <- arrangeGrob(nullGrob(), shared_legend, nullGrob(), ncol = 3, widths = c(1, 2, 1))
fungi_label  <- textGrob("Fungi",       gp = gpar(fontface = "bold", fontsize = 21.6, col = "black"))
bac_label    <- textGrob("Bacteria",    gp = gpar(fontface = "bold", fontsize = 21.6, col = "black"))
pcoa_f_label <- textGrob("PCoA",        gp = gpar(fontface = "bold.italic", fontsize = 16.8, col = "black"))
venn_f_label <- textGrob("ASV Overlap", gp = gpar(fontface = "bold.italic", fontsize = 16.8, col = "black"))
pcoa_b_label <- textGrob("PCoA",        gp = gpar(fontface = "bold.italic", fontsize = 16.8, col = "black"))
venn_b_label <- textGrob("ASV Overlap", gp = gpar(fontface = "bold.italic", fontsize = 16.8, col = "black"))
above_label  <- textGrob("Aboveground", rot = 90, gp = gpar(fontface = "bold", fontsize = 19.2, col = "black"))
below_label  <- textGrob("Belowground", rot = 90, gp = gpar(fontface = "bold", fontsize = 19.2, col = "black"))
label_it <- function(p, lab) arrangeGrob(p, top = textGrob(lab, x = 0.05, just = "left",
                                                           gp = gpar(fontface = "bold", fontsize = 24, col = "black")))
top_block <- arrangeGrob(
  centered_legend,
  nullGrob(), fungi_label, nullGrob(), bac_label, nullGrob(),
  nullGrob(), pcoa_f_label, venn_f_label, pcoa_b_label, venn_b_label,
  above_label,
  label_it(ggplotGrob(pcoa_fa), "A"), label_it(venn_fa, "B"),
  label_it(ggplotGrob(pcoa_ba), "C"), label_it(venn_ba, "D"),
  below_label,
  label_it(ggplotGrob(pcoa_fb), "E"), label_it(venn_fb, "F"),
  label_it(ggplotGrob(pcoa_bb), "G"), label_it(venn_bb, "H"),
  layout_matrix = rbind(c(1, 1, 1, 1, 1), c(2, 3, 4, 5, 6), c(7, 8, 9, 10, 11),
                        c(12, 13, 14, 15, 16), c(17, 18, 19, 20, 21)),
  widths = c(0.08, 1.2, 1, 1.2, 1), heights = c(0.22, 0.07, 0.05, 1, 1))
grid.newpage(); grid.draw(top_block)              # Figure 1
save_fig(top_block, "Figure1", w = 22, h = 16.5)   # submitted figure size


# ##############################################################################
# SECTION C — PERMANOVA + PERMDISP (Supplementary Tables 4/5)
# ##############################################################################
run_one <- function(d, md, formula_str) {
  md <- droplevels(md)
  set.seed(42)
  res <- adonis2(as.formula(paste("d ~", formula_str)), data = md, permutations = 999, by = "terms")
  pr <- as.data.frame(res)[formula_str, ]
  list(R2 = pr$R2, F_stat = pr$F, p = pr$`Pr(>F)`, n = nrow(md))
}
run_bd <- function(d, md, factor_col) {
  groups <- droplevels(md[[factor_col]])
  if (nlevels(groups) < 2) return(list(F_stat = NA, p = NA))
  bdt <- permutest(betadisper(d, groups), permutations = 999)
  list(F_stat = bdt$tab$F[1], p = bdt$tab$`Pr(>F)`[1])
}
rows <- list()
add <- function(yr, king, comp, test, strat_by, strat_level, n, pf, pr2, pp, df, dp) {
  rows[[length(rows) + 1]] <<- data.frame(
    Year = as.character(yr), Kingdom = king, Compartment = comp,
    Test = test, Stratify_by = strat_by, Stratify_level = strat_level, n_samples = n,
    PERMANOVA_F = round(pf, 2), PERMANOVA_R2 = round(pr2, 3), PERMANOVA_P_value = round(pp, 3),
    DISPERSION_F = round(df, 2), DISPERSION_P_value = round(dp, 3), stringsAsFactors = FALSE)
}

# C1: crop species (Year), sequence-keyed single rarefaction (as original)
cat("\n=== Crop species (sequence-keyed) ===\n")
seq_bc <- list()
for (k in c("Fungi", "Bacteria")) {
  ps  <- if (k == "Fungi") seq_fungi else seq_bac
  otu <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) otu <- t(otu)
  md  <- get_meta(ps)[rownames(otu), ]
  D   <- as.matrix(vegdist(otu, method = "bray")); seq_bc[[k]] <- list(D = D, md = md)
  for (comp in c("Pooled", compartments)) {
    ids <- if (comp == "Pooled") rownames(md) else rownames(md)[md$Compartment == comp]
    d <- dsub(D, ids); res <- run_one(d, md[ids, ], "Year"); bd <- run_bd(d, md[ids, ], "Year")
    add("All", k, comp, "Crop_Species", if (comp == "Pooled") NA else "Compartment", comp,
        res$n, res$F_stat, res$R2, res$p, bd$F_stat, bd$p)
    cat("Crop species:", k, comp, "\n")
  }
}

# C2: within year x kingdom x compartment (100-iteration mean Bray-Curtis)
cat("\n=== Within-year ===\n")
for (yr in years) for (king in c("Fungi", "Bacteria")) {
  D <- bray[[paste(king, yr)]]; md_y <- meta[[paste(king, yr)]]
  for (comp in compartments) {
    ids <- rownames(md_y)[md_y$Compartment == comp]
    cat(crop_map[yr], yr, king, comp, "n =", length(ids), "\n")
    if (length(ids) < 10) { cat("  Skipping\n"); next }
    md <- md_y[ids, ]; d <- dsub(D, ids); yr_label <- yr
    res <- run_one(d, md, "Management"); bd <- run_bd(d, md, "Management")
    add(yr_label, king, comp, "Management", NA, "Pooled", res$n, res$F_stat, res$R2, res$p, bd$F_stat, bd$p)
    res <- run_one(d, md, "Growth_Stage_Description"); bd <- run_bd(d, md, "Growth_Stage_Description")
    add(yr, king, comp, "Growth_Stage", NA, "Pooled", res$n, res$F_stat, res$R2, res$p, bd$F_stat, bd$p)
    for (gs in growth_stages) {
      ids_gs <- ids[md$Growth_Stage_Description == gs]
      if (length(ids_gs) < 6 || length(unique(md[ids_gs, "Management"])) < 2) next
      d_gs <- dsub(D, ids_gs); res <- run_one(d_gs, md[ids_gs, ], "Management"); bd <- run_bd(d_gs, md[ids_gs, ], "Management")
      add(yr, king, comp, "Management", "Growth_Stage", gs, res$n, res$F_stat, res$R2, res$p, bd$F_stat, bd$p)
    }
    for (mg in managements) {
      ids_mg <- ids[md$Management == mg]
      if (length(ids_mg) < 6 || length(unique(md[ids_mg, "Growth_Stage_Description"])) < 2) next
      d_mg <- dsub(D, ids_mg); res <- run_one(d_mg, md[ids_mg, ], "Growth_Stage_Description")
      bd <- run_bd(d_mg, md[ids_mg, ], "Growth_Stage_Description")
      add(yr, king, comp, "Growth_Stage", "Management", mg, res$n, res$F_stat, res$R2, res$p, bd$F_stat, bd$p)
    }
  }
}
final <- bind_rows(rows)
write.csv(final, file.path(tab_dir, "PERMANOVA_COMPLETE_TABLE_NEW.csv"), row.names = FALSE)
save_tab(final[final$Test == "Crop_Species", ], "SupplementalTable4")   # between crop years
save_tab(final[final$Test != "Crop_Species", ], "SupplementalTable5")   # within crop year


# ##############################################################################
# SECTION D — FIGURE 2: pairwise PERMANOVA heatmap (100-iteration mean Bray)
# ##############################################################################
set.seed(517)
N_PERM <- 999; MIN_GRP <- 3; MIN_TOT <- 6
pairwise_permanova <- function(D, md, group_var) {
  if (nrow(md) < MIN_TOT) return(NULL)
  g <- as.character(md[[group_var]]); groups <- sort(unique(g[!is.na(g)]))
  if (length(groups) < 2) return(NULL)
  map_dfr(combn(groups, 2, simplify = FALSE), function(pr) {
    ids <- rownames(md)[g %in% pr]; sm <- md[ids, , drop = FALSE]
    sm[[group_var]] <- droplevels(factor(sm[[group_var]])); tb <- table(sm[[group_var]])
    if (length(tb) < 2 || min(tb) < MIN_GRP || length(ids) < MIN_TOT)
      return(tibble(contrast = paste(pr, collapse = " vs "), R2 = NA_real_, p = NA_real_, n = length(ids)))
    d <- dsub(D, ids)
    fit <- adonis2(as.formula(paste("d ~", group_var)), data = sm, permutations = N_PERM)
    tibble(contrast = paste(pr, collapse = " vs "), R2 = fit$R2[1], p = fit$`Pr(>F)`[1], n = length(ids))
  })
}
pairwise_betadisper <- function(D, md, group_var) {
  if (nrow(md) < MIN_TOT) return(NULL)
  g <- as.character(md[[group_var]]); groups <- sort(unique(g[!is.na(g)]))
  if (length(groups) < 2) return(NULL)
  map_dfr(combn(groups, 2, simplify = FALSE), function(pr) {
    ids <- rownames(md)[g %in% pr]; grp <- droplevels(factor(md[ids, group_var])); tb <- table(grp)
    if (length(tb) < 2 || min(tb) < MIN_GRP || length(ids) < MIN_TOT)
      return(tibble(contrast = paste(pr, collapse = " vs "), disp_p = NA_real_))
    pt <- permutest(betadisper(dsub(D, ids), grp), permutations = N_PERM)
    tibble(contrast = paste(pr, collapse = " vs "), disp_p = pt$tab$`Pr(>F)`[1])
  })
}
spec <- expand_grid(kingdom = c("Fungi", "Bacteria"), compartment = compartments, year = years)
run_all_strata <- function(fun, group_var, empty_row) {
  spec %>% dplyr::mutate(res = pmap(list(kingdom, compartment, year), function(k, cp, y) {
    md <- meta[[paste(k, y)]]; md <- md[md$Compartment == cp, , drop = FALSE]
    r <- fun(bray[[paste(k, y)]], md, group_var); if (is.null(r)) empty_row else r
  })) %>% unnest(res)
}
empty_perm <- tibble(contrast = NA_character_, R2 = NA_real_, p = NA_real_, n = 0L)
empty_disp <- tibble(contrast = NA_character_, disp_p = NA_real_)

pw <- bind_rows(run_all_strata(pairwise_permanova, "Management", empty_perm) %>% dplyr::mutate(facet = "Management"),
                run_all_strata(pairwise_permanova, "Growth_Stage_Description", empty_perm) %>% dplyr::mutate(facet = "Growth stage")) %>%
  dplyr::mutate(p_adj = p.adjust(p, method = "BH"), sig = !is.na(p_adj) & p_adj < 0.05)
disp <- bind_rows(run_all_strata(pairwise_betadisper, "Management", empty_disp) %>% dplyr::mutate(facet = "Management"),
                  run_all_strata(pairwise_betadisper, "Growth_Stage_Description", empty_disp) %>% dplyr::mutate(facet = "Growth stage")) %>%
  dplyr::mutate(disp_p_adj = p.adjust(disp_p, method = "BH"), disp_sig = !is.na(disp_p_adj) & disp_p_adj < 0.05)
pw <- pw %>% left_join(disp %>% dplyr::select(kingdom, compartment, year, contrast, facet, disp_sig),
                       by = c("kingdom", "compartment", "year", "contrast", "facet"))
write.csv(pw, file.path(tab_dir, "pairwise_permanova.csv"), row.names = FALSE)

mgmt_levels  <- c("Conventional vs No-Till", "Conventional vs Organic", "No-Till vs Organic")
stage_levels <- c("Inflorescence vs Vegetative", "Reproductive vs Vegetative", "Inflorescence vs Reproductive")
gmax <- pw %>% dplyr::filter(sig) %>% pull(R2) %>% max(na.rm = TRUE)
pw_plot <- pw %>% dplyr::filter(!is.na(contrast)) %>%
  dplyr::mutate(kc = factor(paste(kingdom, compartment), levels = kc_order),
         year_lab = factor(crop_labels[year], levels = crop_labels[c("2020", "2019", "2018")]),
         contrast = factor(contrast, levels = c(mgmt_levels, stage_levels)),
         facet = factor(facet, levels = c("Management", "Growth stage")),
         R2sig = if_else(sig, R2, NA_real_),
         star = case_when(is.na(p_adj) ~ "", p_adj < 0.001 ~ "***", p_adj < 0.01 ~ "**", p_adj < 0.05 ~ "*", TRUE ~ ""),
         label = case_when(is.na(R2) ~ "—", sig ~ paste0(sprintf("%.3f", R2), star), TRUE ~ "n.s."),
         frac = R2sig / gmax,
         txt_col = if_else(!is.na(frac) & frac > 0.62, "white", "black"),
         flag_disp = sig & !is.na(disp_sig) & disp_sig)

make_block <- function(kc_name, tag_start, show_x = FALSE) {
  d <- dplyr::filter(pw_plot, kc == kc_name)
  tags <- tibble(facet = factor(c("Management", "Growth stage"), levels = c("Management", "Growth stage")),
                 tag = LETTERS[tag_start:(tag_start + 1)])
  ggplot(d, aes(contrast, year_lab)) +
    geom_tile(aes(fill = R2sig), colour = "white", linewidth = 0.9) +
    geom_tile(data = dplyr::filter(d, flag_disp), fill = NA, colour = "black", linewidth = 0.5, linetype = "22") +
    geom_text(aes(label = label, colour = txt_col), size = 4.2, fontface = "bold", show.legend = FALSE) +
    geom_text(data = tags, aes(label = tag), x = -Inf, y = Inf, hjust = 1.5, vjust = -0.3, size = 6.2,
              fontface = "bold", colour = "black", inherit.aes = FALSE) +
    facet_grid2(. ~ facet, scales = "free_x", space = "free_x") +
    scale_fill_gradient(low = "white", high = unname(kc_colors[kc_name]), limits = c(0, gmax),
                        na.value = "#e8e6df", name = expression(bold(R^2)),
                        guide = guide_colourbar(barwidth = unit(0.35, "cm"), barheight = unit(2.2, "cm"),
                                                ticks.colour = "black", frame.colour = "black")) +
    scale_colour_identity() +
    coord_cartesian(clip = "off") +
    labs(title = kc_name, x = NULL, y = NULL) +
    theme_minimal(base_size = 13) +
    theme(plot.title = element_text(face = "bold", colour = "black", size = 14.3, hjust = 0, margin = ggplot2::margin(b = 4)),
          panel.grid = element_blank(),
          axis.text.y = element_text(face = "bold", colour = "black"),
          axis.text.x = if (show_x) element_text(angle = 30, hjust = 1, face = "bold", colour = "black") else element_blank(),
          strip.text.x = if (tag_start == 1) element_text(face = "bold", colour = "black", size = 14.3) else element_blank(),
          legend.title = element_text(face = "bold", colour = "black", size = 11.7),
          legend.text = element_text(colour = "black", size = 10.4),
          panel.spacing.x = unit(8, "pt"),
          plot.margin = ggplot2::margin(4, 4, 4, 22))
}
p_pairwise <- plot_grid(make_block(kc_order[1], 1), make_block(kc_order[2], 3),
                        make_block(kc_order[3], 5), make_block(kc_order[4], 7, show_x = TRUE),
                        ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 1, 1, 1.45))
print(p_pairwise)                                   # Figure 2
save_fig(p_pairwise, "Figure2", w = 14, h = 10)


# ##############################################################################
# SECTION E — NEW: MULTI-FACTOR PERMANOVA (R2 Major 3a; R1 Major 2)
# ##############################################################################
tidy_adonis <- function(res, ...) {
  a <- as.data.frame(res); a$term <- rownames(a)
  a %>% dplyr::filter(!term %in% c("Residual", "Total")) %>%
    transmute(..., term, Df, SumOfSqs = round(SumOfSqs, 3), R2 = round(R2, 3),
              F = round(F, 2), p = `Pr(>F)`)
}
# E1: cross-year, per kingdom (sequence-keyed single rarefaction)
cat("\n=== Multi-factor PERMANOVA, cross-year ===\n")
mf_cross <- bind_rows(lapply(c("Fungi", "Bacteria"), function(k) {
  D <- seq_bc[[k]]$D; md <- seq_bc[[k]]$md; d <- as.dist(D)
  set.seed(42)
  res <- adonis2(d ~ Year + Compartment + Management + Growth_Stage_Description,
                 data = md, permutations = 999, by = "margin")
  tidy_adonis(res, Kingdom = k, n = nrow(md))
}))
# E2: within each kingdom x year (100-iteration mean Bray-Curtis)
cat("=== Multi-factor PERMANOVA, within year ===\n")
mf_within <- bind_rows(lapply(c("Fungi", "Bacteria"), function(k) bind_rows(lapply(years, function(y) {
  md <- droplevels(meta[[paste(k, y)]]); d <- dsub(bray[[paste(k, y)]], rownames(md))
  set.seed(42)
  res <- adonis2(d ~ Compartment * Management * Growth_Stage_Description,
                 data = md, permutations = 999, by = "terms")
  cat("  ", k, y, "n =", nrow(md), "\n")
  tidy_adonis(res, Kingdom = k, Year = y, n = nrow(md))
}))))
write.csv(mf_cross,  file.path(tab_dir, "PERMANOVA_multifactor_crossyear.csv"),  row.names = FALSE)
write.csv(mf_within, file.path(tab_dir, "PERMANOVA_multifactor_withinyear.csv"), row.names = FALSE)
mf_cross$term <- dplyr::recode(mf_cross$term, Growth_Stage_Description = "Growth stage", Year = "Crop year")
save_tab(mf_cross,  "Table2")               # main: one model per kingdom, all years
save_tab(list(Within_year = mf_within, Cross_year = mf_cross), "SupplementalTable19")   # full version: within-year models + the Table 2 model


# ##############################################################################
# REPORT TO PASTE BACK
# ##############################################################################
options(width = 200, max.print = 1e5)
cat("\n#################### REPORT TO PASTE BACK ####################\n")
cat("\n[A1] Alpha: Kruskal-Wallis, Management within year (100-iteration Hill means)\n")
print(all_kw %>% dplyr::filter(Factor == "Management") %>% dplyr::select(Kingdom, Compartment, Year, Hill_number, chi_sq, n, p_formatted, p_signif) %>%
        as.data.frame(), row.names = FALSE)
cat("\n[A2] Alpha: Kruskal-Wallis, Growth stage within year\n")
print(all_kw %>% dplyr::filter(Factor == "Growth_Stage_Description") %>% dplyr::select(Kingdom, Compartment, Year, Hill_number, chi_sq, n, p_formatted, p_signif) %>%
        as.data.frame(), row.names = FALSE)
cat("\n[A3] Alpha: Kruskal-Wallis, Year (overall)\n")
print(all_kw %>% dplyr::filter(Factor == "Year") %>% dplyr::select(Kingdom, Compartment, Hill_number, chi_sq, n, p_formatted) %>%
        as.data.frame(), row.names = FALSE)
cat("\n[B1] Figure 1 Euler counts (sequence-keyed, rarefied 3,000)\n"); print(euler_log, row.names = FALSE)
cat("\n[C1] PERMANOVA + PERMDISP (Supp Tables 4/5 format)\n"); print(final, row.names = FALSE)
cat("\n[D1] Pairwise PERMANOVA (BH across all contrasts; disp_sig = PERMDISP also significant)\n")
print(pw %>% dplyr::filter(!is.na(contrast)) %>% transmute(kingdom, compartment, year, facet, contrast, n,
                                                    R2 = round(R2, 3), p_adj = signif(p_adj, 3), sig, disp_sig) %>%
        as.data.frame(), row.names = FALSE)
cat("\n[E1] Multi-factor PERMANOVA, cross-year (by = margin)\n"); print(mf_cross, row.names = FALSE)
cat("\n[E2] Multi-factor PERMANOVA, within year (by = terms)\n"); print(mf_within, row.names = FALSE)
cat("\n#################### END ####################\n")


###############################################################################
###############################################################################
##  PART D — db-RDA + RANDOM FOREST (SUPP TABLE S2, FIGURE 4, SUPP FIG 11, SUPP TABLES RF1/RF2)
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — RERUN: db-RDA (Supp Table 9) + RANDOM FOREST (Figure 4,
#                Supp Figure 9, Supp Tables 10/11) ON THE NEW CHECKPOINTS
# Bacteria + fungi equally, 2018-2020. Loads rds/ only.
# -----------------------------------------------------------------------------
# PART A — db-RDA: original extract_dbrda_stats() logic (capscale
#   D ~ Management + Growth stage; terms kept only with >= 2 levels of
#   >= 2 samples; anova.cca overall + by term, 999 perms, seed 42; adj R2,
#   CAP1/CAP2 %), within year x compartment. CHANGE: D = 100-iteration mean
#   Bray-Curtis (_bray_iter.rds) instead of one rarefaction.
#
# PART B — RANDOM FOREST, management classification. Same features and
#   model family as submitted: rarefied counts (3,000) -> CLR (zeros = 0.5)
#   -> top 500 most variable ASVs per kingdom -> recursive feature
#   elimination (ranger, permutation importance, original sizes) -> ranger
#   tuned over mtry (sqrt(p), 2 sqrt(p), p/3) x min.node.size (1, 5, 10) x
#   num.trees (500, 1000, 2000), gini. 27 models: 3 years x {bacteria, fungi,
#   combined} x {all, aboveground, belowground}; combined pairs bacterial +
#   fungal libraries by CoOccurence (as submitted).
#   CHANGES (for defensibility):
#   1. NESTED CV. The top-500 filter, RFE and all tuning (incl. num.trees)
#      are redone inside every outer training set, so held-out samples never
#      influence feature choice or settings. Submitted version ran RFE once
#      on all samples, then reported the best tuning-grid CV accuracy.
#   2. TWO CV SCHEMES, both nested, everything else identical:
#      RANDOM  = stratified 5-fold by sample (as submitted), inner 5-fold.
#      BLOCKED = whole plots held out; 4 folds (4 plots per system), each
#                fold = one plot of every system; inner folds also by plot.
#      Management is applied per plot and each plot gives 3 reps x 3 stages
#      (x tissues), so RANDOM lets sister samples of a test plot sit in
#      training. BLOCKED is the reported accuracy; RANDOM - BLOCKED = the
#      inflation from plot identity.
#   3. N_REPEATS repeats of each scheme (new fold / plot groupings per
#      repeat); accuracy = mean (SD) over repeats.
#   4. Plot-level test (BLOCKED): held-out predictions pooled over repeats
#      and majority-voted per plot (ties = wrong); exact binomial test vs
#      chance (1/3) on independent plots.
#   Final model refit on all samples (blocked inner CV for RFE + tuning)
#   supplies importance, per-class importance and the classifier-taxa table.
#   OOB accuracy of that final model kept in the table for reference.
#   Figure code = original section 13 visualisation (sequence-keyed
#   cross-year panels); Supp Fig 9A now = random vs blocked accuracy.
# Caveats: bacteria 2019 aboveground (n = 29) descriptive only.
# OUTPUTS: printed figures; tables/ Supplementary_Table_S2_dbRDA.csv,
#   Supplementary_Table_RF1_ModelPerformance.csv,
#   Supplementary_Table_RF2_ClassifierTaxa.csv; rds/rf_v2/ per-model results
#   (reused on rerun unless FORCE_RF = TRUE).
#
# WHY THIS IS DEFENSIBLE
#   - Management is applied to plots (4 per system); reps, stages and tissues
#     from one plot are not independent. CV must hold out the experimental
#     unit, or the model is scored partly on recognising plots it trained on
#     (blocked CV for structured data: Roberts et al. 2017, Ecography 40:913).
#   - Feature selection and tuning done outside CV bias accuracy upward
#     (Ambroise & McLachlan 2002, PNAS 99:6562; Varma & Simon 2006, BMC
#     Bioinformatics 7:91). Nesting removes this.
#   - Significance is tested on the 12 plots (independent units), not on
#     pseudoreplicated samples.
#   - The random-CV run is kept so the size of the inflation is reported,
#     not hidden; it is small, so the submitted conclusions stand.
#
# FINDINGS (run 2026-11-23; 27/27 RF models; 12 db-RDA strata)
#   db-RDA: overall model, management and stage significant in every
#     kingdom x year x compartment (all p <= 0.011). Adj R2 aboveground
#     0.10-0.28, belowground 0.03-0.11. Weakest: bacteria 2019 aboveground
#     (management p = 0.011, n = 29).
#   RF plot-blocked accuracy (mean of 3 repeats) 55-98%, chance 33%.
#     26/27 models above chance at plot level (binomial p <= 0.019); only
#     bacteria 2019 aboveground is not (55.2%, 7/12 plots, p = 0.066;
#     descriptive only).
#   Mean blocked accuracy: fungi belowground 87.5%, combined belowground
#     90.5%, combined pooled 86.3%; bacteria lowest (72.6-76.5%).
#     Highest single model: fungi 2020 belowground 98.4%.
#   Inflation (random - blocked CV): mean 0.1-4.4 points per kingdom x
#     compartment; largest in small aboveground sets (bacteria 2019 +14.9,
#     combined 2019 +9.2, fungi 2019 +5.7) and bacteria 2018 belowground
#     (+6.1); blocked >= random in 4 models.
#   Combined vs best single kingdom: better in 6/9 strata (pooled all years,
#     aboveground 2018 +7.1, belowground 2018 +1.3 and 2019 +10.0); worse
#     aboveground 2019 (-13.6), aboveground 2020 (-7.1), belowground 2020
#     (-2.4). Combined models use only CoOccurence-matched samples, so
#     smaller n aboveground (29, 170 vs 94, 185 for fungi alone).
#   Fold accuracy as low as 28.9% (bacteria 2020 belowground) -> strong
#     plot-to-plot variation in that stratum.
#   num.trees chosen: 500 in 16 models, 1000 in 6, 2000 in 5 (tuning matters).
#   Classifier-taxa table: 7,821 sequence x management x compartment rows;
#     442 are classifiers in all 3 years.
#   FIGURE LAYOUT: panel A labels shortened ("2018\nSoy"), tile text smaller,
#     row heights increased so panels C-E are not compressed.
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(vegan)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(cowplot)
  library(ranger)
  library(caret)
  library(compositions)
})

filter    <- dplyr::filter
select    <- dplyr::select
summarise <- dplyr::summarise
mutate    <- dplyr::mutate
count     <- dplyr::count

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")
rf_dir   <- file.path(rds_dir, "rf_v2")
dir.create(tab_dir, showWarnings = FALSE); dir.create(rf_dir, showWarnings = FALSE)

FORCE_RF  <- FALSE                                  # TRUE = refit every model
N_REPEATS <- 3                                      # repeats of each CV scheme
NTREE_GRID <- c(500, 1000, 2000)
NTHREADS <- max(1, parallel::detectCores() - 1)     # fixed thread count = reproducible

# ---- original palettes / labels ------------------------------------------------------
management_colors  <- c("Conventional" = "#bd461d", "No-Till" = "#0d3660", "Organic" = "#005b40")
kingdom_colors     <- c("Bacteria" = "#83331D", "Fungi" = "#22569F", "Combined" = "#7A6E3C")
compartment_colors <- c("All Compartments" = "#4A4A4A", "Aboveground" = "#7B5EA7", "Belowground" = "#2E7D7B")
kingdom_labels     <- c("bac" = "Bacterial Microbiome", "fun" = "Fungal Microbiome", "combined" = "Combined Microbiome")
compartment_labels <- c("pooled" = "All Compartments", "aboveground" = "Aboveground", "belowground" = "Belowground")
years        <- c("2018", "2019", "2020")
kingdoms     <- c("bac", "fun", "combined")
compartments <- c("pooled", "aboveground", "belowground")
comp_suffix  <- c("all", "a", "b")
mgmt_levels  <- make.names(c("Conventional", "No-Till", "Organic"))
mgmt_display <- c("Conventional", "No-Till", "Organic")
name_map     <- setNames(mgmt_display, mgmt_levels)
set_code     <- c(Fungi = "fun", Bacteria = "bac")

# ---- load ---------------------------------------------------------------------------
fungi_only <- function(ps) {
  K <- as.character(tax_table(ps)[, "Kingdom"])
  prune_taxa(taxa_names(ps)[!is.na(K) & K == "Fungi"], ps)
}
load_rds <- function(k, y, stage) {
  x <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_", stage, ".rds")))
  if (k == "Fungi" && inherits(x, "phyloseq")) x <- fungi_only(x)
  x
}
rare <- bray <- list()
for (k in names(set_code)) for (y in years) {
  rare[[paste(k, y)]] <- load_rds(k, y, "ps_rare")
  bray[[paste(k, y)]] <- as.matrix(load_rds(k, y, "bray_iter"))
}
smeta <- function(ps) data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
slice_comp <- function(ps, cp) {
  sd <- smeta(ps); ps <- prune_samples(rownames(sd)[as.character(sd$Compartment) == cp], ps)
  prune_taxa(taxa_sums(ps) > 0, ps)
}


# ##############################################################################
# PART A — db-RDA (Supplementary Table 9), 100-iteration mean Bray-Curtis
# ##############################################################################
extract_dbrda_stats <- function(D_full, meta, year, compartment, kingdom) {
  if (nrow(meta) < 10) return(NULL)
  meta$Growth_Stage_Description <- factor(as.character(meta$Growth_Stage_Description),
                                          levels = c("Vegetative", "Inflorescence", "Reproductive"))
  meta$Management <- factor(as.character(meta$Management))
  usable <- function(col) { tb <- table(meta[[col]]); sum(tb >= 2) >= 2 }
  terms <- c()
  if (usable("Management")) terms <- c(terms, "Management")
  if (usable("Growth_Stage_Description")) terms <- c(terms, "Growth_Stage_Description")
  if (!length(terms)) { cat("  skip", kingdom, year, compartment, "- no usable terms\n"); return(NULL) }
  for (t in terms) meta[[t]] <- droplevels(meta[[t]])
  D <- as.dist(D_full[rownames(meta), rownames(meta)])
  fit <- tryCatch(capscale(as.formula(paste("D ~", paste(terms, collapse = " + "))), data = meta),
                  error = function(e) { cat("  capscale failed:", kingdom, year, compartment, "-", conditionMessage(e), "\n"); NULL })
  if (is.null(fit)) return(NULL)
  set.seed(42); ctrl <- how(nperm = 999)
  aov_overall <- anova.cca(fit, permutations = ctrl)
  aov_terms   <- anova.cca(fit, by = "term", permutations = ctrl)
  r2_adj <- RsquareAdj(fit)$adj.r.squared
  eig  <- eigenvals(fit, model = "constrained")
  cap1 <- round(100 * eig[1] / sum(eig), 1)
  cap2 <- if (length(eig) > 1) round(100 * eig[2] / sum(eig), 1) else NA
  term_rows <- rownames(aov_terms)[rownames(aov_terms) != "Residual"]
  crop <- switch(year, "2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
  data.frame(Kingdom = kingdom, Year = year, Crop = crop, Compartment = compartment,
             n = nrow(meta), Term = c("Overall Model", term_rows),
             df = c(aov_overall["Model", "Df"], aov_terms[term_rows, "Df"]),
             F_statistic = round(c(aov_overall["Model", "F"], aov_terms[term_rows, "F"]), 2),
             R2_adj = c(round(r2_adj, 3), rep(NA, length(term_rows))),
             p_value = round(c(aov_overall["Model", "Pr(>F)"], aov_terms[term_rows, "Pr(>F)"]), 3),
             CAP1_pct = cap1, CAP2_pct = cap2, stringsAsFactors = FALSE)
}
cat("\n########## db-RDA ##########\n")
dbrda_table <- bind_rows(lapply(years, function(yr) bind_rows(lapply(c("aboveground", "belowground"), function(cp)
  bind_rows(lapply(c("Fungi", "Bacteria"), function(k) {
    md <- smeta(rare[[paste(k, yr)]]); md <- md[as.character(md$Compartment) == cp, , drop = FALSE]
    cat("db-RDA:", k, yr, cp, "n =", nrow(md), "\n")
    extract_dbrda_stats(bray[[paste(k, yr)]], md, yr, tools::toTitleCase(cp), k)
  }))))))
dbrda_table$Significance <- cut(dbrda_table$p_value, c(-Inf, 0.001, 0.01, 0.05, Inf),
                                labels = c("***", "**", "*", "ns"), right = FALSE)
write.csv(dbrda_table, file.path(tab_dir, "Supplementary_Table_S2_dbRDA.csv"), row.names = FALSE)
save_tab(dbrda_table, "SupplementalTable9")


# ##############################################################################
# PART B — RANDOM FOREST: plot-blocked, nested CV
# ##############################################################################
rangerFuncs <- list(                                    # original, threads added
  summary = defaultSummary,
  fit = function(x, y, first, last, ...) {
    df_tmp <- as.data.frame(x); df_tmp$y <- y
    ranger(y ~ ., data = df_tmp, num.trees = 500, importance = "permutation",
           min.node.size = 5, num.threads = NTHREADS)
  },
  pred = function(object, x) predict(object, data = as.data.frame(x))$predictions,
  rank = function(object, x, y) {
    imp <- object$variable.importance
    data.frame(var = names(imp), Overall = as.numeric(imp), row.names = names(imp))
  },
  selectSize = pickSizeBest,
  selectVar  = pickVars)

get_clr_matrix <- function(ps) {
  otu <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) otu <- t(otu)
  otu <- matrix(as.numeric(otu), nrow = nrow(otu), dimnames = dimnames(otu))
  otu[otu == 0] <- 0.5
  as.matrix(compositions::clr(otu))
}
prefix_taxa    <- function(mat, prefix) { colnames(mat) <- paste0(prefix, "_", colnames(mat)); mat }
filter_top_var <- function(mat, top_n = 500) {
  v <- apply(mat, 2, var); mat[, order(v, decreasing = TRUE)[seq_len(min(top_n, ncol(mat)))], drop = FALSE]
}
plot_id <- function(sd) {                               # physical plot, e.g. "T1R3"
  p <- sub(".*?(T[1-4]R[0-9]+).*", "\\1", as.character(sd$Plots))
  p[!grepl("^T[1-4]R[0-9]+$", p)] <- NA
  p
}
get_ps_objects <- function(yr, cs) {
  b <- rare[[paste("Bacteria", yr)]]; f <- rare[[paste("Fungi", yr)]]
  if (cs != "all") { cp <- c(a = "aboveground", b = "belowground")[[cs]]; b <- slice_comp(b, cp); f <- slice_comp(f, cp) }
  list(ps_bac = b, ps_fun = f)
}

# features (CLR, all ASVs) + label + plot; top-500 filter is applied later, inside folds
build_feature_df <- function(ps_bac = NULL, ps_fun = NULL, kingdom = "combined") {
  one <- function(ps, prefix) {
    X <- prefix_taxa(get_clr_matrix(ps), prefix); sd <- smeta(ps)[rownames(X), ]
    list(X = X, y = factor(make.names(as.character(sd$Management)), levels = mgmt_levels), plot = plot_id(sd))
  }
  if (kingdom == "bac") out <- one(ps_bac, "bac")
  else if (kingdom == "fun") out <- one(ps_fun, "fun")
  else {
    sb <- smeta(ps_bac); sf <- smeta(ps_fun)
    if (!"CoOccurence" %in% names(sb) || !"CoOccurence" %in% names(sf)) stop("CoOccurence column missing")
    sb$sample_name_bac <- rownames(sb); sf$sample_name_fun <- rownames(sf)
    sb <- sb[!is.na(sb$CoOccurence) & sb$CoOccurence != "", ]
    sf <- sf[!is.na(sf$CoOccurence) & sf$CoOccurence != "", ]
    matched <- inner_join(sb[, c("sample_name_bac", "CoOccurence", "Management", "Plots")],
                          sf[, c("sample_name_fun", "CoOccurence")], by = "CoOccurence") %>%
      distinct(CoOccurence, .keep_all = TRUE)
    if (!nrow(matched)) stop("No shared CoOccurence values")
    cat("  Matched", nrow(matched), "sample pairs via CoOccurence\n")
    Xb <- prefix_taxa(get_clr_matrix(ps_bac), "bac")[matched$sample_name_bac, , drop = FALSE]
    Xf <- prefix_taxa(get_clr_matrix(ps_fun), "fun")[matched$sample_name_fun, , drop = FALSE]
    rownames(Xb) <- rownames(Xf) <- matched$CoOccurence
    out <- list(X = cbind(Xb, Xf), Xb = Xb, Xf = Xf,
                y = factor(make.names(as.character(matched$Management)), levels = mgmt_levels),
                plot = plot_id(matched))
  }
  keep <- !is.na(out$y) & !is.na(out$plot)
  out$X <- out$X[keep, , drop = FALSE]; out$y <- out$y[keep]; out$plot <- out$plot[keep]
  if (!is.null(out$Xb)) { out$Xb <- out$Xb[keep, , drop = FALSE]; out$Xf <- out$Xf[keep, , drop = FALSE] }
  out
}
# top-500 per kingdom (combined = 500 bacterial + 500 fungal, as submitted), fitted on given rows
select_top <- function(fd, rows) {
  if (is.null(fd$Xb)) colnames(filter_top_var(fd$X[rows, , drop = FALSE]))
  else c(colnames(filter_top_var(fd$Xb[rows, , drop = FALSE])), colnames(filter_top_var(fd$Xf[rows, , drop = FALSE])))
}

# balanced plot folds: each fold holds one plot of every management system
make_plot_folds <- function(y, plot, k = NULL, seed = NULL) {
  pm <- unique(data.frame(plot = plot, y = as.character(y), stringsAsFactors = FALSE))
  if (any(duplicated(pm$plot))) stop("a plot has more than one management label")
  per <- split(sort(pm$plot), pm$y[match(sort(pm$plot), pm$plot)])
  if (!is.null(seed)) { set.seed(seed); per <- lapply(per, function(p) p[sample.int(length(p))]) }  # new plot groupings
  if (is.null(k)) k <- min(lengths(per))
  fold_of <- unlist(unname(lapply(per, function(p) setNames(((seq_along(p) - 1) %% k) + 1, p))))
  unname(fold_of[plot])
}
make_random_folds <- function(y, k = 5, seed = 42) {          # stratified, by sample
  set.seed(seed); fl <- caret::createFolds(y, k = k); f <- integer(length(y))
  for (i in seq_along(fl)) f[fl[[i]]] <- i
  f
}
idx_from_folds <- function(f) {
  u <- sort(unique(f))
  list(index = lapply(setNames(u, paste0("Fold", u)), function(i) which(f != i)),
       indexOut = lapply(setNames(u, paste0("Fold", u)), function(i) which(f == i)))
}

# one full pipeline fit on a training set: top-500 -> RFE -> tuning (mtry, node size, trees) -> ranger
# scheme decides the INNER folds: "blocked" = by plot, "random" = stratified 5-fold by sample
fit_pipeline <- function(fd, rows, scheme = "blocked", seed = 42, importance = "none") {
  vars0 <- select_top(fd, rows)
  df <- as.data.frame(fd$X[rows, vars0, drop = FALSE]); y <- droplevels(fd$y[rows])
  inner <- if (scheme == "blocked") make_plot_folds(y, fd$plot[rows]) else make_random_folds(y, 5, seed)
  if (length(unique(inner)) < 2) stop("fewer than 2 inner folds")
  ix <- idx_from_folds(inner)
  n_feat <- ncol(df)
  sizes  <- unique(round(exp(seq(log(10), log(n_feat), length.out = 8))))
  sizes  <- sort(sizes[sizes <= n_feat], decreasing = TRUE)
  set.seed(seed)
  rfe_res <- rfe(x = df, y = y, sizes = sizes,
                 rfeControl = rfeControl(functions = rangerFuncs, index = ix$index, indexOut = ix$indexOut,
                                         allowParallel = FALSE))
  vars <- predictors(rfe_res); p <- length(vars)
  grid <- expand.grid(mtry = unique(pmax(1, c(floor(sqrt(p)), floor(sqrt(p) * 2), floor(p / 3)))),
                      min.node.size = c(1, 5, 10), splitrule = "gini")
  d2 <- df[, vars, drop = FALSE]; d2$Management <- y
  best <- NULL; best_acc <- -Inf; best_nt <- NA
  for (nt in NTREE_GRID) {                                    # trees tuned on INNER folds only
    set.seed(seed)
    tr <- tryCatch(train(Management ~ ., data = d2, method = "ranger", metric = "Accuracy", tuneGrid = grid,
                         trControl = trainControl(index = ix$index, indexOut = ix$indexOut, allowParallel = FALSE),
                         num.trees = nt, num.threads = NTHREADS), error = function(e) NULL)
    if (is.null(tr)) next
    a <- max(tr$results$Accuracy, na.rm = TRUE)
    if (a > best_acc) { best_acc <- a; best <- tr; best_nt <- nt }
  }
  if (is.null(best)) stop("all num.trees settings failed")
  set.seed(seed)
  m <- ranger(Management ~ ., data = d2, num.trees = best_nt, mtry = best$bestTune$mtry,
              min.node.size = best$bestTune$min.node.size, importance = importance, num.threads = NTHREADS)
  list(model = m, vars = vars, bestTune = best$bestTune, ntrees = best_nt, df_final = d2, inner_acc = best_acc)
}

# outer CV for one scheme x one repeat -> held-out predictions
outer_cv <- function(fd, scheme, rep_i, seed = 42) {
  y <- fd$y
  outer <- if (scheme == "blocked") make_plot_folds(y, fd$plot, seed = if (rep_i == 1) NULL else seed + rep_i)
           else make_random_folds(y, 5, seed + rep_i)
  pred <- factor(rep(NA, length(y)), levels = mgmt_levels); fold_acc <- c()
  for (f in sort(unique(outer))) {
    tr <- which(outer != f); te <- which(outer == f)
    fit <- fit_pipeline(fd, tr, scheme, seed)
    pred[te] <- predict(fit$model, data = as.data.frame(fd$X[te, fit$vars, drop = FALSE]))$predictions
    fold_acc <- c(fold_acc, mean(pred[te] == y[te]))
  }
  cat(sprintf("    %-7s repeat %d: %d folds, accuracy %.1f%% (folds %.0f-%.0f%%)\n", scheme, rep_i,
              length(unique(outer)), 100 * mean(pred == y), 100 * min(fold_acc), 100 * max(fold_acc)))
  list(pred = pred, fold_acc = fold_acc)
}

run_model <- function(fd, seed = 42) {
  y <- fd$y
  bal <- function(pred) mean(sapply(levels(y), function(l) mean(pred[y == l] == l)), na.rm = TRUE)
  cv <- list()
  for (scheme in c("blocked", "random")) cv[[scheme]] <- lapply(seq_len(N_REPEATS), function(r) outer_cv(fd, scheme, r, seed))
  acc_of <- function(sch) sapply(cv[[sch]], function(o) mean(o$pred == y))
  bacc_of <- function(sch) sapply(cv[[sch]], function(o) bal(o$pred))
  # plot-level majority vote over all blocked repeats (ties count as wrong)
  pred_all <- do.call(cbind, lapply(cv$blocked, function(o) as.character(o$pred)))
  pl <- tapply(seq_along(y), fd$plot, function(i) {
    tb <- table(pred_all[i, ]); top <- names(tb)[tb == max(tb)]
    length(top) == 1 && top == as.character(y[i][1])
  })
  bt <- binom.test(sum(pl), length(pl), p = 1/3, alternative = "greater")
  conf <- as.data.frame(table(Actual = factor(rep(name_map[as.character(y)], N_REPEATS), levels = mgmt_display),
                              Predicted = factor(name_map[as.vector(pred_all)], levels = mgmt_display)))
  conf$prop <- ave(conf$Freq, conf$Actual, FUN = function(x) x / sum(x)); conf$n <- conf$Freq; conf$Freq <- NULL
  cat("    final fit on all samples...\n")
  full <- fit_pipeline(fd, seq_along(y), "blocked", seed, importance = "permutation")
  fold_b <- unlist(lapply(cv$blocked, `[[`, "fold_acc"))
  list(model_cv = list(bestTune = full$bestTune, results = data.frame(Accuracy = mean(acc_of("blocked")))),
       model_ranger = full$model, conf_df = conf,
       imp_df = data.frame(ASV = names(full$model$variable.importance),
                           Importance = as.numeric(full$model$variable.importance), stringsAsFactors = FALSE),
       cv_accuracy = mean(acc_of("blocked")), cv_accuracy_sd = sd(acc_of("blocked")),
       balanced_accuracy = mean(bacc_of("blocked")), fold_acc = fold_b,
       random_accuracy = mean(acc_of("random")), random_accuracy_sd = sd(acc_of("random")),
       random_balanced = mean(bacc_of("random")),
       plots_correct = sum(pl), plots_total = length(pl), plot_binom_p = bt$p.value,
       oob_accuracy = 1 - full$model$prediction.error, best_ntrees = full$ntrees,
       n_samples = length(y), n_features_initial = length(select_top(fd, seq_along(y))),
       df_final = full$df_final)
}

cat("\n########## RANDOM FOREST: 27 models, nested CV, blocked + random, x", N_REPEATS, "repeats ##########\n")
all_results <- list(); all_df_final <- list()
for (yr in years) for (ci in seq_along(compartments)) {
  cs <- comp_suffix[ci]; ps_objs <- get_ps_objects(yr, cs)
  for (kg in kingdoms) {
    model_id <- paste0(yr, "_", cs, "_", kg); f_rds <- file.path(rf_dir, paste0("rf_", model_id, ".rds"))
    cat("\n=== RF:", yr, "|", compartments[ci], "|", kg, "===\n")
    if (file.exists(f_rds) && !FORCE_RF) {
      res <- readRDS(f_rds); cat("  loaded saved result\n")
    } else {
      fd <- tryCatch(build_feature_df(if (kg %in% c("bac", "combined")) ps_objs$ps_bac,
                                      if (kg %in% c("fun", "combined")) ps_objs$ps_fun, kg),
                     error = function(e) { cat("  ERROR building features:", conditionMessage(e), "\n"); NULL })
      if (is.null(fd) || length(fd$y) < 10) { cat("  Skipping — insufficient samples\n"); next }
      cat("  Samples =", length(fd$y), "| plots =", length(unique(fd$plot)), "\n"); print(table(fd$y))
      res <- tryCatch(run_model(fd), error = function(e) { cat("  ERROR in RF:", conditionMessage(e), "\n"); NULL })
      if (is.null(res)) next
      saveRDS(res, f_rds)
    }
    cat(sprintf("  BLOCKED %.1f%% (SD %.1f) | RANDOM %.1f%% (SD %.1f) | plots correct %d/%d (p = %.3g) | OOB %.1f%%\n",
                100 * res$cv_accuracy, 100 * res$cv_accuracy_sd, 100 * res$random_accuracy, 100 * res$random_accuracy_sd,
                res$plots_correct, res$plots_total, res$plot_binom_p, 100 * res$oob_accuracy))
    all_results[[model_id]] <- res; all_df_final[[model_id]] <- res$df_final
  }
}

parts_of <- function(mid) strsplit(mid, "_")[[1]]
summary_df <- data.frame(
  Model = names(all_results),
  Year = sapply(names(all_results), function(m) parts_of(m)[1]),
  Compartment = sapply(names(all_results), function(m) compartment_labels[compartments[comp_suffix == parts_of(m)[2]]]),
  Kingdom = sapply(names(all_results), function(m) parts_of(m)[3]),
  n_samples = sapply(all_results, `[[`, "n_samples"),
  N_features_initial = sapply(all_results, `[[`, "n_features_initial"),
  N_features_rfe = sapply(all_df_final, function(d) ncol(d) - 1),
  Accuracy = sapply(all_results, function(r) round(100 * r$cv_accuracy, 1)),
  Accuracy_sd = sapply(all_results, function(r) round(100 * r$cv_accuracy_sd, 1)),
  Random_accuracy = sapply(all_results, function(r) round(100 * r$random_accuracy, 1)),
  Random_sd = sapply(all_results, function(r) round(100 * r$random_accuracy_sd, 1)),
  Inflation = sapply(all_results, function(r) round(100 * (r$random_accuracy - r$cv_accuracy), 1)),
  Balanced_accuracy = sapply(all_results, function(r) round(100 * r$balanced_accuracy, 1)),
  Fold_min = sapply(all_results, function(r) round(100 * min(r$fold_acc), 1)),
  Fold_max = sapply(all_results, function(r) round(100 * max(r$fold_acc), 1)),
  Plots_correct = sapply(all_results, `[[`, "plots_correct"),
  Plots_total = sapply(all_results, `[[`, "plots_total"),
  Plot_binom_p = sapply(all_results, function(r) signif(r$plot_binom_p, 3)),
  OOB_accuracy = sapply(all_results, function(r) round(100 * r$oob_accuracy, 1)),
  Best_ntrees = sapply(all_results, `[[`, "best_ntrees"),
  Best_mtry = sapply(all_results, function(r) r$model_cv$bestTune$mtry),
  Best_nodesize = sapply(all_results, function(r) r$model_cv$bestTune$min.node.size),
  row.names = NULL, stringsAsFactors = FALSE)
saveRDS(summary_df, file.path(rf_dir, "rf_summary_table.rds"))


# ##############################################################################
# PART C — RF FIGURES + TABLES (original section 13 visualisation)
# ##############################################################################
get_perclass_importance <- function(df, seed = 42, best_mtry = NULL, best_nodesize = 5, best_ntrees = 1000) {
  if (is.null(best_mtry)) best_mtry <- floor(sqrt(ncol(df) - 1))
  bind_rows(lapply(levels(droplevels(df$Management)), function(cls) {
    df_bin <- df
    df_bin$Management <- factor(ifelse(df$Management == cls, "target", "other"), levels = c("target", "other"))
    set.seed(seed)
    m <- ranger(Management ~ ., data = df_bin, num.trees = best_ntrees, mtry = best_mtry,
                min.node.size = best_nodesize, importance = "permutation", num.threads = NTHREADS)
    data.frame(ASV = names(m$variable.importance), Importance = as.numeric(m$variable.importance),
               Management = name_map[cls], stringsAsFactors = FALSE)
  }))
}
make_tax_labels <- function(ps, prefix) {
  if (is.null(ps)) return(NULL)
  tax <- as.data.frame(tax_table(ps)); tax$ASV <- paste0(prefix, "_", rownames(tax))
  ktag <- ifelse(prefix == "bac", "[B] ", ifelse(prefix == "fun", "[F] ", ""))
  clean <- function(x) {
    x <- sub("_[0-9.]+$", "", x); x <- gsub("_", " ", x); x[is.na(x) | x == ""] <- NA
    bad <- grepl("Triticum|Bromus|Zea mays|eukaryote|archaeote|Mitochondria|Chloroplast|uncultured|unidentified|metagenome",
                 x, ignore.case = TRUE)
    x[bad] <- NA; x
  }
  get_rank <- function(rank) if (rank %in% colnames(tax)) clean(tax[[rank]]) else rep(NA, nrow(tax))
  best <- coalesce(get_rank("Genus"), get_rank("Family"), get_rank("Order"), get_rank("Class"), get_rank("Phylum"))
  tax$label <- ifelse(!is.na(best), paste0(ktag, best, " (", rownames(tax), ")"), paste0(ktag, rownames(tax)))
  tax[, c("ASV", "label")]
}
get_imp <- function(model_id) {
  result <- all_results[[model_id]]; df_final <- all_df_final[[model_id]]
  p <- parts_of(model_id); yr <- p[1]; cs <- p[2]; kg <- p[3]
  ps_objs <- get_ps_objects(yr, cs)
  imp <- get_perclass_importance(df_final, seed = 42, best_mtry = result$model_cv$bestTune$mtry,
                                 best_nodesize = result$model_cv$bestTune$min.node.size,
                                 best_ntrees = result$best_ntrees)
  tax_labels <- if (kg == "bac") make_tax_labels(ps_objs$ps_bac, "bac")
  else if (kg == "fun") make_tax_labels(ps_objs$ps_fun, "fun")
  else rbind(make_tax_labels(ps_objs$ps_bac, "bac"), make_tax_labels(ps_objs$ps_fun, "fun"))
  imp <- left_join(imp, tax_labels, by = "ASV")
  imp$label <- ifelse(is.na(imp$label), imp$ASV, imp$label)
  imp$Year <- yr; imp$Compartment <- compartment_labels[compartments[comp_suffix == cs]]
  imp$Kingdom <- kingdom_labels[kg]; imp$model_id <- model_id
  imp
}
cat("\nBuilding master importance table...\n")
imp_all <- bind_rows(lapply(names(all_results), function(mid) {
  cat("  ", mid, "\n"); tryCatch(get_imp(mid), error = function(e) { cat("  ERROR:", e$message, "\n"); NULL })
}))
attach_sequence <- function(imp_df) {
  one <- function(asv, yr, cs) {
    ps_objs <- get_ps_objects(yr, cs)
    if (startsWith(asv, "bac_")) { ps <- ps_objs$ps_bac; id <- sub("^bac_", "", asv) }
    else if (startsWith(asv, "fun_")) { ps <- ps_objs$ps_fun; id <- sub("^fun_", "", asv) }
    else return(NA_character_)
    rs <- tryCatch(refseq(ps), error = function(e) NULL)
    if (is.null(rs) || !id %in% names(rs)) return(NA_character_)
    toupper(substr(as.character(rs[id]), 1, 180))          # 180 bp key (all runs)
  }
  cs_of <- setNames(comp_suffix, compartment_labels[compartments])
  imp_df$Sequence <- mapply(one, imp_df$ASV, imp_df$Year, cs_of[as.character(imp_df$Compartment)], USE.NAMES = FALSE)
  imp_df
}
imp_all <- attach_sequence(imp_all)

rf_theme <- theme_classic(base_size = 13) +
  theme(strip.text = element_text(face = "bold", size = 11.7, color = "black"),
        strip.background = element_rect(fill = "grey92", color = NA),
        axis.text = element_text(face = "bold", color = "black"),
        axis.text.y = element_text(size = 7.8), axis.text.x = element_text(size = 10.4),
        plot.title = element_text(face = "bold", size = 16.9, hjust = 0.5),
        plot.subtitle = element_text(size = 11.7, hjust = 0.5, color = "grey40"),
        legend.position = "right", panel.spacing = unit(0.5, "lines"))
heatmap_df <- summary_df %>% dplyr::mutate(
  Kingdom = factor(Kingdom, levels = c("bac", "fun", "combined"), labels = c("Bacteria", "Fungi", "Combined")),
  Year_label = factor(Year, levels = years, labels = c("2018\nSoy", "2019\nWheat", "2020\nMaize")),
  Compartment = factor(Compartment, levels = c("All Compartments", "Aboveground", "Belowground")))
oob_df <- heatmap_df %>% transmute(Model, Year, Compartment, Kingdom, CV_accuracy = Accuracy, Random_accuracy)
acc_gain <- heatmap_df %>% dplyr::select(Year, Compartment, Kingdom, Accuracy) %>%
  pivot_wider(names_from = Kingdom, values_from = Accuracy) %>%
  dplyr::mutate(Best_single = pmax(Bacteria, Fungi, na.rm = TRUE), Gain_combined = Combined - Best_single) %>%
  dplyr::filter(!is.na(Gain_combined))
acc_ab <- heatmap_df %>% dplyr::filter(Compartment %in% c("Aboveground", "Belowground")) %>%
  dplyr::select(Year, Kingdom, Compartment, Accuracy) %>% pivot_wider(names_from = Compartment, values_from = Accuracy)

p_accuracy <- ggplot(heatmap_df, aes(x = Year_label, y = Kingdom, fill = Accuracy)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = paste0(round(Accuracy), "%"), color = Accuracy > 75), size = 4, fontface = "bold") +
  scale_color_manual(values = c("black", "white"), guide = "none") +
  scale_fill_gradient(low = "#f5f1e8", high = "#4c4184", limits = c(0, 100), name = "CV Accuracy (%)") +
  facet_wrap(~ Compartment, ncol = 3) +
  labs(title = "Random Forest Classification Accuracy",
       subtitle = "Management prediction from microbiome composition, plot-blocked nested CV (whole plots held out), mean of repeats",
       x = NULL, y = NULL) +
  theme_classic(base_size = 16) +
  theme(strip.text = element_text(face = "bold", size = 15.6, color = "black"),
        strip.background = element_rect(fill = "grey92", color = NA),
        axis.text = element_text(face = "bold", color = "black", size = 14.3),
        axis.text.x = element_text(lineheight = 0.9),
        plot.title = element_text(face = "bold", size = 18.2, hjust = 0.5),
        plot.subtitle = element_text(size = 13, hjust = 0.5, color = "grey40"),
        legend.position = "right", panel.spacing = unit(1, "lines"))
perclass_acc <- bind_rows(lapply(names(all_results), function(mid) {
  r <- all_results[[mid]]; p <- parts_of(mid)
  r$conf_df %>% group_by(Actual) %>% dplyr::mutate(Recall = n / sum(n)) %>%
    dplyr::filter(Actual == Predicted) %>% dplyr::select(Actual, Recall) %>%
    dplyr::mutate(Year = p[1], Compartment = compartment_labels[compartments[comp_suffix == p[2]]],
           Kingdom = kingdom_labels[p[3]], model_id = mid)
}))
p_perclass <- perclass_acc %>%
  dplyr::mutate(Kingdom = factor(Kingdom, levels = kingdom_labels),
         Compartment = factor(Compartment, levels = c("All Compartments", "Aboveground", "Belowground")),
         Year_label = paste0(Year, "\n", case_when(Year == "2018" ~ "Soy", Year == "2019" ~ "Wheat", Year == "2020" ~ "Maize"))) %>%
  ggplot(aes(x = Year_label, y = Recall, fill = Actual)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_hline(yintercept = 0.33, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  scale_fill_manual(values = management_colors, name = "Management") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  facet_grid(Compartment ~ Kingdom) +
  labs(title = "Per-Class Recall by Model", subtitle = "Dashed line = random chance (0.33)", x = NULL, y = "Recall") +
  rf_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 9.1))
make_consistent <- function(comp_filter) {
  imp_all %>%
    dplyr::filter(Kingdom != "Combined Microbiome", Compartment == comp_filter, Importance > 0, !is.na(Sequence)) %>%
    group_by(Sequence, Management, Kingdom) %>%
    dplyr::summarise(mean_importance = mean(Importance, na.rm = TRUE), n_years = n_distinct(Year),
              taxon = sub(" \\([^)]*\\)$", "", label[which.max(Importance)]), .groups = "drop") %>%
    dplyr::filter(n_years >= 2) %>%
    group_by(Management, Kingdom) %>% slice_max(mean_importance, n = 10) %>% ungroup() %>%
    dplyr::mutate(taxon = factor(taxon, levels = unique(taxon[order(mean_importance)])),
           Kingdom = factor(Kingdom, levels = c("Bacterial Microbiome", "Fungal Microbiome")),
           Years = factor(n_years, levels = c(2, 3), labels = c("2 years", "3 years"))) %>%
    ggplot(aes(x = mean_importance, y = taxon, color = Management)) +
    geom_segment(aes(x = 0, xend = mean_importance, y = taxon, yend = taxon), linewidth = 0.7, alpha = 0.6) +
    geom_point(aes(size = Years), alpha = 0.9) +
    scale_color_manual(values = management_colors) +
    scale_size_manual(values = c("2 years" = 2.5, "3 years" = 5), drop = FALSE, name = "Consistency") +
    facet_grid(Kingdom ~ Management, scales = "free") +
    labs(title = paste0("Cross-Year Consistent Features (by sequence), ", comp_filter),
         subtitle = "Top 10 organisms with positive importance in >=2 years",
         x = "Mean Permutation Importance", y = NULL) + rf_theme
}
p_consistent_above <- make_consistent("Aboveground")
p_consistent_below <- make_consistent("Belowground")
persistence_df <- imp_all %>%
  dplyr::filter(Kingdom != "Combined Microbiome", Importance > 0, !is.na(Sequence)) %>%
  group_by(Sequence, Management, Kingdom, Compartment) %>% dplyr::summarise(n_years = n_distinct(Year), .groups = "drop") %>%
  dplyr::mutate(Persistence = factor(c("1 year", "2 years", "3 years")[n_years], levels = c("1 year", "2 years", "3 years")),
         Kingdom = factor(Kingdom, levels = c("Bacterial Microbiome", "Fungal Microbiome")),
         Compartment = factor(Compartment, levels = c("All Compartments", "Aboveground", "Belowground")))
p_persistence <- persistence_df %>% dplyr::filter(as.character(Compartment) != "All Compartments") %>%
  group_by(Kingdom, Compartment, Management, Persistence) %>% dplyr::summarise(n = n(), .groups = "drop") %>%
  ggplot(aes(x = Management, y = n, fill = Persistence)) +
  geom_col(position = "stack", width = 0.7) +
  scale_fill_manual(values = c("1 year" = "#f5f1e8", "2 years" = "#7A6E3C", "3 years" = "tomato4"), name = "Years as\nclassifier") +
  facet_grid(Compartment ~ Kingdom) +
  labs(title = "Classifier Taxa Persistence Across Crop Rotation (by sequence)",
       subtitle = "Number of organisms with positive importance in 1, 2, or 3 years", x = NULL, y = "Number of taxa") +
  rf_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))
p_kingdom_contrib <- imp_all %>% dplyr::filter(Kingdom == "Combined Microbiome", Importance > 0) %>%
  dplyr::mutate(kingdom_type = ifelse(grepl("^bac_", ASV), "Bacteria", "Fungi")) %>%
  group_by(Year, Compartment, Management, kingdom_type) %>% dplyr::summarise(total_importance = sum(Importance), .groups = "drop") %>%
  group_by(Year, Compartment, Management) %>% dplyr::mutate(pct = 100 * total_importance / sum(total_importance)) %>% ungroup() %>%
  dplyr::mutate(Compartment = factor(Compartment, levels = c("All Compartments", "Aboveground", "Belowground"))) %>%
  ggplot(aes(x = Management, y = pct, fill = kingdom_type)) +
  geom_col(position = "stack", width = 0.7) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  scale_fill_manual(values = c("Bacteria" = "#83331D", "Fungi" = "#22569F"), name = "Kingdom") +
  facet_grid(Compartment ~ Year) +
  labs(title = "Kingdom Contribution to Combined Model Importance",
       subtitle = "% of total permutation importance from each kingdom", x = NULL, y = "% Total Importance") +
  rf_theme + theme(axis.text.x = element_text(angle = 30, hjust = 1))
p_oob <- ggplot(oob_df, aes(x = CV_accuracy, y = Random_accuracy, color = Kingdom)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(aes(shape = Compartment), size = 3, alpha = 0.85) +
  scale_color_manual(values = kingdom_colors) +
  scale_shape_manual(values = c("All Compartments" = 16, "Aboveground" = 17, "Belowground" = 15)) +
  labs(title = "Random vs Plot-Blocked CV Accuracy (both nested)",
       subtitle = "Points above dashed line = accuracy inflated when plots are not held out",
       x = "Plot-blocked CV Accuracy (%)", y = "Random 5-fold CV Accuracy (%)") + rf_theme
p_ab_accuracy <- ggplot(acc_ab, aes(x = Aboveground, y = Belowground, color = Kingdom)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
  geom_point(aes(shape = Year), size = 4, alpha = 0.9) +
  scale_color_manual(values = kingdom_colors) +
  scale_shape_manual(values = c("2018" = 16, "2019" = 17, "2020" = 15)) +
  labs(title = "Aboveground vs Belowground Classification Accuracy",
       subtitle = "Points above dashed line = belowground more classifiable",
       x = "Aboveground CV Accuracy (%)", y = "Belowground CV Accuracy (%)") + rf_theme
p_gain <- ggplot(acc_gain, aes(x = Year, y = Gain_combined, fill = Compartment)) +
  geom_col(position = "dodge", width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  scale_fill_manual(values = compartment_colors) +
  labs(title = "Combined Model Accuracy Gain over Best Single-Kingdom",
       subtitle = "Positive = combined outperforms best single-kingdom model", x = NULL, y = "Accuracy Gain (%)") + rf_theme

table_rf1 <- heatmap_df %>%
  dplyr::mutate(Overfit_Delta = OOB_accuracy - Accuracy,
         Crop = case_when(Year == "2018" ~ "Soybean", Year == "2019" ~ "Wheat", Year == "2020" ~ "Maize")) %>%
  dplyr::select(Year, Crop, Compartment, Kingdom, n_samples, Blocked_CV_Accuracy = Accuracy, Blocked_SD = Accuracy_sd,
         Balanced_accuracy, Random_CV_Accuracy = Random_accuracy, Random_SD = Random_sd, Inflation,
         Fold_min, Fold_max, Plots_correct, Plots_total, Plot_binom_p, OOB_Accuracy = OOB_accuracy, Overfit_Delta,
         N_features_initial, N_features_RFE = N_features_rfe, Best_ntrees, Best_mtry, Best_nodesize) %>%
  dplyr::arrange(Year, Compartment, Kingdom)
write.csv(table_rf1, file.path(tab_dir, "Supplementary_Table_RF1_ModelPerformance.csv"), row.names = FALSE)
save_tab(table_rf1, "SupplementalTable10")
table_rf2 <- imp_all %>%
  dplyr::filter(Kingdom != "Combined Microbiome", Importance > 0, !is.na(Sequence)) %>%
  group_by(Sequence, Management, Kingdom, Compartment) %>%
  dplyr::summarise(Taxonomy = sub(" \\([^)]*\\)$", "", label[which.max(Importance)]),
            Representative_ASV = ASV[which.max(Importance)],
            Mean_Importance = round(mean(Importance, na.rm = TRUE), 6),
            Max_Importance = round(max(Importance, na.rm = TRUE), 6),
            N_years = n_distinct(Year), Years_present = paste(sort(unique(Year)), collapse = ", "), .groups = "drop") %>%
  dplyr::mutate(Persistence = case_when(N_years == 3 ~ "3 years - full rotation", N_years == 2 ~ "2 years - partial",
                                 N_years == 1 ~ "1 year - specific"),
         Kingdom = factor(Kingdom, levels = c("Bacterial Microbiome", "Fungal Microbiome")),
         Compartment = factor(Compartment, levels = c("All Compartments", "Aboveground", "Belowground"))) %>%
  dplyr::arrange(Kingdom, Compartment, Management, dplyr::desc(N_years), dplyr::desc(Mean_Importance)) %>%
  dplyr::select(Kingdom, Compartment, Management, Taxonomy, Representative_ASV, Persistence, N_years,
         Years_present, Mean_Importance, Max_Importance, Sequence)
write.csv(table_rf2, file.path(tab_dir, "Supplementary_Table_RF2_ClassifierTaxa.csv"), row.names = FALSE)

fig4 <- plot_grid(
  plot_grid(p_accuracy, p_perclass, ncol = 2, rel_widths = c(1, 1.2), labels = c("A", "B"), label_size = 14, label_fontface = "bold"),
  plot_grid(p_consistent_above, p_consistent_below, ncol = 2, labels = c("C", "D"), label_size = 14, label_fontface = "bold"),
  plot_grid(p_kingdom_contrib, ncol = 1, labels = "E", label_size = 14, label_fontface = "bold"),
  ncol = 1, rel_heights = c(1, 1.8, 1.3))
fig4_sup <- plot_grid(
  plot_grid(p_oob, p_ab_accuracy, ncol = 2, labels = c("A", "B"), label_size = 14, label_fontface = "bold"),
  plot_grid(p_gain, p_persistence, ncol = 2, rel_widths = c(0.8, 1.2), labels = c("C", "D"), label_size = 14, label_fontface = "bold"),
  ncol = 1, rel_heights = c(1, 1.2))
print(fig4)          # Figure 4
print(fig4_sup)      # Supplementary Figure 9
save_fig(fig4,     "Figure4", w = 20, h = 20)   # submitted shape (square)
save_fig(fig4_sup, "SupplementalFigure11", w = 18, h = 14)


# ##############################################################################
# REPORT TO PASTE BACK
# ##############################################################################
options(width = 220, max.print = 1e5)
cat("\n#################### REPORT TO PASTE BACK ####################\n")
cat("\n[R1] db-RDA (100-iteration mean Bray-Curtis)\n"); print(dbrda_table, row.names = FALSE)
cat("\n[R2] Random forest, nested CV: BLOCKED (reported) vs RANDOM (chance = 33.3%)\n")
print(summary_df %>% dplyr::select(Model, n_samples, N_features_rfe, Accuracy, Accuracy_sd, Random_accuracy, Random_sd,
                            Inflation, Balanced_accuracy, Fold_min, Fold_max, Plots_correct, Plots_total,
                            Plot_binom_p, OOB_accuracy, Best_ntrees), row.names = FALSE)
cat("\n[R3] Mean accuracy by kingdom x compartment\n")
print(heatmap_df %>% group_by(Kingdom, Compartment) %>%
        dplyr::summarise(blocked = round(mean(Accuracy), 1), random = round(mean(Random_accuracy), 1),
                  inflation = round(mean(Inflation), 1), .groups = "drop") %>%
        as.data.frame(), row.names = FALSE)
cat("\n[R4] Classifier taxa table rows:", nrow(table_rf2), "| persistent 3 years:", sum(table_rf2$N_years == 3), "\n")
cat("\n#################### END ####################\n")


###############################################################################
###############################################################################
##  PART E — BRIDGE: ORIGINAL OBJECT NAMES FROM THE NEW RDS FILES
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — BRIDGE: rebuild the ORIGINAL object names from the NEW
# checkpoints, so the remaining original sections run unchanged on the new data.
# -----------------------------------------------------------------------------
# HOW TO USE
#   1. Run the top of KBS_combined_analysis.R up to (not including) SECTION 1
#      (packages, palettes, constants).
#   2. Run THIS script.
#   3. Run the original sections, unchanged, in order:
#        SECTION 3  Community composition tables      (Supp Table 3)
#        SECTION 9  Compartment overlap + cultivar     (Supp Figs 5, 6)
#        SECTION 10 Niche-level clustering             (Supp Figs 3, 4)
#      Do NOT run sections 1, 2, 4-8, 13, 14 (replaced by PARTS A-D and the
#      new pipeline), 11 (replaced by PART H: one DA everywhere), 12
#      (replaced by PART F: ID-collision fix, hubs within kingdom, 2020 soil
#      pairing) or 15 (replaced by PART G).
#
# WHAT IT BUILDS (same names, same structure as original Section 1)
#   physeq_rare_<yr>, physeq_rare_bac_<yr>      rarefied (3,000), whole year
#   ps_unrare_<yr>,   ps_unrare_<yr>_bac        unrarefied, whole year
#   ps_18, ps_19, ps_20                         = ps_unrare_<yr>_bac (alias)
#   psr_<yr>, psr_<yr>_bac                      = physeq_rare_* (alias)
#   psr_<yr>_<a|b>, psr_<yr>_<a|b>_bac          compartment slices (a = above)
#   psr_<yr>_<C|N|O>_<a|b>(_bac)                management x compartment slices
#   seq_fungi, seq_bac                          sequence-keyed (180 bp) merges,
#                                               built WITHOUT merge_phyloseq
#                                               (avoids the sample_data drop bug)
# Source: rds/<bac|fun><yr>_ps_rare.rds and _ps_prerare.rds; fungi restricted
#   to Kingdom == "Fungi". Compartment lower-case "aboveground"/"belowground";
#   Management factor (Conventional, No-Till, Organic); Year factor.
# Single rarefaction is used by these sections as in the original (composition,
#   ordination plots, overlap); every management / stage test reported in the
#   paper uses the 100-iteration distances in the rerun scripts.
# =============================================================================
suppressPackageStartupMessages({ library(phyloseq); library(Biostrings) })

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")
dir.create(tab_dir, showWarnings = FALSE)

bridge_years <- c("2018", "2019", "2020")
bridge_mgmt  <- c("Conventional", "No-Till", "Organic")

tidy_meta <- function(ps) {
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  sd$Compartment <- gsub("-", "", tolower(as.character(sd$Compartment)))
  sd$Management  <- factor(as.character(sd$Management), levels = bridge_mgmt)
  sd$Growth_Stage_Description <- factor(as.character(sd$Growth_Stage_Description),
                                        levels = c("Vegetative", "Inflorescence", "Reproductive"))
  sd$Year <- factor(as.character(sd$Year), levels = bridge_years)
  sample_data(ps) <- sample_data(sd)
  ps
}
load_bridge <- function(code, yr, stage) {
  ps <- readRDS(file.path(rds_dir, paste0(code, yr, "_ps_", stage, ".rds")))
  if (code == "fun") {
    K  <- as.character(tax_table(ps)[, "Kingdom"])
    ps <- prune_taxa(taxa_names(ps)[!is.na(K) & K == "Fungi"], ps)
  }
  tidy_meta(prune_taxa(taxa_sums(ps) > 0, ps))
}
slice <- function(ps, keep) prune_taxa(taxa_sums(prune_samples(keep, ps)) > 0, prune_samples(keep, ps))

for (yr in bridge_years) {
  for (code in c("fun", "bac")) {
    sfx  <- if (code == "bac") "_bac" else ""
    rare <- load_bridge(code, yr, "rare")
    unr  <- load_bridge(code, yr, "prerare")
    assign(paste0(if (code == "bac") "physeq_rare_bac_" else "physeq_rare_", yr), rare)
    assign(paste0("ps_unrare_", yr, sfx), unr)
    assign(paste0("psr_", yr, sfx), rare)
    if (code == "bac") assign(paste0("ps_", substr(yr, 3, 4)), unr)
    sd <- data.frame(sample_data(rare), check.names = FALSE, stringsAsFactors = FALSE)
    for (cp in c(a = "aboveground", b = "belowground")) {
      suf <- names(which(c(a = "aboveground", b = "belowground") == cp))
      ids <- rownames(sd)[sd$Compartment == cp]
      assign(paste0("psr_", yr, "_", suf, sfx), slice(rare, ids))
      for (mg in bridge_mgmt) {
        ids_m <- ids[as.character(sd[ids, "Management"]) == mg]
        if (length(ids_m)) assign(paste0("psr_", yr, "_", substr(gsub("-", "", mg), 1, 1), "_", suf, sfx), slice(rare, ids_m))
      }
    }
  }
}

# sequence-keyed cross-year objects (original relabel_by_seq + merge, bug-free)
seq_merge_bridge <- function(objs) {
  parts <- lapply(objs, function(ps) {
    m <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) m <- t(m)
    s <- toupper(substr(as.character(refseq(ps))[rownames(m)], 1, 180))
    sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
    sd[] <- lapply(sd, function(v) if (is.factor(v)) as.character(v) else v)
    list(m = rowsum(m, group = s), sd = sd)
  })
  all_seq <- unique(unlist(lapply(parts, function(p) rownames(p$m))))
  samp    <- unlist(lapply(parts, function(p) colnames(p$m)))
  otu <- matrix(0, length(all_seq), length(samp), dimnames = list(all_seq, samp))
  for (p in parts) otu[rownames(p$m), colnames(p$m)] <- p$m
  cols <- Reduce(intersect, lapply(parts, function(p) names(p$sd)))
  sd <- do.call(rbind, lapply(parts, function(p) p$sd[, cols, drop = FALSE]))
  tidy_meta(phyloseq(otu_table(otu, taxa_are_rows = TRUE), sample_data(sd)))
}
seq_fungi <- seq_merge_bridge(list(physeq_rare_2018, physeq_rare_2019, physeq_rare_2020))
seq_bac   <- seq_merge_bridge(list(physeq_rare_bac_2018, physeq_rare_bac_2019, physeq_rare_bac_2020))

# ---- check: these must match the pipeline (bac 414/221/394; fungi 340/294/399) ----
cat("\n#################### BRIDGE CHECK ####################\n")
for (yr in bridge_years) {
  cat(sprintf("%s  fungi rare %3d / unrare %3d | bacteria rare %3d / unrare %3d | slices a/b fungi %d/%d bac %d/%d\n", yr,
              nsamples(get(paste0("physeq_rare_", yr))), nsamples(get(paste0("ps_unrare_", yr))),
              nsamples(get(paste0("physeq_rare_bac_", yr))), nsamples(get(paste0("ps_unrare_", yr, "_bac"))),
              nsamples(get(paste0("psr_", yr, "_a"))), nsamples(get(paste0("psr_", yr, "_b"))),
              nsamples(get(paste0("psr_", yr, "_a_bac"))), nsamples(get(paste0("psr_", yr, "_b_bac")))))
}
cat("seq_fungi:", nsamples(seq_fungi), "samples |", ntaxa(seq_fungi), "seqs\n")
cat("seq_bac:  ", nsamples(seq_bac), "samples |", ntaxa(seq_bac), "seqs\n")
cat("Columns present: CoOccurence =", "CoOccurence" %in% sample_variables(physeq_rare_2018),
    "| Cultivar (fungi) =", "Cultivar" %in% sample_variables(physeq_rare_2018),
    "| Plots =", "Plots" %in% sample_variables(physeq_rare_2018), "\n")
cat("#################### END ####################\n")
setwd(tab_dir)   # original sections write their CSVs to the working directory


###############################################################################
###############################################################################
##  PART E2 — COMMUNITY COMPOSITION TABLE (SUPP TABLE 5; original section 3)
###############################################################################
###############################################################################
# Original section 3, unchanged logic; runs on the PART E bridge objects
#   (physeq_rare_* built from the new rds checkpoints).
#  SECTION 3
#  Community composition tables
#
#  Supplemental Table 3

# ====== ENSURE per-year RAREFIED finals exist (composition uses rarefied) ======
suppressPackageStartupMessages({ library(phyloseq); library(data.table); library(openxlsx) })   # loaded here: rbindlist / dcast are used before the original library() line
if (!all(sapply(c("physeq_rare_2018","physeq_rare_2019","physeq_rare_2020"), exists))) {
  if (exists("process_year_fun") && all(sapply(c("main_2018","main_2020","ps_2019"), exists))) {
    cat("Rebuilding fungal per-year finals ...\n")
    body(process_year_fun)[[length(body(process_year_fun))]] <- quote(list(rare = ps_rare, unrare = ps))
    .t <- process_year_fun(main_2018, "2018"); physeq_rare_2018 <- .t$rare
    .t <- process_year_fun(main_2020, "2020"); physeq_rare_2020 <- .t$rare
    .t <- process_year_fun(ps_2019,   "2019"); physeq_rare_2019 <- .t$rare
  } else stop("Fungal per-year finals missing; source the fungal stage first.")
}
.need <- c("physeq_rare_2018","physeq_rare_2019","physeq_rare_2020",
           "physeq_rare_bac_2018","physeq_rare_bac_2019","physeq_rare_bac_2020")
.miss <- .need[!sapply(.need, exists)]
if (length(.miss) > 0) stop("Missing: ", paste(.miss, collapse=", "))

# -------------------------------------------------------------------
# Helper: long-format relative abundance from ONE object, optional ASV filter
# aggregate to taxon with rowsum, then per-sample proportions (numeric-safe)
# -------------------------------------------------------------------
build_relabund <- function(ps, rank, keep_asvs = NULL) {
  otu <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) otu <- t(otu)
  storage.mode(otu) <- "double"
  tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
  if (!is.null(keep_asvs)) {
    keep_asvs <- intersect(keep_asvs, rownames(otu))
    otu <- otu[keep_asvs, , drop = FALSE]; tax <- tax[keep_asvs, , drop = FALSE]
  }
  tax_vec <- tax[rownames(otu), rank]
  tax_vec[is.na(tax_vec) | tax_vec == ""] <- "Unclassified"
  
  agg  <- rowsum(otu, group = tax_vec)
  prop <- sweep(agg, 2, colSums(agg), "/")
  prop[!is.finite(prop)] <- 0
  
  long <- as.data.table(as.table(prop))
  setnames(long, c("Taxon", "Sample", "Abundance"))
  long[, Sample := as.character(Sample)]
  
  meta <- data.table(as.data.frame(sample_data(ps)), keep.rownames = "Sample")
  meta[, Sample := as.character(Sample)]
  merge(long, meta, by = "Sample")
}

build_relabund_years <- function(ps_list, rank, keep_fun = NULL) {
  rbindlist(lapply(ps_list, function(ps) {
    ka <- if (is.null(keep_fun)) NULL else keep_fun(ps)
    build_relabund(ps, rank, keep_asvs = ka)
  }), use.names = TRUE, fill = TRUE)
}

# -------------------------------------------------------------------
# Helper: summarize by Year × Compartment × Management (mean ± SD)
# -------------------------------------------------------------------
summarize_relabund <- function(long_dt, top_n = NULL, min_mean = NULL) {
  summ <- long_dt[, .(mean_pct = round(mean(Abundance)*100, 2),
                      sd_pct   = round(sd(Abundance)*100, 2)),
                  by = .(Year, Compartment, Management, Taxon)]
  overall <- long_dt[, .(overall_mean_pct = round(mean(Abundance)*100, 2)),
                     by = Taxon][order(-overall_mean_pct)]
  if (!is.null(min_mean)) { keep <- overall[overall_mean_pct >= min_mean, Taxon]
  summ <- summ[Taxon %in% keep]; overall <- overall[Taxon %in% keep] }
  if (!is.null(top_n))   { keep <- overall[1:min(top_n, .N), Taxon]
  summ <- summ[Taxon %in% keep]; overall <- overall[Taxon %in% keep] }
  summ[, value := paste0(formatC(mean_pct, format = "f", digits = 2),
                         " ± ",
                         formatC(sd_pct,   format = "f", digits = 2))]
  summ[, condition := paste(Year, Compartment, Management, sep = "_")]
  wide <- dcast(summ, Taxon ~ condition, value.var = "value", fill = "0.00 ± 0.00")
  wide <- merge(wide, overall, by = "Taxon"); setorder(wide, -overall_mean_pct)
  list(wide = wide, overall = overall)
}

fun_objs <- list(physeq_rare_2018, physeq_rare_2019, physeq_rare_2020)
bac_objs <- list(physeq_rare_bac_2018, physeq_rare_bac_2019, physeq_rare_bac_2020)

# -------------------------------------------------------------------
# FUNGAL TABLES
# -------------------------------------------------------------------
cat("Building fungal phylum table...\n")
fun_phylum_long <- build_relabund_years(fun_objs, "Phylum")
fun_phylum_tbl  <- summarize_relabund(fun_phylum_long, top_n = 10)

cat("Building fungal genus table...\n")
fun_genus_long <- build_relabund_years(fun_objs, "Genus")
fun_genus_long <- fun_genus_long[!grepl("^uncultured|^unidentified|^metagenome|^Unclassified",
                                        Taxon, ignore.case = TRUE)]
fun_genus_tbl <- summarize_relabund(fun_genus_long, min_mean = 1)

# -------------------------------------------------------------------
# BACTERIAL: per-object taxonomy filter, then relabund
# -------------------------------------------------------------------
bac_keep_fun <- function(ps) {
  tax_bac <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
  keep1 <- !is.na(tax_bac$Kingdom) & tax_bac$Kingdom == "Bacteria"
  keep2 <- is.na(tax_bac$Order)  | tax_bac$Order  != "Chloroplast"
  keep3 <- is.na(tax_bac$Family) | tax_bac$Family != "Mitochondria"
  euk_patterns <- c("Prosopis","Phytophthora","Pythium","Peronospora","Albugo","Plasmopara","Phytomonas")
  euk_logical <- Reduce(`|`, lapply(euk_patterns, function(p)
    grepl(p, tax_bac$Genus, ignore.case = TRUE) | grepl(p, tax_bac$Species, ignore.case = TRUE)))
  euk_logical[is.na(euk_logical)] <- FALSE
  rownames(tax_bac)[keep1 & keep2 & keep3 & !euk_logical]
}

cat("\nBuilding bacterial phylum table...\n")
bac_phylum_long <- build_relabund_years(bac_objs, "Phylum", keep_fun = bac_keep_fun)
bac_phylum_tbl  <- summarize_relabund(bac_phylum_long, top_n = 10)

cat("Building bacterial genus table...\n")
bac_genus_long <- build_relabund_years(bac_objs, "Genus", keep_fun = bac_keep_fun)
bac_genus_long <- bac_genus_long[!grepl("^uncultured|^unidentified|^metagenome|^Unclassified",
                                        Taxon, ignore.case = TRUE)]
bac_genus_tbl <- summarize_relabund(bac_genus_long, min_mean = 1)

# -------------------------------------------------------------------
# rankings
# -------------------------------------------------------------------
cat("\n=== TOP 10 FUNGAL PHYLA ===\n");                  print(fun_phylum_tbl$overall)
cat("\n=== FUNGAL GENERA >=1% ===\n");                   print(fun_genus_tbl$overall)
cat("\n=== TOP 10 BACTERIAL PHYLA (post-filter) ===\n"); print(bac_phylum_tbl$overall)
cat("\n=== BACTERIAL GENERA >=1% (post-filter) ===\n");  print(bac_genus_tbl$overall)

# -------------------------------------------------------------------
# COMBINE into single supplemental table
# -------------------------------------------------------------------
tag_table <- function(wide_tbl, kingdom, rank) {
  dt <- copy(wide_tbl); dt[, Kingdom := kingdom]; dt[, Rank := rank]
  setcolorder(dt, c("Kingdom","Rank","Taxon","overall_mean_pct")); dt
}
fun_phy <- tag_table(fun_phylum_tbl$wide, "Fungi",    "Phylum")
fun_gen <- tag_table(fun_genus_tbl$wide,  "Fungi",    "Genus")
bac_phy <- tag_table(bac_phylum_tbl$wide, "Bacteria", "Phylum")
bac_gen <- tag_table(bac_genus_tbl$wide,  "Bacteria", "Genus")

combined_supp_tbl <- rbindlist(list(fun_phy, fun_gen, bac_phy, bac_gen),
                               use.names = TRUE, fill = TRUE)
combined_supp_tbl[, Kingdom := factor(Kingdom, levels = c("Fungi","Bacteria"))]
combined_supp_tbl[, Rank    := factor(Rank,    levels = c("Phylum","Genus"))]
setorder(combined_supp_tbl, Kingdom, Rank, -overall_mean_pct)

cat("\n=== COMBINED TABLE — first 15 rows ===\n"); print(head(combined_supp_tbl, 15))
cat("\nDimensions:", nrow(combined_supp_tbl), "rows x", ncol(combined_supp_tbl), "cols\n")
cat("\nSection sizes:\n"); print(combined_supp_tbl[, .N, by = .(Kingdom, Rank)])

fwrite(combined_supp_tbl, "supp_table_community_composition.csv")
save_tab(combined_supp_tbl, "SupplementalTable3")
cat("\nExported: supp_table_community_composition.csv\n")

library(phyloseq); library(data.table); library(openxlsx)

# ---- ensure per-year rarefied finals ----
if (!all(sapply(c("physeq_rare_2018","physeq_rare_2019","physeq_rare_2020"), exists))) {
  if (exists("process_year_fun") && all(sapply(c("main_2018","main_2020","ps_2019"), exists))) {
    body(process_year_fun)[[length(body(process_year_fun))]] <- quote(list(rare = ps_rare, unrare = ps))
    .t <- process_year_fun(main_2018,"2018"); physeq_rare_2018 <- .t$rare
    .t <- process_year_fun(main_2020,"2020"); physeq_rare_2020 <- .t$rare
    .t <- process_year_fun(ps_2019,  "2019"); physeq_rare_2019 <- .t$rare
  } else stop("Fungal finals missing; source the fungal stage first.")
}
stopifnot(all(sapply(c("physeq_rare_bac_2018","physeq_rare_bac_2019","physeq_rare_bac_2020"), exists)))

CUTOFF <- 2
COMPS  <- c("aboveground","belowground"); COMP_TITLE <- c(aboveground="Aboveground", belowground="Belowground")
MGMTS  <- c("Conventional","No-Till","Organic"); MGMT_SHORT <- c(Conventional="Conv","No-Till"="NT",Organic="Org")
CROP   <- c("2018"="Soybean","2019"="Wheat","2020"="Maize")
BC <- "#BFBFBF"
NOT_NAMED <- function(x) grepl("^Unclassified$|^uncultured|^unidentified|^metagenome|Incertae", x, ignore.case=TRUE)

# per-sample genus proportions (each sample sums to 1; sample belongs to one compartment)
genus_long <- function(ps, keep_asvs = NULL) {
  otu <- as(otu_table(ps), "matrix"); if (!taxa_are_rows(ps)) otu <- t(otu)
  storage.mode(otu) <- "double"
  tax <- as.data.frame(tax_table(ps), stringsAsFactors = FALSE)
  if (!is.null(keep_asvs)) { ka <- intersect(keep_asvs, rownames(otu)); otu <- otu[ka,,drop=FALSE]; tax <- tax[ka,,drop=FALSE] }
  g <- tax[rownames(otu), "Genus"]; g[is.na(g) | g==""] <- "Unclassified"
  agg <- rowsum(otu, group = g); prop <- sweep(agg, 2, colSums(agg), "/"); prop[!is.finite(prop)] <- 0
  long <- as.data.table(as.table(prop)); setnames(long, c("Genus","Sample","Abundance"))
  long[, Sample := as.character(Sample)]
  meta <- data.table(as.data.frame(sample_data(ps)), keep.rownames="Sample"); meta[, Sample := as.character(Sample)]
  merge(long, meta, by="Sample")
}
bac_keep <- function(ps) {
  tx <- as.data.frame(tax_table(ps), stringsAsFactors=FALSE)
  k1 <- !is.na(tx$Kingdom) & tx$Kingdom=="Bacteria"
  k2 <- is.na(tx$Order)  | tx$Order  != "Chloroplast"
  k3 <- is.na(tx$Family) | tx$Family != "Mitochondria"
  euk <- Reduce(`|`, lapply(c("Prosopis","Phytophthora","Pythium","Peronospora","Albugo","Plasmopara","Phytomonas"),
                            function(p) grepl(p,tx$Genus,ignore.case=TRUE)|grepl(p,tx$Species,ignore.case=TRUE)))
  euk[is.na(euk)] <- FALSE
  rownames(tx)[k1 & k2 & k3 & !euk]
}
# mean % per Year x Compartment x Management (no prune_samples; filter the long table)
cell_means <- function(ps_list, keep_fun=NULL) {
  long <- rbindlist(lapply(ps_list, function(ps)
    genus_long(ps, keep_asvs = if (is.null(keep_fun)) NULL else keep_fun(ps))),
    use.names=TRUE, fill=TRUE)
  long[, Year := as.character(Year)]
  long[, Compartment := as.character(Compartment)]
  long <- long[Compartment %in% COMPS]
  long[, .(pct = round(mean(Abundance)*100, 2)), by=.(Genus, Year, Compartment, Management)]
}
shade_col <- function(pct) {
  if (is.na(pct) || pct<=0) return(NULL)
  fr <- min(pct/40, 1); r<-round(255+fr*(0-255)); g<-round(255+fr*(91-255)); b<-round(255+fr*(64-255))
  sprintf("#%02X%02X%02X", r, g, b)
}

build_kingdom_sheet <- function(wb, sheet, cm, kingdom) {
  addWorksheet(wb, sheet)
  hdr_yr   <- createStyle(fgFill="#2F4858", fontColour="#FFFFFF", textDecoration="bold", halign="left",  border="TopBottomLeftRight", borderColour=BC)
  hdr_comp <- createStyle(fgFill="#5B7A8C", fontColour="#FFFFFF", textDecoration="bold", halign="left",  border="TopBottomLeftRight", borderColour=BC)
  hdr_mgmt <- createStyle(fgFill="#9DB4C0", fontColour="#000000", textDecoration="bold", halign="center",border="TopBottomLeftRight", borderColour=BC)
  gstyle   <- createStyle(textDecoration="italic", halign="left",  border="TopBottomLeftRight", borderColour=BC)
  ustyle   <- createStyle(halign="left",  textDecoration="bold", fontColour="#7a3030", border="TopBottomLeftRight", borderColour=BC, fgFill="#F2E4E4")
  unum     <- createStyle(numFmt='0.0', halign="center", textDecoration="bold", fontColour="#7a3030", border="TopBottomLeftRight", borderColour=BC, fgFill="#F2E4E4")
  ostyle   <- createStyle(halign="left",  textDecoration="bold", border="TopBottomLeftRight", borderColour=BC, fgFill="#EEEEEE")
  onum     <- createStyle(numFmt='0.0', halign="center", textDecoration="bold", border="TopBottomLeftRight", borderColour=BC, fgFill="#EEEEEE")
  tnum     <- createStyle(numFmt='0.0', halign="center", textDecoration="bold", border="TopBottomLeftRight", borderColour=BC, fgFill="#D9D9D9")
  tstyle   <- createStyle(halign="left",  textDecoration="bold", border="TopBottomLeftRight", borderColour=BC, fgFill="#D9D9D9")
  num0     <- createStyle(numFmt='0.0;;""', halign="center", border="TopBottomLeftRight", borderColour=BC)
  title_st <- createStyle(textDecoration="bold", fontSize=12)
  
  writeData(wb, sheet, paste0(kingdom, " genera \u2014 mean relative abundance (%), aboveground and belowground separately"),
            startRow=1, startCol=1); addStyle(wb, sheet, title_st, rows=1, cols=1)
  
  r <- 3
  for (y in c("2018","2019","2020")) {
    writeData(wb, sheet, paste0(y, "  (", CROP[[y]], ")"), startRow=r, startCol=1)
    mergeCells(wb, sheet, cols=1:4, rows=r); addStyle(wb, sheet, hdr_yr, rows=r, cols=1:4, gridExpand=TRUE)
    r <- r+1
    
    for (cmp in COMPS) {
      sub <- cm[Year==y & Compartment==cmp]
      if (nrow(sub)==0) next
      keep <- sub[pct>=CUTOFF & !NOT_NAMED(Genus), unique(Genus)]
      rank <- sub[Genus %in% keep, .(s=sum(pct)), by=Genus][order(-s), Genus]
      
      writeData(wb, sheet, COMP_TITLE[[cmp]], startRow=r, startCol=1)
      mergeCells(wb, sheet, cols=1:4, rows=r); addStyle(wb, sheet, hdr_comp, rows=r, cols=1:4, gridExpand=TRUE)
      r <- r+1
      
      writeData(wb, sheet, "Genus", startRow=r, startCol=1); addStyle(wb, sheet, hdr_mgmt, rows=r, cols=1)
      cidx<-list(); col<-2
      for (m in MGMTS) { writeData(wb, sheet, MGMT_SHORT[[m]], startRow=r, startCol=col)
        addStyle(wb, sheet, hdr_mgmt, rows=r, cols=col); cidx[[m]]<-col; col<-col+1 }
      r<-r+1
      
      shown   <- setNames(numeric(length(MGMTS)), MGMTS)
      unclass <- setNames(numeric(length(MGMTS)), MGMTS)
      for (m in MGMTS) { uv <- sub[NOT_NAMED(Genus) & Management==m, sum(pct)]; unclass[m] <- if (length(uv)==0) 0 else uv }
      
      for (gn in rank) {
        writeData(wb, sheet, gn, startRow=r, startCol=1); addStyle(wb, sheet, gstyle, rows=r, cols=1)
        for (m in MGMTS) {
          v <- sub[Genus==gn & Management==m, pct]; v <- if (length(v)==0) 0 else v
          shown[m] <- shown[m] + v
          cc <- cidx[[m]]
          writeData(wb, sheet, if (v>0) v else NA, startRow=r, startCol=cc)
          st <- num0; hexc <- shade_col(v)
          if (!is.null(hexc)) st <- createStyle(numFmt='0.0;;""', halign="center",
                                                border="TopBottomLeftRight", borderColour=BC, fgFill=hexc)
          addStyle(wb, sheet, st, rows=r, cols=cc)
        }
        r<-r+1
      }
      
      writeData(wb, sheet, "Other named genera (<2%)", startRow=r, startCol=1); addStyle(wb, sheet, ostyle, rows=r, cols=1)
      for (m in MGMTS) { o <- round(100 - shown[m] - unclass[m],1); if (o<0) o<-0
      writeData(wb, sheet, o, startRow=r, startCol=cidx[[m]]); addStyle(wb, sheet, onum, rows=r, cols=cidx[[m]]) }
      r<-r+1
      writeData(wb, sheet, "Unclassified (no genus)", startRow=r, startCol=1); addStyle(wb, sheet, ustyle, rows=r, cols=1)
      for (m in MGMTS) { writeData(wb, sheet, round(unclass[m],1), startRow=r, startCol=cidx[[m]]); addStyle(wb, sheet, unum, rows=r, cols=cidx[[m]]) }
      r<-r+1
      writeData(wb, sheet, "Total", startRow=r, startCol=1); addStyle(wb, sheet, tstyle, rows=r, cols=1)
      for (m in MGMTS) { writeData(wb, sheet, 100, startRow=r, startCol=cidx[[m]]); addStyle(wb, sheet, tnum, rows=r, cols=cidx[[m]]) }
      r<-r+2
    }
    r<-r+1
  }
  
  setColWidths(wb, sheet, cols=1, widths=26)
  setColWidths(wb, sheet, cols=2:4, widths=9)
  writeData(wb, sheet, "Values = mean relative abundance (%) within each compartment. Aboveground and belowground are separate tables with their own genera (\u22652% in that compartment that year). 'Other named genera' = named genera <2%; 'Unclassified' = reads not resolved to genus. Each column sums to 100.",
            startRow=r, startCol=1)
  addStyle(wb, sheet, createStyle(fontSize=8, textDecoration="italic", fontColour="#808080"), rows=r, cols=1)
}

cm_fun <- cell_means(list(physeq_rare_2018, physeq_rare_2019, physeq_rare_2020))
cm_bac <- cell_means(list(physeq_rare_bac_2018, physeq_rare_bac_2019, physeq_rare_bac_2020), keep_fun=bac_keep)

wb <- createWorkbook()
build_kingdom_sheet(wb, "Fungi",    cm_fun, "Fungal")
build_kingdom_sheet(wb, "Bacteria", cm_bac, "Bacterial")
saveWorkbook(wb, "genus_relabund_byyear.xlsx", overwrite=TRUE)
cat("Saved genus_relabund_byyear.xlsx (sheets: Fungi, Bacteria)\n")
first <- dplyr::first; last <- dplyr::last; between <- dplyr::between   # undo data.table masking for later parts

# =============================================================================
###############################################################################
###############################################################################
##  PART F — CROSS-KINGDOM NETWORKS, POOLED BY COMPARTMENT (TABLE 1, SUPP TABLE 12)
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — SECTION 12 FINAL: CROSS-KINGDOM (BIPARTITE) CO-OCCURRENCE
#   NETWORKS, POOLED BY COMPARTMENT (as submitted). Table 1 + Supplementary
#   Table 12; writes hub_taxa_YrCompMgmt.csv (read by overlap_S13.R).
# -----------------------------------------------------------------------------
# INPUT: ps_unrare_<yr> (fungi), ps_unrare_<yr>_bac (bacteria) from
#   bridge_new_objects.R. Working directory = tables/.
# METHOD (= submitted): one network per Year x Compartment x Management
#   (aboveground = stems + leaves; belowground = soil + roots; all growth
#   stages). Samples paired across kingdoms by CoOccurence; prevalence bacteria
#   > 50%, fungi > 30%; CLR per kingdom (pseudocount 0.5); Spearman between
#   every bacterial and every fungal ASV (bipartite: inter-kingdom edges only);
#   BH-FDR < 0.05 and |rho| >= 0.3; no cap. Modules: fast greedy on |rho|.
#   Hubs: top 10% on BOTH degree and betweenness. Min 20 paired samples,
#   10 taxa per kingdom.
# CHANGES FROM SUBMITTED (bug fixes; pooling unchanged):
#   1. ID-collision fix: bacterial and fungal ASVs sharing an ID (both kingdoms
#      number from 1) were merged into one node (14-282 per network): degrees
#      summed, node labelled "Bacteria", same-ID pairs dropped as self-loops.
#      Corrupted modularity, degree, density and all hub calls (edge counts were
#      unaffected). Nodes now "B|id" / "F|id".
#   2. Hubs within kingdom: in a bipartite network max degree = size of the
#      other kingdom, so a pooled top-10% cutoff selected the smaller kingdom
#      (after fix 1: 2018 belowground 0-10 bacterial vs 93-174 fungal hubs;
#      reversed in 2020 belowground Organic, 23 vs 0). Cutoffs now set within
#      each kingdom.
#   3. Hubs only in networks with >= 100 edges (in sparse networks most nodes
#      have degree 1 and nearly every node passes the 90th percentile). All 15
#      pooled networks pass, so this rule removes nothing here.
#   4. Pairing fix: 2020 belowground soil bacterial records labelled V4 while
#      fungal records for the same plots/replicates are V5 (6/19/20); these
#      samples never paired in the submitted networks. Bacterial V4 -> V5 here:
#      paired samples 58/60/55 -> 70/71/66 (Conv/NT/Org). CORRECT THE BACTERIAL
#      METADATA TOO. 2019 C2 roots (separate root runs; blank CoOccurence in
#      both kingdoms) remain excluded, as in the submitted networks.
#   5. Correlations vectorized (identical to cor.test(spearman, exact = FALSE)).
#   6. Skip log (network_skipped.csv).
# INTERPRETATION NOTE: compartments pool tissues and stages, so edges include
#   shared tissue/stage preference as well as co-variation within a tissue
#   (diagnostic: removing tissue x stage means left 0-16% of edges; per-tissue
#   networks had 67,047 edges vs 1.26 million pooled). Describe as
#   compartment-level co-occurrence; do not interpret edges as interactions.
# FINDINGS:
#   - 15 of 18 networks built; 2019 aboveground not built in any system
#     (12/18/16 paired samples < 20, limited by bacterial n = 29).
#   - 2018 and 2019 identical to the ID-fix run; 2020 belowground changed only
#     through the pairing fix: edges 33,738/15,684/27,344 -> 52,559/34,315/
#     73,124 (Conv/NT/Org).
#   - Total 1,255,703 edges. Belowground networks are 3-300x larger than
#     aboveground (belowground 34,315-272,845 edges; aboveground 639-13,490),
#     following the larger belowground taxon pools (bacteria 773-4,704 vs
#     68-725 after filtering).
#   - Edges about half negative everywhere (prop_negative 0.36-0.52; lowest
#     2019 belowground No-Till 0.363); mean |rho| 0.42-0.47.
#   - Modularity higher aboveground (0.18-0.35) than belowground (0.08-0.23).
#   - 1,158 hubs across all 15 networks. Bacterial hubs outnumber fungal hubs in
#     all belowground networks (34-229 vs 18-43) and in 2020 aboveground;
#     2018 aboveground roughly balanced (16/13, 10/13, 7/8).
#   - No consistent management ranking: belowground edges Org > NT > Conv in
#     2018, Conv > Org > NT in 2019, Org > Conv > NT in 2020; aboveground
#     Organic smallest in 2018 but largest in 2020. One network per stratum
#     (no replication), so management differences in network metrics are
#     descriptive, not tested.
# OUTPUTS (tables/): cross_kingdom_network_summary.csv,
#   cross_kingdom_all_edges.csv, hub_taxa_YrCompMgmt.csv, network_skipped.csv
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq); library(dplyr); library(tidyr); library(igraph)
})
select <- dplyr::select; filter <- dplyr::filter

.need <- c("ps_unrare_2018", "ps_unrare_2019", "ps_unrare_2020",
           "ps_unrare_2018_bac", "ps_unrare_2019_bac", "ps_unrare_2020_bac")
.miss <- .need[!sapply(.need, exists)]
if (length(.miss) > 0) stop("Run bridge_new_objects.R first. Missing: ", paste(.miss, collapse = ", "))

sdf <- function(ps) as(sample_data(ps), "data.frame")
years <- c("2018", "2019", "2020"); compartments <- c("aboveground", "belowground")
managements <- c("Conventional", "No-Till", "Organic")

# ---- pairing fix: 2020 belowground soil bacterial V4 -> V5 (working copies only) ----------
fix_sd <- function(sd, yr, kingdom) {
  sd$CoOccurence  <- as.character(sd$CoOccurence)
  sd$Growth_stage <- as.character(sd$Growth_stage)
  if (yr == "2020" && kingdom == "Bacteria") {
    i <- which(sd$Compartment == "belowground" & sd$Origin == "soil" & sd$Growth_stage == "V4")
    sd$Growth_stage[i] <- "V5"
    sd$CoOccurence[i]  <- sub("V4", "V5", sd$CoOccurence[i], fixed = TRUE)
  }
  sd
}
PS <- list(Bacteria = list(), Fungi = list())
for (yr in years) for (k in c("Bacteria", "Fungi")) {
  ps <- get(if (k == "Bacteria") paste0("ps_unrare_", yr, "_bac") else paste0("ps_unrare_", yr))
  sample_data(ps) <- sample_data(fix_sd(sdf(ps), yr, k))
  PS[[k]][[yr]] <- ps
}

# ========================================
# FUNCTIONS
# ========================================
clr_transform <- function(x) { x[x == 0] <- 0.5; log(x) - mean(log(x)) }

build_correlation_network <- function(ps_bac, ps_fun, cor_threshold = 0.3, fdr_threshold = 0.05) {
  sd_bac_sub <- sdf(ps_bac); sd_fun_sub <- sdf(ps_fun)
  bac_lookup <- setNames(rownames(sd_bac_sub), sd_bac_sub$CoOccurence)
  fun_lookup <- setNames(rownames(sd_fun_sub), sd_fun_sub$CoOccurence)
  common <- sort(intersect(names(bac_lookup), names(fun_lookup)))
  n <- length(common)
  
  otu_bac <- as(otu_table(ps_bac), "matrix"); if (taxa_are_rows(ps_bac)) otu_bac <- t(otu_bac)
  otu_fun <- as(otu_table(ps_fun), "matrix"); if (taxa_are_rows(ps_fun)) otu_fun <- t(otu_fun)
  otu_bac_aligned <- otu_bac[bac_lookup[common], , drop = FALSE]
  otu_fun_aligned <- otu_fun[fun_lookup[common], , drop = FALSE]
  otu_bac_clr <- t(apply(otu_bac_aligned, 1, clr_transform))
  otu_fun_clr <- t(apply(otu_fun_aligned, 1, clr_transform))
  cat("  n =", n, "| calculating", ncol(otu_bac_clr), "x", ncol(otu_fun_clr), "correlations...\n")
  
  # Spearman, p as cor.test(exact = FALSE): t = r*sqrt((n-2)/(1-r^2)), df = n-2
  cor_mat <- suppressWarnings(stats::cor(otu_bac_clr, otu_fun_clr, method = "spearman"))
  t_stat  <- cor_mat * sqrt((n - 2) / pmax(1 - cor_mat^2, 0))
  p_mat   <- 2 * pt(-abs(t_stat), df = n - 2)
  p_adj   <- matrix(p.adjust(p_mat, method = "fdr"), nrow(p_mat), ncol(p_mat))
  
  sig_edges <- which(abs(cor_mat) >= cor_threshold & p_adj < fdr_threshold, arr.ind = TRUE)
  if (nrow(sig_edges) == 0) return(NULL)
  list(edges = data.frame(bac_idx = sig_edges[, 1], fun_idx = sig_edges[, 2],
                          correlation = cor_mat[sig_edges], p_value = p_mat[sig_edges], p_adj = p_adj[sig_edges]),
       bac_names = colnames(otu_bac_aligned), fun_names = colnames(otu_fun_aligned),
       bac_refseq = tryCatch(refseq(ps_bac), error = function(e) NULL),
       fun_refseq = tryCatch(refseq(ps_fun), error = function(e) NULL))
}

# hubs: top q on BOTH degree and betweenness, thresholds within each kingdom
identify_hubs <- function(ig, q = 0.90) {
  # igraph:: on purpose: sna / bipartite / network also define degree() and
  # betweenness() and return unnamed vectors if loaded after igraph
  vn  <- igraph::V(ig)$name
  deg <- igraph::degree(ig);                 names(deg) <- vn
  btw <- igraph::betweenness(ig, weights = 1 / igraph::E(ig)$weight, directed = FALSE)
  names(btw) <- vn
  kg  <- ifelse(startsWith(names(deg), "B|"), "Bacteria", "Fungi")
  hubs <- unlist(lapply(c("Bacteria", "Fungi"), function(k) {
    nm <- names(deg)[kg == k]; if (!length(nm)) return(character(0))
    nm[deg[nm] >= quantile(deg[nm], q) & btw[nm] >= quantile(btw[nm], q)]
  }))
  list(degree = deg, betweenness = btw, hubs = hubs)
}

# ========================================
# MAIN
# ========================================
BAC_PREV <- 0.5; FUN_PREV <- 0.3; COR_THRESHOLD <- 0.3; FDR_THRESHOLD <- 0.05
MIN_PAIRS <- 20; MIN_TAXA <- 10; MIN_EDGES_HUBS <- 100

all_network_results <- list(); all_hub_taxa <- list()
network_summary <- data.frame(); skipped <- data.frame()
log_skip <- function(yr, comp, mgmt, n, nb, nf, why) {
  skipped <<- rbind(skipped, data.frame(Year = yr, Compartment = comp, Management = mgmt,
                                        n_paired_samples = n, n_bacteria = nb, n_fungi = nf,
                                        reason = why, stringsAsFactors = FALSE))
}

for (yr in years) {
  ps_bac_year <- PS$Bacteria[[yr]]; ps_fun_year <- PS$Fungi[[yr]]
  sd_bac <- sdf(ps_bac_year); sd_fun <- sdf(ps_fun_year)
  for (comp in compartments) for (mgmt in managements) {
    cat("\n==== ", yr, comp, mgmt, " ====\n")
    
    bac_subset <- sd_bac[sd_bac$Compartment == comp & sd_bac$Management == mgmt & !is.na(sd_bac$CoOccurence), ]
    fun_subset <- sd_fun[sd_fun$Compartment == comp & sd_fun$Management == mgmt & !is.na(sd_fun$CoOccurence), ]
    common_cooccur <- intersect(bac_subset$CoOccurence, fun_subset$CoOccurence)
    cat("Paired samples:", length(common_cooccur), "\n")
    if (length(common_cooccur) < MIN_PAIRS) {
      log_skip(yr, comp, mgmt, length(common_cooccur), NA, NA, paste0("n paired < ", MIN_PAIRS)); next
    }
    
    ps_bac_sub <- prune_samples(rownames(bac_subset)[bac_subset$CoOccurence %in% common_cooccur], ps_bac_year)
    ps_bac_sub <- prune_taxa(taxa_sums(ps_bac_sub) > 0, ps_bac_sub)
    ps_fun_sub <- prune_samples(rownames(fun_subset)[fun_subset$CoOccurence %in% common_cooccur], ps_fun_year)
    ps_fun_sub <- prune_taxa(taxa_sums(ps_fun_sub) > 0, ps_fun_sub)
    ps_bac_filt <- filter_taxa(ps_bac_sub, function(x) sum(x > 0) > (BAC_PREV * length(x)), TRUE)
    ps_fun_filt <- filter_taxa(ps_fun_sub, function(x) sum(x > 0) > (FUN_PREV * length(x)), TRUE)
    cat("After filtering:", ntaxa(ps_bac_filt), "bacteria,", ntaxa(ps_fun_filt), "fungi\n")
    if (ntaxa(ps_bac_filt) < MIN_TAXA | ntaxa(ps_fun_filt) < MIN_TAXA) {
      log_skip(yr, comp, mgmt, length(common_cooccur), ntaxa(ps_bac_filt), ntaxa(ps_fun_filt),
               paste0("< ", MIN_TAXA, " taxa after prevalence filter")); next
    }
    
    net_result <- build_correlation_network(ps_bac_filt, ps_fun_filt, COR_THRESHOLD, FDR_THRESHOLD)
    if (is.null(net_result)) {
      log_skip(yr, comp, mgmt, length(common_cooccur), ntaxa(ps_bac_filt), ntaxa(ps_fun_filt),
               "no significant edges"); next
    }
    
    bac_tax <- as.data.frame(as(tax_table(ps_bac_filt), "matrix"), stringsAsFactors = FALSE)
    fun_tax <- as.data.frame(as(tax_table(ps_fun_filt), "matrix"), stringsAsFactors = FALSE)
    edges_df <- net_result$edges
    edges_df$from_asv <- net_result$bac_names[edges_df$bac_idx]
    edges_df$to_asv   <- net_result$fun_names[edges_df$fun_idx]
    edges_df$from_kingdom <- "Bacteria"; edges_df$to_kingdom <- "Fungi"
    edges_df$from_phylum <- bac_tax[edges_df$from_asv, "Phylum"]
    edges_df$from_family <- bac_tax[edges_df$from_asv, "Family"]
    edges_df$from_genus  <- bac_tax[edges_df$from_asv, "Genus"]
    edges_df$to_phylum <- fun_tax[edges_df$to_asv, "Phylum"]
    edges_df$to_family <- fun_tax[edges_df$to_asv, "Family"]
    edges_df$to_genus  <- fun_tax[edges_df$to_asv, "Genus"]
    brs <- net_result$bac_refseq; frs <- net_result$fun_refseq
    edges_df$from_seq <- if (!is.null(brs)) as.character(brs[edges_df$from_asv]) else NA_character_
    edges_df$to_seq   <- if (!is.null(frs)) as.character(frs[edges_df$to_asv])   else NA_character_
    edges_df$Year <- yr; edges_df$Compartment <- comp; edges_df$Management <- mgmt
    edges_df$weight <- edges_df$correlation
    edges_df$from_node <- paste0("B|", edges_df$from_asv)
    edges_df$to_node   <- paste0("F|", edges_df$to_asv)
    
    result_name <- paste(yr, comp, mgmt, sep = "_")
    all_network_results[[result_name]] <- edges_df
    
    ig <- igraph::simplify(igraph::graph_from_data_frame(edges_df[, c("from_node", "to_node", "weight")], directed = FALSE),
                   remove.multiple = TRUE, remove.loops = TRUE)
    ig <- igraph::set_edge_attr(ig, "weight", value = abs(igraph::E(ig)$weight))
    modules <- igraph::cluster_fast_greedy(ig, weights = igraph::E(ig)$weight)
    mod <- igraph::modularity(modules); n_mod <- max(igraph::membership(modules))
    
    hubinfo <- identify_hubs(ig, q = 0.90)
    deg <- hubinfo$degree; btw <- hubinfo$betweenness
    hubs_called <- nrow(edges_df) >= MIN_EDGES_HUBS
    hub_nodes <- if (hubs_called) hubinfo$hubs else character(0)
    hub_kingdoms <- ifelse(startsWith(hub_nodes, "B|"), "Bacteria", "Fungi")
    hub_asv      <- sub("^[BF]\\|", "", hub_nodes)
    
    if (length(hub_nodes)) {
      hub_seq <- mapply(function(asv, kg) {
        rs <- if (kg == "Bacteria") brs else frs
        if (is.null(rs) || !asv %in% names(rs)) return(NA_character_)
        as.character(rs[asv])
      }, hub_asv, hub_kingdoms, USE.NAMES = FALSE)
      tax_of <- function(asv, kg, rank) {
        tt <- if (kg == "Bacteria") bac_tax else fun_tax
        if (asv %in% rownames(tt) && rank %in% names(tt)) as.character(tt[asv, rank]) else NA_character_
      }
      hub_df <- data.frame(
        ASV = hub_asv, Kingdom = hub_kingdoms, Sequence = as.character(hub_seq),
        Degree = as.numeric(deg[hub_nodes]), Betweenness = round(as.numeric(btw[hub_nodes]), 2),
        Module = as.numeric(igraph::membership(modules)[hub_nodes]),
        Year = yr, Compartment = comp, Management = mgmt,
        Phylum = mapply(tax_of, hub_asv, hub_kingdoms, MoreArgs = list(rank = "Phylum"), USE.NAMES = FALSE),
        Family = mapply(tax_of, hub_asv, hub_kingdoms, MoreArgs = list(rank = "Family"), USE.NAMES = FALSE),
        Genus  = mapply(tax_of, hub_asv, hub_kingdoms, MoreArgs = list(rank = "Genus"),  USE.NAMES = FALSE),
        stringsAsFactors = FALSE)
      all_hub_taxa[[result_name]] <- hub_df
    }
    
    cat("  Edges:", nrow(edges_df), "| Modularity:", round(mod, 3), "| Modules:", n_mod,
        "| Hubs:", if (hubs_called) length(hub_nodes) else "not called (< 100 edges)", "\n")
    
    network_summary <- rbind(network_summary, data.frame(
      Year = yr, Compartment = comp, Management = mgmt,
      n_paired_samples = length(common_cooccur),
      n_bacteria = ntaxa(ps_bac_filt), n_fungi = ntaxa(ps_fun_filt), n_nodes = igraph::vcount(ig),
      n_edges = nrow(edges_df), n_positive = sum(edges_df$correlation > 0),
      n_negative = sum(edges_df$correlation < 0),
      prop_negative = round(sum(edges_df$correlation < 0) / nrow(edges_df), 3),
      mean_abs_correlation = round(mean(abs(edges_df$correlation)), 3),
      modularity = round(mod, 3), n_modules = n_mod, avg_degree = round(mean(deg), 2),
      density = round(igraph::edge_density(ig), 4), hubs_called = hubs_called,
      n_hubs = if (hubs_called) length(hub_nodes) else NA,
      hub_bac = if (hubs_called) sum(hub_kingdoms == "Bacteria") else NA,
      hub_fun = if (hubs_called) sum(hub_kingdoms == "Fungi") else NA,
      stringsAsFactors = FALSE))
  }
}

# ========================================
# COMPILE + SAVE
# ========================================
hub_all <- bind_rows(all_hub_taxa)
all_edges <- if (length(all_network_results) > 0) bind_rows(all_network_results) else data.frame()
write.csv(network_summary, "cross_kingdom_network_summary.csv", row.names = FALSE)
write.csv(all_edges,       "cross_kingdom_all_edges.csv",       row.names = FALSE)
write.csv(hub_all,         "hub_taxa_YrCompMgmt.csv",           row.names = FALSE)
write.csv(skipped,         "network_skipped.csv",               row.names = FALSE)

options(width = 250, max.print = 1e5)
cat("\n#################### REPORT TO PASTE BACK ####################\n")
cat("Networks built:", nrow(network_summary), "| hubs called in:", sum(network_summary$hubs_called),
    "| Total edges:", nrow(all_edges), "| Total hubs:", nrow(hub_all), "\n")
cat("\n[N1] Network summary (Table 1)\n"); print(network_summary, row.names = FALSE)
cat("\n[N2] Not built\n"); if (nrow(skipped)) print(skipped, row.names = FALSE) else cat("(none)\n")
cat("\n#################### END ####################\n")


###############################################################################
###############################################################################
##  PART I — FIGURE 5: CROSS-KINGDOM NETWORK SUMMARY
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — FIGURE 5 (NEW CODE): cross-kingdom network summary
# -----------------------------------------------------------------------------
# WHY: the Results cite Figure 5 for network size and hubs (L417-418), but no
#   Figure 5 existed in the submission and no code produced one. Full network
#   drawings are unreadable at 600-270,000 edges, so the figure shows the
#   network metrics the text reports, from PART F's summary table.
# INPUT: tables/cross_kingdom_network_summary.csv (PART F).
# PANELS (rows = compartment, columns = crop year, x = management):
#   A  edges per network (log10 scale; labels = edge counts)
#   B  hubs per network, split bacteria / fungi (hubs called within kingdom)
#   C  proportion of negative edges (dashed line = 0.5)
#   2019 aboveground marked "not built (n < 20)" (bacterial pairing).
# Colours: management palette (organic green); kingdoms as in Figure 4.
# Descriptive only: one network per stratum, so differences are not tested.
# Layout: two-line row strips, headroom for edge labels, "not built" kept off
#   the dashed line in C. Numbers = PART F header (no new findings).
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(cowplot); library(scales)
})
base_dir <- "~/Desktop/Paper/NEW_R_Code"
tab_dir  <- file.path(base_dir, "tables")

management_colors <- c("Conventional" = "#bd461d", "No-Till" = "#0d3660", "Organic" = "#005b40")
kingdom_colors    <- c("Bacteria" = "#83331D", "Fungi" = "#22569F")
yr_lab   <- c("2018" = "2018 Soybean", "2019" = "2019 Wheat", "2020" = "2020 Maize")
comp_lab <- c("aboveground" = "Above-\nground", "belowground" = "Below-\nground")

ns <- read.csv(file.path(tab_dir, "cross_kingdom_network_summary.csv"), stringsAsFactors = FALSE)
ns$Year <- as.character(ns$Year)
grid_all <- expand.grid(Year = names(yr_lab), Compartment = names(comp_lab),
                        Management = names(management_colors), stringsAsFactors = FALSE)
net <- grid_all %>% left_join(ns, by = c("Year", "Compartment", "Management")) %>%
  dplyr::mutate(built = !is.na(n_edges),
         Year_f = factor(yr_lab[Year], levels = yr_lab),
         Comp_f = factor(comp_lab[Compartment], levels = comp_lab),
         Management = factor(Management, levels = names(management_colors)))
not_built <- net %>% dplyr::filter(!built) %>% distinct(Year_f, Comp_f)

fig5_theme <- theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", size = 14.3, colour = "black"),
        strip.text.y = element_text(face = "bold", size = 13, colour = "black", angle = -90),
        strip.background = element_rect(fill = "grey92", colour = NA),
        axis.text = element_text(face = "bold", colour = "black"),
        axis.text.x = element_text(angle = 30, hjust = 1),
        axis.title = element_text(face = "bold", colour = "black"),
        legend.title = element_text(face = "bold"), legend.text = element_text(face = "bold"))
nb_label <- function(y) geom_text(data = not_built, aes(x = 2, y = y), label = "not built\n(n < 20)",
                                  inherit.aes = FALSE, size = 3.2, fontface = "italic", colour = "grey40")

p_edges <- ggplot(dplyr::filter(net, built), aes(Management, n_edges, fill = Management)) +
  geom_col(width = .7) +
  geom_text(aes(label = comma(n_edges)), vjust = -.4, size = 3.5, fontface = "bold") +
  nb_label(1e3) +
  scale_y_log10(labels = comma, expand = expansion(mult = c(0, .35))) +
  scale_fill_manual(values = management_colors, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  facet_grid(Comp_f ~ Year_f, drop = FALSE) +
  labs(x = NULL, y = "Edges (log scale)") + fig5_theme

hubs_long <- net %>% dplyr::filter(built) %>%
  dplyr::select(Year_f, Comp_f, Management, Bacteria = hub_bac, Fungi = hub_fun) %>%
  pivot_longer(c(Bacteria, Fungi), names_to = "Kingdom", values_to = "Hubs")
p_hubs <- ggplot(hubs_long, aes(Management, Hubs, fill = Kingdom)) +
  geom_col(width = .7) +
  nb_label(130) +
  scale_fill_manual(values = kingdom_colors) +
  scale_x_discrete(drop = FALSE) +
  facet_grid(Comp_f ~ Year_f, drop = FALSE) +
  labs(x = NULL, y = "Hub taxa", fill = "Kingdom") + fig5_theme

p_neg <- ggplot(dplyr::filter(net, built), aes(Management, prop_negative, colour = Management)) +
  geom_hline(yintercept = .5, linetype = "dashed", colour = "grey50") +
  geom_point(size = 3.5) +
  nb_label(.4) +
  scale_colour_manual(values = management_colors, guide = "none") +
  scale_y_continuous(limits = c(.3, .6)) +
  scale_x_discrete(drop = FALSE) +
  facet_grid(Comp_f ~ Year_f, drop = FALSE) +
  labs(x = NULL, y = "Proportion negative edges") + fig5_theme

fig5 <- plot_grid(p_edges, p_hubs, p_neg, ncol = 1, labels = c("A", "B", "C"),
                  label_size = 16, label_fontface = "bold", align = "v", axis = "lr")
# Figure 5 dropped: networks are reported as Table 3 (built below), not a figure.
# print(fig5)

# ---- Table 3: cross-kingdom network summary (layout of the submitted table) --
# Unbuilt networks dropped (noted below the table); hubs "-" where not called.
table3_networks <- net %>%
  dplyr::filter(built) %>%
  dplyr::arrange(Year, Compartment, Management) %>%
  transmute(Year, Compartment, Management = as.character(Management),
            n = n_paired_samples,
            `Bacterial nodes` = n_bacteria, `Fungal nodes` = n_fungi,
            Edges = n_edges, `Positive edges` = n_positive, `Negative edges` = n_negative,
            `Proportion negative` = prop_negative, `Mean |r|` = mean_abs_correlation,
            Modularity = modularity, Modules = n_modules, `Mean degree` = avg_degree,
            Density = density,
            Hubs             = ifelse(hubs_called %in% TRUE, as.character(n_hubs),  "-"),
            `Bacterial hubs` = ifelse(hubs_called %in% TRUE, as.character(hub_bac), "-"),
            `Fungal hubs`    = ifelse(hubs_called %in% TRUE, as.character(hub_fun), "-"))
print(as.data.frame(table3_networks, check.names = FALSE), row.names = FALSE)

not_built_txt <- net %>% dplyr::filter(!built) %>% distinct(Year, Compartment) %>%
  dplyr::mutate(lab = paste(Compartment, Year)) %>% pull(lab)
t3_note <- paste0(
  "n, number of paired samples; bacterial and fungal nodes, number of ASVs of each kingdom retained in the network; ",
  "edges, number of significant bacterium-fungus correlations (Spearman on CLR-transformed counts, |r| >= 0.3, FDR < 0.05); ",
  "proportion negative, negative edges as a fraction of all edges; mean |r|, mean absolute correlation across edges; ",
  "modularity and modules, from fast-greedy community detection; mean degree, mean number of edges per node; ",
  "density, realised edges as a fraction of all possible edges; hubs, ASVs in the top 10% of both degree and ",
  "betweenness centrality within their kingdom in each network, partitioned into bacterial and fungal; ",
  "-, hubs not called (fewer than 100 edges).",
  if (length(not_built_txt)) paste0(" Networks could not be constructed for: ",
                                    paste(not_built_txt, collapse = ", "), ".") else "")
save_tab(table3_networks, "Table1",
         title = "Table 1. Cross-kingdom bipartite network summary. Network topology by crop year, compartment and management system for co-occurrence networks built from paired fungal and bacterial samples.",
         note = t3_note, blank_cols = c("Year", "Compartment"))

cat("\n[I1] Figure 5 data (from PART F)\n")
print(net %>% transmute(Year, Compartment, Management, built, n_edges, hub_bac, hub_fun, prop_negative),
      row.names = FALSE)

# =============================================================================
# END OF FILE
# =============================================================================

##  PART N — CONSENSUS TAXA (REVIEWER 2, MAJOR 3c)
###############################################################################
###############################################################################
# WHAT IT ANSWERS: which ASVs do ISA, DA, random forest and network hubs agree
#   on, and which management system are they higher or lower in?
# METHOD: an ASV counts if found by >= 2 of the 4 analyses in a kingdom x
#   compartment x year stratum (sequence-keyed, first 180 bp, as PART G).
#   Direction from DESeq2: "higher in X" = higher than both other systems;
#   "lower in X" = lower than both; otherwise "mixed or one contrast".
#   Excluded: Buchnera (aphid endosymbiont); Ralstonia 2018/2019
#   (contaminant-like, PART K). Fungal phylum set from class (fixes the few
#   CONSTAX rows where phylum and class disagree).
# OUTPUTS (tables/): Table_main_consensus_by_management.csv (replaces S13),
#   Table_S_consensus_ASVs.csv; printed figure.
# FINDINGS (run 2026-11-27)
#   All four analyses agree on 69 ASVs (fungi 33, bacteria 36), mostly
#   belowground. 3+ analyses: fungi 22-102 per stratum, bacteria 7-163.
#   Belowground, the commonest one-sided pattern is LOWER IN NO-TILL (lower
#   than both chisel-plowed systems): bacteria 22.7%, fungi 19.6% of 3+ ASVs;
#   it outnumbers "higher in no-till" in 5 of 6 belowground strata.
#   Fungi belowground: higher in organic 34.1%. Bacteria belowground 2020:
#   lower in organic largest (29 of 61). Bacteria aboveground 2020: higher in
#   organic 81 of 149 (stratum awaiting the K7 carry-over check).
#   Recurring all-four taxa: Linnemannia, Minimedusa, Sordariales (lower in
#   no-till, 2018 + 2020); Dothidotthiaceae (higher in organic, 2018 + 2019);
#   Rhizophlyctis (higher in no-till, 2018 + 2020).
###############################################################################
suppressPackageStartupMessages({ library(phyloseq); library(vegan); library(dplyr); library(tidyr); library(ggplot2); library(cowplot) })
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate; summarise <- dplyr::summarise; count <- dplyr::count
base_dir <- "~/Desktop/Paper/NEW_R_Code"; rds_dir <- file.path(base_dir, "rds"); tab_dir <- file.path(base_dir, "tables")
YEARS <- c("2018", "2019", "2020"); STAGES <- c("Vegetative", "Inflorescence", "Reproductive")
MGMT <- c("Conventional", "No-Till", "Organic"); COMPS <- c("aboveground", "belowground")
set_code <- c(Fungi = "fun", Bacteria = "bac"); NPERM <- 999
key180 <- function(s) toupper(substr(as.character(s), 1, 180))
options(width = 220, max.print = 1e5)
KINGS <- c("Fungi", "Bacteria")
crops <- c("2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
pattern_colors <- c("Higher in conventional" = "#bd461d", "Higher in no-till" = "#0d3660", "Higher in organic" = "#005b40",
                    "Lower in conventional"  = "#e89a7a", "Lower in no-till"  = "#7b93c4", "Lower in organic"  = "#6fb89c",
                    "Mixed or one contrast"  = "grey85")
clean <- function(x) sub("^[a-z]__", "", trimws(as.character(x)))
ok    <- function(x) !is.na(x) & x != "" & !grepl("unidentified|uncultured|unknown|metagenome|incertae|^NA$", x, ignore.case = TRUE)
km_of <- function(x) ifelse(grepl("Bacter", x, ignore.case = TRUE), "Bacteria", "Fungi")

tax <- bind_rows(lapply(KINGS, function(k) bind_rows(lapply(YEARS, function(y) {
  ps <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_ps_prerare.rds")))
  tt <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
  best <- apply(tt[, intersect(c("Genus", "Family", "Order", "Class", "Phylum"), names(tt))], 1, function(r) {
    r <- clean(r); r <- r[ok(r)]; if (length(r)) r[1] else "Unclassified" })
  data.frame(Kingdom = k, Year = y, ASV = taxa_names(ps), Sequence = key180(as.character(refseq(ps))[taxa_names(ps)]),
             Taxon = best, Phylum = clean(tt$Phylum), Class = clean(tt$Class),
             tax_string = apply(tt, 1, paste, collapse = ";"), stringsAsFactors = FALSE)
}))))
cmap <- tax %>% dplyr::filter(ok(Class), ok(Phylum)) %>% dplyr::count(Kingdom, Class, Phylum) %>%
  group_by(Kingdom, Class) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup() %>% dplyr::select(Kingdom, Class, Phylum_fix = Phylum)
tax <- tax %>% left_join(cmap, by = c("Kingdom", "Class")) %>%
  dplyr::mutate(Phylum = ifelse(!is.na(Phylum_fix), Phylum_fix, ifelse(ok(Phylum), Phylum, "Unclassified"))) %>% dplyr::select(-Phylum_fix)
tax_seq <- tax %>% distinct(Kingdom, Year, Sequence, .keep_all = TRUE) %>% dplyr::select(-ASV)

isa_n <- read.csv(file.path(tab_dir, "isa_ALL_long.csv"), stringsAsFactors = FALSE) %>% dplyr::filter(!is.na(ASV))
da_n  <- read.csv(file.path(tab_dir, "DESeq2_all_results_by_compartment.csv"), stringsAsFactors = FALSE) %>%
  dplyr::filter(as.logical(significant) %in% TRUE, factor_type == "Management")
rf_n  <- read.csv(file.path(tab_dir, "Supplementary_Table_RF2_ClassifierTaxa.csv"), stringsAsFactors = FALSE)
hub_n <- read.csv(file.path(tab_dir, "hub_taxa_YrCompMgmt.csv"), stringsAsFactors = FALSE)

id_hits <- bind_rows(
  isa_n %>% transmute(Kingdom, Year = as.character(Year), Compartment = tolower(Tissue), ASV = as.character(ASV), method = "ISA"),
  da_n  %>% transmute(Kingdom, Year = as.character(Year), Compartment, ASV = as.character(ASV), method = "DA"),
  hub_n %>% transmute(Kingdom = km_of(Kingdom), Year = as.character(Year), Compartment = gsub("-", "", tolower(Compartment)),
                      ASV = as.character(ASV), method = "Hub")) %>%
  inner_join(tax %>% dplyr::select(Kingdom, Year, ASV, Sequence), by = c("Kingdom", "Year", "ASV")) %>% dplyr::select(-ASV)
rf_hits <- rf_n %>% dplyr::filter(tolower(Compartment) %in% COMPS, !is.na(Sequence)) %>%
  transmute(Kingdom = km_of(Kingdom), Compartment = tolower(Compartment), Year = Years_present, Sequence = key180(Sequence), method = "RF") %>%
  separate_rows(Year, sep = ",\\s*")
hits <- bind_rows(id_hits, rf_hits) %>% distinct()

da_pat <- da_n %>% transmute(Kingdom, Year = as.character(Year), Compartment, ASV = as.character(ASV), comparison, winner = enriched_in) %>%
  inner_join(tax %>% dplyr::select(Kingdom, Year, ASV, Sequence), by = c("Kingdom", "Year", "ASV")) %>%
  dplyr::mutate(loser = mapply(function(cmp, w) setdiff(strsplit(cmp, "_vs_")[[1]], w)[1], comparison, winner)) %>%
  distinct(Kingdom, Year, Compartment, Sequence, comparison, winner, loser) %>%
  group_by(Kingdom, Year, Compartment, Sequence) %>%
  dplyr::summarise(Pattern = { tw <- table(winner); tl <- table(loser)
  if (any(tw >= 2)) paste("Higher in", tolower(names(tw)[tw >= 2][1]))
  else if (any(tl >= 2)) paste("Lower in", tolower(names(tl)[tl >= 2][1]))
  else "Mixed or one contrast" }, .groups = "drop")

cons <- hits %>% group_by(Kingdom, Year, Compartment, Sequence) %>%
  dplyr::summarise(n_methods = n_distinct(method), Methods = paste(sort(unique(method)), collapse = " + "), .groups = "drop") %>%
  dplyr::filter(n_methods >= 2) %>%
  left_join(da_pat, by = c("Kingdom", "Year", "Compartment", "Sequence")) %>%
  left_join(tax_seq, by = c("Kingdom", "Year", "Sequence")) %>%
  dplyr::mutate(Pattern = ifelse(is.na(Pattern), "Mixed or one contrast", Pattern),
         Excluded = case_when(Kingdom == "Bacteria" & grepl("Buchnera", tax_string) ~ "aphid endosymbiont",
                              Kingdom == "Bacteria" & Year %in% c("2018", "2019") & grepl("Ralstonia", tax_string) ~ "contaminant-like",
                              TRUE ~ ""))
keep <- cons %>% dplyr::filter(Excluded == "")

tab_main <- keep %>% group_by(Kingdom, Compartment, Year) %>%
  dplyr::summarise(`2+ analyses` = n(), `3+ analyses` = sum(n_methods >= 3), `All four` = sum(n_methods == 4), .groups = "drop") %>%
  left_join(keep %>% dplyr::filter(n_methods >= 3) %>% dplyr::count(Kingdom, Compartment, Year, Pattern) %>%
              pivot_wider(names_from = Pattern, values_from = n, values_fill = 0),
            by = c("Kingdom", "Compartment", "Year")) %>%
  dplyr::mutate(across(where(is.numeric), ~ replace_na(.x, 0)), `Crop year` = paste0(crops[Year], " (", Year, ")")) %>%
  dplyr::select(Kingdom, Compartment, `Crop year`, `2+ analyses`, `3+ analyses`, `All four`, any_of(names(pattern_colors))) %>%
  dplyr::arrange(factor(Kingdom, KINGS), Compartment, factor(`Crop year`, paste0(crops[c("2018", "2019", "2020")], " (", c("2018", "2019", "2020"), ")")))
write.csv(tab_main, file.path(tab_dir, "Table_main_consensus_by_management.csv"), row.names = FALSE)
save_tab(tab_main, "Table3", blank_cols = c("Kingdom", "Compartment"))
write.csv(cons %>% dplyr::arrange(Kingdom, Compartment, Year, dplyr::desc(n_methods), Taxon),
          file.path(tab_dir, "Table_S_consensus_ASVs.csv"), row.names = FALSE)

# ---- GitHub datasets 1-6 (phylum fix applied to fungal + bacterial ASVs) -----
# Phylum is reset from class (majority phylum per class, `cmap` above) wherever
# a dataset has ASV + Year + Phylum columns. Only rows where the fix changes the
# phylum are touched; unassigned phyla are left as they were.
fix_phylum <- function(df, kingdom = NULL, label = "") {
  if (!all(c("ASV", "Year", "Phylum") %in% names(df))) {
    cat(sprintf("  %-10s no ASV/Year/Phylum columns, left as is\n", label)); return(df) }
  kg  <- if ("Kingdom" %in% names(df)) km_of(df$Kingdom) else rep(kingdom, nrow(df))
  new <- tax$Phylum[match(paste(kg, df$Year, df$ASV), paste(tax$Kingdom, tax$Year, tax$ASV))]
  chg <- !is.na(new) & new != "Unclassified" & (is.na(df$Phylum) | clean(df$Phylum) != new)
  cat(sprintf("  %-10s phylum changed in %d of %d rows\n", label, sum(chg), nrow(df)))
  df$Phylum[chg] <- new[chg]
  df
}
read_tab <- function(f) {                     # tables written to tab_dir or the working dir
  p <- if (file.exists(file.path(tab_dir, f))) file.path(tab_dir, f) else f
  if (!file.exists(p)) { cat("  missing:", f, "\n"); return(NULL) }
  d <- read.csv(p, check.names = FALSE, stringsAsFactors = FALSE)
  if ("Year" %in% names(d)) d$Year <- as.character(d$Year)
  d
}
save_dataset <- function(df, name) {              # .csv for GitHub + .xlsx as submitted
  if (is.null(df)) return(invisible(NULL))
  od <- out_dir_for(name)
  write.csv(df, file.path(od, paste0(name, ".csv")), row.names = FALSE)
  openxlsx::write.xlsx(as.data.frame(df), file.path(od, paste0(name, ".xlsx")), overwrite = TRUE)
  cat("saved:", file.path("Datasets_GitHub", name), "(.csv + .xlsx)\n")
}

cat("\n[N-datasets] phylum fix + GitHub datasets\n")
d1 <- read_tab("isa_ALL_long.csv");                                     if (!is.null(d1)) d1 <- fix_phylum(d1, label = "Dataset1")
d2 <- read_tab("DESeq2_Fungi_SignificantASVs_by_compartment.csv");      if (!is.null(d2)) d2 <- fix_phylum(d2, "Fungi",    "Dataset2")
d3 <- read_tab("DESeq2_Bacteria_SignificantASVs_by_compartment.csv");   if (!is.null(d3)) d3 <- fix_phylum(d3, "Bacteria", "Dataset3")
d4 <- read_tab("hub_taxa_YrCompMgmt.csv");                              if (!is.null(d4)) d4 <- fix_phylum(d4, label = "Dataset4")
d5 <- read_tab("Supplementary_Table_RF2_ClassifierTaxa.csv")            # taxonomy label only, no Phylum column
d6 <- cons %>% dplyr::arrange(Kingdom, Compartment, Year, dplyr::desc(n_methods), Taxon)   # already fixed above

save_dataset(d1, "Dataset1_IndicatorSpeciesAnalysisTaxa")
save_dataset(d2, "Dataset2_DifferentialAbundance_FungalTaxa")
save_dataset(d3, "Dataset3_DifferentialAbundance_BacterialTaxa")
save_dataset(d4, "Dataset4_HubTaxaTable")
save_dataset(d5, "Dataset5_RandomForest_ClassifierTaxa")
save_dataset(d6, "Dataset6_ConsensusTaxa")

fd <- keep %>% dplyr::filter(n_methods >= 3, Taxon != "Unclassified", Taxon != Phylum) %>%
  group_by(Kingdom, Compartment, Year, Taxon, Phylum) %>%
  dplyr::summarise(n_ASVs = n(), all_four = any(n_methods == 4),
            pattern = { t <- table(Pattern); top <- names(t)[t == max(t)]; if (length(top) > 1) "Mixed or one contrast" else top },
            .groups = "drop")
top_taxa <- fd %>% group_by(Kingdom, Taxon, Phylum) %>% dplyr::summarise(n_strata = n(), n_asv = sum(n_ASVs), .groups = "drop") %>%
  dplyr::filter(n_strata >= 2) %>% group_by(Kingdom) %>% dplyr::arrange(dplyr::desc(n_strata), dplyr::desc(n_asv), .by_group = TRUE) %>%
  slice_head(n = 25) %>% ungroup() %>% dplyr::arrange(Kingdom, Phylum, n_strata)
fp <- fd %>% inner_join(top_taxa %>% dplyr::select(Kingdom, Taxon, Phylum), by = c("Kingdom", "Taxon", "Phylum")) %>%
  dplyr::mutate(Kingdom = factor(Kingdom, KINGS),
         Compartment = factor(Compartment, COMPS, c("Aboveground", "Belowground")),
         x = factor(paste0(crops[Year], "\n", Year), paste0(crops, "\n", names(crops))),
         pattern = factor(pattern, names(pattern_colors)),
         row = factor(paste0(Taxon, " (", Phylum, ")"), unique(paste0(top_taxa$Taxon, " (", top_taxa$Phylum, ")"))))

fig_consensus <- ggplot(fp, aes(x, row)) +
  geom_point(aes(size = n_ASVs, fill = pattern), shape = 21, colour = "grey25", stroke = 0.3) +
  geom_point(data = dplyr::filter(fp, all_four), aes(size = n_ASVs), shape = 21, fill = NA, colour = "black", stroke = 1.3, show.legend = FALSE) +
  facet_grid(Kingdom ~ Compartment, scales = "free_y", space = "free_y") +
  scale_fill_manual(values = pattern_colors, name = NULL, drop = FALSE) +
  scale_size_area(max_size = 7, name = "Consensus ASVs") +
  labs(x = NULL, y = NULL,
       caption = paste("Taxa with ASVs found by 3+ of ISA, DA, RF and hub analyses in 2+ strata.",
                       "Dark = higher than both other systems; light = lower than both. Black ring = an ASV found by all four.")) +
  theme_bw(base_size = 12) +
  theme(strip.text = element_text(face = "bold"), axis.text = element_text(colour = "black"),
        panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical",
        plot.caption = element_text(hjust = 0, size = 9)) +
  guides(fill = guide_legend(nrow = 3, override.aes = list(size = 4)),
         size = guide_legend(override.aes = list(fill = "grey70")))
# Consensus taxa are reported as Table 2 (not a figure); plot kept for checking only.
# print(fig_consensus)

cat("\n#################### REPORT N ####################\n")
cat("\n[N1] Consensus ASVs per stratum (replaces Table S13)\n"); print(as.data.frame(tab_main), row.names = FALSE)
cat("\n[N2] ASVs found by all four analyses\n")
print(as.data.frame(keep %>% dplyr::filter(n_methods == 4) %>% dplyr::select(Kingdom, Compartment, Year, Taxon, Phylum, Pattern) %>%
                      dplyr::arrange(Kingdom, Compartment, Year, Taxon)), row.names = FALSE)
cat("\n#################### END N ####################\n")



###############################################################################
###############################################################################
###############################################################################
##
##  SECTION 3 — SUPPLEMENT
##
###############################################################################
###############################################################################
###############################################################################

##  PART M — SAMPLE ACCOUNTING AND LOSS BIAS ON THE FINAL RAREFIED SET
##           (REVIEWER 2, MAJOR 2 AND L268)
###############################################################################
###############################################################################
# =============================================================================
# WHY: the loss-bias table in the draft letter (loss_bias_fisher.csv,
#   2026-11-18) was built before rarefaction (1,080 bacterial / 1,094 fungal
#   samples). The letter must quote the final set (1,029 / 1,033).
# DESIGN per management x stage x compartment cell: 4 plots x 3 replicates x
#   2 tissues = 24; 2019 aboveground = 12 (leaf + stem combined).
# TESTS: Fisher's exact on retained vs lost, BH within step.
#   M1 design -> final set; M2 rarefaction step only; M3 plots per stratum.
# OUTPUTS (tables/): sample_accounting_final_cells.csv,
#   loss_bias_fisher_final.csv, plot_coverage_final.csv
# FINDINGS (run 2026-11-27)
#  TOTALS: bacteria 414 / 221 / 394 = 1,029; fungi 340 / 294 / 399 = 1,033
#    (2018 / 2019 / 2020; design 1,188 per kingdom).
#  M1 DESIGN -> FINAL: management-related loss in 3 of 12 strata (BH < 0.05):
#    fungi 2019 aboveground (organic 33% lost; mostly the organic C2 samples
#    not used), fungi 2018 belowground (no-till 3% vs 15%), bacteria 2020
#    aboveground (conventional 15% vs 3-4%). Stage-related loss: fungi 2018
#    aboveground (vegetative 47%), fungi 2019 aboveground (vegetative 39%),
#    bacteria 2019 aboveground. Compartment: bacteria 2019 (aboveground 73%),
#    fungi 2018 and 2020 (aboveground higher).
#  M2 RAREFACTION STEP ONLY: no management association (all BH >= 0.24).
#  M3 PLOTS: all 12 plots in every stratum except 2019 aboveground (bacteria
#    3-10 plots per stage; fungi vegetative 8 plots, organic C2 absent).
#  LETTER (R2 L268): "Sample loss at rarefaction was not associated with
#    management in any stratum (Fisher's exact tests, BH-adjusted p >= 0.24).
#    Across all processing steps, loss differed among management systems in
#    three of twelve strata, and all twelve plots were retained in every
#    stratum except 2019 aboveground." Replaces the draft "no management
#    effect anywhere" (that was pre-rarefaction).
# =============================================================================
suppressPackageStartupMessages({ library(phyloseq); library(vegan); library(dplyr); library(tidyr); library(ggplot2); library(cowplot) })
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate; summarise <- dplyr::summarise; count <- dplyr::count
base_dir <- "~/Desktop/Paper/NEW_R_Code"; rds_dir <- file.path(base_dir, "rds"); tab_dir <- file.path(base_dir, "tables")
YEARS <- c("2018", "2019", "2020"); STAGES <- c("Vegetative", "Inflorescence", "Reproductive")
MGMT <- c("Conventional", "No-Till", "Organic"); COMPS <- c("aboveground", "belowground")
set_code <- c(Fungi = "fun", Bacteria = "bac"); NPERM <- 999
key180 <- function(s) toupper(substr(as.character(s), 1, 180))
options(width = 220, max.print = 1e5)
COMPS <- c("aboveground", "belowground")
samples_of <- function(k, y, stage) {
  ps <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_ps_", stage, ".rds")))
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  data.frame(Kingdom = k, Year = y, set = stage, Sample = rownames(sd),
             Compartment = as.character(sd$Compartment), Management = as.character(sd$Management),
             Stage = as.character(sd$Growth_Stage_Description),
             plot = sub(".*?(T[1-4]R[0-9]+).*", "\\1", as.character(sd$Plots)), stringsAsFactors = FALSE)
}
S <- bind_rows(lapply(names(set_code), function(k) bind_rows(lapply(YEARS, function(y)
  bind_rows(samples_of(k, y, "prerare"), samples_of(k, y, "rare"))))))
S <- S %>% dplyr::filter(Management %in% MGMT, Stage %in% STAGES, Compartment %in% COMPS)

design <- expand.grid(Kingdom = names(set_code), Year = YEARS, Compartment = COMPS, Management = MGMT,
                      Stage = STAGES, stringsAsFactors = FALSE) %>%
  dplyr::mutate(expected = ifelse(Year == "2019" & Compartment == "aboveground", 12, 24))
cnt <- S %>% dplyr::count(Kingdom, Year, set, Compartment, Management, Stage) %>%
  pivot_wider(names_from = set, values_from = n, values_fill = 0)
cells_m <- design %>% left_join(cnt, by = c("Kingdom", "Year", "Compartment", "Management", "Stage")) %>%
  dplyr::mutate(before_rarefaction = coalesce(prerare, 0L), retained = coalesce(rare, 0L)) %>% dplyr::select(-prerare, -rare) %>%
  dplyr::mutate(pct_retained = round(100 * retained / expected, 1))

fisher_row <- function(d, fac, scope, denom, step) {
  tb <- d %>% group_by(.data[[fac]]) %>% dplyr::summarise(n = sum(.data[[denom]]), ret = sum(retained), .groups = "drop") %>%
    dplyr::mutate(lost = pmax(n - ret, 0))
  p <- if (sum(tb$lost) == 0) 1 else fisher.test(as.matrix(tb[, c("ret", "lost")]))$p.value
  data.frame(step = step, scope = scope, factor = fac, eligible = sum(tb$n), lost = sum(tb$lost),
             pct_lost_by_level = paste(sprintf("%s %d%% (%d/%d)", tb[[fac]], round(100 * tb$lost / pmax(tb$n, 1)),
                                               tb$lost, tb$n), collapse = "; "), p = signif(p, 3))
}
FT <- list()
for (step in c("design -> final", "rarefaction only")) {
  denom <- if (step == "design -> final") "expected" else "before_rarefaction"
  for (k in names(set_code)) for (y in YEARS) {
    d <- cells_m %>% dplyr::filter(Kingdom == k, Year == y)
    FT[[paste(step, k, y)]] <- fisher_row(d, "Compartment", paste(k, y, "all"), denom, step)
    for (cp in COMPS) {
      dc <- d %>% dplyr::filter(Compartment == cp)
      FT[[paste(step, k, y, cp, "M")]] <- fisher_row(dc, "Management", paste(k, y, cp), denom, step)
      FT[[paste(step, k, y, cp, "S")]] <- fisher_row(dc, "Stage", paste(k, y, cp), denom, step)
    }
  }
}
FT <- bind_rows(FT) %>% group_by(step) %>% dplyr::mutate(p_BH = signif(p.adjust(p, "BH"), 3)) %>% ungroup()
cover <- S %>% dplyr::filter(set == "rare") %>% group_by(Kingdom, Year, Compartment, Stage) %>%
  dplyr::summarise(samples = n(), plots = n_distinct(plot), .groups = "drop") %>% dplyr::mutate(all_12_plots = plots == 12)

write.csv(cells_m, file.path(tab_dir, "sample_accounting_final_cells.csv"), row.names = FALSE)
write.csv(FT,      file.path(tab_dir, "loss_bias_fisher_final.csv"),        row.names = FALSE)
write.csv(cover,   file.path(tab_dir, "plot_coverage_final.csv"),           row.names = FALSE)
save_tab(list(Sample_accounting = cells_m, Loss_bias_Fisher = FT, Plot_coverage = cover),
         "SupplementalTable14")

cat("\n#################### REPORT M ####################\n")
cat("\n[M0] Totals (design 1,188 per kingdom)\n")
print(as.data.frame(cells_m %>% group_by(Kingdom, Year) %>%
                      dplyr::summarise(expected = sum(expected), before_rarefaction = sum(before_rarefaction), retained = sum(retained), .groups = "drop")),
      row.names = FALSE)
cat("\n[M1] Loss bias, design -> final set\n"); print(as.data.frame(FT %>% dplyr::filter(step == "design -> final")), row.names = FALSE)
cat("\n[M2] Loss bias at the rarefaction step only\n"); print(as.data.frame(FT %>% dplyr::filter(step == "rarefaction only")), row.names = FALSE)
cat("\n[M3] Strata missing any of the 12 plots\n")
mc <- cover %>% dplyr::filter(!all_12_plots); if (nrow(mc)) print(as.data.frame(mc), row.names = FALSE) else cat("none\n")
cat("\n#################### END M ####################\n")


###############################################################################
###############################################################################
###############################################################################
###############################################################################
##  PART B — SUPP FIG 8: ISA HEATMAPS (former Figure 3) + DESeq2 VOLCANO GRIDS
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — FIGURES: ISA HEATMAPS (Figure 3) + DESeq2 VOLCANO PLOTS
# Reads outputs of the ISA + DESeq2 script; runs no statistics. Prints only.
# -----------------------------------------------------------------------------
# INPUTS
#   rds/isa_cache.rds                          -> ISA heatmaps
#   tables/DESeq2_all_results_by_compartment.csv -> volcano plots
# FIGURE CODE = ORIGINAL (KBS_combined_analysis.R sections 5 and 14):
#   ISA: make_year_heatmap / heatmap_grob / build_isa_block unchanged; top 15
#     indicators per stratum (abundance-ranked), white -> year colour, panels
#     A-B fungi, C-D bacteria, aboveground | belowground. Strata on the
#     unadjusted-p fallback carry "(unadjusted p<0.05)" in the column title
#     (bacteria 2019 aboveground, fungi 2020 aboveground in this run).
#   Volcano: make_volcano unchanged (management / growth-stage palettes,
#     dashed lines at |log2FC| = 1 and padj = 0.05), 3 x 3 grid of
#     year x comparison.
# WHAT CHANGED: volcano grids are now one per kingdom x factor x COMPARTMENT
#   (8 grids; submitted version pooled compartments, 4 grids). Panels from
#   run-confounded contrasts (2019 belowground, Vegetative vs later stages)
#   are marked "C2 roots: separate run" in the title. Organic = green
#   (#005b40, original palette).
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(gridExtra)
  library(ComplexHeatmap)
  library(circlize)
})

filter <- dplyr::filter
mutate <- dplyr::mutate

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")

# ---- original palettes ----------------------------------------------------------------
management_colors   <- c("Conventional" = "#bd461d", "No-Till" = "#0d3660", "Organic" = "#005b40")
growth_stage_colors <- c("Vegetative" = "#7c2529", "Inflorescence" = "#5d325d", "Reproductive" = "#ee8868")
year_colors         <- c("2018" = "#6f8740", "2019" = "#bc8400", "2020" = "#ffba2c")

years         <- c("2018", "2019", "2020")
ISA_TOP_N     <- 15
PADJ_CUTOFF   <- 0.05
LOG2FC_CUTOFF <- 1


# ##############################################################################
# PART 1 — ISA HEATMAPS (Figure 3), original code
# ##############################################################################
isa_cache <- readRDS(file.path(rds_dir, "isa_cache.rds"))
get_isa   <- function(kingdom, tissue, year) isa_cache[[paste(kingdom, tissue, year, sep = "|")]]

isa_head <- function(res, n) {
  if (is.null(res)) return(NULL)
  k <- min(n, nrow(res$matrix))
  res$matrix          <- res$matrix[seq_len(k), , drop = FALSE]
  res$labels_plain    <- res$labels_plain[seq_len(k)]
  res$labels_with_id  <- res$labels_with_id[seq_len(k)]
  res$asv_id          <- res$asv_id[seq_len(k)]
  res$indicator_group <- res$indicator_group[seq_len(k)]
  res$abund           <- res$abund[seq_len(k)]
  res
}

make_year_heatmap <- function(res, year, show_asv) {
  mat      <- res$matrix
  row_labs <- if (show_asv) res$labels_with_id else res$labels_plain
  col_fun  <- colorRamp2(c(0, max(mat, na.rm = TRUE)), c("white", year_colors[year]))
  crop      <- switch(year, "2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
  col_title <- paste0(crop, "\n(", year, ")")
  if (res$threshold != "FDR < 0.05") col_title <- paste0(col_title, "\n(unadjusted p<0.05)")
  Heatmap(
    mat, name = paste0("Rel. Abund. ", year), col = col_fun,
    cluster_rows = FALSE, cluster_columns = FALSE,
    column_title = col_title,
    column_title_gp = gpar(fontsize = 16.8, fontface = "bold", col = "black"),
    row_labels = row_labs, row_names_side = "left",
    row_names_gp = gpar(fontsize = 12, fontface = "bold", col = "black"),
    column_names_gp  = gpar(fontsize = 13.2, fontface = "bold", col = "black"),
    column_names_rot = 45,
    show_heatmap_legend = TRUE,
    heatmap_legend_param = list(
      title = "Rel. Abund.", title_gp = gpar(fontsize = 13.2, fontface = "bold", col = "black"),
      labels_gp = gpar(fontsize = 10.8, fontface = "bold", col = "black"),
      legend_direction = "horizontal", legend_width = unit(2.5, "cm")),
    na_col = "grey95", border = TRUE, border_gp = gpar(col = "black", lwd = 1.5),
    height = unit(min(nrow(mat) * 5.5, 130), "mm")
  )
}

heatmap_grob <- function(res, year, show_asv, w = 5.5, h = 10) {
  if (is.null(res)) return(nullGrob())
  ht <- make_year_heatmap(res, year, show_asv)
  grid.grabExpr(draw(ht, heatmap_legend_side = "bottom", padding = unit(c(2, 2, 8, 2), "mm")),
                width = unit(w, "cm"), height = unit(h, "cm"))
}

add_panel_letter <- function(g, letter) {
  arrangeGrob(g, top = textGrob(letter, x = 0.02, hjust = 0,
                                gp = gpar(fontface = "bold", fontsize = 24, col = "black")))
}

build_isa_block <- function(kingdom, letter_above, letter_below, show_asv = FALSE) {
  mk <- function(tissue, comp_letter) {
    lapply(seq_along(years), function(i) {
      res <- isa_head(get_isa(kingdom, tissue, years[i]), ISA_TOP_N)
      g   <- heatmap_grob(res, years[i], show_asv)
      if (i == 1) g <- add_panel_letter(g, comp_letter)
      g
    })
  }
  ga <- mk("aboveground", letter_above)
  gb <- mk("belowground", letter_below)
  kingdom_lab <- textGrob(kingdom,       gp = gpar(fontface = "bold", fontsize = 24, col = "black"))
  above_lab   <- textGrob("Aboveground", gp = gpar(fontface = "bold", fontsize = 19.2, col = "black"))
  below_lab   <- textGrob("Belowground", gp = gpar(fontface = "bold", fontsize = 19.2, col = "black"))
  spacer      <- nullGrob()
  arrangeGrob(
    kingdom_lab, above_lab, below_lab, spacer,
    ga[[1]], ga[[2]], ga[[3]], gb[[1]], gb[[2]], gb[[3]],
    layout_matrix = rbind(c(1, 1, 1, 1, 1, 1, 1), c(2, 2, 2, 4, 3, 3, 3), c(5, 6, 7, 4, 8, 9, 10)),
    widths  = c(1, 1, 1, 0.05, 1, 1, 1),
    heights = c(0.06, 0.06, 1)
  )
}

# Verification version (row labels include ASV ids)
cat("\n########## ISA heatmaps WITH ASV ids (verification) ##########\n")
grid.newpage(); grid.draw(build_isa_block("Fungi",    "A", "B", show_asv = TRUE))
grid.newpage(); grid.draw(build_isa_block("Bacteria", "C", "D", show_asv = TRUE))

# Figure version (Figure 3, panels A-D)
cat("\n########## Figure 3: ISA heatmaps (no ids) ##########\n")
isa_figure <- arrangeGrob(build_isa_block("Fungi",    "A", "B", show_asv = FALSE),
                          build_isa_block("Bacteria", "C", "D", show_asv = FALSE),
                          ncol = 1, heights = c(1, 1))
grid.newpage(); grid.draw(isa_figure)
save_fig(isa_figure, "Figure3", w = 26, h = 13)   # submitted shape (wide)


# ##############################################################################
# PART 2 — DESeq2 VOLCANO PLOTS, original make_volcano, now per compartment
# ##############################################################################
da <- read.csv(file.path(tab_dir, "DESeq2_all_results_by_compartment.csv"),
               check.names = FALSE, stringsAsFactors = FALSE)
da$Year   <- as.character(da$Year)
lv        <- strsplit(da$comparison, "_vs_", fixed = TRUE)
da$level1 <- vapply(lv, `[`, "", 1)
da$level2 <- vapply(lv, `[`, "", 2)

make_volcano <- function(res_df, title = "", factor_type = "Management") {
  color_palette <- if (factor_type == "Management") management_colors else growth_stage_colors
  # base R on purpose (no dplyr verbs in this path)
  res_df <- as.data.frame(res_df, stringsAsFactors = FALSE)
  res_df$padj <- suppressWarnings(as.numeric(res_df$padj))
  res_df$log2FoldChange <- suppressWarnings(as.numeric(res_df$log2FoldChange))
  res_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), , drop = FALSE]
  res_df$neg_log10_padj <- -log10(res_df$padj)
  level1 <- res_df$level1[1]; level2 <- res_df$level2[1]
  n_level2 <- sum(res_df$enriched_in == level2, na.rm = TRUE)
  n_level1 <- sum(res_df$enriched_in == level1, na.rm = TRUE)
  subtitle <- paste0("↑", level2, ": ", n_level2, " | ↑", level1, ": ", n_level1)
  res_df$enriched_in <- factor(res_df$enriched_in, levels = c(level1, level2, "NS"))

  ggplot(res_df, aes(x = log2FoldChange, y = neg_log10_padj, color = enriched_in)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_vline(xintercept = c(-LOG2FC_CUTOFF, LOG2FC_CUTOFF), linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", color = "grey50") +
    scale_color_manual(values = color_palette, breaks = c(level1, level2), name = "Enriched in") +
    labs(title = title, subtitle = subtitle, x = "log2 Fold Change", y = "-log10(adjusted p-value)") +
    theme_minimal(base_size = 13) +
    theme(legend.position = "bottom",
          legend.title = element_text(size = 10.4), legend.text = element_text(size = 9.1),
          plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 10.4, hjust = 0.5),
          panel.grid.minor = element_blank())
}

comp_sets <- list(
  Management  = list(col = "Management",
                     cmp = c("Conventional_vs_No-Till", "Conventional_vs_Organic", "No-Till_vs_Organic"),
                     lab = c("Conv vs NT", "Conv vs Org", "NT vs Org")),
  GrowthStage = list(col = "Growth_Stage_Description",
                     cmp = c("Vegetative_vs_Inflorescence", "Vegetative_vs_Reproductive",
                             "Inflorescence_vs_Reproductive"),
                     lab = c("Veg vs Inf", "Veg vs Rep", "Inf vs Rep")))

assemble_volcano_grid <- function(kingdom, compartment, comparison_type) {
  cs <- comp_sets[[comparison_type]]
  plot_list <- list()
  for (yr in years) for (i in seq_along(cs$cmp)) {
    d <- da[da$Kingdom == kingdom & da$Compartment == compartment & da$Year == yr &
              da$factor_type == cs$col & da$comparison == cs$cmp[i], , drop = FALSE]
    ttl <- paste0(yr, ": ", sub("_vs_", " vs ", cs$cmp[i]))
    if (nrow(d) && isTRUE(as.logical(d$run_confounded[1]))) ttl <- paste0(ttl, "\n(C2 roots: separate run)")
    if (nrow(d) && !any(!is.na(suppressWarnings(as.numeric(d$padj))))) d <- d[0, ]   # all padj NA -> "No data"
    plot_list[[paste0(yr, "_", i)]] <- if (nrow(d))
      make_volcano(d, ttl, comparison_type) + theme(legend.position = "none")
    else ggplot() + theme_void() + labs(title = paste(yr, cs$lab[i], "- No data"))
  }
  wrap_plots(plot_list, ncol = 3, nrow = 3, byrow = TRUE) +
    plot_annotation(title = paste0(kingdom, " - ",
                                   if (comparison_type == "Management") "Management" else "Growth Stage",
                                   " Comparisons - ", tools::toTitleCase(compartment)),
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 18.2)))
}

cat("\n########## Volcano plots: kingdom x factor x compartment (8 grids) ##########\n")
for (k in c("Fungi", "Bacteria")) for (ct in c("Management", "GrowthStage")) for (cp in c("aboveground", "belowground")) {
  cat("Volcano:", k, ct, cp, "\n")
  print(assemble_volcano_grid(k, cp, ct))
}
cat("\nDone: 3 ISA figures (2 verification + Figure 3), 8 volcano grids.\n")


###############################################################################
###############################################################################
##  PART J — ENVIRONMENTAL COVARIATES (REVIEWER 2, MAJOR 5): FULL TEST BATTERY
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — R2 MAJOR 5: EDAPHIC + CLIMATIC COVARIATES, TESTED EVERY
#   DEFENSIBLE WAY. Management, growth stage, tissue and soil properties;
#   community (beta) and alpha diversity; sample level and plot level.
#   Fungi + bacteria, 2018-2020, aboveground / belowground.
#   Full run ~50 min (run the whole script; figures use battery objects).
# -----------------------------------------------------------------------------
# INPUTS
#   rds/<fun|bac><yr>_ps_rare.rds     counts (rarefied 3,000) + metadata;
#                                     fungi restricted to Kingdom == "Fungi"
#   rds/<fun|bac><yr>_bray_iter.rds   100-iteration mean Bray-Curtis (as in
#                                     PART C within-year tests)
#   kbs_2013_2023.xlsx                KBS LTER workbook (located
#                                     automatically): plots, weather sheets.
#   Collection dates 2018 / 2020 written in from the workbook's sampling_dates
#   sheet; 2019 dates were not recorded.
# SOIL COVARIATES: KBS LTER plot-year means (plots sheet), joined by plot
#   (T x R): moisture, nitrate, ammonium, pH, P, K (all 12 sequenced plots,
#   every year). Not date-matched: 2019 collection dates were not recorded and
#   organic plots were collected 1-17 days after conventional / no-till within
#   a stage (2018: V2 14 d, R2 10 d, R6 1 d; 2020: 17 d at every stage).
#   Soil temperature: descriptive table only (missing for 6 of 18 plots each
#   year, < 1 C SD among plots). A priori set of four (moisture, nitrate, pH,
#   P) for multi-covariate models (12 plots per year); all six in
#   single-covariate tests, forward selection, envfit, db-RDA plots.
# PERMUTATION SCHEMES (999), chosen so the tested term is the one shuffled:
#   ST = within Stage x Tissue blocks  -> management, soil
#   PT = within plot x Tissue blocks   -> stage
#   PS = within plot x Stage blocks    -> tissue
#   T  = within Tissue blocks          -> management within one stage
#   free (plot level, n = 12)          -> management, soil
#   complete enumeration (8 plots)     -> plot-level pairwise management
# TESTS — per kingdom x year x compartment
#   J1  PERMANOVA by terms: Stage [+ Tissue] + Management + soil4 (ST)
#   J2  PERMANOVA by margin, same model (ST)
#   J3  PERMANOVA by margin with all six soil covariates (ST)
#   J4  single-covariate db-RDA, each of six: | stage [+ tissue], and
#       | stage [+ tissue] + management (ST)
#   J5  forward selection of soil covariates | stage [+ tissue] (Blanchet et
#       al. 2008 rule: stop at p > 0.05 or global adjusted R2 exceeded) (ST)
#   J6  variation partitioning management | soil4 | stage [+ tissue]
#   J7  design terms with matched permutations (management ST, stage PT,
#       tissue PS), each | all other terms + soil4
#   J8  PERMDISP: management (ST), stage (PT)
#   J9  Mantel (Spearman): community vs soil4 distance; partial | management,
#       partial | stage (ST)
#   J10 envfit on PCoA: six soil vectors (ST), management (ST) and stage (PT)
#       centroids
#   J11 alpha (observed richness, Shannon; single rarefaction 3,000), mixed
#       models with plot random intercept: full (stage [+ tissue] +
#       management + soil4); management only (stage [+ tissue] +
#       management); management x stage (interaction row only); each soil
#       covariate alone | stage [+ tissue]
#   J12 PLOT LEVEL (n = 12 plots; samples pooled per plot): PERMANOVA by terms
#       management-first and soil-first, each soil covariate alone, envfit
#   J13 soil by management: per year ANOVA, Tukey, Kruskal-Wallis; across
#       years mixed model value ~ management * year (plot random)
#   J14 soil collinearity: Spearman correlations and VIFs (per year)
#   J15 ordination diagnostics: per tissue, single-ASV dominance (largest
#       relative abundance per sample) and the most frequent dominant taxon;
#       tissue r2 on the PCoA (explains clusters in the PCoA panels)
#   J16 management x stage interaction: adonis2 sequential, interaction last,
#       permuted within stage x tissue; cross-checked by J18 (management within
#       each stage). The db-RDA residual-permutation version was dropped: it
#       returned p ~ 1 with F > 1 both uncorrected and Lingoes-corrected.
#   J17 pairwise management PERMANOVA (each pair of systems): sample level
#       (margin | stage [+ tissue], ST); plot level (8 plots per pair, all
#       40,320 permutations enumerated; exact minimum p = 2/70 = 0.029
#       because a split and its mirror give the same F)
#   J18 management within each growth stage: PERMANOVA (margin | tissue,
#       permuted within tissue) and PERMDISP
#   J19 NMDS (k = 2, metaMDS on the same Bray-Curtis, up to 100 random
#       starts): stress, convergence, and Procrustes (protest) agreement with
#       the PCoA
# FIGURES (printed, not saved)
#   (a) PCoA (phyloseq ordinate) + envfit soil vectors, arrow length =
#       sqrt(r2) on a common scale, solid / * = p < 0.05. Main covariate figure.
#   (b) partial db-RDA: six soil covariates | stage [+ tissue]; arrows =
#       correlation with constrained axes, common scale. Arrows are long by
#       construction (the axes are built from the soil variables). Caption
#       must state the soil-constrained axes reproduce management.
#   (c) plot-level PCoA (n = 12, samples pooled per plot) + envfit = the
#       picture of the replication-correct test (J12).
#   (d) full db-RDA: management + six soil | stage [+ tissue]; management
#       centroids (diamonds) and soil arrows together.
#   (e) variation partitioning bars (J6), adjusted R2 per fraction;
#       negative fractions shown as 0.
#   (f) PERMANOVA summary: partial R2 (dot size) of management, stage,
#       tissue, management x stage (J7, J16 row set by J16_FIG) and each soil
#       covariate given stage [+ tissue] + management (J4) across 12 strata;
#       filled = BH < 0.05.
#   (g) alpha: richness and Shannon by stage x management; management-only
#       and management x stage mixed-model p (J11) in each panel.
# WEATHER: antecedent precipitation / air temperature (7, 30 d) per
#   collection date; descriptive only.
# MULTIPLE TESTING: BH within each table (column p_BH).
# CAVEAT: sample-level tests treat samples as units for plot-level
#   covariates, as do all within-year PERMANOVAs in the paper; J11, J12 and
#   plot-level J17 are the replication-correct checks. Soil covariates are
#   partly set by management itself. Bacteria 2019 aboveground (n = 29)
#   descriptive only.
# OUTPUTS (tables/): env_J*.csv, Supplementary_Table_env_soil.csv,
#   Supplementary_Table_env_weather.csv.
# -----------------------------------------------------------------------------
# FINDINGS (run 2026-11-24; all 2,062 samples, 12 plots per kingdom x year)
#  SOIL BY MANAGEMENT (J13): organic had ~3x nitrate and higher ammonium in
#    2018 (Tukey p < 0.001), lower K in every year (2019 Tukey BH p <= 0.046;
#    mixed model management p = 0.005, no interaction), lower P (n.s.).
#    Nitrate: management, year and interaction all p < 0.0001 (organic high
#    2018, conventional high 2020). pH: no management main effect (no-till
#    lower in 2019 only). Kruskal-Wallis BH p >= 0.056 everywhere (n = 4 per
#    system floors the test).
#  COLLINEARITY (J14): 2018 moisture / nitrate / ammonium VIF 11-24 (all
#    organic-driven) -> single-covariate attribution in 2018 not reliable;
#    2019 ammonium / P / K VIF 7-10; 2020 VIF <= 3.5.
#  MANAGEMENT (community):
#    Plot level, n = 12 (J12, management first): significant in all 12
#      strata (p <= 0.024; R2 0.22-0.64).
#    Sample level after stage + tissue (J1): 11/12 (R2 0.029-0.106; not
#      bacteria 2019 aboveground, n = 29). After soil4 (J2) 11/12;
#      matched-permutation test (J7) 12/12.
#    After ALL six soil covariates: belowground significant in 6/6 strata
#      (J3) and 5/6 at plot level (J12 soil first; not bacteria 2020, p =
#      0.084); aboveground only fungi 2018 (J3, and J12 plus bacteria 2020).
#      -> Belowground, management carries community differences beyond
#      measured soil properties. Aboveground, management and soil differences
#      cannot be separated with 12 plots.
#    Variation partitioning (J6): management alone 0.004-0.054 (p <= 0.04 all
#      12); median 63% of the management fraction shared with soil (11
#      strata, excluding bacteria 2019 aboveground; 62% with it).
#    Pairwise (J17): sample level, every pair of systems differs in 11/12
#      strata (33/36 contrasts; the 3 exceptions are bacteria 2019
#      aboveground). Organic is the most distinct system (both organic
#      contrasts larger R2 than conventional vs no-till) in 9/11 strata (not
#      fungi belowground 2019, bacteria belowground 2018). Plot level (exact
#      enumeration): 32/36 contrasts at the minimum attainable p = 0.029 (BH
#      0.033; complete separation of the 8 plots); not separated:
#      conventional vs no-till fungi aboveground 2019 (p = 0.22) and 2020
#      (p = 0.23), bacteria aboveground 2019 conventional vs no-till (p =
#      0.44) and no-till vs organic (p = 0.12).
#    Within each stage (J18): management significant in 31/33 stage x stratum
#      cells (not fungi aboveground 2019 inflorescence, p = 0.067; bacteria
#      aboveground 2019 inflorescence, n = 10); R2 0.04-0.40. Within-stage
#      PERMDISP BH < 0.05 in only 5/33 cells -> much of the J8 dispersion
#      signal comes from pooling stages; the within-stage management effect
#      is mostly a location shift.
#    Dispersion (J8, stages pooled): management PERMDISP significant in 8/12
#      (fungi aboveground 2018, 2020; fungi belowground all three years;
#      bacteria aboveground 2018, 2020; bacteria belowground 2019); organic
#      usually least dispersed (differences in mean distance <= 0.05).
#  MANAGEMENT x STAGE (community, J16):
#    adonis2 (interaction last, within stage x tissue): BH < 0.05 in 10/12
#      strata (not fungi aboveground 2019, BH 0.24; bacteria aboveground 2019,
#      BH 0.077); partial R2 0.019-0.054.
#    db-RDA residual permutation returned p ~ 1 with F 1.2-1.6 (uncorrected
#      and Lingoes-corrected) while F and R2 matched adonis2 -> the test
#      failed, not evidence against an interaction; dropped.
#    J18 agrees: management significant within every stage with R2 varying
#      among stages (e.g. fungi aboveground 2018 0.40 / 0.16 / 0.10).
#  ALPHA (J11):
#    Management only (stage [+ tissue] + management, 9 plot-level df):
#      richness differs among systems (BH < 0.05) in 5/12 strata (fungi
#      aboveground 2018, BH < 0.001; fungi belowground 2020, BH 0.047;
#      bacteria aboveground 2018, BH 0.002; bacteria aboveground 2020, BH <
#      0.001; bacteria belowground 2019, BH 0.005); Shannon in 4/12 (fungi
#      aboveground 2018, BH < 0.001; bacteria aboveground 2018, BH 0.040;
#      bacteria aboveground 2020, BH < 0.001; bacteria belowground 2019, BH
#      0.034). Organic lowest in 2018 aboveground (vegetative stage),
#      highest in bacteria aboveground 2020 and bacteria belowground 2019.
#    Management x stage (interaction row; not estimable for 2019 aboveground,
#      empty cells): richness BH < 0.05 in 4/10 (fungi aboveground 2018,
#      fungi belowground 2018, bacteria belowground 2018, bacteria
#      belowground 2019); Shannon 4/10 (fungi aboveground 2018, fungi
#      belowground 2018, fungi belowground 2019, bacteria belowground 2019).
#    Full model (management + soil4, 5 plot-level df): management significant
#      only in bacteria aboveground 2020; the earlier "no management effect
#      on alpha" came from this over-parameterised model and was wrong.
#    Each soil covariate alone | stage (10 plot-level df): nitrate, ammonium
#      and K significant (BH <= 0.035) for richness and Shannon in 2018
#      aboveground, fungi and bacteria (the organic vegetative samples); K
#      for bacteria aboveground 2020 (richness BH 0.017, Shannon BH 0.007);
#      pH for fungi belowground 2019 richness (BH 0.032); K for bacteria
#      belowground 2019 Shannon (BH 0.047). None in the full model.
#  GROWTH STAGE / TISSUE (J7): stage significant in 12/12 (partial R2
#    0.08-0.26 aboveground, 0.02-0.07 belowground); tissue 0.10-0.27. Stage
#    and tissue dominate alpha (J11) in every stratum with > 29 samples.
#  SOIL COVARIATES (community):
#    Each alone | stage (J4): significant in nearly all strata (sample
#      level), adjusted R2 up to 0.050.
#    Each alone | stage + management (J4): belowground 30/36 covariate tests
#      p < 0.05 (fungi 17/18, bacteria 13/18), adjusted R2 <= 0.006;
#      aboveground 6/36 (figure f, below line).
#    Forward selection (J5): global soil adjusted R2 | stage 0.025-0.104
#      (highest fungi belowground 2020); first selected: nitrate (2018 all
#      four strata, fungi aboveground 2020), K (fungi aboveground 2019, fungi
#      belowground 2020, bacteria belowground 2019-2020, bacteria aboveground
#      2020), pH (fungi belowground 2019).
#    Unique soil fraction (J6) <= 0.015 (except bacteria 2019 aboveground).
#    Mantel (J9): r <= 0.09; significant fungi aboveground 2018, fungi
#      belowground 2018-2020, bacteria belowground 2019; after controlling
#      management only fungi belowground 2019 (r = 0.049, p = 0.003) ->
#      soil-community association runs largely through management.
#    Plot level single covariates (J12): nitrate / ammonium R2 0.43-0.45 in
#      2018 aboveground (both kingdoms) = the organic nitrate difference; K
#      p < 0.05 in 11/12 strata (BH < 0.05 in 6/12; organic low K).
#  ORDINATION DIAGNOSTICS (J15):
#    Tissue r2 on PCoA axes 1-2: belowground 0.45-0.74, aboveground
#      0.19-0.37 -> the separate clusters in the PCoA panels are tissues.
#    Single-ASV dominance (one ASV > 50% of a sample's reads), bacteria, all
#      Sphingomonas: leaf 2018 78% of samples (mean top-ASV share 0.56), stem
#      2018 16%, stem_leaf 2019 21%, leaf 2020 17%, root 2020 25%, root 2018
#      12%; soil 0%. Fungi <= 15% in every tissue (wheat roots 2019,
#      Zymoseptoria; maize stems 2020 14%, Didymellaceae).
#    Bacteria aboveground 2020 tight cluster: Sphingomonas-dominated leaf
#      samples (17%), a biological pattern, not a run effect.
#  NMDS (J19, 100 random starts): no stratum converged (common at n > 90;
#    best-stress solution used); stress 0.094-0.193; Procrustes r with PCoA
#    0.60-0.96, all p = 0.001 (lowest fungi aboveground 2020, r = 0.60,
#    stress 0.19 -> two dimensions are a weak summary there). The PCoA
#    picture is not an artefact of the ordination method.
#  PARTIAL db-RDA (soil | stage [+ tissue]): constrained axis 1 explains
#    1.8-7.4% and axis 2 0.6-5.5% of total variation. Management separates
#    cleanly because soil is one value per plot and differs by system, so the
#    soil-constrained axes rebuild management (figure d places the
#    management centroids along the same soil arrows).
#  PLOT-LEVEL PCoA (figure c): plots separate by system in every stratum
#    except fungi aboveground 2019 / 2020 (conventional and no-till overlap)
#    and bacteria aboveground 2019, matching J17.
#  FLAGS:
#    (1) Sampling-date offset: organic collected 1-17 days later (S2). The
#      largest management effects, fungi aboveground 2018 vegetative (J18 R2
#      0.40 vs 0.16 and 0.10 at later stages) and the 2018 aboveground alpha
#      differences (organic vegetative lowest, figure g), fall on the
#      14-day-offset collection; management and collection date cannot be
#      separated there. Discussion limitation.
#    (2) Dispersion contributes to pooled management effects in 8/12 strata,
#      mostly from pooling stages (J18).
#    (3) 2018 soil covariates collinear.
#    (4) Aboveground management and soil inseparable at 12 plots.
#    (5) PCoA first axis mostly tissue (J15).
#    (6) Sphingomonas dominance in bacterial leaves (2018).
#    (7) Zymoseptoria as the commonest dominant in 2019 wheat roots:
#      RESOLVED (PART K) = artefact of the separate C2 root run.
#    (8) Earlier header text corrected: alpha management (was "no effect",
#      from the 5-df full model), alpha soil covariates (were reported as
#      none significant), shared management fraction (67% -> 63%), stage R2
#      range, K count, unique soil fraction bound. Check manuscript and
#      response letter for the old statements.
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(dplyr); library(tidyr); library(readxl)
  library(nlme); library(ggplot2); library(cowplot); library(ggrepel)
})
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate; summarise <- dplyr::summarise

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")

YEARS   <- c("2018", "2019", "2020")
TRT     <- c(T1 = "Conventional", T2 = "No-Till", T4 = "Organic")
NPERM   <- 999
STAGES  <- c("Vegetative", "Inflorescence", "Reproductive")
crop_of <- c("2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
management_colors <- c("Conventional" = "#bd461d", "No-Till" = "#0d3660", "Organic" = "#005b40")
COV_TAB <- c(Moisture = "SoilMoisture_gg", SoilTemp = "SoilTemp_C", Nitrate = "Nitrate_ugg",
             Ammonium = "Ammonium_ugg", pH = "pH", P = "P_mgkg", K = "K_mgkg")
COV_FIT <- c("Moisture", "Nitrate", "Ammonium", "pH", "P", "K")
COV_DB  <- c("Moisture", "Nitrate", "pH", "P")
J16_ADO <- "adonis2 sequential, within stage x tissue"
J16_FIG <- J16_ADO   # interaction row shown in figure (f)
options(width = 230, max.print = 1e5)

# ---- helpers ----------------------------------------------------------------------------------
safe  <- function(expr, what = "") tryCatch(expr, error = function(e) { cat("   [skipped", what, "]", conditionMessage(e), "\n"); NULL })
mk    <- function(D, rhs, dat, add = FALSE) { f <- as.formula(paste("D ~", rhs)); dbrda(f, data = dat, add = add) }
ado   <- function(D, rhs, dat, by, perm) { f <- as.formula(paste("D ~", rhs)); set.seed(42)
as.data.frame(adonis2(f, data = dat, by = by, permutations = perm)) }
ptest <- function(D, rhs, dat, perm, add = FALSE) { set.seed(42); m <- mk(D, rhs, dat, add)
list(R2 = m$CCA$tot.chi / m$tot.chi, a = anova(m, permutations = perm)) }
radj  <- function(D, rhs, dat) tryCatch(RsquareAdj(mk(D, rhs, dat))$adj.r.squared, error = function(e) NA_real_)
cond_of <- function(x) paste("Condition(", paste(x, collapse = " + "), ")")
bh    <- function(df) { if (!is.null(df) && nrow(df) && "p" %in% names(df)) df$p_BH <- signif(p.adjust(df$p, "BH"), 3); df }
ctrl_blocks <- function(b) how(nperm = NPERM, blocks = factor(b))
sub_dist <- function(D, w) as.dist(as.matrix(D)[w, w])
empty_panel <- function() ggplot() + theme_void()
stratum_data <- function(m) {
  dat <- data.frame(Management = factor(m$Management, names(management_colors)),
                    Stage = factor(m$Growth_Stage_Description), Tissue = factor(m$Origin), plot = factor(m$plot),
                    Observed = m$Observed, Shannon = m$Shannon, base::scale(m[, COV_FIT]), check.names = FALSE)
  droplevels(dat)
}
theme_panel <- function() theme_classic(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11.7),
        plot.subtitle = element_text(size = 9.8), axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"))
panel_title <- function(km, cp, yr) sprintf("%s %s\n%s (%s)", km, cp, crop_of[yr], yr)
strat_lab   <- function(cp, yr) paste0(cp, "\n", crop_of[yr], " ", yr)
STRAT_LEVELS <- unlist(lapply(c("aboveground", "belowground"), function(cp) strat_lab(cp, YEARS)))

# ---- collection dates (from kbs_2013_2023.xlsx, sampling_dates sheet) -----------------------
sdates <- data.frame(
  Year        = rep(c(2018, 2019, 2020), each = 9),
  Collection  = rep(rep(1:3, each = 3), 3),
  GrowthStage = c(rep(c("V2", "R2", "R6"), each = 3), rep(NA, 9), rep(c("V5", "VT", "R4"), each = 3)),
  Treatment   = rep(c("T1", "T2", "T4"), 9),
  SamplingDate = as.Date(c("2018-06-25", "2018-06-25", "2018-07-09",
                           "2018-07-24", "2018-07-24", "2018-08-03",
                           "2018-08-27", "2018-08-27", "2018-08-28",
                           rep(NA, 9),
                           "2020-06-19", "2020-06-19", "2020-07-06",
                           "2020-07-24", "2020-07-24", "2020-08-10",
                           "2020-08-25", "2020-08-25", "2020-09-11")),
  stringsAsFactors = FALSE)

# ---- workbook -------------------------------------------------------------------------------
xl_candidates <- c(file.path(base_dir, "kbs_2013_2023.xlsx"), "~/Desktop/kbs_2013_2023.xlsx",
                   "~/Downloads/kbs_2013_2023.xlsx", "~/Documents/kbs_2013_2023.xlsx")
xl_path <- xl_candidates[file.exists(path.expand(xl_candidates))][1]
if (is.na(xl_path)) {
  hits <- unlist(lapply(c("~/Desktop", "~/Documents", "~/Downloads"), function(d)
    if (dir.exists(path.expand(d))) list.files(path.expand(d), pattern = "^kbs_2013_2023.*\\.xlsx$",
                                               recursive = TRUE, full.names = TRUE)))
  if (!length(hits)) stop("kbs_2013_2023.xlsx not found. Put it in ", base_dir, " and rerun.")
  xl_path <- hits[order(file.mtime(hits), decreasing = TRUE)][1]
}
cat("workbook ->", xl_path, "\n")
pl <- read_excel(xl_path, "plots") %>%
  dplyr::filter(Year %in% 2018:2020, Treatment %in% names(TRT)) %>%
  dplyr::mutate(Year = as.character(Year), plot = paste0(Treatment, ReplicatePlot))
env_py <- data.frame(Year = pl$Year, plot = pl$plot, pl[, unname(COV_TAB)], check.names = FALSE)                                                                                                                                  
names(env_py)[-(1:2)] <- names(COV_TAB)
wx <- suppressWarnings(read_excel(xl_path, "weather")) %>% dplyr::mutate(date = as.Date(date))
                                                                                                                                                                                                                                  
# ---- samples: metadata, alpha, plot soil -----------------------------------------------------
meta <- list(); bray <- list(); otus <- list(); psl <- list(); qc <- list()
for (km in c("Fungi", "Bacteria")) for (yr in YEARS) {
  code <- if (km == "Fungi") "fun" else "bac"; key <- paste(km, yr)
  ps <- readRDS(file.path(rds_dir, paste0(code, yr, "_ps_rare.rds")))
  if (km == "Fungi") { K <- as.character(tax_table(ps)[, "Kingdom"]); ps <- prune_taxa(taxa_names(ps)[!is.na(K) & K == "Fungi"], ps) }
  D <- as.matrix(readRDS(file.path(rds_dir, paste0(code, yr, "_bray_iter.rds"))))
  otu <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) otu <- t(otu)
  sd <- as(sample_data(ps), "data.frame")
  sd$Observed <- rowSums(otu[rownames(sd), ] > 0)
  sd$Shannon  <- vegan::diversity(otu[rownames(sd), ], index = "shannon")
  sd$plot <- sub(".*?(T[1-4]R[0-9]+).*", "\\1", as.character(sd$Plots))
  sd$plot[!grepl("^T[124]R[0-9]+$", sd$plot)] <- NA
  sd$Year <- yr; sd$SampleID_ <- rownames(sd)
  sd <- left_join(sd, env_py, by = c("Year", "plot")); rownames(sd) <- sd$SampleID_
  ok <- !is.na(sd$plot) & complete.cases(sd[, COV_FIT]) & sd$SampleID_ %in% rownames(D)
  qc[[key]] <- data.frame(Kingdom = km, Year = yr, samples = nrow(sd), used = sum(ok), plots = n_distinct(sd$plot[ok]))
  meta[[key]] <- sd[ok, ]; bray[[key]] <- D; otus[[key]] <- otu; psl[[key]] <- ps
}
write.csv(bind_rows(meta), file.path(tab_dir, "env_samples.csv"), row.names = FALSE)

# ---- descriptive tables (soil, weather) ----------------------------------------------------
seq_plots <- bind_rows(lapply(meta, function(m) distinct(m, Year, plot, Management))) %>% distinct()
sp <- seq_plots %>% left_join(env_py, by = c("Year", "plot"))
soil_tab <- sp %>% group_by(Year, Crop = crop_of[Year], Management) %>%
  dplyr::summarise(plots = n(), across(all_of(names(COV_TAB)),
                                list(mean = ~ round(mean(.x, na.rm = TRUE), 2), sd = ~ round(sd(.x, na.rm = TRUE), 2))),
            .groups = "drop") %>% dplyr::arrange(Year, Management)
antecedent <- function(d, days, col, fun) {
  if (is.na(d)) return(NA)
  v <- wx[[col]][wx$date > d - days & wx$date <= d]
  if (sum(!is.na(v)) < days * 0.9) NA else fun(v, na.rm = TRUE)
}
weather_tab <- sdates %>%
  dplyr::mutate(Date = SamplingDate, Management = TRT[Treatment],
         Precip_7d_mm  = sapply(Date, antecedent, days = 7,  col = "precipitation", fun = sum),
         Precip_30d_mm = sapply(Date, antecedent, days = 30, col = "precipitation", fun = sum),
         AirT_7d_C     = round(sapply(Date, antecedent, days = 7,  col = "air_temp_mean", fun = mean), 1),
         AirT_30d_C    = round(sapply(Date, antecedent, days = 30, col = "air_temp_mean", fun = mean), 1),
         Note = ifelse(is.na(Date), "collection date not recorded", "")) %>%
  transmute(Year, Crop = crop_of[as.character(Year)], Collection, GrowthStage, Management, Date,
            Precip_7d_mm, Precip_30d_mm, AirT_7d_C, AirT_30d_C, Note) %>% dplyr::arrange(Year, Collection, Management)
write.csv(soil_tab,    file.path(tab_dir, "Supplementary_Table_env_soil.csv"),    row.names = FALSE)
write.csv(weather_tab, file.path(tab_dir, "Supplementary_Table_env_weather.csv"), row.names = FALSE)

# ---- J13 / J14: soil properties themselves -------------------------------------------------
J13a <- list(); J13b <- list(); J13c <- list(); J14 <- list()
for (yr in YEARS) {
  s <- sp %>% dplyr::filter(Year == .env$yr) %>% dplyr::mutate(Management = factor(Management, names(management_colors)))
  for (v in COV_FIT) {
    fit <- aov(as.formula(paste(v, "~ Management")), data = s); a <- summary(fit)[[1]]
    kw  <- kruskal.test(as.formula(paste(v, "~ Management")), data = s)
    J13a[[paste(yr, v)]] <- data.frame(Year = yr, Covariate = v, F = round(a$`F value`[1], 2), p = a$`Pr(>F)`[1],
                                       KW_chi2 = round(unname(kw$statistic), 2), KW_p = kw$p.value)
    tk <- TukeyHSD(fit)$Management
    J13b[[paste(yr, v)]] <- data.frame(Year = yr, Covariate = v, contrast = rownames(tk),
                                       diff = round(tk[, "diff"], 3), p = tk[, "p adj"])
  }
  X <- as.matrix(s[, COV_FIT])
  cm <- round(stats::cor(X, method = "spearman"), 2)
  vif <- tryCatch(round(diag(solve(stats::cor(X))), 1), error = function(e) rep(NA, length(COV_FIT)))
  J14[[yr]] <- data.frame(Year = yr, Covariate = COV_FIT, VIF_all6 = vif, cm, check.names = FALSE)
}
spl <- sp %>% dplyr::mutate(Management = factor(Management, names(management_colors)), Year = factor(Year), plot = factor(plot))
for (v in COV_FIT) {
  f <- safe(lme(as.formula(paste(v, "~ Management * Year")), random = ~ 1 | plot, data = spl, method = "REML"), v)
  if (is.null(f)) next
  a <- anova(f, type = "marginal")
  J13c[[v]] <- data.frame(Covariate = v, term = rownames(a), numDF = a$numDF, denDF = a$denDF,
                          F = round(a$`F-value`, 2), p = a$`p-value`) %>% dplyr::filter(term != "(Intercept)")
}

# ---- per-stratum test battery (J1-J12, J16-J19) ----------------------------------------------
R <- setNames(vector("list", 19), paste0("J", 1:19)); for (k in names(R)) R[[k]] <- list()
PL <- list()   # plot-level objects for figure (c)
for (km in c("Fungi", "Bacteria")) for (cp in c("aboveground", "belowground")) for (yr in YEARS) {
  key <- paste(km, cp, yr); tag <- data.frame(Kingdom = km, Compartment = cp, Year = yr)
  m <- meta[[paste(km, yr)]]; m <- m[as.character(m$Compartment) == cp, ]
  if (nrow(m) < 20 || n_distinct(m$Management) < 3) { cat("skip", key, "\n"); next }
  cat("\n=====", key, "| n =", nrow(m), "=====\n")
  ids <- rownames(m); D <- as.dist(bray[[paste(km, yr)]][ids, ids])
  dat <- stratum_data(m)
  two_t  <- nlevels(dat$Tissue) > 1
  stg_v  <- c("Stage", if (two_t) "Tissue"); stg <- paste(stg_v, collapse = " + ")
  soil4  <- paste(COV_DB, collapse = " + "); soil6 <- paste(COV_FIT, collapse = " + ")
  ST <- ctrl_blocks(paste(dat$Stage, dat$Tissue))
  PT <- ctrl_blocks(paste(dat$plot, dat$Tissue))
  PS <- ctrl_blocks(paste(dat$plot, dat$Stage))
  n  <- nrow(dat); base <- cbind(tag, n = n)
  keep_terms <- function(a) { a$term <- rownames(a); a[!a$term %in% c("Residual", "Total", "Stage", "Tissue"), ] }
  
  # J1-J3 PERMANOVA
  a <- safe(ado(D, paste(stg, "+ Management +", soil4), dat, "terms", ST), "J1")
  if (!is.null(a)) R$J1[[key]] <- cbind(base, keep_terms(a) %>% transmute(term, Df, R2 = round(R2, 4), F = round(F, 2), p = `Pr(>F)`))
  a <- safe(ado(D, paste(stg, "+ Management +", soil4), dat, "margin", ST), "J2")
  if (!is.null(a)) R$J2[[key]] <- cbind(base, keep_terms(a) %>% transmute(term, Df, R2 = round(R2, 4), F = round(F, 2), p = `Pr(>F)`))
  a <- safe(ado(D, paste(stg, "+ Management +", soil6), dat, "margin", ST), "J3")
  if (!is.null(a)) R$J3[[key]] <- cbind(base, keep_terms(a) %>% transmute(term, Df, R2 = round(R2, 4), F = round(F, 2), p = `Pr(>F)`))
  
  # J4 single-covariate db-RDA
  r0 <- radj(D, stg, dat); r0m <- radj(D, paste(stg, "+ Management"), dat)
  for (v in COV_FIT) {
    t1 <- safe(ptest(D, paste(v, "+", cond_of(stg_v)), dat, ST), paste("J4", v))
    t2 <- safe(ptest(D, paste(v, "+", cond_of(c(stg_v, "Management"))), dat, ST), paste("J4m", v))
    R$J4[[paste(key, v)]] <- cbind(base, Covariate = v,
                                   R2_given_stage = if (!is.null(t1)) round(t1$R2, 4) else NA,
                                   adjR2_given_stage = round(radj(D, paste(stg, "+", v), dat) - r0, 4),
                                   p = if (!is.null(t1)) t1$a$`Pr(>F)`[1] else NA,
                                   R2_given_stage_mgmt = if (!is.null(t2)) round(t2$R2, 4) else NA,
                                   adjR2_given_stage_mgmt = round(radj(D, paste(stg, "+ Management +", v), dat) - r0m, 4),
                                   p_given_mgmt = if (!is.null(t2)) t2$a$`Pr(>F)`[1] else NA)
  }
  
  # J5 forward selection | stage (+ tissue)
  glob <- radj(D, paste(stg, "+", soil6), dat) - r0; sel <- c()
  repeat {
    rem <- setdiff(COV_FIT, sel); if (!length(rem)) break
    adjs <- sapply(rem, function(v) radj(D, paste(c(stg, sel, v), collapse = " + "), dat) - r0)
    if (all(is.na(adjs))) break
    best <- rem[which.max(adjs)]
    t <- safe(ptest(D, paste(best, "+", cond_of(c(stg_v, sel))), dat, ST), "J5")
    if (is.null(t)) break
    p <- t$a$`Pr(>F)`[1]
    R$J5[[paste(key, length(sel) + 1)]] <- cbind(base, step = length(sel) + 1, candidate = best,
                                                 cum_adjR2 = round(adjs[best], 4), global_adjR2 = round(glob, 4), p = p,
                                                 kept = p <= 0.05 && adjs[best] <= glob)
    if (p > 0.05 || adjs[best] > glob) break
    sel <- c(sel, best)
  }
  
  # J6 varpart
  vp <- safe(varpart(D, ~ Management, as.formula(paste("~", soil4)), as.formula(paste("~", stg)), data = dat), "J6")
  if (!is.null(vp)) {
    fr <- vp$part$indfract; getf <- function(l) round(fr$Adj.R.square[rownames(fr) == l], 4)
    tm <- safe(ptest(D, paste("Management +", cond_of(c(COV_DB, stg_v))), dat, ST), "J6 mgmt")
    ts <- safe(ptest(D, paste(soil4, "+", cond_of(c("Management", stg_v))), dat, ST), "J6 soil")
    R$J6[[key]] <- cbind(base, mgmt_only = getf("[a] = X1 | X2+X3"), soil_only = getf("[b] = X2 | X1+X3"),
                         stage_only = getf("[c] = X3 | X1+X2"), mgmt_soil = getf("[d]"), soil_stage = getf("[e]"),
                         mgmt_stage = getf("[f]"), all_three = getf("[g]"), residual = getf("[h] = Residuals"),
                         p_mgmt_only = if (!is.null(tm)) tm$a$`Pr(>F)`[1] else NA,
                         p_soil_only = if (!is.null(ts)) ts$a$`Pr(>F)`[1] else NA)
  }
  
  # J7 design terms with matched permutations
  t <- safe(ptest(D, paste("Management +", cond_of(c(stg_v, COV_DB))), dat, ST), "J7 mgmt")
  if (!is.null(t)) R$J7[[paste(key, "M")]] <- cbind(base, term = "Management", perm = "within stage x tissue", partial_R2 = round(t$R2, 4), p = t$a$`Pr(>F)`[1])
  t <- safe(ptest(D, paste("Stage +", cond_of(c(if (two_t) "Tissue", "Management", COV_DB))), dat, PT), "J7 stage")
  if (!is.null(t)) R$J7[[paste(key, "S")]] <- cbind(base, term = "Stage", perm = "within plot x tissue", partial_R2 = round(t$R2, 4), p = t$a$`Pr(>F)`[1])
  if (two_t) {
    t <- safe(ptest(D, paste("Tissue +", cond_of(c("Stage", "Management", COV_DB))), dat, PS), "J7 tissue")
    if (!is.null(t)) R$J7[[paste(key, "T")]] <- cbind(base, term = "Tissue", perm = "within plot x stage", partial_R2 = round(t$R2, 4), p = t$a$`Pr(>F)`[1])
  }
  
  # J8 PERMDISP
  for (fac in c("Management", "Stage")) {
    bd <- safe(betadisper(D, dat[[fac]]), paste("J8", fac))
    if (is.null(bd)) next
    set.seed(42); pt <- permutest(bd, permutations = if (fac == "Management") ST else PT)
    R$J8[[paste(key, fac)]] <- cbind(base, factor = fac, F = round(pt$tab$F[1], 2), p = pt$tab$`Pr(>F)`[1],
                                     mean_dist = paste(names(tapply(bd$distances, dat[[fac]], mean)),
                                                       round(tapply(bd$distances, dat[[fac]], mean), 3), sep = "=", collapse = "; "))
  }
  
  # J9 Mantel
  soilD <- stats::dist(dat[, COV_DB]); mgD <- stats::dist(model.matrix(~ Management - 1, dat)); stD <- stats::dist(model.matrix(~ Stage - 1, dat))
  set.seed(42); mt <- safe(mantel(D, soilD, method = "spearman", permutations = ST), "J9")
  set.seed(42); pm <- safe(mantel.partial(D, soilD, mgD, method = "spearman", permutations = ST), "J9 | mgmt")
  set.seed(42); ps_ <- safe(mantel.partial(D, soilD, stD, method = "spearman", permutations = ST), "J9 | stage")
  R$J9[[key]] <- cbind(base,
                       r = if (!is.null(mt)) round(mt$statistic, 3) else NA, p = if (!is.null(mt)) mt$signif else NA,
                       r_given_mgmt = if (!is.null(pm)) round(pm$statistic, 3) else NA, p_given_mgmt = if (!is.null(pm)) pm$signif else NA,
                       r_given_stage = if (!is.null(ps_)) round(ps_$statistic, 3) else NA, p_given_stage = if (!is.null(ps_)) ps_$signif else NA)
  
  # J10 envfit (tables; figure built below)
  ord  <- ordinate(prune_samples(ids, psl[[paste(km, yr)]]), method = "PCoA", distance = D)
  sc   <- ord$vectors[ids, 1:2]
  set.seed(42); ef  <- envfit(sc, dat[, COV_FIT], permutations = ST)
  set.seed(42); efm <- envfit(sc, dat["Management"], permutations = ST)
  set.seed(42); efs <- envfit(sc, dat["Stage"], permutations = PT)
  R$J10[[key]] <- rbind(
    cbind(base, term = COV_FIT, type = "vector", r2 = round(ef$vectors$r, 3), p = ef$vectors$pvals),
    cbind(base, term = "Management", type = "centroids", r2 = round(efm$factors$r, 3), p = efm$factors$pvals),
    cbind(base, term = "Stage", type = "centroids", r2 = round(efs$factors$r, 3), p = efs$factors$pvals))
  
  # J11 alpha mixed models (plot random intercept)
  lme_ctl <- lmeControl(opt = "optim")
  for (met in c("Observed", "Shannon")) {
    # full model
    f <- safe(lme(as.formula(paste(met, "~", stg, "+ Management +", soil4)), random = ~ 1 | plot,
                  data = dat, method = "REML", control = lme_ctl), paste("J11", met))
    if (!is.null(f)) {
      a <- anova(f, type = "marginal"); a$term <- rownames(a)
      R$J11[[paste(key, met, "full")]] <- cbind(base, metric = met, model = "full",
                                                a %>% dplyr::filter(term != "(Intercept)") %>% transmute(term, numDF, denDF, F = round(`F-value`, 2), p = `p-value`))
    }
    # management only; management x stage (interaction row only; fails where stage x management cells are empty)
    for (mm in c("management", "management_x_stage")) {
      rhs <- paste(stg, "+ Management", if (mm == "management_x_stage") "+ Management:Stage" else "")
      f <- safe(lme(as.formula(paste(met, "~", rhs)), random = ~ 1 | plot, data = dat, method = "REML",
                    control = lme_ctl), paste("J11", met, mm))
      if (is.null(f)) next
      a <- anova(f, type = "marginal"); a$term <- rownames(a)
      a <- if (mm == "management") a[a$term == "Management", ] else a[grepl(":", a$term), ]
      if (nrow(a)) R$J11[[paste(key, met, mm)]] <- cbind(base, metric = met, model = mm,
                                                         a %>% transmute(term, numDF, denDF, F = round(`F-value`, 2), p = `p-value`))
    }
    # each soil covariate alone | stage (+ tissue)
    for (v in COV_FIT) {
      f <- safe(lme(as.formula(paste(met, "~", stg, "+", v)), random = ~ 1 | plot, data = dat, method = "REML",
                    control = lme_ctl), paste("J11", met, v))
      if (is.null(f)) next
      a <- anova(f, type = "marginal")
      R$J11[[paste(key, met, v)]] <- cbind(base, metric = met, model = "single", term = v,
                                           numDF = a[v, "numDF"], denDF = a[v, "denDF"], F = round(a[v, "F-value"], 2), p = a[v, "p-value"])
    }
  }
  
  # J12 plot level (n = 12): pool samples per plot
  otu <- otus[[paste(km, yr)]][ids, , drop = FALSE]
  PM  <- rowsum(otu, group = as.character(dat$plot)); PM <- PM / rowSums(PM)
  Dp  <- vegdist(PM, "bray")
  plot_ids <- rownames(PM)
  pdat <- env_py[env_py$Year == yr, , drop = FALSE]
  pdat <- pdat[match(plot_ids, pdat$plot), , drop = FALSE]
  pdat <- data.frame(Management = factor(TRT[substr(plot_ids, 1, 2)], names(management_colors)),
                     base::scale(pdat[, COV_FIT]), check.names = FALSE)
  rownames(pdat) <- plot_ids
  free  <- how(nperm = NPERM)
  free8 <- how(nperm = NPERM, minperm = 50000)   # 8! = 40,320 < 50,000 -> complete enumeration
  pb <- cbind(tag, plots = nrow(pdat))
  a1 <- safe(ado(Dp, paste("Management +", soil4), pdat, "terms", free), "J12 m-first")
  a2 <- safe(ado(Dp, paste(soil4, "+ Management"), pdat, "terms", free), "J12 s-first")
  if (!is.null(a1)) R$J12[[paste(key, "m")]] <- cbind(pb, test = "terms, management first",
                                                      a1 %>% dplyr::mutate(term = rownames(a1)) %>% dplyr::filter(!term %in% c("Residual", "Total")) %>% transmute(term, Df, R2 = round(R2, 3), F = round(F, 2), p = `Pr(>F)`))
  if (!is.null(a2)) R$J12[[paste(key, "s")]] <- cbind(pb, test = "terms, soil first",
                                                      a2 %>% dplyr::mutate(term = rownames(a2)) %>% dplyr::filter(!term %in% c("Residual", "Total")) %>% transmute(term, Df, R2 = round(R2, 3), F = round(F, 2), p = `Pr(>F)`))
  for (v in COV_FIT) {
    a <- safe(ado(Dp, v, pdat, "terms", free), paste("J12", v))
    if (!is.null(a)) R$J12[[paste(key, v)]] <- cbind(pb, test = "single covariate", term = v, Df = a$Df[1],
                                                     R2 = round(a$R2[1], 3), F = round(a$F[1], 2), p = a$`Pr(>F)`[1])
  }
  pord <- cmdscale(Dp, k = 2)
  set.seed(42); efp <- safe(envfit(pord, pdat[, COV_FIT], permutations = free), "J12 envfit")
  if (!is.null(efp)) R$J12[[paste(key, "envfit")]] <- cbind(pb, test = "plot envfit", term = COV_FIT, Df = NA,
                                                            R2 = round(efp$vectors$r, 3), F = NA, p = efp$vectors$pvals)
  PL[[key]] <- list(PM = PM, Dp = Dp, pdat = pdat)
  
  # J16 management x stage interaction
  #   adonis2 sequential, interaction last (db-RDA residual-permutation test dropped: it
  #   returned p ~ 1 with F > 1 with and without the Lingoes correction)
  a  <- safe(ado(D, paste(stg, "+ Management + Management:Stage"), dat, "terms", ST), "J16 adonis2")
  ir <- if (!is.null(a)) grep(":", rownames(a), value = TRUE) else character(0)   # label is Stage:Management
  if (length(ir)) R$J16[[paste(key, "ado")]] <- cbind(base, test = J16_ADO,
                                                      Df = a[ir[1], "Df"], partial_R2 = round(a[ir[1], "R2"], 4), F = round(a[ir[1], "F"], 2), p = a[ir[1], "Pr(>F)"])
  
  # J17 pairwise management: sample level (| stage [+ tissue]) and plot level (complete enumeration)
  for (pr in combn(levels(dat$Management), 2, simplify = FALSE)) {
    w  <- dat$Management %in% pr; ds <- droplevels(dat[w, ]); Ds <- sub_dist(D, w)
    a  <- safe(ado(Ds, paste(stg, "+ Management"), ds, "margin", ctrl_blocks(paste(ds$Stage, ds$Tissue))), paste("J17", pr[1], pr[2]))
    if (!is.null(a)) R$J17[[paste(key, "s", pr[1], pr[2])]] <- cbind(tag, level = "sample", contrast = paste(pr, collapse = " vs "),
                                                                     units = nrow(ds), R2 = round(a["Management", "R2"], 4), F = round(a["Management", "F"], 2), p = a["Management", "Pr(>F)"])
    wp <- pdat$Management %in% pr; pds <- droplevels(pdat[wp, , drop = FALSE]); Dps <- sub_dist(Dp, wp)
    a  <- safe(ado(Dps, "Management", pds, "terms", free8), paste("J17 plot", pr[1], pr[2]))
    if (!is.null(a)) R$J17[[paste(key, "p", pr[1], pr[2])]] <- cbind(tag, level = "plot", contrast = paste(pr, collapse = " vs "),
                                                                     units = nrow(pds), R2 = round(a["Management", "R2"], 4), F = round(a["Management", "F"], 2), p = a["Management", "Pr(>F)"])
  }
  
  # J18 management within each growth stage (PERMANOVA | tissue, and PERMDISP)
  for (s in levels(dat$Stage)) {
    w <- dat$Stage == s; ds <- droplevels(dat[w, ]); Ds <- sub_dist(D, w)
    if (nrow(ds) < 9 || nlevels(ds$Management) < 3) next
    tt  <- nlevels(ds$Tissue) > 1
    ctl <- if (tt) ctrl_blocks(ds$Tissue) else how(nperm = NPERM)
    a   <- safe(ado(Ds, paste(if (tt) "Tissue +", "Management"), ds, "margin", ctl), paste("J18", s))
    bd  <- safe(betadisper(Ds, ds$Management), paste("J18 disp", s))
    pd  <- if (!is.null(bd)) { set.seed(42); permutest(bd, permutations = ctl) } else NULL
    if (!is.null(a)) R$J18[[paste(key, s)]] <- cbind(tag, Stage = s, n_stage = nrow(ds),
                                                     R2 = round(a["Management", "R2"], 4), F = round(a["Management", "F"], 2), p = a["Management", "Pr(>F)"],
                                                     disp_F = if (!is.null(pd)) round(pd$tab$F[1], 2) else NA, disp_p = if (!is.null(pd)) pd$tab$`Pr(>F)`[1] else NA)
  }
  
  # J19 NMDS stress + Procrustes agreement with PCoA (up to 100 random starts)
  set.seed(42); nm <- safe(metaMDS(D, k = 2, trymax = 100, autotransform = FALSE, trace = 0), "J19 NMDS")
  if (!is.null(nm)) {
    set.seed(42); pr_ <- protest(sc, scores(nm, display = "sites"), permutations = NPERM)
    R$J19[[key]] <- cbind(base, stress = round(nm$stress, 3), converged = isTRUE(nm$converged), tries = nm$tries,
                          procrustes_r = round(pr_$t0, 3), p = pr_$signif)
  }
}

# ---- FIGURES (a)-(d) + J15 diagnostics + alpha data --------------------------------------------
tax_label <- function(ps, ids) {
  tt <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)[ids, , drop = FALSE]
  pick <- function(r) { r <- r[!is.na(r) & r != "" & !grepl("uncultured|unidentified|metagenome", r, ignore.case = TRUE)]
  if (length(r)) r[1] else "Unclassified" }
  apply(tt[, intersect(c("Genus", "Family", "Order", "Class", "Phylum"), names(tt)), drop = FALSE], 1, pick)
}
pan_a <- list(); pan_b <- list(); pan_c <- list(); pan_d <- list(); J15 <- list(); ALPHA <- list(); TTL <- list()
for (km in c("Fungi", "Bacteria")) for (cp in c("aboveground", "belowground")) for (yr in YEARS) {
  key <- paste(km, cp, yr); ttl <- panel_title(km, cp, yr); TTL[[key]] <- ttl
  pan_a[[key]] <- pan_b[[key]] <- pan_c[[key]] <- pan_d[[key]] <- empty_panel()
  m <- meta[[paste(km, yr)]]; m <- m[as.character(m$Compartment) == cp, ]
  if (nrow(m) < 20 || n_distinct(m$Management) < 3) next
  ids <- rownames(m); D <- as.dist(bray[[paste(km, yr)]][ids, ids])
  dat <- stratum_data(m); two_t <- nlevels(dat$Tissue) > 1
  stg_v <- c("Stage", if (two_t) "Tissue")
  ST <- ctrl_blocks(paste(dat$Stage, dat$Tissue))
  ps_s <- prune_samples(ids, psl[[paste(km, yr)]])
  ALPHA[[key]] <- data.frame(Kingdom = km, Compartment = cp, Year = yr, Management = dat$Management,
                             Stage = factor(as.character(dat$Stage), STAGES), Observed = dat$Observed, Shannon = dat$Shannon)
  
  # J15: single-ASV dominance per tissue + tissue r2 on PCoA
  rel <- otus[[paste(km, yr)]][ids, , drop = FALSE]; rel <- rel / rowSums(rel)
  top_id <- colnames(rel)[apply(rel, 1, which.max)]; top_ab <- apply(rel, 1, max)
  top_tx <- tax_label(ps_s, top_id)
  ord <- ordinate(ps_s, method = "PCoA", distance = D); sc <- ord$vectors[ids, 1:2]; relv <- ord$values$Relative_eig
  tis_r2 <- if (two_t) round(envfit(sc, dat["Tissue"], permutations = 0)$factors$r, 3) else NA
  for (ti in levels(dat$Tissue)) {
    w <- dat$Tissue == ti
    J15[[paste(key, ti)]] <- data.frame(Kingdom = km, Compartment = cp, Year = yr, Tissue = ti, n = sum(w),
                                        mean_top_ASV_share = round(mean(top_ab[w]), 3), pct_samples_top_over_50 = round(100 * mean(top_ab[w] > 0.5)),
                                        most_frequent_dominant = names(sort(table(top_tx[w]), decreasing = TRUE))[1],
                                        tissue_r2_on_PCoA12 = tis_r2)
  }
  
  # (a) PCoA + envfit, arrow length = sqrt(r2) on a common scale
  set.seed(42); ef <- envfit(sc, dat[, COV_FIT], permutations = ST)
  pts <- data.frame(PCo1 = sc[, 1], PCo2 = sc[, 2], Management = dat$Management,
                    Stage = factor(as.character(dat$Stage), STAGES))
  vec <- as.data.frame(scores(ef, "vectors")); names(vec)[1:2] <- c("V1", "V2")
  vec[, 1:2] <- vec[, 1:2] * 0.9 * max(abs(pts[, 1:2]))          # sqrt(r2) already in scores
  vec$var <- rownames(vec); vec$p <- ef$vectors$pvals; vec$lab <- paste0(vec$var, ifelse(vec$p < 0.05, "*", ""))
  pan_a[[key]] <- ggplot(pts, aes(PCo1, PCo2)) +
    geom_point(aes(colour = Management, shape = Stage), size = 1.4, alpha = .7) +
    geom_segment(data = vec, aes(x = 0, y = 0, xend = V1, yend = V2, linetype = p < 0.05),
                 arrow = arrow(length = unit(.12, "cm")), colour = "black", linewidth = .45) +
    geom_text_repel(data = vec, aes(V1, V2, label = lab), size = 3.2, fontface = "bold",
                    min.segment.length = Inf, box.padding = .2, max.overlaps = 20) +
    scale_colour_manual(values = management_colors) +
    scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "dashed"), guide = "none") +
    labs(title = ttl, x = sprintf("Axis.1 (%.1f%%)", 100 * relv[1]), y = sprintf("Axis.2 (%.1f%%)", 100 * relv[2])) +
    theme_panel()
  
  # (b) partial db-RDA: six soil covariates | stage (+ tissue); arrows = correlations, common scale
  mb <- safe(mk(D, paste(paste(COV_FIT, collapse = " + "), "+", cond_of(stg_v)), dat), paste("fig b", key))
  if (!is.null(mb) && !is.null(mb$CCA) && length(mb$CCA$eig) >= 2) {
    si <- scores(mb, display = "sites", choices = 1:2, scaling = 2)
    bp <- scores(mb, display = "bp",    choices = 1:2, scaling = 0)   # raw correlations, |r| <= 1
    bp <- as.data.frame(bp * 0.85 * max(abs(si))); names(bp) <- c("V1", "V2"); bp$var <- rownames(bp)
    pct <- 100 * mb$CCA$eig[1:2] / mb$tot.chi
    ptsb <- data.frame(A1 = si[, 1], A2 = si[, 2], Management = dat$Management, Stage = factor(as.character(dat$Stage), STAGES))
    pan_b[[key]] <- ggplot(ptsb, aes(A1, A2)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_point(aes(colour = Management, shape = Stage), size = 1.4, alpha = .7) +
      geom_segment(data = bp, aes(x = 0, y = 0, xend = V1, yend = V2), arrow = arrow(length = unit(.12, "cm")),
                   colour = "black", linewidth = .45) +
      geom_text_repel(data = bp, aes(V1, V2, label = var), size = 3.2, fontface = "bold",
                      min.segment.length = Inf, box.padding = .2, max.overlaps = 20) +
      scale_colour_manual(values = management_colors) +
      labs(title = ttl, x = sprintf("dbRDA1 (%.1f%%)", pct[1]), y = sprintf("dbRDA2 (%.1f%%)", pct[2])) +
      theme_panel()
  }
  
  # (c) plot-level PCoA (n = 12) + envfit, sqrt(r2) common scale
  if (!is.null(PL[[key]])) {
    pps  <- phyloseq(otu_table(PL[[key]]$PM, taxa_are_rows = FALSE))
    ordp <- ordinate(pps, method = "PCoA", distance = PL[[key]]$Dp)
    scp  <- ordp$vectors[, 1:2]; rvp <- ordp$values$Relative_eig
    set.seed(42); efc <- envfit(scp, PL[[key]]$pdat[, COV_FIT], permutations = how(nperm = NPERM))
    ptc <- data.frame(PCo1 = scp[, 1], PCo2 = scp[, 2], Management = PL[[key]]$pdat$Management, plot = rownames(scp))
    vc  <- as.data.frame(scores(efc, "vectors")); names(vc)[1:2] <- c("V1", "V2")
    vc[, 1:2] <- vc[, 1:2] * 0.9 * max(abs(ptc[, 1:2]))
    vc$var <- rownames(vc); vc$p <- efc$vectors$pvals; vc$lab <- paste0(vc$var, ifelse(vc$p < 0.05, "*", ""))
    pan_c[[key]] <- ggplot(ptc, aes(PCo1, PCo2)) +
      geom_segment(data = vc, aes(x = 0, y = 0, xend = V1, yend = V2, linetype = p < 0.05),
                   arrow = arrow(length = unit(.12, "cm")), colour = "grey30", linewidth = .4) +
      geom_point(aes(colour = Management), size = 3) +
      geom_text_repel(aes(label = plot, colour = Management), size = 2.9, box.padding = .3, max.overlaps = 20) +
      geom_text_repel(data = vc, aes(V1, V2, label = lab), size = 3.2, fontface = "bold",
                      min.segment.length = Inf, box.padding = .2, max.overlaps = 20) +
      scale_colour_manual(values = management_colors) +
      scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "dashed"), guide = "none") +
      labs(title = ttl, subtitle = "plot level, 12 plots", x = sprintf("Axis.1 (%.1f%%)", 100 * rvp[1]),
           y = sprintf("Axis.2 (%.1f%%)", 100 * rvp[2])) +
      theme_panel()
  }
  
  # (d) full db-RDA: management + six soil | stage (+ tissue)
  mf <- safe(mk(D, paste("Management +", paste(COV_FIT, collapse = " + "), "+", cond_of(stg_v)), dat), paste("fig d", key))
  if (!is.null(mf) && !is.null(mf$CCA) && length(mf$CCA$eig) >= 2) {
    si <- scores(mf, display = "sites", choices = 1:2, scaling = 2)
    cn <- as.data.frame(scores(mf, display = "cn", choices = 1:2, scaling = 2)); names(cn) <- c("A1", "A2")
    cn$Management <- factor(sub("^Management", "", rownames(cn)), names(management_colors))
    bp <- scores(mf, display = "bp", choices = 1:2, scaling = 0); bp <- bp[rownames(bp) %in% COV_FIT, , drop = FALSE]
    bp <- as.data.frame(bp * 0.85 * max(abs(si))); names(bp) <- c("V1", "V2"); bp$var <- rownames(bp)
    pct <- 100 * mf$CCA$eig[1:2] / mf$tot.chi
    ptsd <- data.frame(A1 = si[, 1], A2 = si[, 2], Management = dat$Management, Stage = factor(as.character(dat$Stage), STAGES))
    pan_d[[key]] <- ggplot(ptsd, aes(A1, A2)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      geom_point(aes(colour = Management, shape = Stage), size = 1.3, alpha = .45) +
      geom_segment(data = bp, aes(x = 0, y = 0, xend = V1, yend = V2), arrow = arrow(length = unit(.12, "cm")),
                   colour = "black", linewidth = .45) +
      geom_text_repel(data = bp, aes(V1, V2, label = var), size = 3.2, fontface = "bold",
                      min.segment.length = Inf, box.padding = .2, max.overlaps = 20) +
      geom_point(data = cn, aes(A1, A2, fill = Management), shape = 23, size = 4, colour = "black") +
      scale_colour_manual(values = management_colors) + scale_fill_manual(values = management_colors) +
      labs(title = ttl, x = sprintf("dbRDA1 (%.1f%%)", pct[1]), y = sprintf("dbRDA2 (%.1f%%)", pct[2])) +
      theme_panel()
  }
}
leg <- cowplot::get_legend(ggplot(data.frame(x = 1:3, y = 1:3, M = names(management_colors), S = factor(STAGES, STAGES)),
                         aes(x, y, colour = M, shape = S)) + geom_point(size = 3) +
                    scale_colour_manual(values = management_colors, name = "Management") +
                    scale_shape_discrete(name = "Growth stage") +
                    theme(legend.position = "top", legend.title = element_text(face = "bold")))
leg_m <- cowplot::get_legend(ggplot(data.frame(x = 1:3, y = 1:3, M = names(management_colors)), aes(x, y, fill = M)) +
                      geom_col() + scale_fill_manual(values = management_colors, name = "Management") +
                      theme(legend.position = "top", legend.title = element_text(face = "bold")))
grid12 <- function(pl, lg = leg) plot_grid(lg, plot_grid(plotlist = pl, ncol = 3), ncol = 1, rel_heights = c(.05, 1))
fig_env_pcoa       <- grid12(pan_a)
fig_env_dbrda      <- grid12(pan_b)
fig_env_plot_pcoa  <- grid12(pan_c, leg_m)
fig_env_dbrda_full <- grid12(pan_d)
print(fig_env_pcoa)        # (a) PCoA + envfit (arrow = sqrt(r2), common scale; solid / * = p < 0.05)
print(fig_env_dbrda)       # (b) partial db-RDA, soil | stage (+ tissue); arrows = correlations, common scale
print(fig_env_plot_pcoa)   # (c) plot-level PCoA (12 plots) + envfit
print(fig_env_dbrda_full)  # (d) db-RDA management + soil | stage (+ tissue); diamonds = management centroids
R$J15 <- J15

# ---- collect, BH, write ------------------------------------------------------------------------
R$J13 <- list(bind_rows(J13a)); R$J14 <- list(bind_rows(J14))
TAB <- lapply(R, function(x) bh(bind_rows(x)))
J13b_tab <- bh(bind_rows(J13b)); J13c_tab <- bh(bind_rows(J13c))
if (!is.null(TAB$J4) && nrow(TAB$J4)) TAB$J4$p_given_mgmt_BH <- signif(p.adjust(TAB$J4$p_given_mgmt, "BH"), 3)
if (!is.null(TAB$J13) && nrow(TAB$J13)) TAB$J13$KW_p_BH <- signif(p.adjust(TAB$J13$KW_p, "BH"), 3)
if (!is.null(TAB$J18) && nrow(TAB$J18)) TAB$J18$disp_p_BH <- signif(p.adjust(TAB$J18$disp_p, "BH"), 3)
labels <- c(J1 = "PERMANOVA_terms", J2 = "PERMANOVA_margin", J3 = "PERMANOVA_margin_all6", J4 = "single_covariate_dbRDA",
            J5 = "forward_selection", J6 = "varpart", J7 = "design_terms", J8 = "PERMDISP", J9 = "mantel",
            J10 = "envfit", J11 = "alpha_mixed_models", J12 = "plot_level", J13 = "soil_by_management",
            J14 = "soil_collinearity", J15 = "ordination_diagnostics", J16 = "management_x_stage",
            J17 = "pairwise_management", J18 = "management_within_stage", J19 = "nmds_procrustes")
for (k in names(labels)) if (!is.null(TAB[[k]]) && nrow(TAB[[k]]))
  write.csv(TAB[[k]], file.path(tab_dir, sprintf("env_%s_%s.csv", k, labels[[k]])), row.names = FALSE)
write.csv(J13b_tab, file.path(tab_dir, "env_J13_soil_tukey.csv"), row.names = FALSE)
write.csv(J13c_tab, file.path(tab_dir, "env_J13_soil_mixed_model.csv"), row.names = FALSE)
save_tab(TAB$J11, "SupplementalTable16")
save_tab(c(list(Soil = soil_tab, Weather = weather_tab),
           setNames(TAB[names(labels)], paste(names(labels), labels, sep = "_")),
           list(J13_soil_tukey = J13b_tab, J13_soil_mixed_model = J13c_tab)),
         "SupplementalTable17")

# ---- FIGURES (e)-(g): built from the result tables ---------------------------------------------
# (e) variation partitioning bars (negative adjusted R2 fractions shown as 0)
vp_cols <- c("Management only" = "#4d4d4d", "Management + soil (shared)" = "#9a9a9a", "Soil only" = "#c49a3a",
             "Stage / tissue only" = "#7aa6c2", "Other shared" = "#dedede")
vpd <- TAB$J6 %>%
  transmute(Kingdom, Compartment, Year, `Management only` = mgmt_only, `Management + soil (shared)` = mgmt_soil,
            `Soil only` = soil_only, `Stage / tissue only` = stage_only, `Other shared` = soil_stage + mgmt_stage + all_three) %>%
  pivot_longer(-c(Kingdom, Compartment, Year), names_to = "fraction", values_to = "adjR2") %>%
  dplyr::mutate(adjR2 = pmax(adjR2, 0), fraction = factor(fraction, rev(names(vp_cols))),
         Kingdom = factor(Kingdom, c("Fungi", "Bacteria")),
         stratum = factor(strat_lab(Compartment, Year), STRAT_LEVELS))
fig_varpart <- ggplot(vpd, aes(stratum, adjR2, fill = fraction)) +
  geom_col(width = .7, colour = "white", linewidth = .2) +
  facet_wrap(~ Kingdom, ncol = 1) +
  scale_fill_manual(values = vp_cols, breaks = names(vp_cols), name = NULL) +
  labs(x = NULL, y = "Adjusted R2") +
  theme_classic(base_size = 13) +
  theme(legend.position = "top", strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text = element_text(colour = "black"), axis.title = element_text(face = "bold"))
print(fig_varpart)         # (e) varpart: management | soil4 | stage (+ tissue)

# (f) PERMANOVA summary: partial R2 per term x stratum, filled = BH < 0.05
dp <- bind_rows(
  TAB$J7  %>% transmute(Kingdom, Compartment, Year, term, R2 = as.numeric(partial_R2), p_BH),
  TAB$J16 %>% dplyr::filter(test == J16_FIG) %>%
    transmute(Kingdom, Compartment, Year, term = "Management x Stage", R2 = as.numeric(partial_R2), p_BH),
  TAB$J4  %>% transmute(Kingdom, Compartment, Year, term = Covariate, R2 = as.numeric(R2_given_stage_mgmt),
                        p_BH = p_given_mgmt_BH)) %>%
  dplyr::mutate(term = factor(term, rev(c("Management", "Stage", "Tissue", "Management x Stage", COV_FIT))),
         Kingdom = factor(Kingdom, c("Fungi", "Bacteria")),
         stratum = factor(strat_lab(Compartment, Year), STRAT_LEVELS),
         sig = ifelse(!is.na(p_BH) & p_BH < 0.05, "BH p < 0.05", "n.s."))
fig_permanova_summary <- ggplot(dp, aes(stratum, term)) +
  geom_point(aes(size = R2, fill = sig), shape = 21, colour = "black") +
  geom_hline(yintercept = length(COV_FIT) + .5, colour = "grey60", linetype = "dashed") +
  facet_wrap(~ Kingdom, ncol = 1) +
  scale_fill_manual(values = c("BH p < 0.05" = "black", "n.s." = "white"), name = NULL) +
  scale_size_area(max_size = 9, name = "Partial R2") +
  labs(x = NULL, y = NULL,
       caption = "Above line: each design term | all other design terms + soil. Below line: each soil covariate | stage (+ tissue) + management.") +
  theme_classic(base_size = 13) +
  theme(legend.position = "right", strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text = element_text(colour = "black"), plot.caption = element_text(size = 10.4))
# Supplementary Figure 12: all soil-covariate results in ONE figure (A-F)
#   A  PCoA with envfit soil vectors          B  db-RDA, soil covariates
#   C  plot-level PCoA (12 plots)             D  db-RDA, soil + management
#   E  variation partitioning                 F  partial R2, design terms vs soil
#   Large page (zoomable PDF); each panel keeps its own legend.
fig_s12 <- cowplot::plot_grid(
  fig_env_pcoa,  fig_env_dbrda,
  fig_env_plot_pcoa, fig_env_dbrda_full,
  fig_varpart,   fig_permanova_summary,
  ncol = 2, labels = LETTERS[1:6], label_size = 30,
  rel_heights = c(1, 1, 0.75))
print(fig_s12)
save_fig(fig_s12, "SupplementalFigure12", w = 32, h = 34)
print(fig_permanova_summary)   # (f) PERMANOVA / db-RDA partial R2 across strata

# (g) alpha by stage x management; management-only and management x stage p in each panel
AL <- bind_rows(ALPHA)
fmt1  <- function(x) ifelse(is.na(x), NA, ifelse(x < 0.001, "< 0.001", sprintf("%.3f", x)))
fmt_p <- function(p, q) paste0(fmt1(as.numeric(p)), " (BH ", fmt1(as.numeric(q)), ")")
mp <- TAB$J11 %>% dplyr::filter(model == "management") %>%
  transmute(Kingdom, Compartment, Year, metric, p_m = fmt_p(p, p_BH))
mi <- TAB$J11 %>% dplyr::filter(model == "management_x_stage") %>%
  transmute(Kingdom, Compartment, Year, metric, p_i = fmt_p(p, p_BH))
lab_tab <- full_join(mp, mi, by = c("Kingdom", "Compartment", "Year", "metric")) %>%
  dplyr::mutate(lab = paste0("management p ", ifelse(grepl("^<", p_m), "", "= "), coalesce(p_m, "not estimable"),
                      "\nmanagement x stage p ", ifelse(!is.na(p_i) & grepl("^<", p_i), "", "= "),
                      coalesce(p_i, "not estimable (empty cells)")))
alpha_fig <- function(met, ylab) {
  pl <- list()
  for (km in c("Fungi", "Bacteria")) for (cp in c("aboveground", "belowground")) for (yr in YEARS) {
    key <- paste(km, cp, yr); d <- AL %>% dplyr::filter(Kingdom == km, Compartment == cp, Year == yr)
    if (!nrow(d)) { pl[[key]] <- empty_panel(); next }
    lb <- lab_tab$lab[lab_tab$Kingdom == km & lab_tab$Compartment == cp & lab_tab$Year == yr & lab_tab$metric == met]
    pl[[key]] <- ggplot(d, aes(Stage, .data[[met]], fill = Management)) +
      geom_boxplot(outlier.size = .5, width = .7, position = position_dodge(.8), linewidth = .3) +
      scale_fill_manual(values = management_colors) +
      labs(title = TTL[[key]], subtitle = if (length(lb)) lb[1] else NULL, x = NULL, y = ylab) +
      theme_panel()
  }
  grid12(pl, leg_m)
}
fig_alpha_richness <- alpha_fig("Observed", "Observed richness")
fig_alpha_shannon  <- alpha_fig("Shannon", "Shannon")
save_fig(fig_alpha_richness, "Extra_AlphaMixedModel_Richness", w = 16, h = 12)
print(fig_alpha_richness)  # (g1) richness
save_fig(fig_alpha_shannon,  "Extra_AlphaMixedModel_Shannon", w = 16, h = 12)
print(fig_alpha_shannon)   # (g2) Shannon

# ---- REPORT ------------------------------------------------------------------------------------
cat("\n#################### REPORT ####################\n")
cat("\n[J0] Samples used\n"); print(bind_rows(qc), row.names = FALSE)
cat("\n[S1] Soil profile per year x system\n"); print(as.data.frame(soil_tab), row.names = FALSE)
cat("\n[S2] Antecedent weather per collection date (descriptive)\n"); print(as.data.frame(weather_tab), row.names = FALSE)
for (k in names(labels)) {
  cat(sprintf("\n[%s] %s\n", k, labels[[k]]))
  if (!is.null(TAB[[k]]) && nrow(TAB[[k]])) print(TAB[[k]], row.names = FALSE) else cat("(none)\n")
  if (k == "J13") { cat("\n[J13b] Tukey HSD\n"); print(J13b_tab, row.names = FALSE)
    cat("\n[J13c] Mixed model value ~ management * year (plot random)\n"); print(J13c_tab, row.names = FALSE) }
}
cat("\n#################### END ####################\n")

##  PART L — CONSTRAINED ORDINATIONS (CAP) FOR MANAGEMENT AND GROWTH STAGE
##           (REVIEWER 2, MAJOR 3b)
###############################################################################
###############################################################################
# =============================================================================
# METHOD: phyloseq ordinate(method = "CAP") = vegan capscale on the 100-
#   iteration Bray-Curtis matrix, one per kingdom x year x compartment:
#   L1 management: D ~ Management + Condition(Stage [+ Tissue])
#   L2 growth stage: D ~ Stage + Condition(Management [+ Tissue])
#   Permutation test (999): management within stage x tissue blocks, stage
#   within plot x tissue blocks. Constrained % = constrained / total inertia.
#   L3: samples > 3 MAD from their own group median on CAP1 or CAP2, matched
#   against the PART K5 control-pattern list.
# CAVEATS: 2019 belowground vegetative roots on a separate run (stage CAP
#   run-confounded); bacteria 2019 aboveground (n = 29) descriptive. CAP
#   separates groups by construction; the evidence is the test and
#   constrained %, not visual spacing.
# OUTPUTS: tables/CAP_tests.csv, tables/CAP_outliers.csv; two printed figures.
# FINDINGS (run 2026-11-24)
#  L1 MANAGEMENT: constrained 2.9-10.6% of total; p <= 0.002 in 11/12 strata;
#    bacteria aboveground 2019 (n = 29) p = 0.217. Fungi 3.1-10.6%, bacteria
#    2.9-4.9%. Organic sits at one end of CAP1 in 12/12 strata.
#  L2 GROWTH STAGE: constrained 2.4-25.9%; p <= 0.041 in 12/12. Aboveground
#    7.9-25.9% vs belowground 2.4-6.7%.
#  Stage > management in every aboveground stratum; management > stage
#    belowground in fungi 2018 (6.6 vs 3.3%) and 2020 (10.6 vs 2.8%).
#  L3 OUTLIERS: 187 samples > 3 MAD on CAP1 or CAP2 across 24 CAPs; 1 is a
#    K5 "control"-labelled soil. The 2020 bacteria belowground streak
#    (stage CAP1 ~2-3) is conventional and no-till inflorescence roots (the
#    2020 inflorescence cluster flagged in PART H; one run, cause not
#    recorded); the organic group at management CAP1 ~2.5 is organic roots.
#    Report as observed; no exclusions.
# =============================================================================
suppressPackageStartupMessages({ library(phyloseq); library(vegan); library(dplyr); library(tidyr); library(ggplot2); library(cowplot) })
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate; summarise <- dplyr::summarise; count <- dplyr::count
base_dir <- "~/Desktop/Paper/NEW_R_Code"; rds_dir <- file.path(base_dir, "rds"); tab_dir <- file.path(base_dir, "tables")
YEARS <- c("2018", "2019", "2020"); STAGES <- c("Vegetative", "Inflorescence", "Reproductive")
MGMT <- c("Conventional", "No-Till", "Organic"); COMPS <- c("aboveground", "belowground")
set_code <- c(Fungi = "fun", Bacteria = "bac"); NPERM <- 999
key180 <- function(s) toupper(substr(as.character(s), 1, 180))
options(width = 220, max.print = 1e5)
suppressPackageStartupMessages({ library(phyloseq); library(vegan); library(dplyr); library(ggplot2); library(cowplot) })
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate

crop_of  <- c("2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
MIN_N_TEST <- 30
OUT_MAD    <- 3
management_colors <- c("Conventional" = "#bd461d", "No-Till" = "#0d3660", "Organic" = "#005b40")
stage_colors      <- c("Vegetative" = "#7c2529", "Inflorescence" = "#5d325d", "Reproductive" = "#ee8868")
tissue_shapes     <- c(leaf = 16, stem = 17, stem_leaf = 15, root = 16, soil = 17)
mgmt_shapes       <- c("Conventional" = 16, "No-Till" = 17, "Organic" = 15)

load_rare <- function(k, y) {
  ps <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_ps_rare.rds")))
  if (k == "Fungi") { K <- as.character(tax_table(ps)[, "Kingdom"]); ps <- prune_taxa(taxa_names(ps)[!is.na(K) & K == "Fungi"], ps) }
  ps
}
theme_panel <- function() theme_classic(base_size = 12) +
  theme(legend.position = "none", plot.title = element_text(face = "bold", size = 11.7),
        plot.subtitle = element_text(size = 9.8), axis.title = element_text(face = "bold"),
        axis.text = element_text(colour = "black"))
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
run_cap <- function(ps_s, D, term, cond, blk) {
  f   <- as.formula(paste("~", term, "+ Condition(", paste(cond, collapse = " + "), ")"))
  cap <- ordinate(ps_s, method = "CAP", distance = D, formula = f)
  set.seed(42)
  a   <- anova(cap, permutations = how(nperm = NPERM, blocks = factor(blk)))
  ev  <- cap$CCA$eig
  list(cap = cap, p = a$`Pr(>F)`[1], F = a$F[1],
       constrained_pct = 100 * cap$CCA$tot.chi / cap$tot.chi,
       axis_pct = 100 * ev[1:min(2, length(ev))] / cap$tot.chi)
}
cap_scores <- function(r, sd_s) {
  sc <- as.data.frame(scores(r$cap, display = "sites", choices = 1:2)); names(sc) <- c("CAP1", "CAP2")
  cbind(Sample = rownames(sc), sc, sd_s[rownames(sc), c("Management", "Stage", "Tissue", "plot")])
}
cap_outliers <- function(sc, grp, key, cap_name) {
  z <- function(x) { m <- mad(x); if (m == 0) rep(0, length(x)) else (x - median(x)) / m }
  sc %>% group_by(.data[[grp]]) %>% dplyr::mutate(z_CAP1 = round(z(CAP1), 1), z_CAP2 = round(z(CAP2), 1)) %>% ungroup() %>%
    dplyr::filter(abs(z_CAP1) > OUT_MAD | abs(z_CAP2) > OUT_MAD) %>%
    dplyr::mutate(stratum = key, CAP = cap_name, CAP1 = round(CAP1, 2), CAP2 = round(CAP2, 2), .before = 1) %>%
    dplyr::mutate(across(c(Management, Stage, Tissue), as.character))
}

pan_m <- list(); pan_s <- list(); TAB <- list(); OUT <- list()
for (km in c("Fungi", "Bacteria")) for (cp in c("aboveground", "belowground")) for (yr in YEARS) {
  key <- paste(km, cp, yr); ttl <- sprintf("%s %s\n%s (%s)", km, cp, crop_of[yr], yr)
  pan_m[[key]] <- pan_s[[key]] <- ggplot() + theme_void()
  ps <- load_rare(km, yr)
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  Dfull <- as.matrix(readRDS(file.path(rds_dir, paste0(set_code[[km]], yr, "_bray_iter.rds"))))
  ids <- intersect(rownames(sd)[as.character(sd$Compartment) == cp], rownames(Dfull))
  if (length(ids) < 20) next
  ps_s <- prune_samples(ids, ps)
  sd_s <- data.frame(sample_data(ps_s), check.names = FALSE, stringsAsFactors = FALSE)
  sd_s$Management <- factor(sd_s$Management, names(management_colors))
  sd_s$Stage  <- factor(as.character(sd_s$Growth_Stage_Description), STAGES)
  sd_s$Tissue <- factor(as.character(sd_s$Origin))
  sd_s$plot   <- sub(".*?(T[1-4]R[0-9]+).*", "\\1", as.character(sd_s$Plots))
  sd_s <- droplevels(sd_s); sample_data(ps_s) <- sample_data(sd_s)
  D <- as.dist(Dfull[sample_names(ps_s), sample_names(ps_s)])
  two_t <- nlevels(sd_s$Tissue) > 1; n_s <- nsamples(ps_s)
  cat("=====", key, "| n =", n_s, "=====\n")
  m <- tryCatch(run_cap(ps_s, D, "Management", c("Stage", if (two_t) "Tissue"), paste(sd_s$Stage, sd_s$Tissue)),
                error = function(e) { cat("  [skip L1]", conditionMessage(e), "\n"); NULL })
  s <- tryCatch(run_cap(ps_s, D, "Stage", c("Management", if (two_t) "Tissue"), paste(sd_s$plot, sd_s$Tissue)),
                error = function(e) { cat("  [skip L2]", conditionMessage(e), "\n"); NULL })
  for (lst in list(list(r = m, term = "Management"), list(r = s, term = "Stage"))) {
    r <- lst$r; if (is.null(r)) next
    TAB[[paste(key, lst$term)]] <- data.frame(Kingdom = km, Compartment = cp, Year = yr, n = n_s, term = lst$term,
                                              constrained_pct = round(r$constrained_pct, 2), CAP1_pct = round(r$axis_pct[1], 2),
                                              CAP2_pct = if (length(r$axis_pct) > 1) round(r$axis_pct[2], 2) else NA, F = round(r$F, 2), p = r$p,
                                              descriptive = n_s < MIN_N_TEST)
  }
  sub_of <- function(r) sprintf("n = %d, constrained %.1f%%, %s%s", n_s, r$constrained_pct, fmt_p(r$p),
                                if (n_s < MIN_N_TEST) " (descriptive)" else "")
  if (!is.null(m)) {
    sc <- cap_scores(m, sd_s); OUT[[paste(key, "M")]] <- cap_outliers(sc, "Management", key, "management CAP")
    cen <- sc %>% group_by(Management) %>% dplyr::summarise(CAP1 = mean(CAP1), CAP2 = mean(CAP2), .groups = "drop")
    pan_m[[key]] <- ggplot(sc, aes(CAP1, CAP2)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      stat_ellipse(aes(colour = Management), level = 0.68, linewidth = .4) +
      geom_point(aes(colour = Management, shape = Tissue), size = 1.3, alpha = .6) +
      geom_point(data = cen, aes(fill = Management), shape = 23, size = 3.8, colour = "black") +
      scale_colour_manual(values = management_colors) + scale_fill_manual(values = management_colors) +
      scale_shape_manual(values = tissue_shapes) +
      labs(title = ttl, subtitle = sub_of(m), x = sprintf("CAP1 (%.1f%%)", m$axis_pct[1]),
           y = sprintf("CAP2 (%.1f%%)", m$axis_pct[2])) + theme_panel()
  }
  if (!is.null(s)) {
    sc <- cap_scores(s, sd_s); OUT[[paste(key, "S")]] <- cap_outliers(sc, "Stage", key, "stage CAP")
    cen <- sc %>% group_by(Stage) %>% dplyr::summarise(CAP1 = mean(CAP1), CAP2 = mean(CAP2), .groups = "drop")
    pan_s[[key]] <- ggplot(sc, aes(CAP1, CAP2)) +
      geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
      stat_ellipse(aes(colour = Stage), level = 0.68, linewidth = .4) +
      geom_point(aes(colour = Stage, shape = Management), size = 1.3, alpha = .6) +
      geom_point(data = cen, aes(fill = Stage), shape = 23, size = 3.8, colour = "black") +
      scale_colour_manual(values = stage_colors) + scale_fill_manual(values = stage_colors) +
      scale_shape_manual(values = mgmt_shapes) +
      labs(title = ttl, subtitle = sub_of(s), x = sprintf("CAP1 (%.1f%%)", s$axis_pct[1]),
           y = if (length(s$axis_pct) > 1) sprintf("CAP2 (%.1f%%)", s$axis_pct[2]) else "CAP2") + theme_panel()
  }
}
leg_top <- function(vals, nm) cowplot::get_legend(
  ggplot(data.frame(x = seq_along(vals), y = 1, G = factor(names(vals), names(vals))), aes(x, y, fill = G)) +
    geom_point(shape = 23, size = 4) + scale_fill_manual(values = vals, name = nm) +
    theme(legend.position = "top", legend.title = element_text(face = "bold")))
leg_shape <- function(shp, nm) cowplot::get_legend(
  ggplot(data.frame(x = seq_along(shp), y = 1, G = factor(names(shp), names(shp))), aes(x, y, shape = G)) +
    geom_point(size = 2.5, colour = "grey30") + scale_shape_manual(values = shp, name = nm) +
    theme(legend.position = "top", legend.title = element_text(face = "bold")))
tissue_key <- c("leaf / root" = 16, "stem / soil" = 17, "stem + leaf (2019)" = 15)
grid12 <- function(pl, l1, l2) plot_grid(l1, l2, plot_grid(plotlist = pl, ncol = 3), ncol = 1, rel_heights = c(.04, .035, 1))
fig_cap_management <- grid12(pan_m, leg_top(management_colors, "Management"), leg_shape(tissue_key, "Tissue"))
fig_cap_stage      <- grid12(pan_s, leg_top(stage_colors, "Growth stage"), leg_shape(mgmt_shapes, "Management"))
print(fig_cap_management)
print(fig_cap_stage)

CAP_TAB <- bind_rows(TAB) %>% group_by(term) %>% dplyr::mutate(p_BH = signif(p.adjust(p, "BH"), 3)) %>% ungroup() %>%
  dplyr::arrange(term, Kingdom, Compartment, Year)
write.csv(CAP_TAB, file.path(tab_dir, "CAP_tests.csv"), row.names = FALSE)
save_tab(CAP_TAB, "SupplementalTable18")
CAP_OUT <- bind_rows(OUT)
k5_file <- file.path(tab_dir, "checks_K5_control_matches.csv")   # written by PART K (Section 4)
CAP_OUT$in_K5_control_list <- if (file.exists(k5_file)) CAP_OUT$Sample %in% read.csv(k5_file, stringsAsFactors = FALSE)$Sample else NA
write.csv(CAP_OUT, file.path(tab_dir, "CAP_outliers.csv"), row.names = FALSE)

cat("\n#################### REPORT L ####################\n")
cat("\n[L1/L2] CAP tests\n"); print(as.data.frame(CAP_TAB), row.names = FALSE)
cat("\n[L3a] Outliers per stratum x CAP\n"); print(as.data.frame(CAP_OUT %>% dplyr::count(stratum, CAP, name = "n_outliers")), row.names = FALSE)
cat("\n[L3b] 2020 bacteria belowground outliers\n")
print(as.data.frame(CAP_OUT %>% dplyr::filter(stratum == "Bacteria belowground 2020") %>% dplyr::arrange(CAP, dplyr::desc(abs(z_CAP1)))), row.names = FALSE)
cat("\n[L3c] Outliers that are in the K5 control-pattern list\n"); print(table(in_K5 = CAP_OUT$in_K5_control_list))
cat("\n#################### END L ####################\n")


###############################################################################
###############################################################################
###############################################################################
###############################################################################
##  PART O — FIGURES ADDED IN REVISION
##  O1 aboveground vs belowground ASV overlap (Euler; replaces original
##     section 9, first half)                                -> with Figure 1
##  O2 management contrasts with cultivar held constant (replaces original
##     section 9, second half)                              -> Supp
##  O3 tissue-level PCoAs, equal panel size + shared axes (replaces original
##     section 10; R2 L288)                                  -> Supp Figs 3-4
##  O4 PCoA vs CAP side by side, management and growth stage (R2 Major 3b)
##                                                           -> Supp Fig 7
###############################################################################
###############################################################################
# INPUTS: rds/<fun|bac><yr>_ps_rare.rds, _ps_prerare.rds (sequences),
#   _bray_iter.rds (100-iteration Bray-Curtis); tables/CAP_tests.csv (PART L).
#   Nothing here is a new test; O4 reads its p values from PART L.
# O1: ASVs (first 180 bp) present in any aboveground vs any belowground
#   sample of each kingdom-year (rarefied 3,000).
# O3: per kingdom, rows = all samples (coloured by tissue) and each tissue;
#   columns = year x (management, stage). PCoA (phyloseq ordinate) on the
#   100-iteration Bray-Curtis subset. Every panel uses the same symmetric axis
#   limits and a 1:1 aspect, so panels are the same size and comparable
#   (R2 L288). Empty cells = tissue not sampled that year (2019 stem + leaf
#   combined).
# O4: per kingdom x compartment x year, unconstrained PCoA next to the PART L
#   CAP (management | stage [+ tissue]; stage | management [+ tissue]).
# O2: see the O2 block header (cultivar held constant PERMANOVA heatmap).
# FINDINGS: fill after running (O1 shared %).
###############################################################################
suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(dplyr); library(ggplot2)
  library(cowplot); library(eulerr); library(grid); library(gridExtra)
})
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")
YEARS    <- c("2018", "2019", "2020")
STAGES   <- c("Vegetative", "Inflorescence", "Reproductive")
crop_of  <- c("2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
set_code <- c(Fungi = "fun", Bacteria = "bac")
management_colors <- c("Conventional" = "#bd461d", "No-Till" = "#0d3660", "Organic" = "#005b40")
stage_colors      <- c("Vegetative" = "#7c2529", "Inflorescence" = "#5d325d", "Reproductive" = "#ee8868")
kc_colors <- c("Fungi aboveground" = "#84BA5B", "Fungi belowground" = "#8B4513",
               "Bacteria aboveground" = "#6A9BD1", "Bacteria belowground" = "#4A2C7A")
origin_colors     <- c("Leaf" = "#3f8f3f", "Stem" = "#2a9d8f", "Stem+Leaf" = "#8a6d3b", "Root" = "#c08a3e", "Soil" = "#6b4226")
tissue_shapes     <- c(leaf = 16, stem = 17, stem_leaf = 15, root = 16, soil = 17)
mgmt_shapes       <- c("Conventional" = 16, "No-Till" = 17, "Organic" = 15)
key180 <- function(s) toupper(substr(as.character(s), 1, 180))
fmt_p  <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
options(width = 200)

load_rare <- function(k, y) {
  ps <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_ps_rare.rds")))
  if (k == "Fungi") { K <- as.character(tax_table(ps)[, "Kingdom"]); ps <- prune_taxa(taxa_names(ps)[!is.na(K) & K == "Fungi"], ps) }
  ps
}
load_bray <- function(k, y) as.matrix(readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_bray_iter.rds"))))
otu_sxt <- function(ps) { m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m); storage.mode(m) <- "numeric"; m }
prep_meta <- function(ps) {
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  sd$Management <- factor(as.character(sd$Management), names(management_colors))
  sd$Stage  <- factor(as.character(sd$Growth_Stage_Description), STAGES)
  sd$Tissue <- factor(as.character(sd$Origin))
  v <- tolower(as.character(sd$Origin))
  sd$Niche <- factor(case_when(grepl("stem.*leaf|leaf.*stem|stem_leaf", v) ~ "Stem+Leaf", grepl("soil", v) ~ "Soil",
                               grepl("stem", v) ~ "Stem", grepl("leaf", v) ~ "Leaf", grepl("root", v) ~ "Root"),
                     names(origin_colors))
  sample_data(ps) <- sample_data(sd); ps
}
leg_fill <- function(vals, nm) cowplot::get_legend(
  ggplot(data.frame(x = seq_along(vals), y = 1, G = factor(names(vals), names(vals))), aes(x, y, fill = G)) +
    geom_point(shape = 21, size = 4.5) + scale_fill_manual(values = vals, name = nm) +
    theme(legend.position = "top", legend.title = element_text(face = "bold", size = 12), legend.text = element_text(size = 11)))
leg_diamond <- function(vals, nm) cowplot::get_legend(
  ggplot(data.frame(x = seq_along(vals), y = 1, G = factor(names(vals), names(vals))), aes(x, y, fill = G)) +
    geom_point(shape = 23, size = 4.5) + scale_fill_manual(values = vals, name = nm) +
    theme(legend.position = "top", legend.title = element_text(face = "bold", size = 12), legend.text = element_text(size = 11)))
leg_shp <- function(shp, nm) cowplot::get_legend(
  ggplot(data.frame(x = seq_along(shp), y = 1, G = factor(names(shp), names(shp))), aes(x, y, shape = G)) +
    geom_point(size = 3, colour = "grey30") + scale_shape_manual(values = shp, name = nm) +
    theme(legend.position = "top", legend.title = element_text(face = "bold", size = 12), legend.text = element_text(size = 11)))
blank <- ggplot() + theme_void()


# =============================================================================
# O1  ABOVEGROUND vs BELOWGROUND ASV OVERLAP (goes with Figure 1)
# =============================================================================
col_ab <- "#5b4b8a"; col_bg <- "#b3622d"
eu_tab <- list(); eu_pan <- list()
for (k in names(set_code)) for (y in YEARS) {
  ps  <- load_rare(k, y)
  pre <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_ps_prerare.rds")))
  sq  <- setNames(key180(as.character(refseq(pre))), taxa_names(pre))
  otu <- otu_sxt(ps)
  cpv <- as.character(data.frame(sample_data(ps), check.names = FALSE)[rownames(otu), "Compartment"])
  in_cp <- function(cc) { cols <- colnames(otu)[colSums(otu[cpv == cc, , drop = FALSE]) > 0]; unique(na.omit(unname(sq[cols]))) }
  ag <- in_cp("aboveground"); bg <- in_cp("belowground")
  sh <- length(intersect(ag, bg)); a1 <- length(setdiff(ag, bg)); b1 <- length(setdiff(bg, ag))
  pct <- 100 * sh / (a1 + b1 + sh)
  eu_tab[[paste(k, y)]] <- data.frame(Kingdom = k, Year = y, aboveground_only = a1, belowground_only = b1,
                                      shared = sh, pct_shared = round(pct, 1))
  fit <- euler(c(Aboveground = a1, Belowground = b1, "Aboveground&Belowground" = sh))
  g <- plot(fit, fills = list(fill = c(col_ab, col_bg), alpha = 0.55), edges = list(col = "grey40", lwd = 1),
            labels = list(fontsize = 13, font = 2), quantities = list(fontsize = 12))
  eu_pan[[paste(k, y)]] <- arrangeGrob(g, top = textGrob(sprintf("%s, %s (%s)\n%.1f%% shared", k, crop_of[y], y, pct),
                                                         gp = gpar(fontface = "bold", fontsize = 20)))
}
eu_tab <- bind_rows(eu_tab)
write.csv(eu_tab, file.path(tab_dir, "aboveground_belowground_overlap.csv"), row.names = FALSE)
fig_ab_bg_overlap <- arrangeGrob(grobs = eu_pan, ncol = 3)
grid.newpage(); grid.draw(fig_ab_bg_overlap)   # aboveground vs belowground ASV overlap
save_fig(fig_ab_bg_overlap, "SupplementalFigure5", w = 20, h = 10)


# =============================================================================
# O2  MANAGEMENT CONTRASTS WITH CULTIVAR HELD CONSTANT (Supp heatmap; replaces
#     the former section 9 Pioneer-only PCoA figure; R1 Major 1)
# =============================================================================
# DESIGN: conventional and no-till planted the same treated Pioneer cultivar
#   every year; organic planted untreated Viking seed in 2018 and 2020; in
#   2019 all three systems planted Pioneer 25R40. Cultivar-constant tests:
#   2018 conventional vs no-till; 2019 all three systems; 2020 conventional
#   vs no-till. (Organic vs the others in 2018 / 2020 is fully confounded with
#   cultivar and cannot be partitioned.)
# TEST: per kingdom x compartment, PERMANOVA by margin, D ~ Stage [+ Tissue] +
#   Management, permuted within stage x tissue blocks (999), 100-iteration
#   Bray-Curtis; PERMDISP for management; BH across the 12 cells.
# LAYOUT: rows = 2018 / 2019 / 2020 test; columns = kingdom x compartment.
#   Cell = R2 + stars and n; grey = not significant; dashed border = PERMDISP
#   also significant. Bacteria 2019 aboveground (n = 29) descriptive.
# CULTIVAR LABELS: bacterial metadata carry no Cultivar, so the year x
#   management rule is used; it is checked against the fungal labels first.
cult_rule <- function(yr, mgmt) {
  pio <- c("2018" = "Pioneer P22T69R", "2019" = "Pioneer 25R40", "2020" = "Pioneer P0306Q")
  vik <- c("2018" = "Viking O.2188AT12N", "2020" = "Viking O.84-95UP")
  ifelse(as.character(mgmt) == "Organic" & yr != "2019", unname(vik[yr]), unname(pio[yr]))
}
for (y in YEARS) {
  sdf <- data.frame(sample_data(load_rare("Fungi", y)), check.names = FALSE)
  if ("Cultivar" %in% names(sdf)) {
    bad <- sum(cult_rule(y, sdf$Management) != as.character(sdf$Cultivar), na.rm = TRUE)
    if (bad > 0) stop(y, ": cultivar rule disagrees with fungal Cultivar in ", bad, " samples")
    cat("cultivar rule matches fungal labels:", y, "\n")
  }
}
CV_TESTS <- list("2018" = c("Conventional", "No-Till"),
                 "2019" = c("Conventional", "No-Till", "Organic"),
                 "2020" = c("Conventional", "No-Till"))
CV_ROW <- c("2018" = "2018 Soybean\nConv vs No-Till", "2019" = "2019 Wheat\nall systems, one cultivar",
            "2020" = "2020 Maize\nConv vs No-Till")
CV_COL <- c("Fungi aboveground" = "Fungi\naboveground", "Fungi belowground" = "Fungi\nbelowground",
            "Bacteria aboveground" = "Bacteria\naboveground", "Bacteria belowground" = "Bacteria\nbelowground")
CV <- list()
for (km in names(set_code)) for (cp in c("aboveground", "belowground")) for (yr in YEARS) {
  Dfull <- load_bray(km, yr)
  sd <- data.frame(sample_data(prep_meta(load_rare(km, yr))), check.names = FALSE)
  sd <- sd[intersect(rownames(sd)[as.character(sd$Compartment) == cp], rownames(Dfull)), ]
  md <- droplevels(sd[sd$Management %in% CV_TESTS[[yr]], ]); md$Tissue <- factor(md$Tissue)
  stopifnot(length(unique(cult_rule(yr, md$Management))) == 1)
  D  <- as.dist(Dfull[rownames(md), rownames(md)])
  f  <- as.formula(paste("D ~ Stage +", if (nlevels(md$Tissue) > 1) "Tissue +" else "", "Management"))
  set.seed(42)
  a  <- as.data.frame(adonis2(f, data = md, by = "margin",
                              permutations = how(nperm = 999, blocks = factor(paste(md$Stage, md$Tissue)))))
  bd <- permutest(betadisper(D, md$Management), permutations = 999)
  CV[[paste(km, cp, yr)]] <- data.frame(Kingdom = km, Compartment = cp, Year = yr,
    test = paste(CV_TESTS[[yr]], collapse = " vs "), cultivar = unique(cult_rule(yr, md$Management)),
    n = nrow(md), R2 = round(a["Management", "R2"], 4), F = round(a["Management", "F"], 2),
    p = a["Management", "Pr(>F)"], disp_p = bd$tab$`Pr(>F)`[1])
}
CV <- bind_rows(CV) %>% dplyr::mutate(p_BH = p.adjust(p, "BH"), disp_BH = p.adjust(disp_p, "BH"))
write.csv(CV, file.path(tab_dir, "cultivar_constant_permanova.csv"), row.names = FALSE)

cv_plot <- CV %>%
  dplyr::mutate(col = factor(CV_COL[paste(Kingdom, Compartment)], CV_COL),
         row = factor(CV_ROW[Year], rev(CV_ROW)),
         sig = p_BH < 0.05,
         star = case_when(p_BH < 0.01 ~ "**", p_BH < 0.05 ~ "*", TRUE ~ "n.s."),
         label = sprintf("%.3f %s\nn = %d", R2, star, n),
         fillv = ifelse(sig, R2, NA),
         disp_flag = sig & disp_BH < 0.05,
         txt = ifelse(!sig, "grey45", ifelse(R2 > 0.6 * max(R2[sig]), "white", "black")))
fig_cultivar <- ggplot(cv_plot, aes(col, row)) +
  geom_tile(aes(fill = fillv), colour = "white", linewidth = 1.2) +
  geom_tile(data = dplyr::filter(cv_plot, disp_flag), fill = NA, colour = "black", linewidth = 0.7, linetype = "22") +
  geom_text(aes(label = label, colour = txt, fontface = ifelse(sig, "bold", "plain")), size = 4.2, lineheight = 0.9) +
  scale_fill_gradient(low = "#dfe3ea", high = "#13234a", na.value = "grey90",
                      limits = c(0, max(cv_plot$fillv, na.rm = TRUE)), name = expression(bold(R^2))) +
  scale_colour_identity() +
  labs(title = "Management contrasts with cultivar held constant",
       subtitle = paste("PERMANOVA R² for management after growth stage (and tissue); 100-iteration Bray-Curtis, 999 permutations",
                        "within stage x tissue, BH-adjusted (* < 0.05, ** < 0.01).\nGrey = not significant; dashed border =",
                        "groups also differ in spread (PERMDISP). Bacteria aboveground 2019 (n = 29) descriptive."),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(size = 9.5), axis.text = element_text(face = "bold", colour = "black", size = 11),
        legend.title = element_text(face = "bold"))
save_fig(fig_cultivar, "SupplementalFigure6", w = 13, h = 8)
print(fig_cultivar)   # Supp Fig 5: management contrasts with cultivar held constant (Zoom; about 10 x 7 in)


# =============================================================================
# O3  TISSUE-LEVEL PCoAs, EQUAL PANELS + SHARED AXES (Supp Figs 3-4; R2 L288)
# =============================================================================
# Labelling for O3 / O4 grids: crop year once across the top, a short header
#   over each column, the row name once down the left; panels carry no titles.
lab_txt <- function(x, size = 13, angle = 0, face = "bold") ggdraw() + draw_label(x, fontface = face, size = size, angle = angle)
year_header <- function(sub_labels, lead = 0.06) {      # 3 years x length(sub_labels) columns
  yrs <- plot_grid(plotlist = c(list(ggdraw()), lapply(YEARS, function(y) lab_txt(sprintf("%s (%s)", crop_of[y], y), 15))),
                   nrow = 1, rel_widths = c(lead, rep(length(sub_labels), 3)))
  subs <- plot_grid(plotlist = c(list(ggdraw()), rep(lapply(sub_labels, function(l) lab_txt(l, 12, face = "italic")), 3)),
                    nrow = 1, rel_widths = c(lead, rep(1, 3 * length(sub_labels))))
  plot_grid(yrs, subs, ncol = 1)
}
labelled_rows <- function(row_names, row_panels, lead = 0.06) {   # row_panels: list of lists of 6 plots
  plot_grid(plotlist = lapply(seq_along(row_names), function(i)
    plot_grid(plotlist = c(list(lab_txt(row_names[i], 13, angle = 90)), row_panels[[i]]),
              nrow = 1, rel_widths = c(lead, rep(1, length(row_panels[[i]]))), align = "h")),
    ncol = 1)
}
NICHES <- names(origin_colors)
o3_specs <- list()
for (k in names(set_code)) {
  specs <- list()
  for (y in YEARS) {
    Dfull <- load_bray(k, y)
    ps <- prep_meta(load_rare(k, y))
    ps <- prune_samples(intersect(sample_names(ps), rownames(Dfull)), ps)
    sd <- data.frame(sample_data(ps), check.names = FALSE)
    do_ord <- function(ids) {
      p <- prune_samples(ids, ps)
      list(ps = p, ord = ordinate(p, method = "PCoA", distance = as.dist(Dfull[sample_names(p), sample_names(p)])))
    }
    specs[[paste(y, "All samples", "a")]] <- c(do_ord(rownames(sd)), list(y = y, row = "All samples", grp = "Niche"))
    for (nm in NICHES) {
      ids <- rownames(sd)[!is.na(sd$Niche) & sd$Niche == nm]
      if (length(ids) < 6) next
      o <- do_ord(ids)
      specs[[paste(y, nm, "a")]] <- c(o, list(y = y, row = nm, grp = "Management"))
      specs[[paste(y, nm, "b")]] <- c(o, list(y = y, row = nm, grp = "Stage"))
    }
  }
  o3_specs[[k]] <- specs
}
o3_panel <- function(s, L) {
  pal <- switch(s$grp, Niche = origin_colors, Management = management_colors, Stage = stage_colors)
  pct <- 100 * s$ord$values$Relative_eig[1:2]
  p <- plot_ordination(s$ps, s$ord, type = "samples", color = s$grp)
  p$layers <- list()
  p + geom_hline(yintercept = 0, colour = "grey88") + geom_vline(xintercept = 0, colour = "grey88") +
    geom_point(size = 1, alpha = .7) +
    stat_ellipse(aes(group = .data[[s$grp]]), level = 0.68, linewidth = .4) +
    scale_colour_manual(values = pal, drop = FALSE) +
    coord_fixed(xlim = c(-L, L), ylim = c(-L, L)) +
    labs(x = sprintf("PCoA1 (%.0f%%)", pct[1]), y = sprintf("PCoA2 (%.0f%%)", pct[2])) +
    theme_classic(base_size = 10) +
    theme(legend.position = "none",
          axis.title = element_text(face = "bold", size = 9), axis.text = element_text(colour = "black", size = 8))
}
make_tissue_fig <- function(k) {
  specs <- o3_specs[[k]]
  L <- max(sapply(specs, function(s) max(abs(s$ord$vectors[, 1:2]))))
  rows <- c("All samples", NICHES)
  rows <- rows[sapply(rows, function(r) any(sapply(specs, function(s) s$row == r)))]
  row_panels <- lapply(rows, function(r) {
    out <- list()
    for (y in YEARS) for (cl in c("a", "b")) {
      s <- specs[[paste(y, r, cl)]]
      out[[length(out) + 1]] <- if (is.null(s)) blank else o3_panel(s, L)
    }
    out
  })
  legs <- plot_grid(leg_fill(origin_colors, "Tissue"), leg_fill(management_colors, "Management"),
                    leg_fill(stage_colors, "Growth stage"), ncol = 3)
  # "All samples" row is coloured by tissue (left panel of each pair only)
  plot_grid(lab_txt(k, 18), legs, year_header(c("by management", "by stage")),
            labelled_rows(ifelse(rows == "All samples", "All samples\n(by tissue)", rows), row_panels), ncol = 1, rel_heights = c(.02, .03, .035, 1))
}
fig_tissue_fungi    <- make_tissue_fig("Fungi")
fig_tissue_bacteria <- make_tissue_fig("Bacteria")
save_fig(fig_tissue_fungi,    "SupplementalFigure3", w = 20, h = 20)
save_fig(fig_tissue_bacteria, "SupplementalFigure4", w = 20, h = 20)
print(fig_tissue_fungi)      # Supp Fig 3 (Zoom; about 13 x 14 in)
print(fig_tissue_bacteria)   # Supp Fig 4


# =============================================================================
# O4  PCoA vs CAP, SIDE BY SIDE (Supp Fig 7; R2 Major 3b)
# =============================================================================
cap_tab <- read.csv(file.path(tab_dir, "CAP_tests.csv"), stringsAsFactors = FALSE)
ord_panel <- function(ps_s, ord, grp, cols, shp_var, shp_vals, ttl, sub, xl, yl) {
  p  <- plot_ordination(ps_s, ord, type = "samples", color = grp, shape = shp_var)
  d  <- p$data; ax <- names(d)[1:2]
  cen <- d %>% group_by(.data[[grp]]) %>% dplyr::summarise(x = mean(.data[[ax[1]]]), y = mean(.data[[ax[2]]]), .groups = "drop")
  p$layers <- list()
  p + geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
    geom_point(size = 1.2, alpha = .6) +
    stat_ellipse(aes(group = .data[[grp]]), level = 0.68, linewidth = .4) +
    geom_point(data = cen, aes(x, y, fill = .data[[grp]]), inherit.aes = FALSE, shape = 23, size = 3.2, colour = "black") +
    scale_colour_manual(values = cols) + scale_fill_manual(values = cols) + scale_shape_manual(values = shp_vals) +
    labs(subtitle = sub, x = xl, y = yl) +
    theme_classic(base_size = 10) +
    theme(legend.position = "none",
          plot.subtitle = element_text(size = 9), axis.title = element_text(face = "bold", size = 9),
          axis.text = element_text(colour = "black", size = 8))
}
pan_m <- list(); pan_s <- list()
for (km in c("Fungi", "Bacteria")) for (cp in c("aboveground", "belowground")) for (yr in YEARS) {
  Dfull <- load_bray(km, yr)
  ps <- prep_meta(load_rare(km, yr))
  sd <- data.frame(sample_data(ps), check.names = FALSE)
  ps_s <- prune_samples(intersect(rownames(sd)[as.character(sd$Compartment) == cp], rownames(Dfull)), ps)
  sd_s <- droplevels(data.frame(sample_data(ps_s), check.names = FALSE)); sample_data(ps_s) <- sample_data(sd_s)
  D <- as.dist(Dfull[sample_names(ps_s), sample_names(ps_s)])
  two_t <- nlevels(sd_s$Tissue) > 1; n_s <- nsamples(ps_s)
  ttl  <- sprintf("%s %s, %s %s", km, cp, crop_of[yr], yr)
  desc <- if (n_s < 30) " (descriptive)" else ""
  pc  <- ordinate(ps_s, method = "PCoA", distance = D)
  pct <- 100 * pc$values$Relative_eig[1:2]
  cap_of <- function(term, cond) {
    ord <- ordinate(ps_s, method = "CAP", distance = D,
                    formula = as.formula(paste("~", term, "+ Condition(", paste(cond, collapse = " + "), ")")))
    ev  <- 100 * ord$CCA$eig[1:2] / ord$tot.chi
    tst <- cap_tab[cap_tab$Kingdom == km & cap_tab$Compartment == cp & as.character(cap_tab$Year) == yr & cap_tab$term == term, ]
    list(ord = ord, xl = sprintf("CAP1 (%.1f%%)", ev[1]), yl = sprintf("CAP2 (%.1f%%)", ev[2]),
         sub = sprintf("%.1f%% constrained, %s%s", tst$constrained_pct, fmt_p(tst$p), desc))
  }
  cm <- cap_of("Management", c("Stage", if (two_t) "Tissue"))
  cs <- cap_of("Stage", c("Management", if (two_t) "Tissue"))
  key <- paste(km, cp, yr); sub_pc <- paste0("n = ", n_s)
  pan_m[[paste(key, "a")]] <- ord_panel(ps_s, pc, "Management", management_colors, "Tissue", tissue_shapes, ttl, sub_pc,
                                        sprintf("PCoA1 (%.1f%%)", pct[1]), sprintf("PCoA2 (%.1f%%)", pct[2]))
  pan_m[[paste(key, "b")]] <- ord_panel(ps_s, cm$ord, "Management", management_colors, "Tissue", tissue_shapes, ttl, cm$sub, cm$xl, cm$yl)
  pan_s[[paste(key, "a")]] <- ord_panel(ps_s, pc, "Stage", stage_colors, "Management", mgmt_shapes, ttl, sub_pc,
                                        sprintf("PCoA1 (%.1f%%)", pct[1]), sprintf("PCoA2 (%.1f%%)", pct[2]))
  pan_s[[paste(key, "b")]] <- ord_panel(ps_s, cs$ord, "Stage", stage_colors, "Management", mgmt_shapes, ttl, cs$sub, cs$xl, cs$yl)
}
tissue_key <- c("leaf / root" = 16, "stem / soil" = 17, "stem + leaf (2019)" = 15)
O4_ROWS <- c("Fungi\naboveground", "Fungi\nbelowground", "Bacteria\naboveground", "Bacteria\nbelowground")
grid24 <- function(pl, l1, l2) {          # pl in order kingdom > compartment > year > (PCoA, CAP)
  row_panels <- split(pl, rep(seq_along(O4_ROWS), each = 6))
  plot_grid(plot_grid(l1, l2, nrow = 1), year_header(c("PCoA", "CAP"), lead = 0.05),
            labelled_rows(O4_ROWS, row_panels, lead = 0.05), ncol = 1, rel_heights = c(.035, .045, 1))
}
fig_pcoa_cap_management <- grid24(pan_m, leg_diamond(management_colors, "Management"), leg_shp(tissue_key, "Tissue"))
fig_pcoa_cap_stage      <- grid24(pan_s, leg_diamond(stage_colors, "Growth stage"), leg_shp(mgmt_shapes, "Management"))
save_fig(fig_pcoa_cap_management, "SupplementalFigure7", w = 24, h = 16)
save_fig(fig_pcoa_cap_stage,      "SupplementalFigure9", w = 24, h = 16)
print(fig_pcoa_cap_management)   # Supp Fig 7a (Zoom; about 16 x 11 in)
print(fig_pcoa_cap_stage)        # Supp Fig 7b
# Legend line: PCoA (left of each pair) shows all variation; CAP (right) shows the
#   variation explained by management (or stage) after removing the other factor
#   and tissue. CAP separates groups by construction; the permutation p and
#   constrained % are the test.

cat("\n#################### REPORT O ####################\n")
cat("\n[O1] Aboveground vs belowground ASV overlap\n"); print(eu_tab, row.names = FALSE)
cat("\n[O2] Management contrasts with cultivar held constant\n"); print(as.data.frame(CV), row.names = FALSE)
cat("\n#################### END O ####################\n")



###############################################################################
###############################################################################
###############################################################################
##
##  SECTION 4 — REVIEWER CHECKS (letter; one sentence each in the paper)
##
###############################################################################
###############################################################################
###############################################################################

###############################################################################
###############################################################################
##  PART K — TAXON, CONTROL AND CARRY-OVER CHECKS (BUCHNERA, RALSTONIA,
##           ZYMOSEPTORIA, 2020 "CONTROL" LIBRARIES, SOIL CARRY-OVER)
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — CHECKS BEFORE THE TAXON SYNTHESIS (R2 Major 3c)
# Bacteria + fungi, 2018-2020. Loads rds checkpoints only; tables from PARTS
#   A, D, F.
# -----------------------------------------------------------------------------
# WHY: three taxa in the overlap / dominance results needed checking before
#   interpretation, and 2020 aboveground bacteria look soil-like.
#   Buchnera      aphid endosymbiont in 2018 belowground bacteria
#   Ralstonia     2020 belowground bacteria; reagent contaminant or pathogen
#   Zymoseptoria  most frequent dominant fungus in 2019 wheat ROOTS (PART J15)
#   2020 bacteria compartment R2 0.04 (vs 0.10-0.36 elsewhere), aboveground
#                 richness up to ~1,500, 2020 "Control" libraries soil-like
# CHECKS
#   K0 control libraries still in the rds metadata (pattern control / blank /
#      negative / NTC / mock in any field).
#   K1 footprint per target taxon x kingdom x year x compartment x tissue x
#      stage x management; membership in ISA, DA, RF, hub sets.
#   K2 contaminant signature (decontam frequency logic; library size as the
#      biomass proxy): slope of log10(relative abundance) on log10(library
#      size). Contaminant ~ -1; true member ~ 0. Plus plot-level management
#      test (Kruskal-Wallis on 12 plot means).
#   K3 Zymoseptoria, 2019 wheat: tissue x stage x management footprint; root vs
#      shoot / soil across plot x stage cells; by sequencing run.
#   K4 soil carry-over into aboveground samples: soil-shared read fraction;
#      share of aboveground samples whose nearest neighbour is soil / root;
#      distance to same-plot soil minus other-plot soil.
#   K5 which metadata fields / values match the control pattern in bacteria
#      2020, which samples, and whether they are in the analysed data.
#   K6 2019 fungi belowground: Bray-Curtis with vs without Zymoseptoria;
#      PERMANOVA by margin; management within vegetative roots alone.
#   K7 2020 bacteria aboveground: PERMANOVA and alpha mixed models, all samples
#      vs excluding samples whose nearest neighbour is belowground.
# OUTPUTS (tables/): checks_K1_footprint.csv, checks_K1_membership.csv,
#   checks_K2_contaminant.csv, checks_K3_zymoseptoria.csv,
#   checks_K4_carryover_samples.csv, checks_K4_carryover_summary.csv,
#   checks_K5_control_matches.csv, checks_K6_zymoseptoria_sensitivity.csv,
#   checks_K7_carryover_sensitivity.csv
# -----------------------------------------------------------------------------
# FINDINGS (K0-K4 run 2026-11-24)
#  K0: 34 bacterial 2020 libraries match the control pattern in some field;
#    same count as the V4/V5 mislabelled 2020 soils. -> K5.
#  ZYMOSEPTORIA = RUN ARTEFACT: 15-25% of reads in 92-100% of 2019 vegetative
#    roots (all on the separate "200bp" root run; mean 18.6%), 0% in roots at
#    other stages, ~0% in soil, < 1% in stem/leaf; root vs shoot rho = -0.54
#    (p = 0.002). Not in any belowground ISA / DA / RF / hub set. -> K6.
#  BUCHNERA = REAL INSECT MATERIAL in 2018 roots (55-100% of root samples, up
#    to 1.9% of reads; slope -0.18; plot-level management p = 0.017, lowest in
#    organic). Excluded from consensus microbial taxa.
#  RALSTONIA: 2018 / 2019 contaminant-like (slopes -0.67 / -0.93) -> ignore.
#    2020 not contaminant-like (slope -0.4), management-structured (p = 0.03
#    aboveground, 0.013 belowground), up to 25% of reads in stems -> real,
#    hedged.
#  CARRY-OVER (K4): only 2020 has aboveground bacterial samples whose nearest
#    neighbour is belowground (16%; vegetative leaves 41%, stems 22%; 0% in
#    2018 and 2019); neighbours are roots, not soil. Lowest in organic (7% vs
#    20-22%). Fungi: none. -> K7.
#  K5 "CONTROL" LIBRARIES = REAL FIELD SOILS: all 34 are 2020 vegetative soils
#    (Label_12 "Conventional / No-Till / Organic CONTROL"; 4 plots x 3 reps
#    per system, 5,162-56,021 reads), all in the analysed set. Not negative
#    controls -> kept. Same 34 samples as the V4 / V5 metadata mismatch.
#  K6 ZYMOSEPTORIA SENSITIVITY (2019 fungi belowground, n = 200): management
#    R2 0.0634 with vs 0.0637 without (both p = 0.001); stage R2 0.0540 vs
#    0.0517 (both p = 0.001). Removing Zymoseptoria changes nothing.
#    (Vegetative-roots-only test returned NA: adonis2 output had no
#    "Management" row; not needed given the full-stratum result.)
#  K7 CARRY-OVER SENSITIVITY (2020 bacteria aboveground): 32 of 200 samples
#    flagged (mostly vegetative leaves / stems; organic 5). Management R2
#    0.0360 all vs 0.0384 excluding flagged (both p = 0.001); stage 0.079 vs
#    0.078; alpha management richness F 30.2 vs 23.5, Shannon 35.7 vs 23.4
#    (all p < 0.001). Carry-over does not explain the 2020 results.
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq); library(vegan); library(dplyr); library(tidyr); library(nlme)
})
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate; summarise <- dplyr::summarise

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")
YEARS    <- c("2018", "2019", "2020")
STAGES   <- c("Vegetative", "Inflorescence", "Reproductive")
MGMT     <- c("Conventional", "No-Till", "Organic")
set_code <- c(Fungi = "fun", Bacteria = "bac")
TARGETS  <- list(Bacteria = c("Buchnera", "Ralstonia"), Fungi = c("Zymoseptoria"))
SOIL_PREV <- 0.25
NPERM    <- 999
CTRL_PAT <- "control|blank|negative|^NTC|mock"
options(width = 220, max.print = 1e5)

load_ps <- function(k, y, stage = c("rare", "prerare")) {
  stage <- match.arg(stage)
  ps <- readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_ps_", stage, ".rds")))
  if (k == "Fungi") { K <- as.character(tax_table(ps)[, "Kingdom"]); ps <- prune_taxa(taxa_names(ps)[!is.na(K) & K == "Fungi"], ps) }
  ps
}
otu_sxt <- function(ps) { m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m); storage.mode(m) <- "numeric"; m }
meta_of <- function(ps) {
  sd <- data.frame(sample_data(ps), check.names = FALSE, stringsAsFactors = FALSE)
  sd$plot   <- sub(".*?(T[1-4]R[0-9]+).*", "\\1", as.character(sd$Plots))
  sd$Tissue <- as.character(sd$Origin)
  sd$Stage  <- factor(as.character(sd$Growth_Stage_Description), STAGES)
  sd$Management <- factor(as.character(sd$Management), MGMT)
  sd
}
match_taxa <- function(ps, pat) {
  tt <- as(tax_table(ps), "matrix")
  taxa_names(ps)[apply(tt, 1, function(r) any(grepl(pat, r, ignore.case = TRUE)))]
}
key180 <- function(s) toupper(substr(as.character(s), 1, 180))
blocks <- function(b) how(nperm = NPERM, blocks = factor(b))
perm_terms <- function(D, md, label) {
  md <- droplevels(md); md$Tissue <- factor(md$Tissue)
  two_t <- nlevels(md$Tissue) > 1
  f <- as.formula(paste("D ~", paste(c("Stage", if (two_t) "Tissue", "Management"), collapse = " + ")))
  set.seed(42); am <- as.data.frame(adonis2(f, data = md, by = "margin", permutations = blocks(paste(md$Stage, md$Tissue))))
  set.seed(42); as <- as.data.frame(adonis2(f, data = md, by = "margin", permutations = blocks(paste(md$plot, md$Tissue))))
  data.frame(version = label, n = nrow(md),
             Management_R2 = round(am["Management", "R2"], 4), Management_p = am["Management", "Pr(>F)"],
             Stage_R2 = round(as["Stage", "R2"], 4), Stage_p = as["Stage", "Pr(>F)"])
}

isa <- read.csv(file.path(tab_dir, "isa_ALL_long.csv"), stringsAsFactors = FALSE, check.names = FALSE)
da  <- read.csv(file.path(tab_dir, "DESeq2_all_results_by_compartment.csv"), stringsAsFactors = FALSE)
da  <- da[as.logical(da$significant) %in% TRUE & da$factor_type == "Management", ]
rf  <- read.csv(file.path(tab_dir, "Supplementary_Table_RF2_ClassifierTaxa.csv"), stringsAsFactors = FALSE)
rf$km <- ifelse(grepl("Bacter", rf$Kingdom, ignore.case = TRUE), "Bacteria", "Fungi"); rf$Sequence <- key180(rf$Sequence)
hub <- read.csv(file.path(tab_dir, "hub_taxa_YrCompMgmt.csv"), stringsAsFactors = FALSE)
hub$km <- ifelse(grepl("Bacter", hub$Kingdom, ignore.case = TRUE), "Bacteria", "Fungi")

# ---- K0 + K1 + K2 -----------------------------------------------------------------------------
K1 <- list(); K1m <- list(); K2 <- list(); CTRL <- list()
for (k in names(TARGETS)) for (y in YEARS) {
  ps_r <- load_ps(k, y, "rare"); ps_p <- load_ps(k, y, "prerare")
  otu  <- otu_sxt(ps_r); rel <- otu / rowSums(otu); md <- meta_of(ps_r)[rownames(otu), ]
  otp  <- otu_sxt(ps_p); lib <- rowSums(otp); mdp <- meta_of(ps_p)[rownames(otp), ]
  is_ctrl <- apply(mdp, 1, function(r) any(grepl(CTRL_PAT, r, ignore.case = TRUE)))
  CTRL[[paste(k, y)]] <- data.frame(Kingdom = k, Year = y, control_libraries_in_rds = sum(is_ctrl))
  for (tg in TARGETS[[k]]) {
    ids <- match_taxa(ps_r, tg); idp <- match_taxa(ps_p, tg)
    if (!length(ids) && !length(idp)) { K1[[paste(k, y, tg)]] <- data.frame(Kingdom = k, Year = y, Taxon = tg, ASVs = 0); next }
    ra <- if (length(ids)) rowSums(rel[, ids, drop = FALSE]) else rep(0, nrow(rel))
    K1[[paste(k, y, tg)]] <- data.frame(md[, c("Compartment", "Tissue", "Stage", "Management")], ra = ra) %>%
      group_by(Compartment, Tissue, Stage, Management) %>%
      dplyr::summarise(n = n(), prevalence_pct = round(100 * mean(ra > 0)), mean_ra_pct = round(100 * mean(ra), 3),
                max_ra_pct = round(100 * max(ra), 2), .groups = "drop") %>%
      dplyr::mutate(Kingdom = k, Year = y, Taxon = tg, ASVs = length(ids), .before = 1)
    sq <- key180(as.character(refseq(ps_p))[idp])
    for (cp in c("aboveground", "belowground")) {
      K1m[[paste(k, y, tg, cp)]] <- data.frame(Kingdom = k, Year = y, Compartment = cp, Taxon = tg, ASVs_in_data = length(idp),
                                               ISA = sum(isa$Kingdom == k & as.character(isa$Year) == y & tolower(isa$Tissue) == cp & isa$ASV %in% idp),
                                               ISA_groups = paste(sort(unique(isa$Indicator_group[isa$Kingdom == k & as.character(isa$Year) == y &
                                                                                                    tolower(isa$Tissue) == cp & isa$ASV %in% idp])), collapse = "; "),
                                               DA = n_distinct(da$ASV[da$Kingdom == k & as.character(da$Year) == y & da$Compartment == cp & da$ASV %in% idp]),
                                               DA_enriched_in = paste(sort(unique(da$enriched_in[da$Kingdom == k & as.character(da$Year) == y &
                                                                                                   da$Compartment == cp & da$ASV %in% idp])), collapse = "; "),
                                               RF = sum(rf$km == k & tolower(rf$Compartment) == cp & grepl(y, rf$Years_present, fixed = TRUE) & rf$Sequence %in% sq),
                                               Hub = sum(hub$km == k & as.character(hub$Year) == y & gsub("-", "", tolower(hub$Compartment)) == cp & hub$ASV %in% idp))
    }
    if (length(idp)) for (cp in c("aboveground", "belowground")) {
      w  <- as.character(mdp$Compartment) == cp & !is_ctrl
      rp <- rowSums(otp[w, idp, drop = FALSE]) / lib[w]; pres <- rp > 0
      fit <- if (sum(pres) >= 8) lm(log10(rp[pres]) ~ log10(lib[w][pres])) else NULL
      pm  <- data.frame(plot = mdp$plot[w], Management = mdp$Management[w], rp = rp) %>%
        group_by(plot, Management) %>% dplyr::summarise(rp = mean(rp), .groups = "drop")
      kw  <- if (n_distinct(pm$Management) == 3 && any(pm$rp > 0)) kruskal.test(rp ~ Management, data = pm) else NULL
      K2[[paste(k, y, tg, cp)]] <- data.frame(Kingdom = k, Year = y, Taxon = tg, Compartment = cp,
                                              samples = sum(w), present_in = sum(pres),
                                              slope_logRA_on_logLib = if (!is.null(fit)) round(coef(fit)[2], 2) else NA,
                                              slope_SE = if (!is.null(fit)) round(summary(fit)$coef[2, 2], 2) else NA,
                                              spearman_rho = if (sum(pres) >= 8) round(stats::cor(rp[pres], lib[w][pres], method = "spearman"), 2) else NA,
                                              plot_mean_pct = paste(sprintf("%s=%.3f", levels(pm$Management),
                                                                            100 * tapply(pm$rp, pm$Management, mean)), collapse = "; "),
                                              mgmt_KW_p_plots = if (!is.null(kw)) signif(kw$p.value, 3) else NA,
                                              verdict = if (is.null(fit)) "too few detections" else
                                                if (coef(fit)[2] < -0.6) "contaminant-like (dilutes with library size)" else "not contaminant-like")
    }
  }
}
K1 <- bind_rows(K1); K1m <- bind_rows(K1m); K2 <- bind_rows(K2); CTRL <- bind_rows(CTRL)

# ---- K3 Zymoseptoria, 2019 wheat --------------------------------------------------------------
ps_z <- load_ps("Fungi", "2019", "rare"); oz <- otu_sxt(ps_z); rz <- oz / rowSums(oz); mz <- meta_of(ps_z)[rownames(oz), ]
idz  <- match_taxa(ps_z, "Zymoseptoria")
mz$ra <- if (length(idz)) rowSums(rz[, idz, drop = FALSE]) else 0
K3_tissue <- mz %>% group_by(Tissue, Stage, Management) %>%
  dplyr::summarise(n = n(), prevalence_pct = round(100 * mean(ra > 0)), mean_ra_pct = round(100 * mean(ra), 2),
            pct_samples_over_10pct = round(100 * mean(ra > 0.10)), .groups = "drop")
cells <- mz %>% group_by(plot, Stage, Tissue) %>% dplyr::summarise(ra = mean(ra), .groups = "drop") %>%
  pivot_wider(names_from = Tissue, values_from = ra)
sp_test <- function(a, b) { ok <- !is.na(a) & !is.na(b); if (sum(ok) < 6) return(c(NA, NA))
ct <- suppressWarnings(cor.test(a[ok], b[ok], method = "spearman")); c(round(ct$estimate, 2), signif(ct$p.value, 3)) }
shoot_col <- intersect(c("stem_leaf", "leaf", "stem"), names(cells))[1]
r_shoot <- if (!is.na(shoot_col) && "root" %in% names(cells)) sp_test(cells$root, cells[[shoot_col]]) else c(NA, NA)
r_soil  <- if (all(c("root", "soil") %in% names(cells))) sp_test(cells$root, cells$soil) else c(NA, NA)
K3_pair <- data.frame(comparison = c(paste("root vs", shoot_col), "root vs soil"),
                      spearman_rho = c(r_shoot[1], r_soil[1]), p = c(r_shoot[2], r_soil[2]))
K3_run <- if ("SeqRun" %in% names(mz)) mz %>% dplyr::filter(Tissue == "root") %>% group_by(SeqRun, Stage) %>%
  dplyr::summarise(n = n(), mean_ra_pct = round(100 * mean(ra), 2), .groups = "drop") else data.frame(note = "no SeqRun column")

# ---- K4 soil carry-over into aboveground samples ---------------------------------------------
K4 <- list()
for (k in names(set_code)) for (y in YEARS) {
  ps <- load_ps(k, y, "rare"); otu <- otu_sxt(ps); md <- meta_of(ps)[rownames(otu), ]
  D  <- as.matrix(readRDS(file.path(rds_dir, paste0(set_code[[k]], y, "_bray_iter.rds"))))
  ids <- intersect(rownames(otu), rownames(D)); otu <- otu[ids, ]; md <- md[ids, ]; D <- D[ids, ids]
  soil <- ids[md$Tissue == "soil"]; above <- ids[md$Compartment == "aboveground"]
  if (!length(soil) || !length(above)) next
  soil_asv <- colnames(otu)[colMeans(otu[soil, , drop = FALSE] > 0) >= SOIL_PREV]
  frac <- rowSums(otu[above, soil_asv, drop = FALSE]) / rowSums(otu[above, , drop = FALSE])
  diag(D) <- Inf
  nn_tissue <- md$Tissue[apply(D[above, , drop = FALSE], 1, which.min)]
  same_minus_other <- sapply(above, function(s) {
    same  <- soil[md[soil, "plot"] == md[s, "plot"] & md[soil, "Stage"] == md[s, "Stage"]]
    other <- soil[md[soil, "plot"] != md[s, "plot"] & md[soil, "Stage"] == md[s, "Stage"]]
    if (!length(same) || !length(other)) return(NA)
    mean(D[s, same]) - mean(D[s, other])
  })
  K4[[paste(k, y)]] <- data.frame(Kingdom = k, Year = y, Sample = above, Tissue = md[above, "Tissue"],
                                  Stage = md[above, "Stage"], Management = md[above, "Management"],
                                  soil_ASVs = length(soil_asv), soil_shared_frac = frac,
                                  nn_is_soil = nn_tissue == "soil", nn_is_belowground = nn_tissue %in% c("soil", "root"),
                                  d_same_minus_other = same_minus_other)
}
K4s <- bind_rows(K4)
k4_summ <- function(g) g %>% dplyr::summarise(n = n(),
                                       soil_shared_median = round(median(soil_shared_frac), 3), pct_nn_soil = round(100 * mean(nn_is_soil)),
                                       pct_nn_belowground = round(100 * mean(nn_is_belowground)),
                                       d_same_minus_other_median = round(median(d_same_minus_other, na.rm = TRUE), 4), .groups = "drop")
K4_sum <- bind_rows(
  K4s %>% group_by(Kingdom, Year) %>% k4_summ() %>% dplyr::mutate(level = "all aboveground"),
  K4s %>% group_by(Kingdom, Year, Tissue, Stage) %>% k4_summ() %>% dplyr::mutate(level = "tissue x stage"),
  K4s %>% group_by(Kingdom, Year, Management) %>% k4_summ() %>% dplyr::mutate(level = "management")) %>%
  dplyr::mutate(Tissue = as.character(Tissue), Stage = as.character(Stage), Management = as.character(Management)) %>%
  dplyr::arrange(Kingdom, Year, level)
K4_wil <- K4s %>% group_by(Kingdom, Year) %>% dplyr::summarise(
  wilcox_p_same_plot_closer = signif(tryCatch(wilcox.test(d_same_minus_other, alternative = "less")$p.value,
                                              error = function(e) NA), 3), .groups = "drop")
K4_mgmt <- K4s %>% group_by(Kingdom, Year) %>% group_modify(~ {
  t <- tryCatch(kruskal.test(soil_shared_frac ~ Management, data = .x), error = function(e) NULL)
  data.frame(test = "soil_shared_frac ~ Management (samples)", p = if (!is.null(t)) signif(t$p.value, 3) else NA)
}) %>% ungroup()

# ---- K5 "control" matches, bacteria 2020 ------------------------------------------------------
ps_p <- load_ps("Bacteria", "2020", "prerare"); ps_r <- load_ps("Bacteria", "2020", "rare")
mdp  <- data.frame(sample_data(ps_p), check.names = FALSE, stringsAsFactors = FALSE)
hit  <- sapply(mdp, function(col) grepl(CTRL_PAT, as.character(col), ignore.case = TRUE))
hit_rows <- rownames(mdp)[rowSums(hit) > 0]; hit_cols <- colnames(hit)[colSums(hit) > 0]
K5_fields <- bind_rows(lapply(hit_cols, function(cl) {
  v <- as.character(mdp[hit_rows, cl]); v <- v[grepl(CTRL_PAT, v, ignore.case = TRUE)]
  as.data.frame(table(value = v), stringsAsFactors = FALSE) %>% dplyr::mutate(field = cl, .before = 1)
}))
show_cols <- intersect(c("Compartment", "Origin", "Growth_Stage_Description", "Growth_stage", "Management", "Plots"), names(mdp))
K5 <- data.frame(Sample = hit_rows, in_analysed_data = hit_rows %in% sample_names(ps_r),
                 reads = sample_sums(ps_p)[hit_rows], mdp[hit_rows, unique(c(hit_cols, show_cols)), drop = FALSE],
                 check.names = FALSE)

# ---- K6 Zymoseptoria sensitivity, 2019 fungi belowground --------------------------------------
psz <- load_ps("Fungi", "2019", "rare")
sdz <- data.frame(sample_data(psz), check.names = FALSE, stringsAsFactors = FALSE)
psz <- prune_samples(rownames(sdz)[as.character(sdz$Compartment) == "belowground"], psz)
ozb <- otu_sxt(psz); mzb <- meta_of(psz)[rownames(ozb), ]
zy  <- match_taxa(psz, "Zymoseptoria")
rel_all <- ozb / rowSums(ozb)
oz_nz   <- ozb[, setdiff(colnames(ozb), zy), drop = FALSE]; keep_nz <- rowSums(oz_nz) > 0
rel_nz  <- oz_nz[keep_nz, ] / rowSums(oz_nz[keep_nz, ])
K6 <- bind_rows(
  perm_terms(vegdist(rel_all, "bray"), mzb, "with Zymoseptoria"),
  perm_terms(vegdist(rel_nz, "bray"), mzb[keep_nz, ], "without Zymoseptoria"))
vr <- rownames(mzb)[mzb$Tissue == "root" & mzb$Stage == "Vegetative"]
veg_test <- function(rel, label) {
  ids <- intersect(vr, rownames(rel)); md <- droplevels(mzb[ids, ]); D <- vegdist(rel[ids, ], "bray")
  set.seed(42); a <- as.data.frame(adonis2(D ~ Management, data = md, permutations = how(nperm = NPERM)))
  data.frame(version = label, subset = "vegetative roots only", n = length(ids),
             Management_R2 = round(a["Management", "R2"], 4), Management_p = a["Management", "Pr(>F)"])
}
K6v <- bind_rows(veg_test(rel_all, "with Zymoseptoria"), veg_test(rel_nz, "without Zymoseptoria"))
K6_zy_share <- data.frame(Zymoseptoria_ASVs = length(zy),
                          mean_share_veg_roots_pct = round(100 * mean(rowSums(rel_all[vr, zy, drop = FALSE])), 2))

# ---- K7 carry-over sensitivity, 2020 bacteria aboveground -------------------------------------
flag <- K4s$Sample[K4s$Kingdom == "Bacteria" & K4s$Year == "2020" & K4s$nn_is_belowground]
psb <- load_ps("Bacteria", "2020", "rare")
sdb <- data.frame(sample_data(psb), check.names = FALSE, stringsAsFactors = FALSE)
psb <- prune_samples(rownames(sdb)[as.character(sdb$Compartment) == "aboveground"], psb)
ob  <- otu_sxt(psb); mb <- meta_of(psb)[rownames(ob), ]; mb$Tissue <- factor(mb$Tissue)
mb$Observed <- rowSums(ob > 0); mb$Shannon <- vegan::diversity(ob, "shannon")
Db  <- as.matrix(readRDS(file.path(rds_dir, "bac2020_bray_iter.rds")))
ids_all <- intersect(rownames(mb), rownames(Db)); ids_cut <- setdiff(ids_all, flag)
alpha_mgmt <- function(md) {
  out <- lapply(c("Observed", "Shannon"), function(met) {
    f <- lme(as.formula(paste(met, "~ Stage + Tissue + Management")), random = ~ 1 | plot, data = md,
             method = "REML", control = lmeControl(opt = "optim"))
    a <- anova(f, type = "marginal")
    setNames(c(round(a["Management", "F-value"], 2), signif(a["Management", "p-value"], 3)),
             paste0(met, c("_mgmt_F", "_mgmt_p")))
  })
  as.data.frame(t(unlist(out)))
}
K7 <- bind_rows(
  cbind(perm_terms(as.dist(Db[ids_all, ids_all]), mb[ids_all, ], "all samples"), alpha_mgmt(droplevels(mb[ids_all, ]))),
  cbind(perm_terms(as.dist(Db[ids_cut, ids_cut]), mb[ids_cut, ], "excluding belowground-like"), alpha_mgmt(droplevels(mb[ids_cut, ]))))
K7_flagged <- mb[intersect(flag, rownames(mb)), ] %>% dplyr::count(Tissue, Stage, Management, name = "n_flagged")

# ---- write + report ---------------------------------------------------------------------------
write.csv(K1,        file.path(tab_dir, "checks_K1_footprint.csv"),               row.names = FALSE)
write.csv(K1m,       file.path(tab_dir, "checks_K1_membership.csv"),              row.names = FALSE)
write.csv(K2,        file.path(tab_dir, "checks_K2_contaminant.csv"),             row.names = FALSE)
write.csv(K3_tissue, file.path(tab_dir, "checks_K3_zymoseptoria.csv"),            row.names = FALSE)
write.csv(K4s,       file.path(tab_dir, "checks_K4_carryover_samples.csv"),       row.names = FALSE)
write.csv(K4_sum,    file.path(tab_dir, "checks_K4_carryover_summary.csv"),       row.names = FALSE)
write.csv(K5,        file.path(tab_dir, "checks_K5_control_matches.csv"),         row.names = FALSE)
write.csv(bind_rows(K6, K6v), file.path(tab_dir, "checks_K6_zymoseptoria_sensitivity.csv"), row.names = FALSE)
write.csv(K7,        file.path(tab_dir, "checks_K7_carryover_sensitivity.csv"),   row.names = FALSE)

cat("\n#################### REPORT K ####################\n")
cat("\n[K0] Control libraries still present in the rds metadata\n"); print(CTRL, row.names = FALSE)
cat("\n[K1a] Membership of target ASVs in ISA / DA / RF / hub sets\n"); print(as.data.frame(K1m), row.names = FALSE)
cat("\n[K2] Contaminant frequency signature (slope ~ -1 = contaminant, ~ 0 = real)\n"); print(K2, row.names = FALSE)
cat("\n[K3b] Zymoseptoria root vs shoot / soil\n"); print(K3_pair, row.names = FALSE)
cat("\n[K4a] Soil carry-over into aboveground samples (all aboveground)\n")
print(as.data.frame(K4_sum %>% dplyr::filter(level == "all aboveground")), row.names = FALSE)
cat("\n[K5a] Metadata fields / values matching the control pattern (bacteria 2020)\n"); print(K5_fields, row.names = FALSE)
cat("\n[K5b] Matching samples (in_analysed_data = in the rarefied set)\n"); print(table(in_analysed_data = K5$in_analysed_data))
print(K5, row.names = FALSE)
cat("\n[K6a] Zymoseptoria share of 2019 vegetative roots\n"); print(K6_zy_share, row.names = FALSE)
cat("\n[K6b] 2019 fungi belowground, with vs without Zymoseptoria\n"); print(K6, row.names = FALSE)
cat("\n[K6c] Management within 2019 vegetative roots\n"); print(K6v, row.names = FALSE)
cat("\n[K7a] Flagged 2020 bacterial aboveground samples (nearest neighbour belowground)\n"); print(as.data.frame(K7_flagged), row.names = FALSE)
cat("\n[K7b] 2020 bacteria aboveground, all vs excluding belowground-like samples\n"); print(as.data.frame(K7), row.names = FALSE)
cat("\n#################### END K ####################\n")


###############################################################################
###############################################################################
###############################################################################
###############################################################################
##  PART G — FOUR-WAY OVERLAP ISA | DA | RF | HUBS (SUPP TABLE 13)
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — SECTION 15 REWRITE: FOUR-WAY ANALYSIS OVERLAP
#   (Supplementary Table 13 + overlap figure), NOW PER COMPARTMENT
# Indicator species (ISA) | Differential abundance (DESeq2) | Random forest |
# Network hubs. Bacteria + fungi, 2018-2020, aboveground / belowground.
# Replaces ASV_overlap.R (submitted version).
# -----------------------------------------------------------------------------
# INPUTS (tables/, written by the rerun scripts)
#   isa_ALL_long.csv                         ISA, all significant indicators
#   DESeq2_all_results_by_compartment.csv    DA, management contrasts only
#   Supplementary_Table_RF2_ClassifierTaxa.csv  RF classifier taxa (positive
#                                            importance, final models)
#   hub_taxa_YrCompMgmt.csv                  network hubs (Section 12 final:
#                                            pooled compartment networks,
#                                            ID-collision fixed, hubs within
#                                            kingdom)
#   rds/<bac|fun><yr>_ps_prerare.rds         ID -> sequence + taxonomy lookup
# METHOD = SUBMITTED ASV_overlap.R (set per analysis, membership patterns,
#   per-analysis summary, shared-ASV list, wide summary, Euler panels with
#   diagError), with these changes:
#   1. PER COMPARTMENT. Strata = kingdom x year x compartment (12), not
#      kingdom x year (6). The submitted DA tables had no compartment field,
#      so the overlap pooled compartments. DA is now per compartment, so every
#      analysis is compared within compartment and the pooling caveat is gone.
#   2. KEYED BY SEQUENCE (first 180 bp), not by Zotu ID. The submitted zid()
#      regex only matched "Zotu" IDs; 2019 objects are now sequence-merged
#      (seqNNNNNN IDs) and RF features carry bac_/fun_ prefixes, so ID
#      matching would silently miss overlaps. Sequence is the cross-run
#      identity used everywhere else.
#   3. DA read from the per-compartment results table (significant management
#      contrasts) instead of the wide "-"/arrow significance tables.
#   4. Taxon names from the phyloseq tax_table (finest informative rank, so
#      e.g. "Chytridiomycota" = classified to phylum only) instead of stitched
#      from the four output tables.
#   5. No PDF export (figure printed only).
#   Management-only sets throughout (ISA = management indicators; DA =
#   management contrasts; RF = management classifier; hubs from
#   management-specific networks), as submitted. RF uses no cap (RF_TOP = Inf).
# CAVEATS: bacteria 2019 aboveground (n = 29) descriptive only. 2019
#   aboveground has no networks in either kingdom (bacterial pairing n < 20),
#   so its overlap is three-way. Hubs come from compartment-pooled networks, so
#   hub status partly reflects shared tissue/stage preference.
# FINDINGS:
#   - Lookup check: 0 unmapped IDs in every kingdom x year (fungi 1,989-2,679
#     IDs; bacteria 6,546-8,655), so no set is undercounted.
#   - Euler fits reliable everywhere (diagError 0.002-0.018, stress <= 0.001);
#     the figure areas can be read as drawn.
#   - Share of recovered ASVs found by >= 2 analyses:
#       Fungi    belowground 53.6-59.6%  aboveground 28.6-47.5%
#       Bacteria belowground 13.8-20.9%  aboveground 28.8-41.0%
#     Belowground bacterial overlap is low because the DA set is very large
#     (1,696-4,821 ASVs vs ISA 255-940, RF 164-485, hubs 118-394); most DA
#     ASVs are found by DA alone. Fungal sets are similar in size, so overlap
#     is higher.
#   - ASVs found by 3+ analyses: fungi 22-102 per stratum, bacteria 7-163.
#   - ASVs found by all four: 70 in total (fungi 33, bacteria 37); 0-17 per
#     stratum. Most belowground (fungi 2018: 17; bacteria 2019: 17). None in
#     2019 aboveground (no hubs) or fungal 2019/2020 aboveground.
#   - Recurring all-four taxa: fungi Linnemannia, Minimedusa polyspora,
#     Rhizophlyctis and Sordariales (2018 and 2020 belowground),
#     Dothidotthiaceae (2018 and 2019 belowground), Helotiales (2018 above-
#     and belowground), AMF Gigaspora (2) and Rhizophagus (2018 belowground);
#     bacteria Sphingomonas/Sphingomonadaceae (belowground all three years),
#     Hymenobacter (2018 belowground, 2020 aboveground), Pseudomonadales (2018
#     and 2020 aboveground).
#   - CHECK BEFORE INTERPRETING: Buchnera (2018 belowground bacteria; aphid
#     endosymbiont, likely insect material) and Ralstonia (2020 belowground
#     bacteria; common reagent contaminant as well as plant pathogen).
# OUTPUTS (tables/): Table_S_overlap_summary.csv, Table_S_overlap_intersections.csv,
#   Table_S_overlap_shared_ASVs.csv, Table_S_overlap_wide.csv
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(eulerr)
  library(grid)
  library(gridExtra)
  library(ggplotify)
})
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate

base_dir <- "~/Desktop/Paper/NEW_R_Code"
rds_dir  <- file.path(base_dir, "rds")
tab_dir  <- file.path(base_dir, "tables")

years   <- c("2018", "2019", "2020")
crops   <- c("2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
comps   <- c("aboveground", "belowground")
kings   <- c("Fungi", "Bacteria")
methods <- c("Indicator species", "Differential abundance", "Random forest", "Network hub")
RF_TOP  <- Inf
key180  <- function(s) toupper(substr(as.character(s), 1, 180))

# ---- ID -> sequence and sequence -> taxon lookups, per kingdom x year ----------------
bad_lab <- "unidentified|uncultured|unknown|metagenome|incertae|^NA$"
lookups <- list(); seq_tax <- c()
for (k in kings) for (y in years) {
  ps <- readRDS(file.path(rds_dir, paste0(if (k == "Fungi") "fun" else "bac", y, "_ps_prerare.rds")))
  ids <- taxa_names(ps)
  sq  <- setNames(key180(as.character(refseq(ps))[ids]), ids)
  tt  <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)[ids, , drop = FALSE]
  nm  <- apply(tt[, intersect(c("Genus", "Family", "Order", "Class", "Phylum"), names(tt)), drop = FALSE], 1, function(r) {
    r <- trimws(as.character(r)); r <- r[!is.na(r) & r != "" & !grepl(bad_lab, r, ignore.case = TRUE)]
    if (length(r)) r[1] else "Unclassified"
  })
  lookups[[paste(k, y)]] <- sq
  new <- !(sq %in% names(seq_tax)); seq_tax <- c(seq_tax, setNames(nm[new], sq[new]))
}
to_seq <- function(ids, k, y) { s <- unname(lookups[[paste(k, y)]][as.character(ids)]); unique(s[!is.na(s)]) }
tax_of <- function(s) ifelse(s %in% names(seq_tax), unname(seq_tax[s]), "Unclassified")

# ---- read the four analyses ------------------------------------------------------------
isa <- read.csv(file.path(tab_dir, "isa_ALL_long.csv"), stringsAsFactors = FALSE, check.names = FALSE)
isa <- isa[!is.na(isa$ASV), ]
da  <- read.csv(file.path(tab_dir, "DESeq2_all_results_by_compartment.csv"), stringsAsFactors = FALSE)
da  <- da[as.logical(da$significant) %in% TRUE & da$factor_type == "Management", ]
rf  <- read.csv(file.path(tab_dir, "Supplementary_Table_RF2_ClassifierTaxa.csv"), stringsAsFactors = FALSE)
rf$km <- ifelse(grepl("Bacter", rf$Kingdom, ignore.case = TRUE), "Bacteria", "Fungi")
rf$Sequence <- key180(rf$Sequence)
hub <- read.csv(file.path(tab_dir, "hub_taxa_YrCompMgmt.csv"), stringsAsFactors = FALSE)
hub$km <- ifelse(grepl("Bacter", hub$Kingdom, ignore.case = TRUE), "Bacteria", "Fungi")
hub$Compartment <- gsub("-", "", tolower(hub$Compartment))

get_sets <- function(k, y, cp) {
  i <- isa[isa$Kingdom == k & as.character(isa$Year) == y & tolower(isa$Tissue) == cp, ]
  d <- da[da$Kingdom == k & as.character(da$Year) == y & da$Compartment == cp, ]
  r <- rf[rf$km == k & tolower(rf$Compartment) == cp & grepl(y, rf$Years_present, fixed = TRUE), ]
  r <- r[order(-r$Mean_Importance), ]; r_seq <- unique(r$Sequence[!is.na(r$Sequence)])
  r_seq <- r_seq[seq_len(min(RF_TOP, length(r_seq)))]
  h <- hub[hub$km == k & as.character(hub$Year) == y & hub$Compartment == cp, ]
  h_seq <- unique(c(to_seq(h$ASV, k, y), if ("Sequence" %in% names(h)) key180(h$Sequence[!is.na(h$Sequence)])))
  setNames(list(to_seq(i$ASV, k, y), to_seq(d$ASV, k, y), r_seq, h_seq), methods)
}
strata <- expand.grid(Kingdom = kings, Year = years, Compartment = comps, stringsAsFactors = FALSE)
strata <- strata[order(match(strata$Kingdom, kings), strata$Compartment, strata$Year), ]
crop_year <- function(y) paste0(unname(crops[y]), " (", y, ")")
note_of   <- function(k, y, cp) if (k == "Bacteria" && y == "2019" && cp == "aboveground") "descriptive only (n = 29)" else ""

# ---- TABLE 1: per-analysis summary -----------------------------------------------------
summary_tbl <- bind_rows(lapply(seq_len(nrow(strata)), function(j) {
  k <- strata$Kingdom[j]; y <- strata$Year[j]; cp <- strata$Compartment[j]; s <- get_sets(k, y, cp)
  bind_rows(lapply(methods, function(m) {
    uniq <- setdiff(s[[m]], Reduce(union, s[setdiff(methods, m)])); n <- length(s[[m]])
    data.frame(Kingdom = k, Compartment = cp, `Crop year` = crop_year(y), Analysis = m,
               `ASVs recovered` = n, `Shared with other analyses` = n - length(uniq),
               `Unique to this analysis` = length(uniq),
               `Percent shared` = if (n == 0) NA else round(100 * (n - length(uniq)) / n, 1),
               Note = note_of(k, y, cp), check.names = FALSE, stringsAsFactors = FALSE)
  }))
}))

# ---- TABLE 2: intersections -------------------------------------------------------------
intersections <- bind_rows(lapply(seq_len(nrow(strata)), function(j) {
  k <- strata$Kingdom[j]; y <- strata$Year[j]; cp <- strata$Compartment[j]; s <- get_sets(k, y, cp)
  all <- Reduce(union, s); if (!length(all)) return(NULL)
  memb <- sapply(methods, function(m) all %in% s[[m]])
  pat  <- apply(memb, 1, function(r) paste(methods[r], collapse = " + "))
  tb   <- as.data.frame(table(pat), stringsAsFactors = FALSE); names(tb) <- c("Combination", "n")
  tb$k <- lengths(strsplit(tb$Combination, " \\+ ")); tb <- tb[order(-tb$k, -tb$n), ]
  data.frame(Kingdom = k, Compartment = cp, `Crop year` = crop_year(y),
             `Analyses in agreement` = tb$Combination, `Number of analyses` = tb$k, ASVs = tb$n,
             `Percent of total` = round(100 * tb$n / length(all), 1), `Total ASVs recovered` = length(all),
             check.names = FALSE, stringsAsFactors = FALSE)
}))

# ---- TABLE 3: shared ASVs (>= 2 analyses), named ------------------------------------------
shared_asvs <- bind_rows(lapply(seq_len(nrow(strata)), function(j) {
  k <- strata$Kingdom[j]; y <- strata$Year[j]; cp <- strata$Compartment[j]; s <- get_sets(k, y, cp)
  all <- Reduce(union, s); if (!length(all)) return(NULL)
  memb <- sapply(methods, function(m) all %in% s[[m]]); kk <- rowSums(memb); keep <- kk >= 2
  if (!any(keep)) return(NULL)
  out <- data.frame(Kingdom = k, Compartment = cp, `Crop year` = crop_year(y),
                    Taxon = tax_of(all[keep]), `Number of analyses` = kk[keep],
                    `Analyses in agreement` = apply(memb[keep, , drop = FALSE], 1, function(r) paste(methods[r], collapse = " + ")),
                    Sequence = all[keep], check.names = FALSE, stringsAsFactors = FALSE)
  out[order(-out$`Number of analyses`, out$Taxon), ]
}))

# ---- TABLE 4: wide summary (one row per stratum) -----------------------------------------
overlap_wide <- bind_rows(lapply(seq_len(nrow(strata)), function(j) {
  k <- strata$Kingdom[j]; y <- strata$Year[j]; cp <- strata$Compartment[j]; s <- get_sets(k, y, cp)
  all <- Reduce(union, s); memb <- sapply(methods, function(m) all %in% s[[m]])
  kk <- if (length(all)) rowSums(matrix(memb, ncol = length(methods))) else integer(0)
  data.frame(Kingdom = k, Compartment = cp, `Crop year` = crop_year(y),
             `Indicator species` = length(s[[1]]), `Differential abundance` = length(s[[2]]),
             `Random forest` = length(s[[3]]), `Network hub` = length(s[[4]]),
             `Total ASVs recovered` = length(all), `Shared by 2 or more` = sum(kk >= 2),
             `Shared by 3 or more` = sum(kk >= 3), `Shared by all four` = sum(kk == 4),
             `Percent shared` = if (length(all)) round(100 * sum(kk >= 2) / length(all), 1) else NA,
             Note = note_of(k, y, cp), check.names = FALSE, stringsAsFactors = FALSE)
}))

write.csv(summary_tbl,   file.path(tab_dir, "Table_S_overlap_summary.csv"),       row.names = FALSE)
save_tab(summary_tbl, "SupplementalTable13")   # agreement among approaches
write.csv(intersections, file.path(tab_dir, "Table_S_overlap_intersections.csv"), row.names = FALSE)
write.csv(shared_asvs,   file.path(tab_dir, "Table_S_overlap_shared_ASVs.csv"),   row.names = FALSE)
write.csv(overlap_wide,  file.path(tab_dir, "Table_S_overlap_wide.csv"),          row.names = FALSE)

# ---- Euler panels: rows = kingdom x compartment, columns = years -------------------------
set_cols <- c("Indicator species" = "#6f8740", "Differential abundance" = "#bc8400",
              "Random forest" = "#bd461d", "Network hub" = "#4A2C7A")
short    <- c("Indicator species" = "ISA", "Differential abundance" = "DA",
              "Random forest" = "RF", "Network hub" = "Hub")
euler_diag <- list()
mk_panel <- function(k, y, cp) {
  s <- get_sets(k, y, cp); s <- s[lengths(s) > 0]
  if (length(s) < 2) return(nullGrob())
  names(s) <- short[names(s)]
  fit <- euler(s)
  euler_diag[[paste(k, cp, y)]] <<- data.frame(Kingdom = k, Compartment = cp, Year = y,
                                              diagError = round(fit$diagError, 3), stress = round(fit$stress, 3))
  as.grob(plot(fit, fills = list(fill = unname(set_cols[names(short)[match(names(s), short)]]), alpha = 0.55),
               labels = list(fontsize = 13.2, fontface = "bold", col = "black"),
               quantities = list(fontsize = 10.8, fontface = "bold", col = "black"),
               main = list(label = sprintf("%s %s\n%s", k, cp, crop_year(y)), fontsize = 11, fontface = "bold")))
}
panels <- list()
for (k in kings) for (cp in comps) for (y in years) panels[[length(panels) + 1]] <- mk_panel(k, y, cp)
overlap_figure <- arrangeGrob(grobs = panels, nrow = 4, ncol = 3)
grid.newpage(); grid.draw(overlap_figure)
euler_diag <- bind_rows(euler_diag)

# ---- REPORT ------------------------------------------------------------------------------
options(width = 220, max.print = 1e5)
cat("\n#################### REPORT TO PASTE BACK ####################\n")
cat("\n[O1] Wide summary (one row per kingdom x compartment x year)\n"); print(overlap_wide, row.names = FALSE)
cat("\n[O2] ASVs found by all four analyses\n")
four <- shared_asvs[shared_asvs$`Number of analyses` == 4, c("Kingdom", "Compartment", "Crop year", "Taxon")]
if (nrow(four)) print(four, row.names = FALSE) else cat("(none)\n")
cat("\n[O3] ASVs found by 3+ analyses, count by kingdom x compartment x year\n")
print(shared_asvs %>% dplyr::filter(`Number of analyses` >= 3) %>% dplyr::count(Kingdom, Compartment, `Crop year`) %>% as.data.frame(),
      row.names = FALSE)
cat("\n[O4] Euler fit (diagError > ~0.05 = areas not trustworthy; use the table)\n"); print(euler_diag, row.names = FALSE)
cat("\n[O5] Lookup check: ISA / DA / hub IDs that failed to map to a sequence\n")
for (k in kings) for (y in years) {
  ids <- c(isa$ASV[isa$Kingdom == k & as.character(isa$Year) == y],
           da$ASV[da$Kingdom == k & as.character(da$Year) == y],
           hub$ASV[hub$km == k & as.character(hub$Year) == y])
  cat(sprintf("  %-8s %s: %d of %d IDs unmapped\n", k, y, sum(!ids %in% names(lookups[[paste(k, y)]])), length(ids)))
}
cat("\n#################### END ####################\n")




###############################################################################
###############################################################################
###############################################################################
##
##  SECTION 5 — RETIRED (kept for the record; not run)
##
###############################################################################
###############################################################################
###############################################################################

{   # PART H: management / growth-stage UpSets = Supp Figs 8 and 10 (PCoAs here are
    # for checking; Supp Figs 7 and 9 are the PCoA | CAP versions from PART O)
###############################################################################
###############################################################################
##  PART H — SUPP FIGS 7-10: PCoA + DIFFERENTIAL-ABUNDANCE UPSETS (replaces original section 11)
###############################################################################
###############################################################################
# =============================================================================
# FEMS REVISION — SECTION 11 REWRITE: MANAGEMENT / GROWTH-STAGE PCoA + UpSet
#   Supplementary Figure 7 (management PCoA), 8 (management DA UpSet),
#   9 (growth-stage PCoA), 10 (growth-stage DA UpSet). Fungi + bacteria,
#   2018-2020, aboveground / belowground.
# -----------------------------------------------------------------------------
# INPUTS: psr_<yr>_<a|b>(_bac) from PART E (rarefied, for PCoA);
#   tables/DESeq2_all_results_by_compartment.csv from PART A (for UpSets).
# PCoA = ORIGINAL (phyloseq ordinate PCoA, Bray-Curtis, ellipses, marginal
#   densities), unchanged except axis breaks and label sizes.
# EXPORT: figures are drawn for a wide device (~22 x 14 in, as in the original
#   submission). In a small plot pane, panels and labels will overlap.
# WHAT CHANGED AND WHY
#   1. UpSet membership now read from PART A instead of a second DESeq2 run.
#      Original section 11 fitted its own 3-level model (~ Management or
#      ~ Stage, one fit per tissue, default results() alpha), separate from
#      the pairwise models behind the DA Datasets and Supplementary Table 8.
#      The two gave different counts for the same comparisons. One DA
#      everywhere now: an ASV is in set L if it is significantly enriched in L
#      (padj < 0.05, |log2FC| > 1) in any pairwise contrast within that
#      kingdom x year x compartment — the same rule the original used.
#   2. 2019 belowground growth-stage panels labelled "C2 roots: separate run"
#      (confirmed by [H3]; same flag as the volcano plots).
#   3. Counts tables (mgmt_upset_counts.csv, stage_upset_counts.csv) come from
#      the same membership, so they match the figures and Datasets.
#   4. Set-size bars: the original drew them as a separate ggplot beside the
#      UpSet at 1/5 width; at figure size the bars were squeezed out. Now
#      ComplexUpset's own set-size panel (aligned to matrix rows, same colours,
#      counts labelled on bars, axis numbers dropped). Matrix row order fixed
#      (sort_sets = FALSE); empty sets kept so every panel shows all 3 levels.
#   5. Layout: single-line row labels, 3-4 axis breaks on PCoA, smaller matrix
#      dots and legend text, so nothing clips or collides.
#   6. [H3] diagnostic: sequencing run x growth stage x tissue per slice.
# CAVEATS: bacteria 2019 aboveground (n = 29; vegetative n = 4) descriptive
#   only; fungi 2018 aboveground vegetative stem n = 2.
# OUTPUTS: printed figures; tables/mgmt_upset_counts.csv, stage_upset_counts.csv
# -----------------------------------------------------------------------------
# FINDINGS (run 2026-11-24)
#  Interpretation of cells: "X only" = higher in X than >=1 other level;
#  two-level cells (X + Y) = ASVs lower in the third level. "All three" = 0 in
#  every stratum, as expected (would need A > B > C > A).
#  MANAGEMENT (Supp Fig 8), ASVs in >=1 set, 2018 / 2019 / 2020:
#    Fungi    aboveground 169 / 46 / 40       belowground 570 / 895 / 799
#    Bacteria aboveground 499 / 30 / 1,918    belowground 4,349 / 4,821 / 1,696
#    Bacterial belowground totals equal the PART G DA sets (1,696-4,821).
#    Organic-only is the largest single-level set in 6 of 12 strata: fungi
#      2019 and 2020 (both compartments; 23, 283, 22, 236) and bacteria 2019
#      belowground (2,505) and 2020 aboveground (1,567 of 1,918). No-till-only
#      largest in 4 (fungi 2018 ag 48 and bg 186; bacteria 2018 bg 1,954 and
#      2020 bg 513); conventional-only in 2 (bacteria 2018 ag 179, 2019 ag 27).
#    Largest two-level cells: Conventional + Organic (lower under no-till) in
#      bacteria belowground 2018 (394) and 2019 (641); Conventional + No-Till
#      (lower under organic) in fungi 2018 ag (64), bacteria 2018 ag (124),
#      bacteria 2020 bg (230).
#  GROWTH STAGE (Supp Fig 10), 2018 / 2019 / 2020:
#    Fungi    aboveground 294 / 151 / 219     belowground 129 / 83 / 170
#    Bacteria aboveground 539 / 71 / 2,095    belowground 1,327 / 939 / 1,063
#    Aboveground: Reproductive-only largest in 2018 (fungi 161, bacteria 275)
#      and bacteria 2019 (37) and 2020 (1,609); fungi 2019 Vegetative-only 60;
#      fungi 2020 Inflorescence + Reproductive 88 (lower at vegetative,
#      matching the separate vegetative cloud in Supp Fig 9E).
#    Belowground: Vegetative-only largest in bacteria 2018 (637) and fungi 2020
#      (90); Reproductive-only in fungi 2018 (78). 2019 Vegetative-only (fungi
#      65, bacteria 630) = C2 roots, run-confounded, not interpretable.
#      Bacteria 2020: Inflorescence-only 808 of 1,063.
#  [H3] SEQUENCING RUN
#    2019 belowground: vegetative roots on their own run in both kingdoms
#      (fungi "2019 root run (200bp)" n = 33; bacteria "2019 root run" n = 28);
#      all other 2019 belowground samples on the main run. C2 flag confirmed.
#    All other slices: one run per kingdom x year; no stage x run confounding.
#  FLAGS
#    Bacteria 2020 inflorescence (VT) samples form their own PCoA cluster in
#      both compartments, managements mixed (Supp Fig 9K/L; 7K/L); this drives
#      the 808 above. NOT a sequencing-run effect (single run, [H3]). Cause
#      undetermined: extraction / PCR plate is not in the metadata, and fungi
#      from the same samples show no VT cluster. Report as observed; do not
#      attribute to tasseling biology.
#    Bacteria 2020 aboveground has more DA ASVs than belowground (1,918 vs
#      1,696 management; 2,095 vs 1,063 stage). Resolve with the open soil
#      carry-over check before interpreting.
#    Bacteria 2019 aboveground (30 / 71 ASVs, n = 29) descriptive only.
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq); library(dplyr); library(tibble); library(ggplot2)
  library(cowplot); library(ComplexUpset); library(ggExtra); library(scales)
})
filter <- dplyr::filter; select <- dplyr::select; mutate <- dplyr::mutate

base_dir <- "~/Desktop/Paper/NEW_R_Code"
tab_dir  <- file.path(base_dir, "tables")

management_colors <- c("Conventional" = "#bd461d", "No-Till" = "#0d3660", "Organic" = "#005b40")
stage_colors      <- c("Vegetative" = "#7c2529", "Inflorescence" = "#5d325d", "Reproductive" = "#ee8868")
years <- c("2018", "2019", "2020")

.need <- c(outer(c("psr_2018", "psr_2019", "psr_2020"), c("_a", "_b", "_a_bac", "_b_bac"), paste0))
.miss <- .need[!sapply(.need, exists)]
if (length(.miss)) stop("Run PART E (bridge) first. Missing: ", paste(.miss, collapse = ", "))

da <- read.csv(file.path(tab_dir, "DESeq2_all_results_by_compartment.csv"), stringsAsFactors = FALSE)
da$Year <- as.character(da$Year)
da <- da[as.logical(da$significant) %in% TRUE, ]

# ---- shared helpers ---------------------------------------------------------
blend_colors <- function(cv) {
  if (length(cv) == 1) return(cv)
  rc <- t(sapply(cv, function(x) col2rgb(x)[, 1])); a <- pmin(colMeans(rc) * 0.8, 255)
  rgb(a[1], a[2], a[3], maxColorValue = 255)
}
blank_plot <- function(msg = "No enriched ASVs") ggplot() +
  annotate("text", x = .5, y = .5, label = msg, size = 5, color = "gray50", fontface = "italic") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) + theme_void()

get_present_labels <- function(df, sets, ints) {
  out <- logical(length(ints))
  for (i in seq_along(ints)) {
    cols <- ints[[i]]; oth <- setdiff(sets, cols)
    m <- Reduce(`&`, lapply(cols, function(c) df[[c]]))
    if (length(oth)) m <- m & Reduce(`&`, lapply(oth, function(c) !df[[c]]))
    out[i] <- any(m, na.rm = TRUE)
  }
  sapply(ints, function(x) paste(x, collapse = "&"))[out]
}

# ComplexUpset's own set-size panel (aligned, coloured, counts on bars, no axis numbers)
make_upset_with_sets <- function(df, sets, ints, queries_fn, set_cols) {
  present <- get_present_labels(df, sets, ints)
  ymax    <- max(colSums(df[, sets, drop = FALSE])) * 1.6           # room for count labels
  set_q   <- lapply(sets, function(s) upset_query(set = s, fill = set_cols[[s]]))
  ComplexUpset::upset(
    as.data.frame(df), intersect = sets, intersections = ints,
    sort_intersections_by = NULL, sort_sets = FALSE, keep_empty_groups = TRUE,
    n_intersections = length(ints), min_size = 0, width_ratio = .3, name = "",
    queries = c(queries_fn(present), set_q),
    matrix = intersection_matrix(geom = geom_point(size = 2.2)),
    set_sizes = upset_set_size() +
      geom_text(aes(label = after_stat(count)), stat = "count", hjust = 1.15,
                size = 2.8, fontface = "bold", color = "black") +
      expand_limits(y = ymax) + ylab("Set size") +
      theme(axis.text.x  = element_blank(), axis.ticks.x = element_blank(),
            axis.title.x = element_text(size = 11.7, face = "bold", color = "black"),
            panel.grid = element_blank()),
    base_annotations = list('Intersection size' = intersection_size(text = list(size = 2.6))),
    themes = upset_modify_themes(list(
      'intersections_matrix' = theme(panel.grid = element_blank(), panel.background = element_blank(),
                                     text = element_text(color = "black", size = 11.7, face = "bold")),
      'Intersection size' = theme(panel.grid.major.y = element_line(color = "gray90", linewidth = .3),
                                  panel.grid.major.x = element_blank(), panel.background = element_blank(),
                                  text = element_text(color = "black", size = 11.7, face = "bold"),
                                  axis.title.y = element_text(size = 11.7, face = "bold"),
                                  axis.text = element_text(color = "black", face = "bold", size = 11.7),
                                  axis.ticks = element_line(color = "black")))))
}

pcoa_core <- function(ps, group_vec, pal) {
  ord <- ordinate(ps, method = "PCoA", distance = "bray"); eig <- ord$values$Relative_eig
  d <- as.data.frame(as.matrix(ord$vectors[, 1:2])); colnames(d) <- c("PCo1", "PCo2")
  d$Group <- factor(group_vec, levels = names(pal))
  p <- ggplot(d, aes(PCo1, PCo2, color = Group)) + geom_point(size = 2, alpha = .75) +
    stat_ellipse(aes(group = Group), linewidth = .6, alpha = .5) +
    scale_color_manual(values = pal, drop = FALSE) +
    scale_x_continuous(breaks = breaks_pretty(n = 3)) +          # fewer ticks: no collisions
    scale_y_continuous(breaks = breaks_pretty(n = 4)) +
    theme_classic(base_size = 13) +
    labs(x = sprintf("Axis.1 (%.1f%%)", 100 * eig[1]), y = sprintf("Axis.2 (%.1f%%)", 100 * eig[2])) +
    theme(legend.position = "none",
          axis.title = element_text(size = 14.3, face = "bold", color = "black"),
          axis.text  = element_text(size = 13, face = "bold", color = "black"),
          axis.line  = element_line(color = "black", linewidth = .7),
          axis.ticks = element_line(color = "black", linewidth = .7))
  tryCatch(ggMarginal(p, type = "density", groupColour = TRUE, groupFill = TRUE, alpha = .4, size = 4),
           error = function(e) p,
           warning = function(w) tryCatch(
             suppressWarnings(ggMarginal(p, type = "density", groupColour = TRUE, groupFill = TRUE, alpha = .4, size = 4)),
             error = function(e2) p))
}

# ---- set definitions (original) --------------------------------------------
fixed_sets_mgmt <- c("Conventional", "No-Till", "Organic")
fixed_ints_mgmt <- list("Conventional", "No-Till", "Organic",
                        c("Conventional", "No-Till"), c("Conventional", "Organic"), c("No-Till", "Organic"))
mgmt_icol <- c(
  "Conventional&No-Till" = blend_colors(management_colors[c("Conventional", "No-Till")]),
  "Conventional&Organic" = blend_colors(management_colors[c("Conventional", "Organic")]),
  "No-Till&Organic"      = blend_colors(management_colors[c("No-Till", "Organic")]))
queries_mgmt <- function(pl) {
  q <- list()
  add <- function(n, i, f) if (n %in% pl) q[[length(q) + 1]] <<- upset_query(intersect = i, fill = f)
  add("Conventional", "Conventional", management_colors["Conventional"])
  add("No-Till", "No-Till", management_colors["No-Till"])
  add("Organic", "Organic", management_colors["Organic"])
  add("Conventional&No-Till", c("Conventional", "No-Till"), mgmt_icol["Conventional&No-Till"])
  add("Conventional&Organic", c("Conventional", "Organic"), mgmt_icol["Conventional&Organic"])
  add("No-Till&Organic", c("No-Till", "Organic"), mgmt_icol["No-Till&Organic"])
  q
}
fixed_sets_stage <- c("Vegetative", "Inflorescence", "Reproductive")
fixed_ints_stage <- list("Vegetative", "Inflorescence", "Reproductive",
                         c("Vegetative", "Inflorescence"), c("Vegetative", "Reproductive"), c("Inflorescence", "Reproductive"))
stage_icol <- c(
  "Vegetative&Inflorescence"   = blend_colors(stage_colors[c("Vegetative", "Inflorescence")]),
  "Vegetative&Reproductive"    = blend_colors(stage_colors[c("Vegetative", "Reproductive")]),
  "Inflorescence&Reproductive" = blend_colors(stage_colors[c("Inflorescence", "Reproductive")]))
queries_stage <- function(pl) {
  q <- list()
  add <- function(n, i, f) if (n %in% pl) q[[length(q) + 1]] <<- upset_query(intersect = i, fill = f)
  add("Vegetative", "Vegetative", stage_colors["Vegetative"])
  add("Inflorescence", "Inflorescence", stage_colors["Inflorescence"])
  add("Reproductive", "Reproductive", stage_colors["Reproductive"])
  add("Vegetative&Inflorescence", c("Vegetative", "Inflorescence"), stage_icol["Vegetative&Inflorescence"])
  add("Vegetative&Reproductive", c("Vegetative", "Reproductive"), stage_icol["Vegetative&Reproductive"])
  add("Inflorescence&Reproductive", c("Inflorescence", "Reproductive"), stage_icol["Inflorescence&Reproductive"])
  q
}

# ---- membership from PART A (one DA everywhere) -----------------------------
# ASV is in set L if enriched in L in any significant pairwise contrast of that factor
da_membership <- function(kingdom, yr, tissue, factor_type, sets) {
  d <- da[da$Kingdom == kingdom & da$Year == yr & da$Compartment == tissue & da$factor_type == factor_type, ]
  if (!nrow(d)) return(NULL)
  m <- data.frame(ASV = unique(d$ASV), stringsAsFactors = FALSE)
  for (s in sets) m[[s]] <- m$ASV %in% d$ASV[d$enriched_in == s]
  m <- m[rowSums(m[, sets, drop = FALSE]) > 0, , drop = FALSE]
  if (!nrow(m)) NULL else m
}
mgmt_membership  <- function(kingdom, yr, tissue) da_membership(kingdom, yr, tissue, "Management", fixed_sets_mgmt)
stage_membership <- function(kingdom, yr, tissue) da_membership(kingdom, yr, tissue, "Growth_Stage_Description", fixed_sets_stage)

flag_panel <- function(p, txt) plot_grid(ggdraw() + draw_label(txt, size = 10.8, fontface = "italic"), p,
                                         ncol = 1, rel_heights = c(.08, 1))
run_upset_mgmt2 <- function(kingdom, yr, tissue) {
  m <- mgmt_membership(kingdom, yr, tissue); if (is.null(m)) return(blank_plot())
  make_upset_with_sets(m, fixed_sets_mgmt, fixed_ints_mgmt, queries_mgmt, management_colors)
}
run_upset_stage2 <- function(kingdom, yr, tissue) {
  m <- stage_membership(kingdom, yr, tissue); if (is.null(m)) return(blank_plot("No enriched ASVs"))
  p <- make_upset_with_sets(m, fixed_sets_stage, fixed_ints_stage, queries_stage, stage_colors)
  if (yr == "2019" && tissue == "belowground") p <- flag_panel(p, "C2 roots: separate run")
  p
}

make_pcoa_mgmt  <- function(ps, pal) pcoa_core(ps, as.character(sample_data(ps)$Management), pal)
make_pcoa_stage <- function(ps, pal) pcoa_core(ps, as.character(sample_data(ps)$Growth_Stage_Description), pal)

build_metric_lists <- function(metric) {
  pf <- list(); pb <- list(); uf <- list(); ub <- list()
  pal <- if (metric == "mgmt") management_colors else stage_colors
  mkp <- if (metric == "mgmt") make_pcoa_mgmt   else make_pcoa_stage
  mku <- if (metric == "mgmt") run_upset_mgmt2  else run_upset_stage2
  for (yr in years) for (suf in c("a", "b")) {
    tis <- ifelse(suf == "a", "aboveground", "belowground"); key <- paste0(yr, "_", tis)
    message(metric, "  ", key)
    pf[[key]] <- mkp(get(paste0("psr_", yr, "_", suf)), pal)
    pb[[key]] <- mkp(get(paste0("psr_", yr, "_", suf, "_bac")), pal)
    uf[[key]] <- mku("Fungi", yr, tis); ub[[key]] <- mku("Bacteria", yr, tis)
  }
  list(pcoa_fungi = pf, pcoa_bac = pb, upset_fungi = uf, upset_bac = ub)
}
M <- build_metric_lists("mgmt")
S <- build_metric_lists("stage")

# ---- layout (original structure; single-line row labels, smaller legend) ------
crop_of   <- function(y) switch(y, "2018" = "Soybean", "2019" = "Wheat", "2020" = "Maize")
mk_header <- function(t, sz = 26) ggdraw() + draw_label(t, fontface = "bold", size = sz)
mk_ylab   <- function(t, sz = 15) ggdraw() + draw_label(t, fontface = "bold", size = sz, angle = 90)
make_legend <- function(color_palette, legend_title, pt = 8, ts = 20, ls = 18, kw = 1.1) {
  ld <- data.frame(x = seq_along(color_palette),
                   Group = factor(names(color_palette), levels = names(color_palette)))
  lp <- ggplot(ld, aes(x, x, color = Group)) + geom_point(size = pt) +
    scale_color_manual(values = color_palette, name = legend_title) +
    guides(color = guide_legend(
      title.theme = element_text(size = ts, face = "bold"),
      label.theme = element_text(size = ls, face = "bold"),
      override.aes = list(size = pt), title.position = "left",
      direction = "horizontal", keywidth = unit(kw, "cm"), keyheight = unit(kw, "cm"))) +
    theme(legend.position = "top")
  cowplot::get_legend(lp)
}
build_grid <- function(plist, off, hdr_sz = 18, lbl_sz = 22, ylab_sz = 15, ylab_w = .1) {
  ch <- plot_grid(ggdraw(), mk_header("Aboveground", hdr_sz), mk_header("Belowground", hdr_sz),
                  ncol = 3, rel_widths = c(ylab_w, 1, 1))
  ls <- LETTERS[(off + 1):(off + 6)]; rows <- list()
  for (i in seq_along(years)) {
    yr   <- years[i]
    body <- plot_grid(plist[[paste0(yr, "_aboveground")]], plist[[paste0(yr, "_belowground")]],
                      ncol = 2, labels = ls[(2 * i - 1):(2 * i)], label_size = lbl_sz, label_fontface = "bold")
    rows[[yr]] <- plot_grid(mk_ylab(paste0(crop_of(yr), " (", yr, ")"), ylab_sz), body,
                            ncol = 2, rel_widths = c(ylab_w, 2))
  }
  plot_grid(ch, rows[["2018"]], rows[["2019"]], rows[["2020"]], ncol = 1, rel_heights = c(.13, 1, 1, 1))
}
assemble_single <- function(fungi_list, bac_list, color_palette, legend_title) {
  leg <- make_legend(color_palette, legend_title)
  plot_grid(leg,
            plot_grid(mk_header("Fungi", 28), mk_header("Bacteria", 28), ncol = 2),
            plot_grid(build_grid(fungi_list, 0), build_grid(bac_list, 6), ncol = 2),
            ncol = 1, rel_heights = c(.05, .05, 1))
}

fig_mgmt_pcoa   <- assemble_single(M$pcoa_fungi,  M$pcoa_bac,  management_colors, "Management")
fig_mgmt_upset  <- assemble_single(M$upset_fungi, M$upset_bac, management_colors, "Management")
fig_stage_pcoa  <- assemble_single(S$pcoa_fungi,  S$pcoa_bac,  stage_colors,      "Growth Stage")
fig_stage_upset <- assemble_single(S$upset_fungi, S$upset_bac, stage_colors,      "Growth Stage")
print(fig_mgmt_pcoa)     # Supplementary Figure 7
print(fig_mgmt_upset)    # Supplementary Figure 8
save_fig(fig_mgmt_upset,  "SupplementalFigure8",  w = 22, h = 14)
print(fig_stage_pcoa)    # Supplementary Figure 9
print(fig_stage_upset)   # Supplementary Figure 10
save_fig(fig_stage_upset, "SupplementalFigure10", w = 22, h = 14)

# ---- UpSet count tables (same membership as figures) ------------------------
cell_counts <- function(m, sets) {
  combos <- list(sets[1], sets[2], sets[3], c(sets[1], sets[2]), c(sets[1], sets[3]),
                 c(sets[2], sets[3]), c(sets[1], sets[2], sets[3]))
  nm <- c(paste(sets[1], "only"), paste(sets[2], "only"), paste(sets[3], "only"),
          paste(sets[1], "+", sets[2]), paste(sets[1], "+", sets[3]), paste(sets[2], "+", sets[3]), "All three")
  setNames(sapply(combos, function(isect) {
    others <- setdiff(sets, isect)
    inall  <- Reduce(`&`, lapply(isect, function(c) m[[c]]))
    inno   <- if (length(others)) Reduce(`&`, lapply(others, function(c) !m[[c]])) else TRUE
    sum(inall & inno, na.rm = TRUE)
  }), nm)
}
empty7 <- function(sets) setNames(rep(0L, 7),
                                  c(paste(sets[1], "only"), paste(sets[2], "only"), paste(sets[3], "only"),
                                    paste(sets[1], "+", sets[2]), paste(sets[1], "+", sets[3]),
                                    paste(sets[2], "+", sets[3]), "All three"))
export_counts <- function(kind) {
  sets <- if (kind == "mgmt") fixed_sets_mgmt else fixed_sets_stage
  memf <- if (kind == "mgmt") mgmt_membership else stage_membership
  rows <- list()
  for (yr in years) for (tis in c("aboveground", "belowground")) for (km in c("Fungi", "Bacteria")) {
    m   <- memf(km, yr, tis)
    cnt <- if (is.null(m)) empty7(sets) else cell_counts(m, sets)
    rows[[length(rows) + 1]] <- data.frame(Kingdom = km, Year = yr, Tissue = tis,
                                           as.list(cnt), TOTAL = sum(cnt), check.names = FALSE)
  }
  do.call(rbind, rows)
}
mgmt_counts_table  <- export_counts("mgmt")
stage_counts_table <- export_counts("stage")
write.csv(mgmt_counts_table,  file.path(tab_dir, "mgmt_upset_counts.csv"),  row.names = FALSE)
write.csv(stage_counts_table, file.path(tab_dir, "stage_upset_counts.csv"), row.names = FALSE)

options(width = 220)
cat("\n#################### REPORT ####################\n")
cat("\n[H1] Management UpSet counts (from PART A DESeq2)\n");   print(mgmt_counts_table,  row.names = FALSE)
cat("\n[H2] Growth-stage UpSet counts (from PART A DESeq2)\n"); print(stage_counts_table, row.names = FALSE)

# ---- [H3] run-confounding check: sequencing run x growth stage x tissue ------
cat("\n[H3] SeqRun x growth stage x tissue, per kingdom / year / compartment\n")
for (yr in years) for (suf in c("a", "b")) for (km in c("Fungi", "Bacteria")) {
  nm <- paste0("psr_", yr, "_", suf, if (km == "Bacteria") "_bac" else "")
  sd <- as(sample_data(get(nm)), "data.frame")
  cat("\n--", km, yr, ifelse(suf == "a", "aboveground", "belowground"), "(", nm, ") --\n")
  if (!"SeqRun" %in% names(sd)) { cat("no SeqRun column\n"); next }
  print(ftable(table(Stage = sd$Growth_Stage_Description, Tissue = sd$Origin,
                     Run = sd$SeqRun, useNA = "ifany")))
}
cat("\n#################### END ####################\n")


}   # end PART H
