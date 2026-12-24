# reproduce_dataset_numbers.R
# Recomputes the numbers reported from Datasets 1-6 (.csv).

datasets_dir <- "path/to/Datasets"

rd <- function(n) read.csv(list.files(datasets_dir, pattern = paste0("^Dataset", n, ".*csv$"), full.names = TRUE)[1],
                           check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
d1 <- rd(1); d2 <- rd(2); d3 <- rd(3); d4 <- rd(4); d5 <- rd(5); d6 <- rd(6)
stg <- c("Vegetative", "Inflorescence", "Reproductive")
mgt <- c("Conventional", "No-Till", "Organic")

enriched <- function(d, y, comp, lv) {
  cols <- grep(paste0("^", y, "_", comp, "_.*(", paste(lv, collapse = "|"), ")"), names(d), value = TRUE)
  sapply(lv, function(l) Reduce(`|`, lapply(cols, function(cc) d[[cc]] %in% paste0("\u2191", l))))
}

# ---- Supplementary Figures 9, 10: differential abundance (total | unique) ----
for (lv in list(stg, mgt)) for (k in c("Fungi", "Bacteria")) for (comp in c("aboveground", "belowground"))
  for (y in 2018:2020) {
    E <- enriched(if (k == "Fungi") d2 else d3, y, comp, lv)
    if (!length(E)) next
    u <- colSums(E & rowSums(E) == 1)
    cat(k, comp, y, ":", sum(rowSums(E) > 0), "|", paste(names(u), u, collapse = ", "), "\n")
  }
E <- enriched(d2, 2019, "aboveground", stg)
cat("\nFungi above 2019 vegetative:", sum(E[, 1]), "| Blumeria:", sum(E[, 1] & d2$Genus %in% "Blumeria"), "\n")
E <- enriched(d2, 2018, "aboveground", stg)
cat("Fungi above 2018 reproductive genera:", names(head(sort(table(d2$Genus[E[, 3]]), TRUE), 6)), "\n")
E <- enriched(d3, 2020, "belowground", stg)
cat("Bacteria below 2020 inflorescence-only families:",
    names(head(sort(table(d3$Family[E[, 2] & rowSums(E) == 1]), TRUE), 3)), "\n")

# ---- Figure 3: indicator species (n | % by group | top taxa) ----
for (k in c("Fungi", "Bacteria")) for (t in c("aboveground", "belowground")) for (y in 2018:2020) {
  s <- d1[d1$Kingdom == k & d1$Tissue == t & d1$Year == y, ]
  pc <- round(100 * prop.table(table(s$Indicator_group)), 1)
  cat("\n", k, t, y, ": n =", nrow(s), "|", unique(s$Threshold), "|", paste(names(pc), pc, collapse = ", "), "\n")
  for (g in names(pc)) cat("  ", g, ":", head(s$ASV_label[s$Indicator_group == g][order(-s$Abundance[s$Indicator_group == g])], 4), "\n")
}

# ---- Discussion: AMF families (indicator or differentially abundant, belowground) ----
for (f in c("Glomeraceae", "Gigasporaceae")) for (y in 2018:2020) {
  gen  <- unique(c(na.omit(d2$Genus[d2$Family == f]), f))
  cols <- grep(paste0("^", y, "_belowground_(Conventional|No-Till|Organic)"), names(d2), value = TRUE)
  dd <- d2[d2$Family %in% f, ]; lab <- list()
  for (i in seq_len(nrow(dd))) { v <- sub("\u2191", "", unlist(dd[i, cols])); v <- v[!is.na(v) & v != "-" & v != ""]
    if (length(v)) lab[[dd$ASV[i]]] <- unique(c(lab[[dd$ASV[i]]], v)) }
  s <- d1[d1$Kingdom == "Fungi" & d1$Tissue == "belowground" & d1$Year == y & sub(" .*", "", d1$ASV_label) %in% gen, ]
  for (i in seq_len(nrow(s))) lab[[s$ASV[i]]] <- unique(c(lab[[s$ASV[i]]], s$Indicator_group[i]))
  cat(f, y, ": total", length(lab), "| no-till only", sum(sapply(lab, identical, "No-Till")),
      "| any no-till", sum(sapply(lab, function(x) "No-Till" %in% x)), "\n")
}

# ---- Table 2: hubs per network; taxa by number of belowground networks ----
d4$net <- paste(d4$Year, d4$Compartment, d4$Management)
print(table(d4$net, d4$Kingdom))
bg <- d4[tolower(d4$Compartment) == "belowground", ]
print(head(sort(tapply(bg$net, bg$Family, function(x) length(unique(x))), TRUE), 10))
print(head(sort(tapply(bg$net, bg$Genus,  function(x) length(unique(x))), TRUE), 10))

# ---- Figure 4, Supplementary Figure 11: classifiers recurring in 2+ years ----
s5 <- d5[d5$Compartment != "All Compartments", ]
for (k in c("Fung", "Bact")) for (cmp in c("Aboveground", "Belowground")) {
  x <- s5[grepl(k, s5$Kingdom) & s5$Compartment == cmp, ]
  cat(k, cmp, ": 2+ years", round(100 * mean(x$N_years >= 2), 1), "%\n")
}
for (cmp in c("Aboveground", "Belowground")) {
  x <- s5[s5$Management == "Organic" & s5$Compartment == cmp & s5$N_years >= 2, ]
  cat("Organic", cmp, ":", head(x$Taxonomy[order(-x$Mean_Importance)], 6), "\n")
}

# ---- Table 3, Supplementary Table 12: ASVs by number of approaches; classifier + hub ----
print(table(paste(d6$Kingdom, d6$Compartment, d6$Year), d6$n_methods))
d6$taxon <- sapply(strsplit(d6$tax_string, ";"), function(v) { v <- v[1:6]; tail(v[!is.na(v) & nzchar(v) & v != "NA"], 1) })
rh <- d6[grepl("RF", d6$Methods) & grepl("Hub", d6$Methods), ]
for (cmp in c("aboveground", "belowground")) {
  yr <- tapply(rh$Year[rh$Compartment == cmp], rh$taxon[rh$Compartment == cmp], function(v) paste(sort(unique(v)), collapse = ","))
  yr <- yr[grepl(",", yr)]
  cat("\nClassifier + hub, 2+ years,", cmp, ":\n"); print(yr[order(-nchar(yr))])
}
