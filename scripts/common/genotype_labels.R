# Genotype labels for the revised figures (allele-labeling harmonization, rule v2).
# Rule: the allele of a SINGLE mutant is shown only the first time that genotype
# appears in a figure (panel-letter reading order); later panels use the gene name.
# Double mutants are always labeled by gene names only. Genes with two alleles in
# the study (dbl-1, daf-4, lin-31) always carry the allele when a single mutant.
# Does not modify data/plotting_metadata/genotype_labels.csv. Requires `datg`
# from load_phenotype_data.R only for nothing (self-contained).
#
# Columns of datg_v2:
#   label        gene name only (two-allele genes keep allele); doubles gene names only
#   label_allele single mutants as gene(allele); doubles gene names only  (first appearance)
#   label_ldh    Fig. 2 style: modifiers by allele name (ldh101/102/103), genes otherwise
#   label_ldh_allele  as label_ldh but single mutants as gene(allele) (first appearance)

.two_allele <- c("dbl-1", "daf-4", "lin-31")

.gene_of   <- function(x) sub("\\(.*$", "", x)
.single_labs <- function(g) {            # g = single-mutant genotype string
  gene <- .gene_of(g)
  c(label = if (gene %in% .two_allele) g else gene, label_allele = g)
}

.singles <- c("sma-9(wk55)", "sma-6(wk7)", "sma-4(jj278)", "sma-3(e491)", "sma-2(e502)",
              "dbl-1(nk3)", "dbl-1(ok3749)", "daf-2(e1370)", "tax-2(gk117937)",
              "daf-7(ok3125)", "daf-1(m40)", "daf-14(ok3647)", "daf-4(e1364)", "daf-4(ok827)",
              "lin-31(gk569)", "lin-31(n1053)", "rbm-17(ldh101)", "dpy-18(ldh102)", "zip-3(ldh103)")
.doubles <- c("dbl-1(nk3); sma-9(wk55)", "sma-2(e502); sma-9(wk55)", "sma-3(e491); sma-9(wk55)",
              "sma-4(jj278); sma-9(wk55)", "sma-6(wk7); sma-9(wk55)", "tax-2(gk117937); sma-9(wk55)",
              "daf-2(e1370); sma-9(wk55)", "daf-2(e1370); dbl-1(nk3)", "daf-14(ok3647); dbl-1(nk3)",
              "dpy-18(ldh102); sma-9(wk55)", "zip-3(ldh103); sma-9(wk55)", "rbm-17(ldh101); sma-9(wk55)",
              "sma-4(jj278); rbm-17(ldh101)", "sma-6(wk7); rbm-17(ldh101)",
              "sma-2(e502); zip-3(ldh103)")

datg_v2 <- rbind(
  data.frame(genotype = "wild type", label = "wild type", label_allele = "wild type",
             stringsAsFactors = FALSE),
  do.call(rbind, lapply(.singles, function(g) {
    v <- .single_labs(g); data.frame(genotype = g, label = v[["label"]],
                                     label_allele = v[["label_allele"]], stringsAsFactors = FALSE)
  })),
  do.call(rbind, lapply(.doubles, function(g) {
    l <- paste(.gene_of(strsplit(g, "; ", fixed = TRUE)[[1]]), collapse = "; ")
    data.frame(genotype = g, label = l, label_allele = l, stringsAsFactors = FALSE)
  })),
  data.frame(genotype = "sma-2(e502) dpy-18(ldh102); sma-9(wk55)",
             label = "sma-2; sma-9", label_allele = "sma-2; sma-9", stringsAsFactors = FALSE)
)

# Fig. 2 naming: modifiers referred to by allele name only (genes not yet mapped)
.ldh <- c(
  "sma-6(wk7); rbm-17(ldh101)"                  = "sma-6; ldh101",
  "sma-2(e502); zip-3(ldh103)"                  = "sma-2; ldh103",
  "sma-2(e502); sma-9(wk55)"                    = "sma-2; sma-9",
  "sma-2(e502) dpy-18(ldh102); sma-9(wk55)"     = "sma-2; sma-9; ldh102",
  "dpy-18(ldh102); sma-9(wk55)"                 = "sma-9; ldh102",
  "dpy-18(ldh102)"                              = "ldh102"
)
datg_v2$label_ldh        <- datg_v2$label
datg_v2$label_ldh_allele <- datg_v2$label_allele
i <- match(names(.ldh), datg_v2$genotype)
datg_v2$label_ldh[i] <- unname(.ldh); datg_v2$label_ldh_allele[i] <- unname(.ldh)
