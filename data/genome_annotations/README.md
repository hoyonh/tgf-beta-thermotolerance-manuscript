# Figure S5 page-4 annotation subset

[`SFIG5_page4_WS298_gene_models.tsv`](SFIG5_page4_WS298_gene_models.tsv)
contains the 86 WormBase WS298 annotation records needed to draw the three
gene-model panels on Figure S5 page 4. It was selected directly from
`WS298_cache.rds` (SHA-256
`61e1d514d4aef72ac4bff782400005bb496d12b4e6f6552688790c9987c7d676`), a
537,077-record parsed cache made from the WormBase-source records in
`c_elegans.PRJNA13758.WS298.annotations.gff3.gz` (SHA-256
`4c84b835c5eba84d2128947ae5646329c0172e25c29b40b416b9bf7807146030`).

The subset is the union of:

- all parsed records whose `gene_name` is `rbm-17`;
- all parsed records whose `gene_name` is `dpy-18`; and
- all parsed records on chromosome II overlapping 13,949,500–13,962,500, the
  displayed `zip-3` locus window.

The nine retained fields are exactly those required by the gene-model plotting
code: chromosome, feature type, start, end, strand, gene identifier, transcript
identifier, gene name, and gene biotype. Coordinates and annotation values were
not recalculated or updated from an external database.

The full `WS298_cache.rds` and WS298 GFF3 are not included. The repository
instead contains the exact minimal historical annotation subset required by
the current [SFIG5 builder](../../scripts/figures/supplementary/SFIG5.R) to
reproduce page 4 of the [four-page SFIG5 PDF](../../outputs/figures/supplementary/SFIG5.pdf).

The regenerated four-page `SFIG5.pdf` uses the repository's current
deterministic plotting functions. Its pages 1–3 therefore differ slightly at
the rendered-pixel level from the previously tracked static three-page PDF,
which did not exactly reflect the current deterministic plotting output. No
page-1–3 plotting code was changed for the page-4 reproducibility repair, and
their scientific content and appearance are unchanged. Regenerated page 4 is
identical to the validated page used in the submission Supplementary Figures
PDF.
