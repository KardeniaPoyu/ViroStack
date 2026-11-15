# contig_stats (example module)

Enable with `modules: {contig_stats: {enabled: true}}`; it reads each sample's contigs (an assembly from
`assembly` or the `contigs` column of `samples.tsv`) and writes `results/contig_stats/<sample>/lengths.tsv`
(contigs, total_bp, n50_bp). Setting: `min_length_bp` (default 1000). It needs no database.
