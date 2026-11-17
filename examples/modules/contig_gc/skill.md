# contig_gc (example)

Per-contig length and GC fraction for each sample (`results/contig_gc/SAMPLE/gc.tsv`, one row per contig in
assembly order). It shows how a module splits one step into chunks: set
`modules.contig_gc.parameters.chunks.table` in the project configuration (default 1, operational) and the
contigs of each sample are split into that many pieces, computed as separate jobs and merged in order.
The merged table equals the unsplit one; `tests/test_contig_gc_chunks.py` proves it.
