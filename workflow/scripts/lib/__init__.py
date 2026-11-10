"""Shared helpers for workflow scripts: tables, FASTA, public result states.

New scripts import from here instead of redefining readers and writers. Put
``workflow/scripts`` on ``sys.path`` once at the top of a script, then use
``from lib.tables import read_tsv``.
"""
