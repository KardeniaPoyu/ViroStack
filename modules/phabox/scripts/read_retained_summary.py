"""Read saved PhaBOX observations without changing their reported values."""

from modules.phabox.scripts.saved_table import read_phabox


def phabox(read):
    read.load_table("phabox", read_phabox, empty_header=["status"])
