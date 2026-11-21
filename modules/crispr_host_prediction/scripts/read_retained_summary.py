"""Read the retained CRISPR evidence without changing its labels."""

from modules.crispr_host_prediction.scripts.saved_crispropendb_table import read_crispropendb


def crispropendb(read):
    read.load_table("crispropendb", read_crispropendb)
