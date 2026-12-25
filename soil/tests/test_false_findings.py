"""No module may take sequencing depth, or the cores of the plots, for biology.

Soils of two groups hold the same kind of community and the same genes, so whatever a module calls a difference, a
relation or an indicator here is false. In the first design one group was sequenced twenty times deeper, and pH
rises with depth. In the second every field has one plot of each group and three cores were taken from every plot,
which are no three plots. In the third the plots of one group have three cores and those of the other a single one:
three cores put together hold more kinds than one. The modules for which this went wrong once had passed their own
tests.
"""

import json
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "modules/nutrient_cycles")]
import check  # noqa: E402
import steps  # noqa: E402

TAXA = {"abundance": "abundance"}
# Per module that compares groups: inputs, settings that make it quick, and what it would call a finding.
CLAIMS = {
    "alpha_diversity": (TAXA, {"permutations": 199}, [("tests", "p_adjusted <= 0.05")]),
    "assembly_process": (TAXA, {"randomizations": 99}, [("group_comparison", "q <= 0.05")]),
    "beta_diversity": (TAXA, {"permutations": 199, "draws": 20}, [("permanova", "p_adjusted <= 0.05")]),
    "cazymes": (
        {"gene_abundance": "genes", "cazymes": "overview"},
        {},
        [("comparison", "q <= 0.05")],
    ),
    "composition": (
        {**TAXA, "taxonomy": "taxonomy"},
        {"permutations": 999},
        [("tests", "p_adjusted <= 0.05")],
    ),
    "cooccurrence_network": (
        TAXA,
        {"permutations": 100, "draws": 10, "min_samples": 10, "max_features": 100},
        [("group_comparison", "q <= 0.05")],
    ),
    "differential_abundance": (TAXA, {"mc_samples": 32}, [("differential_abundance", "support == 'both'")]),
    "diversity_environment": (
        TAXA,
        {"permutations": 999, "variables": ["pH"]},
        [("relations", "q <= 0.05")],
    ),
    "environment_links": (
        TAXA,
        {"permutations": 999, "draws": 20, "variables": ["pH"]},
        [("factor_tests", "q <= 0.05"), ("taxa_correlations", "q <= 0.05")],
    ),
    "group_prediction": (
        TAXA,
        {"permutations": 39, "trees": 50, "repeats": 2},
        [("performance", "p <= 0.05"), ("importance", "p_adjusted <= 0.05")],
    ),
    "indicator_taxa": (TAXA, {"permutations": 999}, [("indicators", "status == 'indicator'")]),
    "nutrient_cycles": ({"ko": "ko"}, {}, [("comparison", "q <= 0.05")]),
    "resistance_genes": (
        {"gene_abundance": "genes", "resistance": "rgi"},
        {},
        [("comparison", "q <= 0.05")],
    ),
    "venn_overlap": (TAXA, {"permutations": 199}, [("random_groups", "p <= 0.05")]),
}
# Why depth cannot matter to the others that read a table of groups.
NO_CLAIM = {
    "growth_potential": "compares traits of genomes, weighted by the abundance of the genomes",
    "metabolic_potential": "compares traits of genomes, weighted by the abundance of the genomes",
    "pangenome": "compares genomes, whose completeness it accounts for",
    "secondary_metabolites": "works on contigs and accounts for their lengths",
}
SETS, SLOW = 10, {"group_prediction": 4, "differential_abundance": 6, "cooccurrence_network": 6}
# Cores of a plot of the first and of the second group, and how unlike they are, as a share of what the plots differ
# by. With 1.5, two cores hold 1.10 times as many kinds as one at the same number of reads; two samples from one place
# of 88 published soils (Lauber et al. 2009) hold 1.14 times as many.
DESIGNS = {"depth": (1, 1, 0), "cores": (3, 3, 0.5), "uneven": (1, 3, 1.5)}


def soils(folder, seed, design):
    """Tables of taxa, of the genes of a catalogue and of KOs; twenty plots that differ by chance alone. Those of
    one group are sequenced deeper, or there are ten fields with two plots each and the cores of ``DESIGNS``."""
    rng = np.random.default_rng((5, seed))
    *cores, unlike = DESIGNS[design]
    deeper = design == "depth"
    of_plot = np.repeat([0, 1], 10) if deeper else np.tile([0, 1], 10)
    plot = np.repeat(np.arange(20), np.array(cores)[of_plot])
    side = of_plot[plot]
    names = [f"S{i + 1}" for i in range(len(side))]

    def counted(rows, spread, noise, shallow, deep, file, index):
        """Write a table of counts; returns the reads to expect of every row at the lower depth."""
        weight = rng.normal(0, spread, len(rows))[:, None]
        weight = weight + rng.normal(0, noise, (len(rows), 20))[:, plot]
        if unlike:
            weight += rng.normal(0, noise * unlike, weight.shape)
        weight = np.exp(weight)
        weight /= weight.sum(axis=0)
        reads = rng.multinomial(np.where(side, deep, shallow) if deeper else 4 * shallow, weight.T).T
        table = pd.DataFrame(reads, rows, names)
        table[table.sum(axis=1) > 0].to_csv(folder / f"{file}.tsv", sep="\t", index_label=index)
        return weight.mean(axis=1) * shallow

    taxa = [f"ASV{i + 1}" for i in range(1000)]
    counted(taxa, 2.2, 0.8, 1500, 30000, "abundance", "feature")
    phyla = pd.DataFrame({"feature": taxa, "phylum": [f"P{i % 12 + 1}" for i in range(1000)]})
    phyla.to_csv(folder / "taxonomy.tsv", sep="\t", index=False)
    genes = np.array([f"g{i + 1}" for i in range(6000)])
    expected = counted(genes, 1.8, 0.4, 30000, 600000, "genes", "gene")
    kos = {k for d in steps.read_steps()["definition"] for k in re.findall(r"K\d{5}", d)}
    kos = [*sorted(kos), *(f"K{i}" for i in range(30000, 35000))]
    counted(kos, 2.2, 0.4, 30000, 600000, "ko", "ko")

    head = "Gene ID\tEC#\tdbCAN_hmm\tdbCAN_sub\tDIAMOND\t#ofTools\tRecommend Results\tSubstrate\n"
    families = [(g, f"GH{rng.integers(1, 150)}") for g in genes[:500]]
    rows = [f"{g}\t-\t{f}(1-300)\t-\t{f}\t2\t{f}\t-\n" for g, f in families]
    (folder / "overview.tsv").write_text(head + "".join(rows))
    # Of resistance genes, one of about a single read in each of twenty drug classes
    head = "ORF_ID\tContig\tCut_Off\tBest_Hit_ARO\tBest_Identities\tModel_type\tDrug Class\tResistance Mechanism\t"
    head += "AMR Gene Family\tPercentage Length of Reference Sequence\n"
    classes = """tetracycline penam aminoglycoside macrolide glycopeptide phenicol sulfonamide fosfomycin rifamycin
        lincosamide streptogramin diaminopyrimidine fluoroquinolone nitroimidazole fusidane mupirocin nucleoside
        oxazolidinone pleuromutilin elfamycin""".split()
    rows = [
        f"{g}\t\tStrict\tgene\t90\tprotein homolog model\t{name} antibiotic\tantibiotic inactivation\tfamily\t99\n"
        for g, name in zip(genes[(expected > 0.7) & (expected < 1.5)], classes)
    ]
    (folder / "rgi.tsv").write_text(head + "".join(rows))
    ph = np.round(5 + (0 if design == "cores" else 2) * side + rng.uniform(0, 1, 20)[plot], 2)
    groups = pd.DataFrame({"sample": names, "group": np.array(["a", "b"])[side], "pH": ph})
    groups["field"] = [f"F{p // 2}" for p in plot]
    groups["plot"] = [f"P{p}" for p in plot]
    if design != "uneven":
        groups = groups.drop(columns="plot")
    groups.to_csv(folder / "groups.tsv", sep="\t", index=False)


@pytest.fixture(scope="module", params=DESIGNS)
def data(tmp_path_factory, request):
    folders = [tmp_path_factory.mktemp(request.param) for _ in range(SETS)]
    for seed, folder in enumerate(folders):
        soils(folder, seed, request.param)
    return folders, request.param


def repeats(name, design):
    """The setting that tells a module which samples belong together."""
    if design == "uneven":
        spec = yaml.safe_load((ROOT / "modules" / name / "module.yaml").read_text(encoding="utf-8"))
        return {"unit" if "unit" in spec["settings"] else "block": "plot"}
    return {"block": "field"} if design == "cores" else {}


def false_claims(name, folder, design, python, env):
    inputs, settings, claims = CLAIMS[name]
    command = [python, str(ROOT / "modules" / name / "run.py"), "--out", str(folder / name)]
    for key, table in {**inputs, "groups": "groups"}.items():
        command += ["--input", f"{key}={folder / table}.tsv"]
    for key, value in {"group": "group", **settings, **repeats(name, design)}.items():
        command += ["--set", f"{key}={json.dumps(value)}"]
    env = {**env, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}  # four at a time, one core each
    done = subprocess.run(command, env=env, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-1500:]
    tables = [(pd.read_csv(folder / name / f"{file}.tsv", sep="\t"), rule) for file, rule in claims]
    return sum(len(table.query(rule)) for table, rule in tables)


@pytest.mark.parametrize("name", CLAIMS)
def test_neither_depth_nor_cores_are_called_a_difference(name, data):
    # The environment may have to be built: once, before the threads
    environment = check.environment(ROOT / "modules" / name)
    (folders, design), sets = data, SLOW.get(name, SETS)
    with ThreadPoolExecutor(4) as pool:
        found = list(pool.map(lambda f: false_claims(name, f, design, *environment), folders[:sets]))
    # One data set in twenty may show something by chance; more than two of ten, or one of four to six, are too many
    assert sum(n > 0 for n in found) <= sets // 4, f"false findings per data set: {found}"


def test_every_module_that_reads_groups_is_covered():
    reads = set()
    for file in (ROOT / "modules").glob("*/module.yaml"):
        spec = yaml.safe_load(file.read_text(encoding="utf-8"))
        if "groups" in spec["inputs"]:
            reads.add(spec["name"])
    assert reads == {*CLAIMS, *NO_CLAIM}, (
        "enter the new module in CLAIMS, or say in NO_CLAIM why it needs none"
    )
