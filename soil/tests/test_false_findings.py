"""No module may take sequencing depth, or the cores of one plot, for biology.

Soils of two groups hold the same kind of community and the same genes, so whatever a module calls a difference, a
relation or an indicator here is false. In the first design one group was sequenced twenty times deeper, and pH
rises with depth. In the second every field has one plot of each group and three cores were taken from every plot,
which are no three plots. The modules for which this went wrong once had passed their own tests.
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
    "composition": "describes shares, which are right on average at any depth, and tests nothing",
    "growth_potential": "compares traits of genomes, weighted by the abundance of the genomes",
    "metabolic_potential": "compares traits of genomes, weighted by the abundance of the genomes",
    "pangenome": "compares genomes, whose completeness it accounts for",
    "secondary_metabolites": "works on contigs and accounts for their lengths",
}
SETS, SLOW = 10, {"group_prediction": 4, "differential_abundance": 6, "cooccurrence_network": 6}


def soils(folder, seed, cores=False):
    """Tables of taxa, of the genes of a catalogue and of KOs; twenty plots that differ by chance alone. Those of
    one group are sequenced deeper, or, with ``cores``, there are ten fields with two plots each and three cores."""
    rng = np.random.default_rng((5, seed))
    side = np.repeat([0, 1] * 10, 3) if cores else np.repeat([0, 1], 10)
    plot = np.repeat(np.arange(20), 3) if cores else np.arange(20)
    names = [f"S{i + 1}" for i in range(len(side))]

    def counted(rows, spread, noise, shallow, deep, file, index):
        """Write a table of counts; returns the reads to expect of every row at the lower depth."""
        weight = rng.normal(0, spread, len(rows))[:, None]
        weight = weight + rng.normal(0, noise, (len(rows), len(set(plot))))[:, plot]
        if cores:
            weight += rng.normal(0, noise / 2, weight.shape)
        weight = np.exp(weight)
        weight /= weight.sum(axis=0)
        reads = rng.multinomial(np.where(side, deep, shallow) if not cores else 4 * shallow, weight.T).T
        table = pd.DataFrame(reads, rows, names)
        table[table.sum(axis=1) > 0].to_csv(folder / f"{file}.tsv", sep="\t", index_label=index)
        return weight.mean(axis=1) * shallow

    counted([f"ASV{i + 1}" for i in range(1000)], 2.2, 0.8, 1500, 30000, "abundance", "feature")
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
    ph = np.round(5 + (0 if cores else 2) * side + rng.uniform(0, 1, len(set(plot)))[plot], 2)
    groups = pd.DataFrame({"sample": names, "group": np.array(["a", "b"])[side], "pH": ph})
    groups["field"] = [f"F{p // 2}" for p in plot]
    groups.to_csv(folder / "groups.tsv", sep="\t", index=False)


@pytest.fixture(scope="module", params=["depth", "cores"])
def data(tmp_path_factory, request):
    folders = [tmp_path_factory.mktemp(request.param) for _ in range(SETS)]
    for seed, folder in enumerate(folders):
        soils(folder, seed, request.param == "cores")
    return folders, {"block": "field"} if request.param == "cores" else {}


def false_claims(name, folder, design, python, env):
    inputs, settings, claims = CLAIMS[name]
    command = [python, str(ROOT / "modules" / name / "run.py"), "--out", str(folder / name)]
    for key, table in {**inputs, "groups": "groups"}.items():
        command += ["--input", f"{key}={folder / table}.tsv"]
    for key, value in {"group": "group", **settings, **design}.items():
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
