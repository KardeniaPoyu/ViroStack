"""The shared base of the community analyses: tables are refused with a reason, never repaired silently."""

import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import community  # noqa: E402
from community import figures, taxa  # noqa: E402

ZH_EN = {"zh": "说明", "en": "text"}


def table(path, text):
    path.write_text(text)
    return path


def test_abundance_keeps_order_and_values(tmp_path):
    frame = community.read_abundance(
        table(tmp_path / "a.tsv", "id\tS2\tS1\nf1\t3\t0\nf2\t1\t2\n"), counts=True
    )
    assert list(frame.columns) == ["S2", "S1"] and list(frame.index) == ["f1", "f2"]
    assert frame.loc["f1", "S2"] == 3


@pytest.mark.parametrize(
    "text, message",
    [
        ("id\tS1\tS1\nf1\t1\t2\n", "used twice: S1"),
        ("id\tS1\tS2\nf1\t1\t\n", "f1 / S2 is ''"),
        ("id\tS1\tS2\nf1\t1\tNA\n", "f1 / S2 is 'NA'"),
        ("id\tS1\tS2\nf1\t1\t-2\n", "f1 / S2 is '-2'"),
        ("id\tS1\tS2\nf1\t1\tinf\n", "f1 / S2 is 'inf'"),
        ("id\tS1\tS2\nf1\t1\t2\nf1\t1\t2\n", "'f1' has more than one row"),
        ("id\tS1\tS2\nf1\t1\t0\n", "no abundance at all: S2"),
        ("id\tS1\n", "no rows"),
    ],
)
def test_unusable_abundance_is_refused_with_its_place(tmp_path, text, message):
    with pytest.raises(community.TableError, match="(?s)" + message):
        community.read_abundance(table(tmp_path / "a.tsv", text))


def test_counts_must_be_whole_numbers(tmp_path):
    path = table(tmp_path / "a.tsv", "id\tS1\nf1\t1.5\n")
    assert community.read_abundance(path).loc["f1", "S1"] == 1.5
    with pytest.raises(community.TableError, match="read counts"):
        community.read_abundance(path, counts=True)


def test_groups_follow_the_abundance_columns_not_their_own_order(tmp_path):
    path = table(tmp_path / "g.tsv", "sample\tsite\tph\nS1\ta\t6.5\nS2\tb\tNA\nS3\ta\t7\n")
    groups = community.read_groups(path, ["S2", "S1"])
    assert list(community.group_labels(groups, "site")) == ["b", "a"]
    ph = community.numeric_variables(groups, ["ph"])["ph"]
    assert np.isnan(ph["S2"]) and ph["S1"] == 6.5
    with pytest.raises(community.TableError, match="S9"):
        community.read_groups(path, ["S1", "S9"])
    with pytest.raises(community.TableError, match="'a' is not a number"):
        community.numeric_variables(groups.loc[["S1"]], ["site"])


def test_adjusted_p_values_match_a_hand_calculation():
    # sorted 0.01 0.02 0.03 0.5, n = 4: 0.04, 0.04, 0.04, 0.5; the test that was not run does not count
    result = community.adjust_pvalues([0.03, 0.01, float("nan"), 0.5, 0.02])
    assert np.allclose(result[[0, 1, 3, 4]], [0.04, 0.04, 0.5, 0.04]) and np.isnan(result[2])


def test_summary_records_numbers_and_refuses_what_is_not_there(tmp_path):
    (tmp_path / "t.tsv").write_text("x\n")
    base = {"module": "m", "question": ZH_EN, "method": ZH_EN}
    finding = {"text": ZH_EN, "values": {"r2": np.float64(0.5), "p": float("nan")}}
    community.write_summary(
        tmp_path / "summary.json", **base, findings=[finding], tables=[{"file": "t.tsv", "title": ZH_EN}]
    )
    record = json.loads((tmp_path / "summary.json").read_text())
    assert record["findings"][0]["values"] == {"r2": 0.5, "p": None}
    with pytest.raises(ValueError, match="not a file next to"):
        community.write_summary(
            tmp_path / "summary.json", **base, findings=[], figures=[{"file": "no.png", "title": ZH_EN}]
        )
    with pytest.raises(ValueError, match="says why"):
        community.write_summary(tmp_path / "summary.json", **base, findings=[], state="not_applicable")


def test_names_in_chinese_are_drawn_not_boxed(tmp_path):
    """A figure of a soil study carries Chinese names; drawn in a font without them, each is a box."""
    import warnings

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if community.chinese_font() is None:
        pytest.skip("no font for Chinese on this machine")
    figure, axis = plt.subplots()
    axis.set_xticks([0, 1], ["土壤 甲", "森 林"])  # made before the figure is saved
    axis.set_ylabel("每百万条 reads")
    axis.set_title("固氮（N2→NH4+）")
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        figure.tight_layout()  # the layout pass draws the labels, and drew them as boxes
        community.save_figure(figure, tmp_path / "x")
    plt.close(figure)


def test_a_column_of_repeated_sampling_is_found_and_a_paired_design_is_not():
    frame = pd.DataFrame(
        {
            "group": ["a"] * 6 + ["b"] * 6,
            "plot": [f"p{i // 3}" for i in range(12)],  # three samples of one plot, inside one group
            "pair": [f"q{i % 6}" for i in range(12)],  # the same six plots in both groups: a paired design
            "ph": [f"{5 + i / 10}" for i in range(12)],
            "soc": ["33.7", "33.7", *(f"{20 + i}.1" for i in range(10))],  # the same carbon twice is no plot
        },
        index=[f"s{i}" for i in range(12)],
    )
    found = community.repeated_samples(frame, frame["group"], skip=["group"])
    assert list(found) == ["plot"] and found["plot"][0] == ("p0", ["s0", "s1", "s2"])
    limits = community.repeats_limit(frame, frame["group"], ["group"], "差别")
    assert len(limits) == 1 and "--set block=plot" in limits[0]["zh"] and "单独运行" not in limits[0]["zh"]
    # One of four plots holds both groups: as a block it would leave the other three out of the comparison
    frame.loc["s0", "group"] = "b"
    limits = community.repeats_limit(frame, frame["group"], ["group"], "差别")
    assert len(limits) == 1 and "--set block=plot 重跑（单独运行" in limits[0]["zh"]


def test_libraries_added_up_within_their_block_are_not_called_repeats():
    """A community sequenced three times in each of four paired plots: the pair is the block, and following the
    advice to name the community instead would throw the pairs away."""
    rows = [(g, f"pair{p}", f"{p}{g}") for p in range(4) for g in "ab" for _ in range(3)]
    frame = pd.DataFrame(rows, columns=["group", "pair", "community"], index=[f"s{i}" for i in range(24)])
    assert set(community.repeated_samples(frame, frame["group"], ["group"])) == {"community", "pair"}
    assert community.repeated_samples(frame, frame["group"], ["group", "pair"], "pair") == {}
    frame["pair"] = [f"half{i // 12}" for i in range(24)]  # now a block holds two communities of each group
    assert community.repeats_limit(frame, frame["group"], ["group", "pair"], "差别", "pair") == []
    frame["farm"] = [f"farm {g}{i % 2}" for i, g in enumerate(frame["group"])]  # across blocks, not added up
    assert list(community.repeated_samples(frame, frame["group"], ["group", "pair"], "pair")) == ["farm"]


def test_a_species_is_named_with_its_genus_and_a_feature_with_its_phylum():
    """Databases give "celatum"; and "Alphaproteobacteria (222768)" was read as the abundance of the whole class."""
    rows = {
        "9": ("Bacteria", "Actinobacteria", "Streptomycetales", "Streptomyces", "celatum"),
        "8": ("Bacteria", "Actinobacteria", "Streptomycetales", "Streptomyces", "Streptomyces mirabilis"),
        "7": ("Bacteria", "Acidobacteria", "iii1-15", "NA", ""),
        "6": ("Bacteria", "WPS-2", "", "", ""),
        "5": ("", "", "", "", "celatum"),
        "ASV_0123456789abcdef01234567": ("NA", "NA", "NA", "NA", "NA"),
    }
    names = ["kingdom", "phylum", "order", "genus", "species"]
    taxonomy = pd.DataFrame.from_dict(rows, orient="index", columns=names)
    assert [taxa.called(f, taxonomy) for f in rows] == [
        "Streptomyces celatum (9)",
        "Streptomyces mirabilis (8)",
        "iii1-15 (7)",
        "WPS-2 (6)",
        "celatum (5)",
        "ASV_01234567…",
    ]
    # Counts summed by genus have names for ids: "unclassified…" would be any of them
    whole = ["unclassified Acidobacteriaceae", "Gammaproteobacteria"]
    assert [taxa.called(f) for f in whole] == whole
    said = [taxa.described(f, taxonomy) for f in rows]
    assert said[0] == (
        "9（Actinobacteria 门 Streptomyces celatum）",
        "9 (phylum Actinobacteria, Streptomyces celatum)",
    )
    assert said[2] == ("7（Acidobacteria 门 iii1-15 目）", "7 (phylum Acidobacteria, order iii1-15)")
    assert said[3] == ("6（WPS-2 门）", "6 (phylum WPS-2)")
    assert said[5] == ("ASV_01234567…",) * 2 and taxa.described("x") == ("x", "x")
    # Without a column called phylum the most precise name still says what it is
    assert taxa.described("7", taxonomy.rename(columns={"phylum": "Rank2"}))[0] == "7（iii1-15 目）"


def test_counts_are_summed_by_rank_and_the_nameless_stay_with_their_family():
    rows = {
        "a": ("P1", "F1", "G1", "x"),
        "b": ("P1", "F1", "G1", ""),
        "c": ("P1", "F1", "uncultured", "uncultured bacterium"),
        "d": ("P1", "F2", "Uncultured_bacterium", "soil metagenome"),
        "e": ("P2", "F3", "G1", ""),  # another genus of the same name
        "f": ("P2", "NA", "", ""),
        "g": ("", "", "Unknown_Genus", ""),
    }
    taxonomy = pd.DataFrame.from_dict(rows, orient="index", columns=["phylum", "family", "genus", "species"])
    counts = pd.DataFrame({"s1": [1.0, 2, 4, 8, 16, 32, 64], "s2": 1.0}, index=list("abcdefg"))
    genera = taxa.at_rank(counts, taxonomy, "genus")
    assert genera["s1"].to_dict() == {
        "G1 (F1)": 3, "unclassified F1": 4, "unclassified F2": 8, "G1 (F3)": 16, "unclassified P2": 32,
        "Unclassified": 64,
    }  # fmt: skip
    assert genera["s2"].sum() == 7
    assert taxa.at_rank(counts, taxonomy, "phylum")["s1"].to_dict() == {
        "P1": 15,
        "P2": 48,
        "Unclassified": 64,
    }
    with pytest.raises(community.TableError, match="no rank 'class'"):
        taxa.at_rank(counts, taxonomy, "class")
    with pytest.raises(community.TableError, match="no row for 1 features, first 'g'"):
        taxa.at_rank(counts, taxonomy.drop(index="g"), "genus")


def test_labels_that_cover_each_other_are_moved_apart():
    """The names of two soil properties with the same arrow were printed on top of each other."""
    figure, axis = plt.subplots(figsize=(4, 3))
    axis.set(xlim=(0, 1), ylim=(0, 1))
    texts = [axis.text(0.4, y, name) for y, name in ((0.5, "silt_clay"), (0.5, "temperature"), (0.51, "ph"))]
    far = axis.text(0.4, 0.9, "elevation")
    figures.keep_apart([*texts, far])
    boxes = [text.get_window_extent() for text in (*texts, far)]
    assert not any(a.overlaps(b) for i, a in enumerate(boxes) for b in boxes[:i])
    assert far.get_position() == (0.4, 0.9) and all(
        text.get_position()[0] == pytest.approx(0.4) for text in texts
    )
    plt.close(figure)
    figures.keep_apart([])


def test_the_caption_names_the_marks_that_are_drawn():
    """With five or more in every group a box with the median is drawn; the caption spoke of a line at the mean."""
    for each, word, lines in ((5, "中位数", 0), (4, "平均值", 2)):
        labels = pd.Series(["a"] * each + ["b"] * 9)
        figure, axis = plt.subplots()
        figures.by_group(axis, pd.Series(range(len(labels)), dtype=float), labels, {"a": "red", "b": "blue"})
        assert word in figures.drawn_as(labels)[0]
        assert sum(type(part).__name__ == "LineCollection" for part in axis.collections) == lines
        plt.close(figure)
