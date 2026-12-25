"""soil.py: messy tables are read right or refused, modules are found by their folder, one failure stays one."""

import json
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import community  # noqa: E402
import soil  # noqa: E402
from app import intake, report, runner  # noqa: E402

ABUNDANCE = "id,S-1,S-2,S-3,S-4\nf1,1,2,3,4\nf2,5,6,7,8\n"
GROUPS = "sample,treat,plot,pH\nS-1,对照,A,6.1\nS-2,对照,B,6.2\nS-3,施肥,A,6.3\nS-4,施肥,B,6.4\n"

FAKE = """
import sys
from pathlib import Path
sys.path.insert(0, {root!r})
import community as c
inputs, settings, out = c.start(__file__)
Path({log!r}).open("a").write(Path(__file__).parent.name + "\\n")
{body}
"""
WRITE = """
t = lambda text: {"zh": text, "en": "EN"}
table = c.read_abundance(inputs["abundance"])
c.write_table(out / "t.tsv", table, index=True)
c.write_summary(out / "summary.json", module=Path(__file__).parent.name, question=t("问什么"), method=t("怎么算。"),
    findings=[{"text": t(f"总和 {table.to_numpy().sum():.0f} <b>"), "values": {}}], limits=[t("说明不了因果")],
    tables=[{"file": "t.tsv", "title": t("表")}], settings=settings)
"""
UNSUITED = """
t = lambda text: {"zh": text, "en": "EN"}
c.write_summary(out / "summary.json", module=Path(__file__).parent.name, question=t("问什么"), method=t("怎么算。"),
    findings=[], limits=[t("每组至少要 5 个样品")], state="not_applicable")
"""


@pytest.fixture
def modules(tmp_path):
    """A folder of made-up modules and the log of which of them ran."""
    root, log = tmp_path / "modules", tmp_path / "ran.txt"
    log.touch()

    def add(name, body=WRITE, inputs="abundance: {required: true, zh: 丰度, en: a}", settings="{}"):
        folder = root / name
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "run.py").write_text(FAKE.format(root=str(ROOT), log=str(log), body=body))
        (folder / "module.yaml").write_text(
            f"name: {name}\ntitle: {{zh: 模块{name}, en: x}}\nquestion: {{zh: 问, en: q}}\ninputs:\n  {inputs}\n"
            f"settings: {settings}\noutputs: [summary.json]\ntools: []\nexample: {{inputs: {{}}}}\n"
        )
        return folder

    add.root, add.log = root, log
    return add


def put(folder, **files):
    folder.mkdir(exist_ok=True)
    for name, text in files.items():
        target = folder / name.replace("__", ".")
        target.write_bytes(text) if isinstance(text, bytes) else target.write_text(text, encoding="utf-8")
    return folder


def read(folder, declared=("abundance", "groups", "taxonomy", "ko")):
    return intake.prepare(folder, set(declared))


def clean(found, role="abundance"):
    assert not found.problems, found.problems
    frame = found.tables[role]
    return frame.set_index(frame.columns[0])


EXPECTED = pd.DataFrame({"S-1": [1, 5], "S-2": [2, 6], "S-3": [3, 7], "S-4": [4, 8]}, index=["f1", "f2"])


@pytest.mark.parametrize(
    "text, said",
    [
        (ABUNDANCE, "逗号"),
        (ABUNDANCE.encode("utf-8-sig"), "BOM"),
        (ABUNDANCE.replace("id", "特征").encode("gbk"), "GBK"),
        (ABUNDANCE.replace(",", "\t").encode("utf-16"), "UTF-16"),
        (ABUNDANCE.replace(",", ";"), "分号"),
        ("id,f1,f2\nS-1,1,5\nS-2,2,6\nS-3,3,7\nS-4,4,8\n", "已转成每列一个样品"),
        ("\n" + ABUNDANCE.replace("\n", "\n\n"), "空行"),
        (ABUNDANCE.replace("\n", ",,\n"), "删去 2 个空列|逗号"),
        (ABUNDANCE.replace("f1,1", " f1 , 1 "), "多余的空格"),
        ("表1 各样品丰度,,,,\n" + ABUNDANCE + "注：单位为条数,,,,\n", "标题或说明"),
        (ABUNDANCE.replace("id,", ""), "右移一格"),
        (ABUNDANCE.replace("S-", "s_"), "S-1"),
        (ABUNDANCE.replace("S-1", "Ｓ-1"), "Ｓ-1→S-1"),
        (ABUNDANCE + "合计,6,8,10,12\n", "合计"),
        ("id,S-1,S-2,S-3,S-4,total\nf1,1,2,3,4,10\nf2,5,6,7,8,26\n", "正好是其他列之和"),
    ],
)
def test_the_usual_damage_is_undone_and_told(tmp_path, text, said):
    folder = put(tmp_path / "d", abundance__csv=text, groups__csv=GROUPS)
    before = {p.name: p.read_bytes() for p in folder.iterdir()}
    found = read(folder)
    assert (clean(found).astype(float) == EXPECTED).all().all()
    assert re.search(said, "\n".join(found.changes)), found.changes
    assert {p.name: p.read_bytes() for p in folder.iterdir()} == before


@pytest.mark.parametrize(
    "abundance, groups, said",
    [
        (ABUNDANCE.replace("S-4", "S-04"), GROUPS, "S-04 是不是 S-4"),
        (ABUNDANCE.replace("5,6", ",6"), GROUPS, "f2 在样品 S-1 里是空的"),
        (ABUNDANCE.replace("5,6", "ND,6"), GROUPS, "是“ND”"),
        (ABUNDANCE.replace("5,6", "-5,6"), GROUPS, "大于等于 0"),
        (ABUNDANCE.replace("f2", "f1"), GROUPS, "不止一行"),
        (ABUNDANCE.replace("S-2", "S-1"), GROUPS, "列名重复：S-1"),
        (ABUNDANCE.replace("f2", "1-Sep"), GROUPS, "改成了日期"),
        (ABUNDANCE.replace("S-", "Q"), GROUPS, "没有一个样品名和分组表对得上"),
        (ABUNDANCE.replace("f2,5,6,7,8", "f2,0,0,0,0").replace("1,2", "0,2"), GROUPS, "S-1 的丰度全是 0"),
        (ABUNDANCE, GROUPS.replace("S-2,对照", "S-2,"), "样品 S-2 是空的"),
        (ABUNDANCE, GROUPS.replace("S-2,对照", "S-1,对照"), "S-1 出现了不止一行"),
        (ABUNDANCE, GROUPS.replace("对照,B", "Ctrl,B").replace("对照", "ctrl"), "只差大小写"),
        (ABUNDANCE, GROUPS.replace("6.2", "<0.1"), "低于检出限"),
    ],
)
def test_what_could_mean_two_things_stops_with_its_place(tmp_path, abundance, groups, said):
    found = read(put(tmp_path / "d", abundance__csv=abundance, groups__csv=groups))
    assert re.search(re.escape(said), "\n".join(found.problems)), found.problems


def test_columns_are_guessed_and_the_configuration_wins(tmp_path):
    folder = put(tmp_path / "d", 丰度__csv=ABUNDANCE, 分组__csv=GROUPS.replace("6.4", "未测"))
    found = read(folder)
    assert found.roles == {"group": "treat", "block": "plot", "unit": None, "variables": ["pH"]}
    assert list(clean(found, "groups")["pH"]) == ["6.1", "6.2", "6.3", "NA"] and len(found.guesses) == 3
    put(folder, soil__yaml="分组列：plot\nblock: 无\n环境因子列: []\n")
    found = read(folder)
    assert found.roles == {"group": "plot", "block": None, "unit": None, "variables": []}
    assert not found.guesses
    put(folder, soil__yaml="group: 土地\n")
    assert "不在分组表里" in read(folder).problems[0]
    put(folder, soil__yaml="gruop: treat\n")
    assert "不认识“gruop”" in read(folder).problems[0]


def split_plots(**named):
    """Two treatments in each of three blocks, a plot of each, two cores of every plot: 12 samples."""
    rows, cores = ["sample,treat,block,plot,pH"], []
    for i in range(12):
        treat, block = "对照施肥"[2 * (i % 2) :][:2], f"B{i // 4}"
        rows.append(f"S-{i},{treat},{block},{named.get('plot', '{block}{treat}').format(**locals())},{5 + i}")
        cores.append(f"S-{i}")
    table = [
        f"id,{','.join(cores)}",
        *(f"f{k},{','.join(str(k * i + 1) for i in range(12))}" for k in (1, 2)),
    ]
    return {"groups__csv": "\n".join(rows) + "\n", "abundance__csv": "\n".join(table) + "\n"}


def test_blocks_and_repeated_cores_are_told_apart(tmp_path, modules):
    """A published experiment had both: following the report, its reader would have lost the blocks."""
    both = "{group: {default: '', zh: 组, en: g}, block: {default: '', zh: 区组, en: b}, unit: {default: '', zh: 地, en: u}}"
    inputs = "abundance: {required: true, zh: 丰度, en: a}\n  groups: {required: true, zh: 分组, en: g}"
    modules("knows", inputs=inputs, settings=both)
    modules("merges", inputs=inputs, settings=both.replace(", unit: {default: '', zh: 地, en: u}", ""))
    folder = put(tmp_path / "d", **split_plots())

    def planned():
        found, tasks = runner.plan(folder, modules.root)
        return found, {t.name: (t.settings.get("block"), t.settings.get("unit")) for t in tasks}

    found, given = planned()
    assert not found.problems and found.roles["variables"] == ["pH"]
    assert given == {"knows": ("block", "plot"), "merges": ("block", None)}
    assert any("把“plot”相同的样品当作同一块地的重复取样" in x for x in found.guesses)
    assert any("12 个样品，独立的只有 6 个" in x and "“unit: plot”" in x for x in found.samples)
    # Without blocks, a module that merges the samples of a block is given the plots as one
    put(folder, soil__yaml="block: 无\nunit: plot\n")
    assert planned()[1] == {"knows": (None, "plot"), "merges": ("plot", None)}
    put(folder, soil__yaml="unit: 无\n")
    assert planned()[1] == {"knows": ("block", None), "merges": ("block", None)}
    # what cannot be a repeated plot is refused with the way out
    put(folder, soil__yaml="unit: block\nblock: 无\n")
    assert "“B0”跨了不止一个“treat”：对照、施肥" in planned()[0].problems[0]
    assert "请改成 block: block" in planned()[0].problems[0]
    put(folder, soil__yaml="unit: plot\nblock: block\n", **split_plots(plot="{treat}号"))
    assert "“对照号”跨了不止一个“block”：B0、B1、B2" in planned()[0].problems[0]


def test_places_of_a_survey_are_not_blocks_because_a_few_hold_two_kinds_of_soil(tmp_path, modules):
    both = "{group: {default: '', zh: 组, en: g}, block: {default: '', zh: 区组, en: b}, unit: {default: '', zh: 地, en: u}}"
    inputs = "abundance: {required: true, zh: 丰度, en: a}\n  groups: {required: true, zh: 分组, en: g}"
    modules("knows", inputs=inputs, settings=both)
    modules("merges", inputs=inputs, settings=both.replace(", unit: {default: '', zh: 地, en: u}", ""))
    names = [f"S{i}" for i in range(16)]
    land = ["林地"] * 8 + ["草地"] * 8
    land[1] = "草地"  # one of eight places has both
    rows = "\n".join(f"{n},{v},P{i // 2}" for i, (n, v) in enumerate(zip(names, land)))
    table = "\n".join(f"f{k}," + ",".join(str(k * i + 1) for i in range(16)) for k in (1, 2))
    folder = put(
        tmp_path / "d",
        groups__csv=f"sample,土地利用,样地\n{rows}\n",
        abundance__csv=f"id,{','.join(names)}\n{table}\n",
    )
    found, tasks = runner.plan(folder, modules.root)
    unit = "样地 + 土地利用"
    assert not found.problems and found.roles["block"] is None and found.roles["unit"] == unit
    assert {t.name: (t.settings.get("block"), t.settings.get("unit")) for t in tasks} == {
        "knows": (None, unit),
        "merges": (unit, None),
    }
    assert found.tables["groups"][unit].nunique() == 9
    assert any(
        "“样地”相同、“土地利用”也相同的样品算同一块地的重复：16 个样品，独立的只有 9 个" in x
        for x in found.samples
    )
    assert not any("没有用到的列" in x for x in found.notes)
    put(folder, soil__yaml="block: 样地\n")
    found = runner.plan(folder, modules.root)[0]
    assert any("8 个取值里只有 1 个" in x and "请改成 unit: 样地" in x for x in found.samples)


def test_repeated_places_are_asked_about_before_anything_runs(tmp_path):
    """The 88 published soils came from 38 places. Only the report said so, after every analysis had run."""
    names = [f"S{i}" for i in range(16)]
    use = ["林地"] * 8 + ["草地"] * 8
    table = "\n".join(f"f{k}," + ",".join(str(k * i + 1) for i in range(16)) for k in (1, 2))

    def asked(column, values, soil=""):
        rows = "\n".join(map(",".join, zip(names, use, values)))
        files = {"groups__csv": f"sample,土地利用,{column}\n{rows}\n", "soil__yaml": soil or "skip: []\n"}
        found = read(put(tmp_path, abundance__csv=f"id,{','.join(names)}\n{table}\n", **files))
        assert not found.problems
        return "".join(x for x in found.guesses if "当作独立的" in x)

    places = [f"valley {i // 3}" if i < 8 else f"hill {i // 3}" for i in range(16)]
    assert "（最多的是 valley 0，3 个）" in asked("specific_location", places)
    assert "请写“unit: specific_location”" in asked("specific_location", places)
    assert '请写“unit: "site: name"”' in asked("site: name", places)
    assert asked("specific_location", places, "unit: 无\n") == ""
    assert asked("specific_location", places, "unit: specific_location\n") == ""
    assert asked("specific_location", names) == ""
    # A place that holds every kind of soil is a block, not a repeat
    assert "请写“block: sampling_site”" in asked("sampling_site", [f"valley {i % 2}" for i in range(16)])
    assert asked("sampling_site", [f"valley {i % 2}" for i in range(16)], "block: sampling_site\n") == ""


def test_a_table_chosen_by_treatment_is_noticed_before_anything_runs(tmp_path):
    rng = np.random.default_rng(8)
    names, use = [f"S{i + 1}" for i in range(8)], ["对照"] * 4 + ["施肥"] * 4
    reads = rng.poisson(np.exp(rng.normal(0, 2, 800))[:, None], (800, 8))
    table = pd.DataFrame(reads, [f"f{i}" for i in range(800)], names)
    in_most = np.maximum((reads[:, :4] > 0).sum(axis=1), (reads[:, 4:] > 0).sum(axis=1)) >= 3
    groups = pd.DataFrame({"sample": names, "处理": use}).to_csv(index=False)
    for kept, said in ((reads.any(axis=1), False), ((reads > 0).sum(axis=1) >= 3, False), (in_most, True)):
        put(tmp_path, abundance__csv=table[kept].to_csv(index_label="id"), groups__csv=groups)
        found = read(tmp_path)
        assert not found.problems and ("像是按“处理”筛过的" in " ".join(found.notes)) == said


def test_modules_run_side_by_side_use_one_thread_each(tmp_path, modules, monkeypatch):
    """Eleven analyses took 5 min 48 s when three at a time started four threads each, and half of it so."""
    body = "import os\nprint(os.environ.get('OPENBLAS_NUM_THREADS'), os.environ['OMP_NUM_THREADS'])" + WRITE
    modules("m", body)
    folder = put(tmp_path / "d", abundance__csv=ABUNDANCE, groups__csv=GROUPS)
    for name in runner.THREADS:
        monkeypatch.delenv(name, raising=False)
    assert soil.main(["run", str(folder), "--modules", str(modules.root)]) == 0
    log = folder / intake.RESULTS / "logs/m.txt"
    assert log.read_text().split() == ["1", "1"]
    monkeypatch.setenv("OMP_NUM_THREADS", "3")  # who sets it knows why
    put(folder, abundance__csv=ABUNDANCE.replace("8", "9"))
    assert soil.main(["run", str(folder), "--modules", str(modules.root)]) == 0
    assert log.read_text().split() == ["1", "3"]


def test_the_guessed_groups_are_not_75_samples_against_3(tmp_path):
    """The first text column of a published sheet was the country; the program compared 75 soils with 3."""
    rows = "\n".join(
        f"S-{i},{'USA' if i > 3 else 'Peru'},{'forest' if i % 2 else 'grass'},{0 if i > 4 else 2.5 + i / 7}"
        for i in range(1, 21)
    )
    samples = ",".join(f"S-{i}" for i in range(1, 21))
    abundance = f"id,{samples}\nf1,{','.join('123456789' * 2 + '12')}\nf2,{','.join('9' * 20)}\n"
    folder = put(tmp_path / "d", abundance__csv=abundance, groups__csv=f"sample,country,cover,TN\n{rows}\n")
    found = read(folder)
    assert found.roles["group"] == "cover"
    assert any("forest（10 个）、grass（10 个）" in x for x in found.guesses)
    assert any("country 也可以，要换就写“group: country”" in x for x in found.guesses)
    # but with even groups the first column is taken, as it was
    lines = rows.replace("Peru", "USA").split("\n")
    even = "\n".join(line.replace("USA", "Peru") if i % 4 < 2 else line for i, line in enumerate(lines))
    put(folder, groups__csv=f"sample,country,cover,TN\n{even}\n")
    assert read(folder).roles["group"] == "country"


def survey(folder, soil="", **columns):
    """20 samples of two covers, five of each at a place, with further columns of the groups table."""
    names = [f"S-{i}" for i in range(20)]
    columns = {"cover": ["forest", "grass"] * 10} | columns
    rows = [",".join(["sample", *columns])] + [
        ",".join(map(str, row)) for row in zip(names, *columns.values())
    ]
    counts = [f"f{k},{','.join(str(10 * k + i) for i in range(20))}" for k in (1, 2, 3)]
    files = {"abundance__csv": "\n".join([f"id,{','.join(names)}", *counts]) + "\n"}
    return put(folder, groups__csv="\n".join(rows) + "\n", soil__yaml=soil or "skip: []\n", **files)


def test_a_factor_that_is_0_in_many_samples_waits_for_an_answer(tmp_path):
    """Nitrogen was 0 in 77 of 88 published soils, where it had not been measured, and the report explained
    14.7% of the community with it. A reader could not tell what to do: which file, which line."""
    nitrogen = [0 if i % 4 else 0.1 + i / 50 for i in range(20)]
    dose = [0, 0, 60, 60, 120] * 4  # levels of a treatment: nobody needs to be asked
    given = {"TN": nitrogen, "dose": dose}
    found = read(survey(tmp_path, **given))
    assert not found.problems and found.roles["variables"] == ["dose"]
    asked = found.guesses[0]
    assert "“TN”有 15 个样品正好是 0，其余 5 个在 0.1 到 0.42 之间" in asked and "先没有用这个因子" in asked
    lines = re.findall("“(zero: [^”]+)”", asked)
    assert lines == ["zero: {TN: 没测}", "zero: {TN: 真的是0}"]
    # each line, copied as it stands, settles it
    found = read(survey(tmp_path, soil=lines[0] + "\n", **given))
    assert found.roles["variables"] == ["TN", "dose"] and not any("正好是 0" in x for x in found.guesses)
    assert list(clean(found, "groups")["TN"]).count("NA") == 15
    assert any("“TN”里的 15 个 0 已按 soil.yaml 记为没测" in x for x in found.changes)
    found = read(survey(tmp_path, soil=lines[1] + "\n", **given))
    assert found.roles["variables"] == ["TN", "dose"] and not any("正好是 0" in x for x in found.guesses)
    assert list(clean(found, "groups")["TN"]).count("0") == 15
    assert "要写“没测”或者“真的是0”" in read(survey(tmp_path, soil="zero: {TN: 可能}\n", **given)).problems[0]
    assert "N2 不在分组表里" in read(survey(tmp_path, soil="zero: {N2: 没测}\n", **given)).problems[0]
    # a name that means something in YAML comes with its quotes
    found = read(survey(tmp_path, **{"N: total": nitrogen}))
    line = re.findall("“(zero: .+?)”，真的", found.guesses[0])[0]
    assert read(survey(tmp_path, soil=line, **{"N: total": nitrogen})).roles["variables"] == ["N: total"]


def test_lines_copied_out_of_the_report_add_up(tmp_path):
    """Two analyses each asked for a line ``settings: {...}``; PyYAML kept the second and dropped the first."""
    soil = "settings: {a: {rank: genus}}\nsettings: {b: {depth: 5}}\nsettings: {a: {seed: 2}}\n"
    config = read(survey(tmp_path, soil=soil)).config
    assert config["settings"] == {"a": {"rank": "genus", "seed": 2}, "b": {"depth": 5}}
    twice = read(survey(tmp_path, soil="group: cover\ngroup: sample\n")).problems
    assert twice == ["soil.yaml 里“group”写了两次，内容不一样，请只留一个。"]
    assert "写法不对" in read(survey(tmp_path, soil="[a]: 1\n")).problems[0]
    config = read(
        survey(tmp_path, soil="settings: {a: {b: 010, c: 1:30, d: off, e: 1e-3, f: -2, g: .5, h: }}")
    ).config
    assert config["settings"]["a"] == {
        "b": "010",
        "c": "1:30",
        "d": "off",
        "e": 1e-3,
        "f": -2,
        "g": 0.5,
        "h": None,
    }


def test_the_name_that_notepad_gives_the_file_is_known(tmp_path):
    """Notepad saves soil.yaml.txt, Windows hides the .txt, and the file was read as one more table."""
    folder = survey(tmp_path)
    (folder / "soil.yaml").rename(folder / "soil.yaml.txt")
    (folder / "soil.yaml.txt").write_text("block: 无\nenvironment: []\n", encoding="utf-8")
    found = read(folder)
    assert found.config == {"block": None, "environment": []} and not found.notes and not found.problems
    put(folder, soil__yaml="block: 无\n")
    assert "有 2 个设置文件：soil.yaml、soil.yaml.txt" in read(folder).problems[0]


def test_groups_get_names_that_can_be_read_alone(tmp_path, modules):
    """A published experiment calls its groups yes and no; the report compared "yes" with "no"."""
    inputs = "abundance: {required: true, zh: 丰度, en: a}\n  groups: {required: true, zh: 分组, en: g}"
    settings = "{group: {default: '', zh: 组, en: g}, reference: {default: '', zh: 对照, en: r}, "
    settings += "times: {default: 0, zh: 次, en: t}, both: {default: true, zh: 都, en: b}}"
    modules("m", inputs=inputs, settings=settings)

    def labels(values, soil=""):
        found, (task,) = runner.plan(survey(tmp_path / "d", soil=soil, cover=values), modules.root)
        assert not found.problems
        return list(dict.fromkeys(clean(found, "groups")["cover"])), task.settings, found.changes

    # YAML reads no as False, and the module was asked for a control group of that name
    soil = "settings: {m: {reference: no, times: 3, both: no}}\ngroup: cover\n"
    named, given, changes = labels(["no", "yes"] * 10, soil)
    assert named == ["cover=no", "cover=yes"] and any("no→cover=no、yes→cover=yes" in x for x in changes)
    assert given == {"group": "cover", "reference": "cover=no", "times": 3, "both": False}
    assert labels([0, 50] * 10, "group: cover\n")[0] == ["cover=0", "cover=50"]
    assert labels(["ENVO:grassland soil", "ENVO:shrubland"] * 10)[0] == ["grassland soil", "shrubland"]
    for left in (["ENVO:grassland", "forest"], ["C:N low", "C:N high"], ["对照", "施肥"]):
        named, _, changes = labels(left * 10)
        assert named == left and not any("组名" in x for x in changes)


def test_the_report_begins_with_what_went_in(tmp_path, modules):
    """A reader did not learn that 88 samples had become 51, nor how many of each group and how sour they were."""
    inputs = "abundance: {required: true, zh: 丰度, en: a}\n  groups: {required: true, zh: 分组, en: g}"
    modules("m", inputs=inputs)
    modules("tree", inputs="tree: {required: true, zh: 系统发育树, en: t}")
    site = [f"P{i // 5}{i % 2}" if i < 10 else f"Q{i // 2}{i % 2}" for i in range(20)]
    ph = ["" if i == 3 else 4 + i / 10 for i in range(20)]
    folder = survey(tmp_path / "d", site=site, pH=ph, water=[-1 - i for i in range(20)])
    assert soil.main(["run", str(folder), "--modules", str(modules.root)]) == 0
    results = folder / intake.RESULTS
    table = pd.read_csv(results / "tables" / intake.OVERVIEW, sep="\t", dtype=str, index_col=0)
    assert list(table.columns) == ["forest", "grass", "全部"]
    assert list(table.loc["样品数"]) == ["10", "10", "20"]
    assert table.loc["独立样品数", "全部"] == str(len(set(site)))
    assert table.loc["pH", "forest"] == "4.9（4–5.8）" and table.loc["pH", "grass"].endswith("，1 个没测")
    assert table.loc["每个样品的 reads", "全部"] == "88.5（60–117）"
    assert table.loc["water", "全部"] == "-10.5（-20 到 -1）"  # not “-20–-1”
    page = (results / report.NAME).read_text(encoding="utf-8")
    first = page.split("<h2>主要发现</h2>")[0]
    for cell in ("4.9（4–5.8）", "88.5（60–117）", "数据概况，按“cover”分组"):
        assert cell in first
    assert f"20 个样品，独立的只有 {len(set(site))} 个" in first and "“unit: site”" in first
    # What lacks a table is not a failure, and does not fill the page
    rest = page.split('id="undone"')[1]
    assert "<details" in rest.split("系统发育树")[0] and "这不是出错" in rest
    # Words are explained where they are used, and only then
    assert "怎么读这份报告" in first and "<dt>独立样品</dt>" in first and "<dt>VIF</dt>" not in page


def test_groups_with_few_independent_samples_are_named_first(tmp_path):
    sites = [f"P{i % 2}{i // 2 if i % 2 else i // 7}" for i in range(20)]  # ten grass plots, three of forest
    said = " ".join(read(survey(tmp_path, soil="unit: site\n", site=sites)).samples)
    assert "独立样品不到 5 个的组：forest（3 个）。说到它们的结论只能当线索。每组最好有" in said
    sites = [f"P{i % 2}{i // 10}" for i in range(20)]
    said = " ".join(read(survey(tmp_path, soil="unit: site\n", site=sites)).samples)
    assert "每组的独立样品都不到 5 个：forest（2 个）、grass（2 个）" in said and "多半做不了检验" in said
    assert not read(survey(tmp_path)).samples


def test_a_missing_rank_is_replaced_by_the_nearest(tmp_path, modules):
    """Without a phylum the composition and the heat map failed with an English sentence."""
    inputs = "abundance: {required: true, zh: 丰度, en: a}\n  taxonomy: {required: true, zh: 分类, en: t}"
    modules("m", inputs=inputs, settings="{rank: {default: phylum, zh: 等级, en: rank}}")
    folder = put(tmp_path / "d", abundance__csv=ABUNDANCE, groups__csv=GROUPS)
    for names, wanted in (("order,genus", "order"), ("domain,class", "class"), ("phylum,genus", None)):
        put(folder, taxonomy__csv=f"id,{names}\nf1,A,B\nf2,A,C\n")
        found, (task,) = runner.plan(folder, modules.root)
        assert task.settings.get("rank") == wanted and not task.blocked
        assert any(f"改用 {wanted}" in x for x in found.notes) == bool(wanted)
    put(folder, soil__yaml="settings: {m: {rank: genus}}\n", taxonomy__csv="id,class,genus\nf1,A,B\nf2,A,C\n")
    assert runner.plan(folder, modules.root)[1][0].settings["rank"] == "genus"
    put(folder, taxonomy__csv="id,名称,备注\nf1,A,B\nf2,A,C\n")
    assert "看不出哪一列是哪个分类等级，有的列是 名称、备注" in read(folder).problems[0]


def test_advice_is_given_in_the_words_of_soil_yaml():
    said = report.in_soil_yaml
    assert said("p 值会偏小；请加 --set unit=采样 地 重跑。", "alpha_diversity") == (
        "p 值会偏小；请在 soil.yaml 里写“unit: 采样 地”再运行一次。"
    )
    # A module without a setting for the unit asks for a block: one column gets one name in soil.yaml
    assert said("加 --set block=core 重跑", "x", ["core"]) == "在 soil.yaml 里写“unit: core”再运行一次"
    assert said("加 --set block=pair 重跑", "x", ["core"]) == "在 soil.yaml 里写“block: pair”再运行一次"
    # What only concerns who runs a module by hand is left out, whatever the column is called
    alone = "加 --set block=地点（县） 重跑（单独运行的话，把 地点（县） 和分组写在一起），让它们先合并。"
    assert said(alone, "x", ["地点（县）"]) == "在 soil.yaml 里写“unit: 地点（县）”再运行一次，让它们先合并。"
    assert said("请加 --set permutations=900 重跑。", "cooccurrence_network") == (
        "请在 soil.yaml 里写“settings: {cooccurrence_network: {permutations: 900}}”再运行一次。"
    )
    assert said("换一个种子（--set seed=2），会有出入", "x") == (
        "换一个种子（在 soil.yaml 里写“settings: {x: {seed: 2}}”），会有出入"
    )
    assert (
        said("可以用 --set depth=N 提高深度", "x")
        == "可以在 soil.yaml 里写“settings: {x: {depth: N}}” 提高深度"
    )
    assert (
        'block: "a: b"' in said("加 --set block=a: b 重跑", "x") and said("没有建议。", "x") == "没有建议。"
    )


def test_a_workbook_with_all_tables_and_separate_soil_properties(tmp_path):
    book = openpyxl.Workbook()
    rows = {
        "丰度": [["OTU", "S1", "S2"], ["f1", 1, 2.0], ["f2", 3, 0]],
        "分组": [["样品编号", "处理"], ["S1", "甲"], ["S2", "乙"]],
        "环境因子": [["因子", "S2", "S1"], ["有机碳", 3.5, 2.5]],
        "分类": [["OTU", "Taxon"], ["f1", "d__Bacteria; p__Actinomycetota; g__"], ["f2", "Unassigned"]],
    }
    for name, lines in rows.items():
        sheet = book.create_sheet(name)
        for line in lines:
            sheet.append(line)
    (tmp_path / "d").mkdir()
    book.save(tmp_path / "d" / "数据.xlsx")
    found = read(tmp_path / "d")
    assert clean(found).loc["f1"].to_dict() == {"S1": "1", "S2": "2"}
    assert clean(found, "groups")["有机碳"].to_dict() == {"S1": "2.5", "S2": "3.5"}
    assert clean(found, "taxonomy")["phylum"].to_dict() == {"f1": "Actinomycetota", "f2": "NA"}


def test_taxonomy_inside_the_abundance_table_and_missing_rows(tmp_path):
    text = "# Constructed from biom file\n#OTU ID\tS-1\tS-2\tS-3\tS-4\ttaxonomy\nf1\t1\t2\t3\t4\tk__Bacteria; p__X\n"
    text += "f2\t5\t6\t7\t8\tk__Archaea; p__\n"
    folder = put(tmp_path / "d", table_otu__txt=text, groups__csv=GROUPS)
    found = read(folder)
    assert (clean(found).astype(float) == EXPECTED).all().all()
    assert clean(found, "taxonomy")["domain"].to_dict() == {"f1": "Bacteria", "f2": "Archaea"}
    put(folder, taxonomy__csv="id,phylum\nf1,X\n")
    assert "1 个特征在这里找不到，例如 f2" in read(folder).problems[0]


@pytest.mark.parametrize(
    "names", ["kingdom,phyla,genus", "Kingdom,Phylum,Genera", "domain,phylum,genus", "Rank1,Rank2,Rank6"]
)
def test_ranks_are_known_by_all_their_names_and_lose_their_prefixes(tmp_path, names):
    """A published table names the second rank 'phyla'; only the renamed columns used to lose their 'g__'."""
    text = f"id,{names}\nf1,k__Bacteria,p__Firmicutes,g__Bacillus\nf2,k__Bacteria,p__Chloroflexi,g__\n"
    found = read(put(tmp_path / "d", abundance__csv=ABUNDANCE, groups__csv=GROUPS, taxonomy__csv=text))
    assert not found.problems
    table = clean(found, "taxonomy")
    assert list(table.columns) == ["domain", "phylum", "genus"]
    assert list(table.loc["f1"]) == ["Bacteria", "Firmicutes", "Bacillus"]
    assert table.loc["f2", "genus"] == "NA" and any("等级前缀" in x for x in found.changes)


def test_ko_numbers_serve_both_inputs_and_dropped_samples_leave(tmp_path):
    folder = put(tmp_path / "d", counts__csv=ABUNDANCE.replace("f", "K0000"), groups__csv=GROUPS)
    put(folder, soil__yaml="drop_samples: [S-4]\n")
    found = read(folder)
    assert list(clean(found, "ko").columns) == ["S-1", "S-2", "S-3"] and len(found.tables["groups"]) == 3


def test_two_files_for_one_role_are_not_chosen_between(tmp_path):
    folder = put(tmp_path / "d", otu1__csv=ABUNDANCE, otu2__csv=ABUNDANCE, groups__csv=GROUPS)
    assert "有 2 张表都像“丰度表”" in read(folder).problems[0]
    put(folder, soil__yaml="files: {abundance: otu2.csv}\n")
    assert read(folder).found["abundance"] == "otu2.csv"


def test_names_match_only_when_there_is_one_way():
    match = intake.match_names
    assert match(["X1.A", "b 2"], ["1-A", "B2"]) == ({"X1.A": "1-A", "b 2": "B2"}, [])
    assert match(["S1-1"], ["S11"])[1] == ["S1-1"] and match(["S1"], ["S01"])[1] == ["S1"]
    assert match(["a-1", "a.1"], ["a_1"])[1] == ["a-1", "a.1"]


def test_run_keeps_going_reuses_and_forgets(tmp_path, modules, capsys):
    modules("good", settings="{block: {default: '', zh: 区组, en: b}}")
    modules("bad", body="raise SystemExit('bad: 第 3 行 <坏了>')")
    modules("silent", body="")
    modules("few", body=UNSUITED)
    modules("tree", inputs="tree: {required: true, zh: 系统发育树, en: t}")
    broken = modules("broken")
    (broken / "module.yaml").write_text("name: broken\n")
    folder = put(tmp_path / "d", abundance__csv=ABUNDANCE, groups__csv=GROUPS)
    arguments = ["run", str(folder), "--modules", str(modules.root)]
    assert soil.main(arguments) == 2
    results = folder / intake.RESULTS
    state = runner.read_state(results)["modules"]
    assert {k: v["status"] for k, v in state.items()} == {
        "good": "done",
        "few": "done",
        "bad": "failed",
        "silent": "failed",
        "tree": "blocked",
        "broken": "blocked",
    }
    assert state["good"]["settings"] == {"block": "plot"}
    page = (results / report.NAME).read_text(encoding="utf-8")
    for text in (
        "总和 36 &lt;b&gt;",
        "说明不了因果",
        "每组至少要 5 个样品",
        "第 3 行 &lt;坏了&gt;",
        "系统发育树",
    ):
        assert text in page
    assert "http" not in page

    ran = modules.log.read_text().split()
    soil.main(arguments)
    again = modules.log.read_text().split()[len(ran) :]
    assert sorted(again) == ["bad", "silent"]  # finished ones are reused, failed ones are tried again
    run = modules.root / "few/run.py"
    run.write_text(run.read_text() + "# changed\n")
    put(folder, soil__yaml="skip: [bad, silent]\nblock: 无\n")
    assert soil.main(arguments) == 0
    assert sorted(modules.log.read_text().split()[len(ran) + 2 :]) == ["few", "good"]
    put(folder, abundance__csv=ABUNDANCE.replace("7,8", "7,9"))
    assert soil.main(["report", str(folder)]) == 0
    assert "表格在分析之后改过" in (results / report.NAME).read_text(encoding="utf-8")
    put(folder, soil__yaml="skip: [good]\n")
    soil.main(arguments)
    assert not (results / "modules/good").exists()


def test_a_stopped_module_and_a_wrong_setting(tmp_path, modules, capsys):
    modules("slow", body="import time; time.sleep(30)")
    folder = put(tmp_path / "d", abundance__csv=ABUNDANCE, groups__csv=GROUPS)
    soil.main(["run", str(folder), "--modules", str(modules.root), "--minutes", "0.03"])
    assert "没有跑完" in runner.read_state(folder / intake.RESULTS)["modules"]["slow"]["error"]
    put(folder, soil__yaml="settings: {slow: {tpo: 3}}\n")
    assert soil.main(["check", str(folder), "--modules", str(modules.root)]) == 1
    assert "没有参数 tpo" in capsys.readouterr().out


def test_the_report_only_quotes_the_records(tmp_path):
    """Every sentence of a module's part of the page is in its summary.json, word for word."""
    folder = tmp_path / "d"
    folder.mkdir()
    for name in ("abundance", "groups", "taxonomy"):
        (folder / f"{name}.tsv").write_bytes((ROOT / f"example/{name}.tsv").read_bytes())
    assert soil.main(["run", str(folder)]) in (0, 2)
    results = folder / intake.RESULTS
    page = (results / report.NAME).read_text(encoding="utf-8")
    record = json.loads((results / "modules/composition/summary.json").read_text(encoding="utf-8"))
    part = re.search(r'<section class="card" id="composition">(.*?)</section>', page, re.S).group(1)
    items = re.findall(r"<li>([^<]+)</li>", part)
    said = [f["text"]["zh"] for f in record["findings"]] + [v["zh"] for v in record["limits"]]
    above = page.split("主要发现")[0]  # what several analyses say, or which samples were used, is said there
    assert items == [text for text in said if text not in above]
    assert [text for text in items if text in said[: len(record["findings"])]]
    # Every analysis has a paragraph of its own among the methods, in both languages
    count = len([m for m in runner.read_state(results)["modules"].values() if m["status"] == "done"])
    done = [json.loads(p.read_text(encoding="utf-8")) for p in (results / "modules").glob("*/summary.json")]
    done = [record for record in done if record["state"] == "completed"]
    assert len(done) <= count
    paragraphs = re.findall(r"<p><b>[^<]+</b>([^<]+)</p>", page.split("方法（改一改")[1])
    for record in done:
        for language in ("zh", "en"):
            assert report.e(record["method"][language].strip()) in paragraphs


def test_a_reminder_many_analyses_share_is_said_once_and_their_own_limits_are_seen(tmp_path):
    """Eight analyses warned of the same repeated samples: the first page said it eight times and nothing else."""
    plain = "plot 列里有重复取样；请加 --set block=plot 重跑。"
    fuller = "plot 列里有重复取样：p1（3 个）、p2（2 个）；请加 --set block=plot 重跑。确实独立的可以不管。"
    merged = "已把 88 个样品合并成 51 个（reads 相加{}），以合并后的样品为单位。"
    reason = "同一个 plot 的样品取自同一块地，所以一块地只算一个。"
    limits = {
        "one": [plain, "一的局限。"],
        "two": [fuller, {"zh": merged.format(""), "about": "samples"}, "二的局限。"],
        "three": [
            {"zh": reason + merged.format("，环境因子取平均"), "about": "samples"},
            {"zh": "这项分析把几个样品全部加在一起。", "about": "samples"},
            "三的局限。",
            "三的第二条。",
        ],
    }
    entries = {}
    for name, given in limits.items():
        folder = tmp_path / intake.RESULTS / "modules" / name
        folder.mkdir(parents=True)
        same = {"zh": "同", "en": "same"}
        community.write_summary(
            folder / "summary.json",
            module=name,
            question=same,
            method=same,
            findings=[{"text": {"zh": f"{name} 的结论。", "en": "x"}, "values": {}}],
            limits=[{"en": "x", **(text if isinstance(text, dict) else {"zh": text})} for text in given],
        )
        entries[name] = {"status": "done", "title": f"分析 {name}", "question": "问", "tools": []}
    state = {"modules": entries, "finished": "", "guesses": [], "found": {}, "changes": [], "notes": []}
    page = report.build(tmp_path, state).read_text(encoding="utf-8")
    first, rest = page.split("每项分析的全部结果")
    told = "p1（3 个）、p2（2 个）；请在 soil.yaml 里写“block: plot”再运行一次。确实独立的可以不管。（分析 one、分析 two都有这一条）"
    assert first.count("重复取样") == 1 and told in first
    # the same but for the brackets and the reason: once, with the data, as is what one analysis did alone
    assert first.count("已把 88 个样品") == first.count("，环境因子取平均") == 1
    data = first.split('id="samples"')[1].split("</ul>")[0]
    assert (
        reason in data
        and "分析 two、分析 three：" in data
        and "分析 three：这项分析把几个样品全部加在一起。" in data
    )
    assert re.findall(r'<p class="limit">局限：(.*?)</p>', first) == [
        "一的局限。",
        "二的局限。",
        "三的局限。",
    ]
    # Below, an analysis has only what is its own, and says that there is more above; the methods name the samples
    sections, below = rest.split("方法（改一改")
    assert "重复取样" not in rest and "已把 88 个样品" not in sections and below.count("已把 88 个样品") == 1
    assert sections.count('href="#common"') == 2 and sections.count('href="#samples"') == 2
    assert "三的第二条。" in sections
    # What the program has already asked for, above everything, is not asked for a second time
    page = report.build(tmp_path, state | {"guesses": ["每个样品都当作独立的，请写“block: plot”。"]})
    first, rest = page.read_text(encoding="utf-8").split("每项分析的全部结果")
    assert first.count("block: plot") == 1 and first.count("已把 88 个样品") == 1
    assert "一的局限。" in first and "重复取样" not in rest


def test_a_table_is_only_turned_round_when_most_of_it_says_so(tmp_path):
    """Two features that happen to be named like samples must not turn the table round."""
    rows = "id,run_1,run_2,run_3,run_4\nS-1,1,2,3,4\nS-2,5,6,7,8\nf3,9,10,11,12\nf4,1,1,1,1\nf5,2,2,2,2\n"
    found = read(put(tmp_path / "d", abundance__csv=rows, groups__csv=GROUPS))
    assert not any("每列一个样品" in c for c in found.changes)
    said = " ".join(found.problems)
    assert "run_1" in said and "没有一个样品名和分组表对得上" in said  # the columns are what to mend
    # A table that really is the wrong way round is still turned
    turned = "id,f1,f2\nS-1,1,5\nS-2,2,6\nS-3,3,7\nS-4,4,8\n"
    found = read(put(tmp_path / "e", abundance__csv=turned, groups__csv=GROUPS))
    assert not found.problems and any("每列一个样品" in c for c in found.changes)
    # Three samples, three features, and the names only match down: still turned
    small = "id,f1,f2,f3\nS-1,1,5,2\nS-2,2,6,3\nS-3,3,7,4\n"
    found = read(put(tmp_path / "f", abundance__csv=small, groups__csv=GROUPS))
    assert any("每列一个样品" in c for c in found.changes)


def test_every_shared_helper_counts_as_the_code_of_a_module(tmp_path, modules):
    """A module reads community/: a change there must make it run again, whichever file it is in."""
    folder = modules("one")
    probe = ROOT / "community/_probe_of_the_review.py"
    probe.write_text("VALUE = 1\n")
    try:
        before = runner.code_files(folder)
        assert probe in before
        key = runner.digest(before)
        probe.write_text("VALUE = 2\n")
        assert runner.digest(runner.code_files(folder)) != key
    finally:
        probe.unlink()


def test_a_copied_module_folder_is_refused_before_it_can_hide_the_original(tmp_path, modules, capsys):
    """Copying a module folder and forgetting the name inside makes two analyses with one title."""
    modules("one")
    copy = modules("two")
    text = (copy / "module.yaml").read_text().replace("name: two", "name: one")
    (copy / "module.yaml").write_text(text)
    folder = put(tmp_path / "p", abundance__csv=ABUNDANCE, groups__csv=GROUPS)
    assert soil.main(["run", str(folder), "--modules", str(modules.root)]) == 0
    said = capsys.readouterr().out
    assert "name 是 one，但文件夹叫 two" in said
    state = runner.read_state(folder / intake.RESULTS)
    assert state["modules"]["one"]["status"] == "done" and state["modules"]["two"]["status"] == "blocked"
    assert (folder / intake.RESULTS / "modules/one/summary.json").is_file()


def test_one_group_still_gets_a_description(tmp_path, modules, capsys):
    """A survey with no treatments: every sample is 'forest'. Describing it is still possible."""
    modules("one")
    groups = "sample,land_use,pH\nS-1,forest,6.1\nS-2,forest,6.2\nS-3,forest,6.3\nS-4,forest,6.4\n"
    folder = put(tmp_path / "p", abundance__csv=ABUNDANCE, groups__csv=groups)
    assert soil.main(["run", str(folder), "--modules", str(modules.root)]) == 0
    said = capsys.readouterr().out
    assert "用“land_use”这一列分组" in said and "只有一个组，不能做组间比较" in said
    state = runner.read_state(folder / intake.RESULTS)
    assert state["modules"]["one"]["status"] == "done"
    assert state["roles"]["group"] == "land_use"
