"""What the samples are independent of, and which comparisons that allows.

- independent_samples: the tables a module goes on with, and what the reader has to know about the design;
- chosen_by_group: whether features were left out by looking at the groups that are to be compared;
- copies, without_copies: samples whose numbers are the same throughout, one sample entered twice;
- equally_many: as many samples from every plot, before they are merged;
- merge_replicates: repeated cores or repeated sequencing of one plot become one sample;
- one_per_block: the samples of one group in one block become one sample too;
- block_kind: whether a block column crosses the groups, or names the plots themselves;
- Relabelings: every way to hand the group labels round that the design allows, and the smallest p value
  they can give, so that a design too small to reach 0.05 is called that, not "no difference";
- group_sums: the sum of squares between groups, after blocks, for one number per sample or a distance matrix.
"""

from __future__ import annotations

import itertools
import math
import re
from dataclasses import dataclass
from typing import Iterator, Sequence

import numpy as np
import pandas as pd

import community as c
from community.text import both, names, on_samples, quoted

NONE, CROSSED, NESTED = "none", "crossed", "nested"
FEW = 5  # independent samples of a group: what is found in fewer is a hint, and the reader is told so
# Words in the header of a column that names where samples were taken
PLACES = set(
    "plot plots block blocks site sites field fields farm farms quadrat location station pit".split()
)
PLACES_ZH = re.compile("样地|地块|小区|区组|地点|样点|采样点|样方|剖面")
# and of one that names what was done to them
TREATMENTS = set("treatment treatments treat trt group groups grouping regime".split())
TREATMENTS_ZH = re.compile("处理|分组|组别")


@dataclass
class Samples:
    """``block`` is None unless it crosses the groups; ``notes`` belong under the limits of the summary."""

    abundance: pd.DataFrame
    groups: pd.DataFrame
    labels: pd.Series
    block: pd.Series | None
    notes: list[dict[str, str]]


def independent_samples(
    abundance: pd.DataFrame,
    groups: pd.DataFrame,
    group: str,
    block: str | None = None,
    unit: str | None = None,
    counts: bool = True,
    strict: bool = False,
) -> Samples:
    """Merge repeats of one plot, keep a block only if it is one, and say what the groups table gives away.

    ``unit`` names the column that tells which samples repeat each other. A ``block`` whose every value occurs
    in one group only is such a column too, whatever it was called, and is treated as one. Where a unit is a
    place, and some places hold samples of several groups, only those of one group repeat each other.

    With ``strict`` the samples of one group in one block count as one, unless ``unit`` says which of them are
    plots of their own. Mostly they are cores of the one plot a treatment has in a block. Tested as plots, such
    cores gave a false difference in 30 to 81 of 100 simulated experiments, and one sample per plot in 4 to 6
    (modules/beta_diversity/tests/simulated_designs.py).
    """
    notes, columns = [], [name for name in (group, block, unit) if name is not None]
    for name in columns:
        c.group_labels(groups, name)
    if group in (block, unit):
        raise c.TableError(f"{group!r} is the grouping column; block and unit have to be other columns")
    abundance, groups = without_copies(abundance, groups, columns, notes)
    labels = groups[group]
    if counts and (least := chosen_by_group(abundance, labels)):
        notes.append(
            both(
                f"这张表像是按 {group} 筛过的：每个特征都至少在某一组的 {least} 个样品里出现；照 reads 数推算，只差一个样品的"
                "特征应该还有不少，表里却一个也没有。这样筛会凭空造出组间差别，只看有没有的比较（例如 Jaccard 距离、特有类群）"
                "最严重。请换成没有筛过的表重跑；要去掉少见的特征，就按它在全部样品里出现几次来筛，不看是哪一组。",
                f"The table looks chosen by {group}: every feature occurs in at least {least} samples of some group, "
                "while judging by the reads there should be many that miss this by one sample. Such a choice makes "
                "differences between groups that do not exist, above all where only presence counts (Jaccard distances, "
                "unique features). Use the table from before; to leave out rare features, count the samples they "
                "occur in regardless of the group.",
            )
        )
    cells = None if block is None else c.group_labels(groups, block)
    kind = block_kind(labels, cells)
    if kind == NESTED and unit is None:
        unit = block
        notes.append(
            on_samples(
                f"{quoted(block)} 列的每个取值只出现在一个组里，所以它不是区组，而是同一块地的重复取样。",
                f"Every value of {quoted(block, zh=False)} occurs in one group only, so it names plots sampled repeatedly, "
                "not blocks.",
            )
        )
    elif kind == NONE and block is not None:
        notes.append(
            both(
                f"{quoted(block)} 列的每个取值只有一个样品，不能当区组，检验没有用它。",
                f"Every value of {quoted(block, zh=False)} has a single sample; it cannot serve as a block and was not used.",
            )
        )
    if kind != CROSSED:
        block = None
    if unit is not None:
        sheet, name, plots = groups, unit, c.group_labels(groups, unit)
        shared = block_kind(labels, plots) == CROSSED and seldom_shared(groups, unit, group)
        if shared:
            name = f"{unit} {group}"
            sheet = groups.assign(**{name: [f"{u} {g}" for u, g in zip(plots, labels)]})
        too, too_en = (f"、{quoted(group)} 也相同", f" and {quoted(group, zh=False)}") if shared else ("", "")
        plot = same_place(
            f"{quoted(unit)} 列相同{too}的样品", f"Samples with the same {quoted(unit, zh=False)}{too_en}"
        )
        kept = equally_many(abundance, sheet[name], labels, notes, plot, counts)
        same = [group] if block is None else [group, block]
        abundance, sheet = merge_replicates(abundance[kept], sheet.loc[kept], name, same, counts)
        groups = sheet[groups.columns]
        labels = groups[group]
        say_merged(notes, plot, len(kept), abundance.shape[1], counts)
    if strict and block is not None and unit is None:
        data = one_per_block(Samples(abundance, groups, labels, groups[block], notes), group, block, counts)
        abundance, groups, labels, notes = data.abundance, data.groups, data.labels, data.notes
    if block is not None:
        kinds = groups[group].groupby(groups[block].to_numpy(), sort=False).nunique()
        alone = [name for name, count in kinds.items() if count < 2]
        if alone:
            notes.append(
                both(
                    f"区组 {names(alone)} 里只有一个组的样品，区组内没有可比的对象，这些样品对组间比较没有贡献。",
                    f"Blocks with samples of one group only add nothing to the comparison: {names(alone, zh=False)}.",
                )
            )
    twins = [name for name in same_split(groups, group) if name != unit]
    if twins:
        notes.append(
            both(
                f"{names(twins)} 列和分组完全重合。如果它是批次、地点或采样时间，组间的差异也可能来自它，"
                "这份数据分不开。",
                f"{names(twins, zh=False)} splits the samples exactly as the groups do. If it is a batch, a site "
                "or a date, a difference between groups may as well come from it; these data cannot tell.",
            )
        )
    if unit is None:
        notes += undeclared_repeats(groups, group, "unit", crossed=block is None)
    if block is None and unit is None:
        named = possible_repeats(groups, group, crossed=True)
        for name in [name for name in possible_blocks(groups, group) if name not in named]:
            notes.append(
                both(
                    f"{name} 列的每个取值在两个以上的组里都有。如果它是区组或地点，加 --set block={name} "
                    "重跑，比较会更准。",
                    f"Every value of {name} occurs in more than one group. If it is a block or a site, "
                    f"--set block={name} makes the comparison more precise.",
                )
            )
    return Samples(abundance, groups, labels, None if block is None else groups[block], notes)


def chosen_by_group(counts: pd.DataFrame, labels: pd.Series, shuffles: int = 20) -> int | None:
    """k, if only features that occur in at least k samples of some group were left in the table.

    A choice like that favours features that chance put into one group. It shows by what is missing: next to a
    feature that just reaches k samples in one group there have to be others, as common, that got to k - 1. The
    reads tell how many. None at all where ten are expected is no accident. Only features count that a choice
    by the total number of samples would have left in, and the table must lose features if samples change groups.
    The same goes for a table in which features were set to 0 in every group where they reached less than k.
    """
    reads = counts.to_numpy(float)
    reads = reads[(reads > 0).any(axis=1)]
    codes, kinds = pd.factorize(labels)
    if len(reads) < 10 or len(kinds) < 2:
        return None
    occurs, member = reads > 0, np.eye(len(kinds))[codes]
    size, found, total = member.sum(axis=0), occurs @ member, occurs.sum(axis=1)
    absent = np.exp(-(reads @ member) / size)  # chance not to find it in a sample of this group; at least
    spare = (total > total.min())[:, None]

    def expected(least, cells):  # features in one sample less, by those that are in ``least``
        ratio = least / np.maximum(size - least + 1, 1) * absent / np.maximum(1 - absent, 1e-12)
        return ratio[cells].sum()

    most = found.max(axis=1, keepdims=True)
    just = (found == most.min()) & (most == most.min())
    just &= just.sum(axis=1, keepdims=True) == 1  # in one group: with one sample less there, in none
    for least, cells, lost in (
        (most.min(), just, lambda other, k: (other.max(axis=1) < k).sum()),
        (
            found[found > 0].min(),
            found == found[found > 0].min(),
            lambda other, k: ((0 < other) & (other < k)).sum(),
        ),
    ):
        if least >= 2 and expected(least, cells & spare) >= 10:
            rng = np.random.default_rng(1)
            others = [lost(occurs @ member[rng.permutation(len(codes))], least) for _ in range(shuffles)]
            if np.mean(others) >= 10:
                return int(least)
    return None


def one_per_block(data: Samples, group: str, block: str | None, counts: bool = True) -> Samples:
    """One sample for every group in every block, for a module that would rather miss something than count
    several samples of one field as so many fields."""
    if data.block is None:
        return data
    cells = pd.Series([f"{b} {g}" for b, g in zip(data.block, data.labels)], data.labels.index)
    if cells.is_unique:
        return data
    name, notes = f"{block} {group}", list(data.notes)
    kept = equally_many(data.abundance, cells, data.labels, notes, in_one_block(block), counts)
    sheet = data.groups.assign(**{name: cells}).loc[kept]
    abundance, sheet = merge_replicates(data.abundance[kept], sheet, name, [group, block], counts)
    merged, merged_en = how_merged(len(kept), abundance.shape[1], counts)
    shown, shown_en = quoted(block), quoted(block, zh=False)
    note = on_samples(
        f"同一个 {shown} 里同一组的样品多半是同一块地的几个土芯，算一个{merged}，只在 {shown} 内比较。如果它们来自几块互不相干的地，请在分组表里加一列"
        "写明每个样品是哪块地，加 --set unit=列名 重跑，就会分开算。",
        f"Samples of one group in one {shown_en} are mostly cores of one plot and count as one{merged_en}, compared "
        f"within {shown_en}. If they "
        "are plots of their own, name the plot of every sample in a column and run again with --set unit=COLUMN.",
    )
    groups = sheet.drop(columns=name)
    return Samples(abundance, groups, groups[group], groups[block], [*notes, note])


def how_merged(before: int, after: int, counts: bool) -> tuple[str, str]:
    """How many samples became how many, to end a sentence with; nothing if every plot had a single one left."""
    if after == before:
        return "", ""
    return (
        f"：{before} 个样品合并成 {after} 个（{'reads 相加' if counts else '取平均'}）",
        f": {before} samples were merged into {after} ({'reads added' if counts else 'averaged'})",
    )


# How the reason ends that a note on the samples begins with
ONCE = {"zh": "所以一块地只算一个。", "en": "so a plot counts once."}


def same_place(which: str, which_en: str) -> tuple[str, str]:
    """Why several samples count as one, to begin a note with."""
    return (
        f"{which}取自同一块地，彼此相似，不是几个独立的重复，{ONCE['zh']}",
        f"{which_en} come from one plot. They resemble each other and are no replicates of their own, {ONCE['en']}",
    )


def say_merged(
    notes: list, plot: tuple[str, str], before: int, after: int, counts: bool, more=("", "")
) -> None:
    """Tell that samples of one ``plot`` became one, with the reason unless ``equally_many`` has given it."""
    if after == before:
        return
    told = any(note["zh"].startswith(plot[0]) for note in notes)
    reason, reason_en = ("", "") if told else (plot[0], f"{plot[1]} ")
    how, how_en = ("reads 相加", "reads added") if counts else ("取平均", "averaged")
    notes.append(
        on_samples(
            f"{reason}已把 {before} 个样品合并成 {after} 个（{how}{more[0]}），检验以合并后的样品为单位。",
            f"{reason_en}{before} samples were merged into {after} ({how_en}{more[1]}), and every test counts those.",
        )
    )


def in_one_block(block: str) -> tuple[str, str]:
    shown, shown_en = quoted(block), quoted(block, zh=False)
    return same_place(f"同一个 {shown} 里同一组的样品多半", f"Samples of one group in one {shown_en} mostly")


def equally_many(
    table: pd.DataFrame,
    plots: pd.Series,
    labels: pd.Series | None,
    notes: list,
    plot: tuple[str, str],
    counts: bool = True,
) -> pd.Index:
    """The samples to merge: equally many from every plot, as far as there are, those with the most reads.

    At the same number of reads several samples put together hold more kinds than one: in published soils two
    from one place 1.14 times as many. Where one group has one core per plot and the other three, communities
    that are alike then differ in richness in 76 of 100 simulated experiments and in composition in 44; with
    equal numbers in 3 and 5 (the third design of tests/test_false_findings.py). ``plots`` names the plot of
    every sample, and ``plot`` says for ``notes`` what makes samples one plot (Chinese, English). The number
    taken is the largest that nine plots in ten of every group have.
    """
    size = plots.groupby(plots.to_numpy(), sort=False).size()
    if size.nunique() == 1:
        return plots.index
    group = pd.Series("", size.index)
    if labels is not None:
        group = labels[plots.index].groupby(plots.to_numpy(), sort=False).first()
    number = int(min(np.sort(sizes)[len(sizes) // 10] for _, sizes in size.groupby(group)))
    reads = table[plots.index].sum() if counts else pd.Series(0, plots.index)
    ranked = plots[reads.sort_values(ascending=False, kind="stable").index]
    kept = plots.index[(ranked.groupby(ranked.to_numpy()).cumcount() < number)[plots.index]]
    short, few, many = int((size < number).sum()), size.min(), size.max()
    said = f"{plot[0]}各块地的样品数不一样（{few} 到 {many} 个）；几个样品合在一起，测到的种类天然就多，全部合并也会造出假差别"
    said_en = f"{plot[1]} The plots have unequal numbers of samples ({few} to {many}), and several samples put together "
    said_en += "hold more kinds than one, so that adding all of them up would make false differences too"
    if len(kept) < len(plots):
        said += f"，所以每块地只用{' reads 最多的' if counts else ''} {number} 个：{len(plots)} 个样品用了 {len(kept)} 个"
        said_en += f"; so {number} of every plot{', those with the most reads,' if counts else ''} were taken, {len(kept)} "
        said_en += f"of {len(plots)} samples"
    if short:
        said += f"。有 {short} 块地不到 {number} 个，它们的种类会显得少一点"
        said_en += f". {short} plots have fewer and look a little poorer"
    notes.append(on_samples(f"{said}。", f"{said_en}."))
    return kept


def copies(abundance: pd.DataFrame) -> list[list[str]]:
    """Sets of samples that agree in every number. Two sequenced samples never do; ten features are asked
    for, so that a small table does not match by chance."""
    values = abundance.to_numpy()
    same: dict[bytes, list[str]] = {}
    for name, cells in zip(abundance.columns, values.T):
        if (cells > 0).sum() >= 10:
            same.setdefault(np.ascontiguousarray(cells).tobytes(), []).append(name)
    return [members for members in same.values() if len(members) > 1]


def without_copies(
    abundance: pd.DataFrame, groups: pd.DataFrame, columns: Sequence[str], notes: list
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The tables with every sample once, named in ``notes``. Copies must agree in ``columns`` of the groups."""
    drop = []
    for same in copies(abundance):
        for column in columns:
            if groups.loc[same, column].nunique() > 1:
                raise c.TableError(
                    f"samples {', '.join(same)} have exactly the same numbers but differ in {column!r}: one "
                    "sample was entered twice; correct the abundance table"
                )
        drop += same[1:]
        notes.append(
            both(
                f"{names(same)} 的数据一模一样，是同一份数据重复录入，只算一个样品（留下 {quoted(same[0])}）。",
                f"{names(same, zh=False)} have exactly the same numbers: one sample entered more than once. Only "
                f"{quoted(same[0], zh=False)} was kept.",
            )
        )
    return abundance.drop(columns=drop), groups.drop(index=drop)


def merge_replicates(
    abundance: pd.DataFrame, groups: pd.DataFrame, column: str, same: Sequence[str], counts: bool = True
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Samples sharing a value of ``column`` become one sample, named by that value.

    Reads are added (``counts``) or shares averaged. The columns in ``same`` (grouping, block) must agree
    within a unit. Other columns of the groups table: numbers are averaged, text that differs is joined.
    Where every value has one sample they keep the names under which their tubes can be found.
    """
    units = c.group_labels(groups, column)
    if units.is_unique:
        return abundance, groups
    for name in same:
        kinds = c.group_labels(groups, name).groupby(units.to_numpy(), sort=False).unique()
        for unit, values in kinds.items():
            if len(values) > 1:
                raise c.TableError(
                    f"groups column {column!r}: {unit!r} has samples of more than one {name} "
                    f"({', '.join(values)}). Give every plot its own name; a name that comes back in each "
                    "group is a block, not a repeated sample"
                )
    order = list(dict.fromkeys(units))
    joined = abundance.T.groupby(units.to_numpy(), sort=False)
    merged = (joined.sum() if counts else joined.mean()).T[order]
    merged.index.name = abundance.index.name
    rows = {}
    for unit in order:
        rows[unit] = {name: _one_value(groups.loc[units == unit, name]) for name in groups.columns}
    return merged, pd.DataFrame.from_dict(rows, orient="index", columns=groups.columns).rename_axis("sample")


def _one_value(cells: pd.Series) -> str:
    values = list(dict.fromkeys(cells))
    if len(values) == 1:
        return values[0]
    known = [v for v in values if v not in c.MISSING]
    number = pd.to_numeric(cells[~cells.isin(c.MISSING)], errors="coerce")
    if len(number) and number.notna().all():
        return repr(float(number.mean()))
    return " / ".join(known)


def block_kind(labels: pd.Series, block: pd.Series | None) -> str:
    """``crossed``: a block holds several groups, so groups can be compared inside it. ``nested``: every
    block holds one group and several samples, so the block is the plot and its samples are repeats of it.
    ``none``: no block column, or one that gives every sample its own name."""
    if block is None:
        return NONE
    table = pd.crosstab(block.to_numpy(), labels.to_numpy())
    if ((table > 0).sum(axis=1) > 1).any():
        return CROSSED
    return NESTED if (table.sum(axis=1) > 1).any() else NONE


def seldom_shared(groups: pd.DataFrame, name: str, column: str) -> bool:
    """Do fewer than half of the values of ``name`` hold samples of several groups? Such places are no blocks:
    compared inside them, the groups would lose every sample of the other places."""
    return bool((groups[column].groupby(groups[name].to_numpy()).nunique() > 1).mean() < 0.5)


def joined_by_hand(groups: pd.DataFrame, name: str, column: str) -> tuple[str, str]:
    """What a module that has only a block needs for a place that seldom holds several groups, in brackets.

    The app joins place and group by itself, and its report leaves out brackets that begin like these.
    """
    if block_kind(groups[column], groups[name]) != CROSSED or not seldom_shared(groups, name, column):
        return "", ""
    return (
        f"（单独运行这个模块的话，先加一列把 {name} 和分组写在一起，拿那一列当 block；不然只有同时有几个组的 {name} 参加比较）",
        f" (first join {name} and the group in a column of its own and name that one, or only those that hold "
        "several groups are compared)",
    )


def same_split(groups: pd.DataFrame, column: str) -> list[str]:
    """Other columns that split the samples exactly as ``column`` does: the two cannot be told apart."""
    wanted = pd.factorize(groups[column])[0]
    return [
        name
        for name in groups.columns
        if name != column and np.array_equal(pd.factorize(groups[name])[0], wanted)
    ]


def _codes(cells: pd.Series) -> bool:
    """Could these cells name plots or blocks? Text and whole numbers can, measurements cannot."""
    number = pd.to_numeric(cells, errors="coerce")
    measured = number.notna().all() and (number != np.floor(number)).any()
    return not (cells.isin(c.MISSING).any() or measured)


def names_a_place(column: str) -> bool:
    """Does the header of a column say that it names plots, sites or the like?"""
    return bool(PLACES & set(re.split(r"[\W_\d]+", str(column).lower())) or PLACES_ZH.search(str(column)))


def names_a_treatment(column: str) -> bool:
    """Does it say that it names what was done to the samples? No plot, however evenly it divides a group."""
    words = set(re.split(r"[\W_\d]+", str(column).lower()))
    return bool(TREATMENTS & words or TREATMENTS_ZH.search(str(column)))


def _numbers_of_plots(name: str, cells: pd.Series) -> bool:
    """Text, plots counted from 0 or 1, or anything under a header like 'plot'; not 1200 mm of rain."""
    number = pd.to_numeric(cells, errors="coerce")
    return names_a_place(name) or number.isna().any() or number.between(0, len(cells)).all()


def possible_repeats(groups: pd.DataFrame, column: str, crossed: bool = False) -> list[str]:
    """Columns that perhaps name plots, sites or specimens sampled more than once, the likeliest first.

    Every value lies in one group only, or most values of a column whose header names places. With ``crossed``
    also places that hold several groups: a column whose header says so, or one with all groups in every value
    and several samples of each. What merely sorts the samples into kinds (texture, biome) is spread over the
    groups unevenly or has few values for many samples; merging samples by it would ruin the analysis, so it is
    not named. Nor is a column of treatments: warmed and clipped, warmed only, clipped only, neither lie in the
    groups warmed and not warmed as plots would. Of several columns that divide the samples in the same way one
    is enough.
    """
    found, seen = [], set()
    others = [name for name in groups.columns if name != column and not names_a_treatment(name)]
    for name in sorted(others, key=lambda n: not names_a_place(n)):
        cells = groups[name]
        if not (_codes(cells) and _numbers_of_plots(name, cells)):
            continue
        kind = block_kind(groups[column], cells)
        if kind == CROSSED:
            table = pd.crosstab(cells.to_numpy(), groups[column].to_numpy()).to_numpy()
            even = (table > 0).all() and len(table) > np.median(table) > 1
            place = names_a_place(name) and table.max() > 1
            likely = place and seldom_shared(groups, name, column) or crossed and (even or place)
        else:
            likely = kind == NESTED and cells.nunique() > groups[column].nunique()
        division = tuple(pd.factorize(cells)[0])
        if likely and division not in seen:
            seen.add(division)
            found.append(name)
    return found


def undeclared_repeats(
    groups: pd.DataFrame,
    group: str,
    setting: str,
    harm: tuple[str, str] = ("现在的 p 值会偏小", "the p values here are too small"),
    crossed: bool = True,
    paired: bool = True,
) -> list[dict[str, str]]:
    """A note for every column that seems to name plots sampled repeatedly; ``setting`` is where to declare it.

    A place where the groups meet (left out without ``crossed``) can only be declared as the block. ``paired``
    says that the module compares groups inside a block, and does not merely merge the samples of one group.
    """
    notes, inside = [], possible_repeats(groups, group)
    for name in possible_repeats(groups, group, crossed):
        where = setting if name in inside else "block"
        if block_kind(groups[group], groups[name]) == NESTED:
            zh = f"{name} 列里同一个取值有多个样品，而且只在一个组里出现。如果它们是同一块地的重复取样，"
            en = f"Several samples share a value of {name}, each value in one group only. If these are repeats of one "
            en += "plot they"
        else:
            zh = f"{name} 列里同一个取值在同一个组里有多个样品。如果它们是在同一个地方取的，"
            en = f"Several samples of one group share a value of {name}. If these come from one place they"
        more, more_en = joined_by_hand(groups, name, group) if where == "block" and paired else ("", "")
        notes.append(
            both(
                f"{zh}就不是独立样品，{harm[0]}；请加 --set {where}={name} 重跑{more}。",
                f"{en} are not independent and {harm[1]}: run again with --set {where}={name}{more_en}.",
            )
        )
    return notes


def possible_blocks(groups: pd.DataFrame, column: str) -> list[str]:
    """Columns whose every value occurs in several groups: perhaps blocks or sites.

    A column with one value in every group is a part of the treatment (warmed or not, of the groups warmed,
    clipped, both, neither): groups that differ in it never meet inside one of its values.
    """
    found = []
    for name in groups.columns:
        if name != column and _codes(groups[name]) and groups[name].nunique() > 1:
            across = groups[column].groupby(groups[name].to_numpy()).nunique() > 1
            if across.all() and (groups[name].groupby(groups[column].to_numpy()).nunique() > 1).any():
                found.append(name)
    return found


class Relabelings:
    """The group labels as given (row 0 of ``codes``) and every other allocation the design allows.

    Labels move only inside a block. When there are no more than ``limit`` allocations all of them are used
    and the p value is exact; otherwise ``limit`` random ones are drawn.
    """

    def __init__(self, labels: pd.Series, block: pd.Series | None = None, limit: int = 9999, seed: int = 1):
        self.names = list(dict.fromkeys(labels))
        lookup = {name: i for i, name in enumerate(self.names)}
        observed = np.array([lookup[name] for name in labels])
        self.blocks = np.zeros(len(observed), int) if block is None else pd.factorize(block)[0]
        members = [np.flatnonzero(self.blocks == b) for b in range(self.blocks.max() + 1)]
        self.table = np.array([np.bincount(observed[m], minlength=len(self.names)) for m in members])
        self.total = math.prod(_arrangements(row) for row in self.table)
        self.exact = self.total <= limit + 1
        if self.exact:
            choices = [list(_spread(row)) for row in self.table]
            codes = np.empty((self.total, len(observed)), int)
            for i, parts in enumerate(itertools.product(*choices)):
                for m, part in zip(members, parts):
                    codes[i, m] = part
            first = int(np.flatnonzero((codes == observed).all(axis=1))[0])
            codes[[0, first]] = codes[[first, 0]]
        else:
            rng = np.random.default_rng(seed)
            codes = np.repeat(observed[None], limit + 1, axis=0)
            for m in members:
                if len(m) > 1:
                    codes[1:, m] = rng.permuted(codes[1:, m], axis=1)
        self.codes = codes

    @property
    def smallest_p(self) -> float:
        """The p value of the strongest possible result, for a statistic that ignores the groups' names."""
        return max(_smallest_p(self.table), 0.0 if self.exact else 1 / len(self.codes))

    @property
    def more_orders_help(self) -> bool:
        """Is it the number of random orders, and not the number of samples, that limits the p value?"""
        return not self.exact and _smallest_p(self.table) < 1 / len(self.codes)

    def missing(self, level: float = 0.05) -> int:
        """How much the design lacks before p < ``level`` is possible: samples more in every group or, with
        blocks, blocks more that hold one sample of each group."""
        table, more = self.table, 0
        while _smallest_p(table) >= level:
            more += 1
            table = table + 1 if len(self.table) == 1 else np.vstack([table, np.ones_like(table[:1])])
        return more

    def p_value(self, statistic: np.ndarray) -> float:
        """Share of allocations at least as extreme as the observed one, which is row 0 and counts itself."""
        observed = statistic[0]
        if not np.isfinite(observed):
            return math.nan
        slack = 1e-9 * max(abs(observed), np.nanmax(np.abs(statistic)), 1e-300)
        return float((statistic >= observed - slack).mean())


def _smallest_p(table: np.ndarray) -> float:
    columns = [tuple(column) for column in table.T]
    same = math.prod(math.factorial(columns.count(column)) for column in set(columns))
    return same / math.prod(_arrangements(row) for row in table)


def _arrangements(sizes: Sequence[int]) -> int:
    return math.factorial(int(sum(sizes))) // math.prod(math.factorial(int(n)) for n in sizes)


def _spread(sizes: Sequence[int]) -> Iterator[tuple[int, ...]]:
    """Every distinct order of ``sizes[g]`` copies of each code g."""
    if not sum(sizes):
        yield ()
        return
    for g, n in enumerate(sizes):
        if n:
            rest = list(sizes)
            rest[g] -= 1
            for tail in _spread(rest):
                yield (g, *tail)


def without_blocks(square: np.ndarray, blocks: np.ndarray) -> np.ndarray:
    """A matrix of cross products with the block means (one block: the overall mean) taken out of both sides."""
    member = (blocks[:, None] == np.unique(blocks)[None, :]).astype(float)
    keep = np.eye(len(blocks)) - member @ (member / member.sum(axis=0)).T
    return keep @ square @ keep


def group_sums(square: np.ndarray, relabelings: Relabelings) -> tuple[np.ndarray, float, int, int]:
    """(between-group sums of squares of every relabeling, their total after blocks, df groups, df residual).

    ``square`` is y y' for one number per sample, or the Gower matrix -D^2/2 of a distance matrix. Blocks are
    fitted first, so a group is judged against the variation inside blocks.
    """
    table = relabelings.table.astype(float)
    inner = without_blocks(square, relabelings.blocks)
    # What is left of the group indicators once the block means are out: the same for every relabeling.
    left = np.diag(table.sum(axis=0)) - table.T @ (table / table.sum(axis=1, keepdims=True))
    inverse = np.linalg.pinv(left, rcond=1e-10, hermitian=True)
    df_group = int(np.linalg.matrix_rank(left, tol=1e-8 * max(table.sum(), 1), hermitian=True))
    df_left = len(square) - len(table) - df_group
    sums = np.empty(len(relabelings.codes))
    kinds = np.arange(len(relabelings.names))
    step = max(1, int(4e7 / (len(kinds) * len(square))))  # allocations at a time: at most 0.3 GB
    for start in range(0, len(sums), step):
        codes = relabelings.codes[start : start + step]
        member = (codes[:, None, :] == kinds[None, :, None]).astype(float)
        crossed = (member @ inner) @ member.transpose(0, 2, 1)
        sums[start : start + step] = np.einsum("pab,ab->p", crossed, inverse)
    return sums, float(np.trace(inner)), df_group, df_left


def holm(values: Sequence[float]) -> np.ndarray:
    """Holm-adjusted p values over the finite ones; a test that was not run (NaN) stays NaN."""
    p = np.asarray(values, float)
    out = np.full(p.shape, np.nan)
    known = np.flatnonzero(np.isfinite(p))
    order = known[np.argsort(p[known], kind="stable")]
    out[order] = np.minimum(np.maximum.accumulate(p[order] * np.arange(len(order), 0, -1)), 1.0)
    return out


def letters(names: Sequence[str], different: Sequence[tuple[str, str]]) -> dict[str, str]:
    """Compact letter display: two groups share a letter unless they are in ``different``.

    ``names`` in the order in which letters are handed out, usually highest mean first (insert and absorb,
    Piepho 2004).
    """
    sets = [frozenset(names)]
    for a, b in different:
        split = []
        for members in sets:
            split += [members - {a}, members - {b}] if {a, b} <= members else [members]
        unique = list(dict.fromkeys(split))
        sets = [s for s in unique if not any(s < other for other in unique)]
    rank = {name: i for i, name in enumerate(names)}
    sets.sort(key=lambda s: sorted(rank[name] for name in s))
    return {name: "".join(chr(97 + i) for i, s in enumerate(sets) if name in s) for name in names}
