"""A table of soil properties next to the community: which samples are independent, where they lie, what to say.

Shared by the modules that relate something measured on the community to properties of the soil.
"""

from __future__ import annotations

import pandas as pd

import community as c
from community import design, text

LEAST_UNITS = 8  # fewer independent samples show nothing about a gradient
MANY_MISSING = 0.2  # a factor missing in more than this share of the samples is told apart from the others


class Notes(list):
    def say(self, zh, en, first=False):
        self.insert(0, {"zh": zh, "en": en}) if first else self.append({"zh": zh, "en": en})


def independent_units(abundance, groups, factors, block, group, counts, notes, unit=None):
    """(abundance, groups, block, group): copies are out, samples of one ``unit`` are one, and a block becomes
    one sample when every factor was measured once per block. ``block`` and ``group`` are None where they no
    longer say anything. Samples of one block that agree in every factor are cores of one plot, or plots given
    one dose: they count as one unless ``unit`` tells them apart, or cores would pass for plots."""
    given = [name for name in (block, group, unit) if name is not None]
    abundance, groups = design.without_copies(abundance, groups, [*given, *factors], notes)
    if unit is not None and not groups[unit].is_unique:
        if group is not None and (groups.groupby(unit)[group].nunique() > 1).any():
            group = None
        plot = f"{unit} 列相同的样品算同一块地。", f"Samples with the same {unit} count as one plot."
        kept = design.equally_many(abundance, groups[unit], None, notes, plot, counts)
        before, same = len(kept), [] if block is None else [block]
        abundance, groups = design.merge_replicates(abundance[kept], groups.loc[kept], unit, same, counts)
        if len(groups) < before:
            notes.say(
                f"{unit} 列相同的样品是同一块地的重复，不能当独立样品：已把 {before} 个样品合并成 {len(groups)} 个"
                f"（{'reads 相加' if counts else '取平均'}，环境因子取平均），所有检验以合并后的样品为单位。",
                f"Samples with the same {unit} repeat one plot and are not independent: {before} samples were merged into "
                f"{len(groups)} ({'reads added' if counts else 'averaged'}, factors averaged), and every test counts those.",
            )
    if block is None or groups[block].is_unique:
        return abundance, groups, None, group
    cells = groups[block].to_numpy()
    if (c.numeric_variables(groups, factors).groupby(cells).nunique() > 1).any(axis=None):
        if unit is None:
            abundance, groups = one_per_plot(abundance, groups, factors, block, counts, notes)
        return abundance, groups, block, group
    if group is not None and (groups[group].groupby(cells).nunique() > 1).any():
        group = None
    plot = f"同一个 {block} 的样品算同一块地。", f"Samples with the same {block} count as one plot."
    kept = design.equally_many(abundance, groups[block], None, notes, plot, counts)
    abundance, groups = design.merge_replicates(abundance[kept], groups.loc[kept], block, [], counts)
    merged, merged_en = design.how_merged(len(kept), len(groups), counts)
    notes.say(
        f"环境因子每个 {block} 只有一个值，所以同一个 {block} 的样品算一个{merged}，独立单位是 {len(groups)} 个。",
        f"Factors have one value per {block}, so its samples count as one{merged_en}; {len(groups)} units remain.",
    )
    return abundance, groups, None, group


def one_per_plot(abundance, groups, factors, block, counts, notes):
    """The samples of one block that agree in every factor as one sample, named by the first of them."""
    table = c.numeric_variables(groups, factors).assign(**{"\0block": groups[block]})
    table = table[table[factors].notna().any(axis=1)]
    names = pd.Series(groups.index, groups.index)
    for members in table.groupby(list(table.columns), dropna=False, sort=False).groups.values():
        if len(members) > 1:
            names[members] = f"{members[0]} +{len(members) - 1}"
    if names.is_unique:
        return abundance, groups
    plot = (
        f"同一个 {block} 里环境因子完全一样的样品算同一块地。",
        f"Samples of one {block} that agree in every factor count ",
    )
    plot = plot[0], plot[1] + "as one plot."
    kept = design.equally_many(abundance, names, None, notes, plot, counts)
    sheet = groups.assign(**{"\0plot": names}).loc[kept]
    abundance, sheet = design.merge_replicates(abundance[kept], sheet, "\0plot", [block], counts)
    merged, merged_en = design.how_merged(len(kept), len(sheet), counts)
    notes.say(
        f"同一个 {block} 里环境因子完全一样的样品，多半来自同一块地，算一个{merged}。如果它们来自几块互不相干的地"
        "（比如几个小区施了一样多的肥），请在分组表里加一列写明每个样品是哪块地，加 --set unit=列名 重跑，就会分开算。",
        f"Samples of one {block} that agree in every factor probably come from one plot and count as one{merged_en}. "
        "If they are plots of their own, given the same dose for example, name the plot of every sample in a column "
        "and run again with --set unit=COLUMN.",
    )
    return abundance, sheet.drop(columns="\0plot")


def about_repeats(groups, table, used, notes):
    """Samples with the same value of every factor may be cores of one plot, counted here as independent."""
    whole = table.dropna(axis=1) if table.notna().all().any() else table
    rows = pd.Series(whole.groupby(list(whole.columns), dropna=False, sort=False).ngroup(), table.index)
    alike = [list(members) for members in rows.groupby(rows).groups.values() if len(members) > 1]
    # The finest column that repeats and has one value of every factor for each of its own values.
    named = [
        name
        for name in groups.columns
        if name not in used
        and groups[name].nunique() < len(groups)
        and (rows.groupby(groups[name].to_numpy()).nunique() == 1).all()
    ]
    if not named and sum(map(len, alike)) < len(table) / 2:
        return  # a few equal values are chance
    if named:
        name = max(named, key=lambda column: groups[column].nunique())
        do, do_en = f"请加 --set unit={name} 重跑", f"run again with --set unit={name}"
    else:
        do = "请在分组表里加一列写明每个样品来自哪块地，用 --set unit=列名 重跑"
        do_en = "add a column that names the plot of every sample and run again with --set unit=COLUMN"
    notes.say(
        f"有 {len(alike)} 组样品的环境因子完全一样，例如 {text.names(alike[0], 4)}。如果它们是同一块地的几个重复，"
        f"就不是独立样品，这里的 p 值会偏小：{do}。如果是按设计给了一样的量（例如施肥量），可以不管这条。",
        f"{len(alike)} sets of samples agree in every factor, such as {text.names(alike[0], 4, zh=False)}. If they are "
        f"repeats of one plot they are not independent and the p values here are too small: {do_en}. If the values "
        "are alike by design, such as a dose, ignore this.",
    )


def strongest_first(tests, total, missing=MANY_MISSING):
    """The factors by ``adjusted_r2``, but those measured in few of the ``total`` samples (``few``) come last.

    15% of the variation among 9 samples is no more than 11% among 51: it is a share of something else, and with
    so few samples chance alone makes a large one.
    """
    few = (total - tests["samples"]) / total > missing
    order = tests.assign(few=few).sort_values("adjusted_r2", ascending=False, kind="stable")
    return order.sort_values("few", kind="stable")


def with_shares(ranked, digits=0):
    """What ``strongest_first`` gave, for a sentence, in Chinese and in English: ``ph（11%）、soc（4%）``."""
    zh, en = [], []
    for few, rows in ranked.groupby("few", sort=False):
        shares = [f"{100 * value:.{digits}f}%" for value in rows["adjusted_r2"]]
        if few:
            told = [f"{share}，{n} 个样品" for share, n in zip(shares, rows["samples"])]
            told_en = [f"{share}, {n} samples" for share, n in zip(shares, rows["samples"])]
        else:
            told = told_en = shares
        zh.append("、".join(f"{name}（{share}）" for name, share in zip(rows["factor"], told)))
        en.append(", ".join(f"{name} ({share})" for name, share in zip(rows["factor"], told_en)))
        if few:
            zh[-1] += "只在一部分样品里测了" + ("，百分数不能和前面的比大小" if zh[:-1] else "")
            en[-1] += " measured in some of the samples only" + (
                ", so that the shares cannot be compared" if en[:-1] else ""
            )
    return "；".join(zh), "; ".join(en)


def tick_names(ranked, total):
    """Names of factors for an axis, with the number of samples where some have no value."""
    return [
        name if n == total else f"{name} (n = {n})" for name, n in zip(ranked["factor"], ranked["samples"])
    ]


def coordinates(groups, settings, notes):
    if not settings["latitude"] or not settings["longitude"]:
        return None
    place = c.numeric_variables(groups, [settings["latitude"], settings["longitude"]])
    if place.isna().any().any():
        absent = "、".join(place.index[place.isna().any(axis=1)])
        notes.say(
            f"样品 {absent} 没有经纬度，没有做空间分析。", f"No spatial analysis: {absent} lack coordinates."
        )
        return None
    lat, lon = place.iloc[:, 0], place.iloc[:, 1]
    if lat.abs().max() > 90 or lon.abs().max() > 180:
        raise c.TableError("latitude must lie within -90..90 and longitude within -180..180 decimal degrees")
    if len(set(zip(lat, lon))) < 6:
        notes.say(
            f"只有 {len(set(zip(lat, lon)))} 个不同的地点，没有做空间分析（至少要 6 个）。",
            "Fewer than 6 distinct places, so no spatial analysis.",
        )
        return None
    return place
