"""A table of soil properties next to the community: which samples are independent, where they lie, what to say.

Shared by the modules that relate something measured on the community to properties of the soil.
"""

from __future__ import annotations

import pandas as pd

import community as c
from community import design, text

LEAST_UNITS = 8  # fewer independent samples show nothing about a gradient


class Notes(list):
    def say(self, zh, en, first=False):
        self.insert(0, {"zh": zh, "en": en}) if first else self.append({"zh": zh, "en": en})


def independent_units(abundance, groups, factors, block, group, counts, notes):
    """(abundance, groups, block, group): copies are out, and a block becomes one sample when every factor was
    measured once per block. ``block`` and ``group`` are None where they no longer say anything."""
    given = [name for name in (block, group) if name is not None]
    abundance, groups = design.without_copies(abundance, groups, [*given, *factors], notes)
    if block is None or groups[block].is_unique:
        return abundance, groups, None, group
    cells = groups[block].to_numpy()
    if (c.numeric_variables(groups, factors).groupby(cells).nunique() > 1).any(axis=None):
        return abundance, groups, block, group
    if group is not None and (groups[group].groupby(cells).nunique() > 1).any():
        group = None
    before = len(groups)
    abundance, groups = design.merge_replicates(abundance, groups, block, [], counts)
    notes.say(
        f"环境因子每个 {block} 只有一个值，所以 {before} 个样品按 {block} 合并（{'reads 相加' if counts else '取平均'}），"
        f"独立单位是 {len(groups)} 个。",
        f"Factors have one value per {block}: {before} samples were merged into {len(groups)} units "
        f"({'reads added' if counts else 'averaged'}).",
    )
    return abundance, groups, None, group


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
        do, do_en = f"请加 --set block={name} 重跑", f"run again with --set block={name}"
    else:
        do = "请在分组表里加一列写明每个样品来自哪块地，用 --set block=列名 重跑"
        do_en = "add a column that names the plot of every sample and run again with --set block=COLUMN"
    notes.say(
        f"有 {len(alike)} 组样品的环境因子完全一样，例如 {text.names(alike[0], 4)}。如果它们是同一块地的几个重复，"
        f"就不是独立样品，这里的 p 值会偏小：{do}。如果是按设计给了一样的量（例如施肥量），可以不管这条。",
        f"{len(alike)} sets of samples agree in every factor, such as {text.names(alike[0], 4, zh=False)}. If they are "
        f"repeats of one plot they are not independent and the p values here are too small: {do_en}. If the values "
        "are alike by design, such as a dose, ignore this.",
    )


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
