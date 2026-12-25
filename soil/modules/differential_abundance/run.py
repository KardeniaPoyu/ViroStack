"""Features that differ between groups: two methods of different principle, and what both of them say."""

import subprocess
import sys
import tempfile
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import community as c  # noqa: E402
import control  # noqa: E402
from community import design, taxa  # noqa: E402
from community.text import both, on_samples, quoted, some  # noqa: E402

QUESTION = {
    "zh": "哪些类群或功能在各组之间不一样多，差几倍？",
    "en": "Which taxa or functions differ in abundance between groups, and by how much?",
}
BOTH, ONE_LINDA, ONE_ALDEX, NEITHER = "both", "linda_only", "aldex2_only", "neither"
FILTERED = "not_tested"
UNITS = "independent units"
LEAST = 10  # features: both methods find their baseline in the many that do not change


class Unsuited(Exception):
    """The data cannot answer the question: why, as limits for the reader."""


def merge_repeats(counts, frame, block):
    """Samples of one group in one block are repeats, not replicates: add their counts to one unit.

    Numeric columns are averaged.
    """
    if not block:
        return counts, frame
    keys = list(zip(frame["group"], frame["block"]))
    if len(set(keys)) == len(keys):
        return counts, frame
    members = {}
    for sample, key in zip(frame.index, keys):
        members.setdefault(key, []).append(sample)
    units = {f"{g}|{b}": samples for (g, b), samples in members.items()}
    merged = pd.DataFrame({unit: counts[samples].sum(axis=1) for unit, samples in units.items()})
    rows = {}
    for unit, samples in units.items():
        part = frame.loc[samples]
        row = {}
        for name in frame.columns:
            if part[name].dtype == float:
                row[name] = part[name].mean()
            elif part[name].nunique(dropna=False) > 1:
                raise c.TableError(f"covariate {name!r} differs between repeated samples of {unit}")
            else:
                row[name] = part[name].iloc[0]
        rows[unit] = row
    table = pd.DataFrame.from_dict(rows, orient="index")[list(frame.columns)]
    return merged, table


def design_frame(groups, settings):
    """group, block and covariates, one row per sample, before anything is left out."""
    frame = pd.DataFrame({"group": c.group_labels(groups, settings["group"])})
    if settings["block"]:
        frame["block"] = c.group_labels(groups, settings["block"])
    for name in settings["covariates"]:
        if name not in groups.columns:
            raise c.TableError(f"groups table has no column {name!r}; it has: {', '.join(groups.columns)}")
        if name in (settings["group"], settings["block"]):
            raise c.TableError(f"{name!r} is already the group or the block; take it out of covariates")
        text = groups[name].where(~groups[name].isin(c.MISSING))
        numbers = pd.to_numeric(text, errors="coerce")
        numeric = numbers.notna().sum() == text.notna().sum()
        frame[f"covariate {name}"] = numbers.astype(float) if numeric else text.astype(object)
    return frame


def informative(frame):
    """Units that take part in a comparison: with blocks across groups, those whose block has two groups."""
    if "block" not in frame:
        return frame
    spans = frame.groupby("block")["group"].transform("nunique") > 1
    return frame[spans]


def prepare(counts, frame, settings):
    """(counts, design, notes): units, enough of them, in a design where the group effect can be estimated."""
    notes = []
    covariates = [n for n in frame.columns if n.startswith("covariate ")]
    absent = list(frame.index[frame[covariates].isna().any(axis=1)]) if covariates else []
    if absent:
        notes.append(
            both(
                f"样品 {'、'.join(absent)} 的协变量有缺失，没有参加检验。",
                f"Left out for a missing covariate: {', '.join(absent)}.",
            )
        )
        frame = frame.drop(index=absent)
        counts = counts[frame.index]
    before = len(frame)
    counts, frame = merge_repeats(counts, frame, "block" in frame)
    if len(frame) < before:
        why, why_en = design.in_one_block(settings["block"])
        notes.append(
            on_samples(
                f"{why}这里比的是差多少倍，不是有没有，reads 越多越准，所以一块地的几个样品全部加在一起用，"
                f"和要数种类的分析不同：{before} 个样品合并成 {len(frame)} 个（reads 相加）。",
                f"{why_en} Here amounts are compared, not presence, and more reads make them more precise, so that all "
                f"samples of a plot are added up: {before} samples became {len(frame)}.",
            )
        )
    if "block" in frame and not (frame.groupby("block")["group"].nunique() > 1).any():
        frame = frame.drop(columns="block")  # every block belongs to one group: the blocks are the units
    names = list(dict.fromkeys(frame["group"]))
    while True:
        used = informative(frame)
        sizes = {name: int((used["group"] == name).sum()) for name in names}
        small = [n for n in names if sizes[n] < settings["min_units"]]
        if not small:
            break
        names = [n for n in names if n not in small]
        listed = "、".join(f"{quoted(n)}（{sizes[n]} 个）" for n in small)
        frame = frame[frame["group"].isin(names)]
        rest, rest_en = f"，比较的是其余 {len(frame)} 个样品", f"; {len(frame)} are left"
        notes.append(
            both(
                f"{listed}能用来比较的独立样品不到 {settings['min_units']} 个，没有参加检验{rest if names else ''}。",
                f"Not tested, fewer than {settings['min_units']} {UNITS}: "
                + ", ".join(f"{n} ({sizes[n]})" for n in small)
                + f"{rest_en if names else ''}.",
            )
        )
    if len(names) < 2:
        raise Unsuited(
            [
                *notes,
                both(
                    f"至少要两个组、每组 {settings['min_units']} 个以上独立样品才能检验。请增加独立的样地或小区，"
                    "同一块地多取几个样不算。",
                    f"Needs two groups with at least {settings['min_units']} {UNITS} each.",
                ),
            ]
        )
    frame = used
    model = pd.get_dummies(frame, drop_first=True, dtype=float)
    model.insert(0, "one", 1.0)
    rank = np.linalg.matrix_rank((model / model.abs().max().replace(0, 1)).to_numpy())
    if rank < model.shape[1]:
        raise Unsuited(
            [
                both(
                    "分组和协变量或区组重合（知道一个就知道另一个），分不清差异来自哪一个。请去掉重合的协变量，"
                    "或补充能把两者分开的样品。",
                    "The groups coincide with a covariate or the blocks, so their effects cannot be told apart.",
                )
            ]
        )
    left = len(frame) - rank
    if left < 3:
        raise Unsuited(
            [
                both(
                    f"{len(frame)} 个独立样品要估计 {rank} 个量，只剩 {left} 个自由度，至少要 3 个。请减少协变量或增加样品。",
                    f"{len(frame)} {UNITS} for {rank} coefficients leave {left} degrees of freedom; 3 are needed.",
                )
            ]
        )
    return counts[frame.index], frame, notes


def keep_features(counts, min_prevalence):
    """Detected in enough units, whatever their group: the rule must not look at the comparison."""
    needed = max(3, int(np.ceil(min_prevalence * counts.shape[1] - 1e-9)))
    return (counts > 0).sum(axis=1) >= needed, needed


def write_job(folder, counts, frame, pairs):
    """Files for fit.R; groups, blocks and covariates get plain names, so that no label can break a formula."""
    codes = {name: f"g{i}" for i, name in enumerate(dict.fromkeys(frame["group"]))}
    design = pd.DataFrame({"group": frame["group"].map(codes)})
    for i, name in enumerate(n for n in frame.columns if n != "group"):
        column = frame[name]
        if column.dtype != float:
            column = column.map({v: f"v{k}" for k, v in enumerate(dict.fromkeys(column))})
        design[f"x{i}"] = column
    plain = counts.astype(int)
    plain.index = [f"f{i}" for i in range(len(plain))]
    plain.columns = design.index = [f"s{i}" for i in range(plain.shape[1])]
    c.write_table(folder / "counts.tsv", plain, index=True)
    c.write_table(folder / "design.tsv", design, index=True)
    table = pd.DataFrame([(codes[a], codes[b]) for a, b in pairs], columns=["numerator", "denominator"])
    c.write_table(folder / "pairs.tsv", table)


def fit(folders, seed, mc_samples):
    command = ["Rscript", str(HERE / "fit.R"), str(seed), str(mc_samples), *map(str, folders)]
    done = subprocess.run(command, capture_output=True, text=True)
    if done.returncode:
        raise RuntimeError(f"R stopped:\n{done.stderr[-1500:]}")


def read_job(folder, counts, frame, alpha):
    """The fits with adjusted p values, and what the two methods say together."""
    result = pd.read_csv(folder / "result.tsv", sep="\t")
    names = list(dict.fromkeys(frame["group"]))
    result["feature"] = counts.index[result["feature"].str[1:].astype(int)]
    for column in ("numerator", "denominator"):
        result[column] = [names[int(v[1:])] for v in result[column]]
    # One family: every feature of every comparison.
    result["linda_q"] = c.adjust_pvalues(result["linda_p"])
    result["aldex2_q"] = c.adjust_pvalues(result["aldex2_p"])
    linda, aldex = result["linda_q"] <= alpha, result["aldex2_q"] <= alpha
    same = np.sign(result["linda_log2fc"]) == np.sign(result["aldex2_log2fc"])
    result["support"] = np.select(
        [linda & aldex & same, linda & ~aldex, aldex & ~linda], [BOTH, ONE_LINDA, ONE_ALDEX], NEITHER
    )
    return result


def fold_axis(axis):
    """Ticks that can be read: a quarter, as much, four times; not -2, 0, 2."""
    low, high = axis.get_xlim()
    low, high = min(low, -1.3), max(high, 1.3)
    step = max(1, int(np.ceil((high - low) / 7)))
    at = [k * step for k in range(-60, 61) if low <= k * step <= high]
    axis.set_xticks(at, [f"1/{2**-k:,}" if k < 0 else f"{2**k:,}" for k in at])
    axis.set_xlim(low, high)
    axis.axvline(0, color="black", linewidth=0.5, zorder=0)


def p_axis(axis, alpha):
    top = max(axis.get_ylim()[1], -np.log10(alpha) * 1.15)
    step = max(1, int(np.ceil(top / 6)))
    at = range(0, int(top) + 1, step)
    axis.set_yticks(at, [f"{10.0**-k:g}" if k < 4 else f"$10^{{-{k}}}$" for k in at])
    axis.set_ylim(-0.04 * top, top)
    axis.axhline(-np.log10(alpha), color="black", linewidth=0.8, linestyle="--")


def draw(result, pairs, taxonomy, stem, alpha):
    """Every tested feature of every comparison, and next to them the changes that both methods support, if any."""
    looks = [
        (NEITHER, "#BDBDBD", "o", "Neither method"),
        (ONE_LINDA, "#E69F00", "^", "LinDA only"),
        (ONE_ALDEX, "#56B4E9", "s", "ALDEx2 only"),
        (BOTH, "#D55E00", "D", "Both methods"),
    ]
    parts = [result[(result["numerator"] == a) & (result["denominator"] == b)] for a, b in pairs]
    found = any((part["support"] == BOTH).any() for part in parts)
    columns = 2 if found else min(3, len(pairs))
    lines = len(pairs) if found else -(-len(pairs) // columns)
    figure, axes = plt.subplots(
        lines, columns, figsize=(10.5 if found else 4.2 * columns, 4.5 * lines), squeeze=False
    )
    for k, ((a, b), part) in enumerate(zip(pairs, parts)):
        left = axes[k, 0] if found else axes.flat[k]
        for support, colour, mark, label in looks:
            some_of_them = part[part["support"] == support]
            left.scatter(
                some_of_them["linda_log2fc"],
                -np.log10(some_of_them[["linda_q", "aldex2_q"]].max(axis=1)),
                c=colour,
                marker=mark,
                s=22,
                linewidths=0,
                label=f"{label} ({len(some_of_them)})",
            )
        fold_axis(left)
        p_axis(left, alpha)
        left.set_xlabel(f"Times as much in {a}\nas in {b}")
        if found or k % columns == 0:
            left.set_ylabel("Adjusted p, the larger of the two methods")
        left.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.24), ncols=2)
        if found:
            draw_changes(axes[k, 1], part[part["support"] == BOTH], a, b, taxonomy)
    for axis in axes.flat[len(pairs) * (2 if found else 1) :]:
        axis.set_visible(False)
    for axis in axes.flat:
        axis.spines[["top", "right"]].set_visible(False)
    figure.tight_layout(h_pad=2.5, w_pad=2)
    files = c.save_figure(figure, stem)
    plt.close(figure)
    return files, found


def draw_changes(axis, best, a, b, taxonomy, most=15):
    if best.empty:
        axis.text(0.5, 0.5, "No feature is supported by both methods", ha="center", va="center")
        axis.set_axis_off()
        return
    order = best["linda_log2fc"].abs().sort_values(ascending=False, kind="stable").index
    top = best.loc[order].head(most).sort_values("linda_log2fc", kind="stable")
    y, colours = range(len(top)), np.where(top["linda_log2fc"] > 0, "#D55E00", "#0072B2")
    axis.hlines(y, top["log2fc_low"], top["log2fc_high"], color=colours, linewidth=1.5)
    axis.scatter(top["linda_log2fc"], y, color=colours, s=26, zorder=3)
    axis.set_yticks(y, [taxa.called(f, taxonomy) for f in top["feature"]], fontsize=8)
    axis.set_ylim(-0.7, len(top) - 0.3)
    fold_axis(axis)
    more = f", the {most} largest of {len(best)}" if len(best) > most else ""
    axis.set(xlabel=f"Times as much in {a}\nas in {b}, 95% CI", title=f"Both methods{more}")


def blank_figure(stem):
    figure, axis = plt.subplots(figsize=(6, 2))
    axis.text(0.5, 0.5, "Not applicable to these data", ha="center", va="center")
    axis.set_axis_off()
    c.save_figure(figure, stem)
    plt.close(figure)


def times(log2fc):
    """A fold change people can read: '4.0 倍' or '1/4.0'."""
    return f"{2**log2fc:.1f} 倍" if log2fc >= 0 else f"1/{2**-log2fc:.1f}"


def sensitivity(counts, frame, pairs, quiet, settings, folder):
    """How many differences of known size, made in this table, both methods find; None if there is no room."""
    if len(quiet) < len(control.FOLDS):
        return None
    rng = np.random.default_rng(settings["seed"])
    tables, folders = [], []
    for i in range(control.tables_needed(len(counts), frame["group"].nunique())):
        tables.append(control.plant(counts, frame["group"], quiet, rng, i))
        folders.append(folder / f"control{i}")
        folders[-1].mkdir()
        write_job(folders[-1], tables[-1][0], frame, pairs)
    fit(folders, settings["seed"], min(control.INSTANCES, settings["mc_samples"]))
    results = [read_job(f, table, frame, settings["alpha"]) for f, (table, _) in zip(folders, tables)]
    return control.score(results, [made for _, made in tables], pairs, BOTH, settings["alpha"])


def recovered(tries):
    """What the control says about these data: (zh, en, {fold: share found})."""
    share = {f: part["found_both"].sum() / part["made"].sum() for f, part in tries.groupby("fold")}
    small, large = min(share), max(share)
    if not any(share.values()):
        zh, en = f"连真差 {large} 倍的也几乎找不到", f"even {large}-fold differences are hardly ever found"
    elif share[small] >= share[large]:  # the two shares differ by chance only
        either = 100 * tries["found_both"].sum() / tries["made"].sum()
        zh = f"真差 {small} 到 {large} 倍的能找到约 {either:.0f}%"
        en = f"about {either:.0f}% of {small}- to {large}-fold differences are found"
    else:
        zh = f"真差 {large} 倍的能找到约 {100 * share[large]:.0f}%，真差 {small} 倍的约 {100 * share[small]:.0f}%"
        en = (
            f"about {100 * share[large]:.0f}% of {large}-fold and {100 * share[small]:.0f}% of {small}-fold "
            "differences are found"
        )
    return zh, en, share


def versus(a, b):
    """The two groups of a comparison in a sentence, in Chinese and English."""
    return f"{quoted(a)} 和 {quoted(b)}", f"{quoted(a, zh=False)} and {quoted(b, zh=False)}"


def in_words(tries):
    """What a difference that was not found means here: (zh, en, values)."""
    if tries is None:
        return "没有找到不等于没有差别", "this is not evidence of equality", {}
    zh, en, share = recovered(tries)
    values = {f"found_of_{fold}_fold": value for fold, value in share.items()}
    zh = f"没有找到不等于没有差别：在这份数据里人为造出差别再检验一遍，{zh}"
    return zh, f"this is not evidence of equality: of differences made in these data for a test, {en}", values


def overall(tries):
    """How sensitive the test is in these data, where no other sentence says it."""
    zh, en, share = recovered(tries)
    return {
        "text": both(
            f"这份数据能查出多大的差别：在没有检出差别的特征里人为造出差别，再检验一遍，{zh}。没有报出来的，不能说没有差别。",
            f"What these data can show: of differences made in features without one, {en}.",
        ),
        "values": {f"found_of_{fold}_fold": value for fold, value in share.items()},
    }


def by_one(rows):
    """What one method alone supports, over ``rows`` of the comparisons: (zh, en), empty if there is nothing."""
    linda, aldex = (sum(r[kind] for r in rows) for kind in (ONE_LINDA, ONE_ALDEX))
    if not linda + aldex:
        return "", ""
    which, which_en = (
        ("都只有 LinDA 支持", "LinDA only")
        if not aldex
        else ("都只有 ALDEx2 支持", "ALDEx2 only")
        if not linda
        else (f"LinDA {linda} 个，ALDEx2 {aldex} 个", f"LinDA {linda}, ALDEx2 {aldex}")
    )
    several = "，几个比较加在一起" if len(rows) > 1 else ""
    return (
        f"另有 {linda + aldex} 个只得到一种方法支持（{which}{several}），证据不够，不作为结论。",
        f" Another {linda + aldex} are supported by one method only ({which_en}) and are not conclusions.",
    )


def over_all(rows, tested, what, tries):
    """The first finding where there are several comparisons: how many features differ in which of them."""
    total = sum(r[BOTH] for r in rows)
    pairs = [versus(r["numerator"], r["denominator"]) for r in rows]
    quiet, quiet_en, values = in_words(tries)
    if total:
        listed = some(
            [f"{zh} {r[BOTH] or '没有'}{' 个' if r[BOTH] else ''}" for (zh, _), r in zip(pairs, rows)]
        )
        listed_en = some([f"{en} {r[BOTH]}" for (_, en), r in zip(pairs, rows)], zh=False)
        zh = f"检验了 {tested} 个{what[0]}，两种方法都支持有差异的：{listed}。"
        en = f"Of {tested} {what[1]} tested, both methods support a difference in: {listed_en}."
    else:
        zh = f"{some([zh for zh, _ in pairs])}：各检验了 {tested} 个{what[0]}，没有一个得到两种方法共同支持。"
        en = f"{some([en for _, en in pairs], zh=False)}: none of {tested} {what[1]} is supported by both methods."
    if not all(r[BOTH] for r in rows):
        zh, en = f"{zh}{quiet}。", f"{en} Where none was found, {quiet_en}."
    one, one_en = by_one(rows)
    values |= {"comparisons": len(rows), "tested": tested, "both": total}
    return {"text": both(zh + one, en + one_en), "values": values}


def finding(part, row, taxonomy, alpha, what=("特征", "features"), tries=None, alone=True):
    """One comparison: its numbers and its largest change. Of several, ``over_all`` has given the numbers."""
    a, b = row["numerator"], row["denominator"]
    (zh_pair, en_pair), tested = versus(a, b), int((part["support"] != FILTERED).sum())
    best = part[part["support"] == BOTH]
    up, down = int((best["linda_log2fc"] > 0).sum()), int((best["linda_log2fc"] < 0).sum())
    values = {"numerator": a, "denominator": b, "tested": tested, "both": len(best), "higher": up}
    values |= {"lower": down, "one_method": row[ONE_LINDA] + row[ONE_ALDEX], "alpha": alpha}
    if len(best) == 0:
        quiet, quiet_en, more = in_words(tries)
        zh = f"{zh_pair} 相比：检验了 {tested} 个{what[0]}，没有一个得到两种方法共同支持。{quiet}。"
        en = f"{en_pair}: none of {tested} {what[1]} is supported by both methods; {quiet_en}."
        values |= more
    else:
        largest = best.loc[best["linda_log2fc"].abs().idxmax()]
        size, low, high = largest["linda_log2fc"], largest["log2fc_low"], largest["log2fc_high"]
        name, name_en = taxa.described(largest["feature"], taxonomy)
        zh = (
            f"{zh_pair} 相比：检验了 {tested} 个{what[0]}，两种方法都支持有差异的有 {len(best)} 个"
            if alone
            else f"{zh_pair} 相比，有差异的 {len(best)} 个{what[0]}"
        )
        if len(best) == 1:
            zh += "："
        elif up and down:
            zh += f"，{up} 个在 {quoted(a)} 更多，{down} 个更少。变化最大的是 "
        else:
            zh += f"，都是在 {quoted(a)} 更{'多' if up else '少'}。变化最大的是 "
        zh += f"{name}，在 {quoted(a)} 约为 {quoted(b)} 的 {times(size)}（95% 区间 {times(low)} 到 {times(high)}）。"
        en = (
            f"{en_pair}: {len(best)} of {tested} {what[1]} are supported by both methods, {up} higher and "
            f"{down} lower in {quoted(a, zh=False)}. The largest change is {name_en}, log2 fold change {size:.2f} "
            f"(95% CI {low:.2f} to {high:.2f})."
        )
        values |= {"feature": largest["feature"], "log2fc": size, "low": low, "high": high}
    one, one_en = by_one([row]) if alone else ("", "")
    return {"text": both(zh + one, en + one_en), "values": values}


def describe(counts, frame):
    """Prevalence and mean share per group, of every feature, tested or not."""
    share = counts / counts.sum() * 100
    result = {}
    for name in dict.fromkeys(frame["group"]):
        units = frame.index[frame["group"] == name]
        result[name] = pd.DataFrame(
            {"prevalence": (counts[units] > 0).mean(axis=1), "mean_percent": share[units].mean(axis=1)}
        )
    return result


def analyse(counts, frame, settings, folder):
    """The whole table: one row per comparison and feature, filtered features included."""
    kept, needed = keep_features(counts, settings["min_prevalence"])
    if kept.sum() < LEAST:
        raise Unsuited(
            [
                both(
                    f"只有 {int(kept.sum())} 个特征在至少 {needed} 个独立样品里测到，少于 {LEAST} 个。这两种方法要靠多数特征没变来"
                    "找基准，特征太少时结果不可信。",
                    f"Only {int(kept.sum())} features are detected in {needed} {UNITS}; at least {LEAST} are needed.",
                )
            ]
        )
    depth = counts[kept].sum()
    if (depth == 0).any():
        raise Unsuited(
            [
                both(
                    f"样品 {'、'.join(depth.index[depth == 0])} 过滤后没有剩下任何计数，请检查这些样品。",
                    f"No counts are left after filtering in {', '.join(depth.index[depth == 0])}.",
                )
            ]
        )
    names = list(dict.fromkeys(frame["group"]))
    reference = settings["reference"]
    if reference and reference not in names:
        raise Unsuited(
            [
                both(
                    f"对照组 {reference} 不在能检验的组里；有的是 {'、'.join(names)}。",
                    f"The reference group {reference} is not among the groups tested.",
                )
            ]
        )
    pairs = (
        [(n, reference) for n in names if n != reference]
        if reference
        else [(b, a) for a, b in combinations(names, 2)]
    )
    write_job(folder, counts[kept], frame, pairs)
    fit([folder], settings["seed"], settings["mc_samples"])
    result = read_job(folder, counts[kept], frame, settings["alpha"])
    quiet = result.groupby("feature", sort=False)["support"].agg(lambda s: (s == NEITHER).all())
    tries = sensitivity(counts[kept], frame, pairs, quiet.index[quiet], settings, folder)
    about = describe(counts, frame)
    tables = []
    for a, b in pairs:
        part = result[(result["numerator"] == a) & (result["denominator"] == b)].set_index("feature")
        part = part.reindex(counts.index)
        part["numerator"], part["denominator"] = a, b
        part["support"] = part["support"].fillna(FILTERED)
        for side, name in (("numerator", a), ("denominator", b)):
            part[f"{side}_prevalence"] = about[name]["prevalence"]
            part[f"{side}_mean_percent"] = about[name]["mean_percent"]
        tables.append(part.reset_index(names="feature"))
    return pd.concat(tables, ignore_index=True), pairs, kept, needed, tries


TRIED = ["numerator", "denominator", "fold", "made", "found_both", "found_linda", "found_aldex2"]
COLUMNS = ["feature", "name", "numerator", "denominator", "support", "log2fc", "log2fc_low", "log2fc_high"]
COLUMNS += ["linda_p", "linda_q", "aldex2_log2fc", "aldex2_p", "aldex2_q", "numerator_prevalence"]
COLUMNS += ["denominator_prevalence", "numerator_mean_percent", "denominator_mean_percent"]


def coarser(counts, taxonomy, settings):
    """(rank, share of zeros) when features are summed by genus, or by family if no genus is given; or None."""
    if taxonomy is None:
        return None
    for words in (("genus", "属"), ("family", "科")):
        for rank in taxonomy.columns:
            if rank.lower() in words:
                table = taxa.at_rank(counts, taxonomy, rank)
                kept = keep_features(table, settings["min_prevalence"])[0]
                return (rank, no_reads(table[kept])) if kept.sum() >= LEAST else None
    return None


def no_reads(counts):
    """Share of the cells without a single read: what makes ALDEx2, and with it both methods together, miss."""
    return float((counts == 0).to_numpy().mean())


def hard_to_find(tries, counts, least, what, instead):
    """A limit for data in which even the larger difference is more often missed than found; or None."""
    large = max(control.FOLDS)
    most = tries[tries["fold"] == large]
    found, made = int(most["found_both"].sum()), int(most["made"].sum())
    if found >= 0.5 * made:
        return None
    zeros = no_reads(counts)
    came_zh = f"只找回约 {100 * found / made:.0f}%" if found else "一个也没找回"
    zh = f"这份数据很难查出差别：人为造出的 {large} 倍差别{came_zh}，所以没报出来的说明不了什么。最少的组有 {least} 个独立样品"
    en = (
        f"Differences are hard to find in these data: {found} of {made} {large}-fold differences made for a test "
        f"came back. The smallest group has {least} {UNITS}"
    )
    if zeros < 0.2:
        return {"zh": f"{zh}；要查得更灵，得多取独立样品。", "en": f"{en}; more of them would help."}
    zh += f"；受检的{what[0]}平均在 {100 * zeros:.0f}% 的独立样品里一条 reads 也没有，零越多越难查。多取独立样品、测得更深都有用。"
    en += f", and the {what[1]} tested have no read in {100 * zeros:.0f}% of the units on average."
    if instead and instead[1] < zeros - 0.1:
        zh += f"把同一个 {instead[0]} 的合起来检验，零会减到 {100 * instead[1]:.0f}%，也会灵一些：请加 --set rank={instead[0]} 重跑。"
        en += f" Summed by {instead[0]} it is {100 * instead[1]:.0f}%: rerun with --set rank={instead[0]}."
    return {"zh": zh, "en": en}


def method_text(settings, needed, zeros, blocked, tried=False):
    adjusted = [*settings["covariates"], *([settings["block"]] if blocked else [])]
    zh = (
        (
            f"先按 {settings['rank']} 合并计数，没有这一级名字的归到已知的最低一级；"
            if settings["rank"]
            else ""
        )
        + f"用 LinDA（对中心对数比做线性回归，并校正成分数据带来的整体偏移）和 ALDEx2（{settings['mc_samples']} 次 Dirichlet "
        f"抽样后对中心对数比做线性回归）分别检验原始计数，只检验在至少 {needed} 个独立样品里测到的特征；"
        # The English sentence named the zero handling and the Chinese one did not, though it decides results
        f"LinDA 里 0 的处理按测序量和设计有没有关系自动选，这次用的是"
        f"{'插补（imputation）' if zeros == 'imputation' else '加伪计数（pseudo-count）'}；"
        + (f"模型里同时校正 {'、'.join(adjusted)}；" if adjusted else "")
        + f"p 值对所有特征和所有比较一起用 Benjamini-Hochberg 法校正，两种方法校正后都不超过 {settings['alpha']} 且方向一致才算有差异。"
        + (
            "为了知道这份数据能查出多大的差别，从没有检出差别的特征里挑一批，在一个组（或其余各组）把计数随机减到 1/4 或 1/8"
            "（Gerard 2020），用同样的办法再检验，看能找回多少。"
            if tried
            else ""
        )
    )
    en = (
        (f"Counts were summed by {settings['rank']}. " if settings["rank"] else "")
        + f"Read counts were tested with LinDA (zeros: {zeros}) and with ALDEx2 ({settings['mc_samples']} Dirichlet "
        f"instances, linear model on centred log-ratios), for features detected in at least {needed} {UNITS}"
        + (f", adjusting for {', '.join(adjusted)}" if adjusted else "")
        + ". P values were adjusted over all features and comparisons (Benjamini-Hochberg); a feature is called "
        f"different when both methods give an adjusted p of at most {settings['alpha']} in the same direction."
        + (
            " Sensitivity was estimated by thinning the counts of features without a sign of a difference to 1/4 or "
            "1/8 in one group (Gerard 2020) and testing again."
            if tried
            else ""
        )
    )
    return {"zh": zh, "en": en}


def main(argv=None):
    inputs, settings, out = c.start(__file__, argv)
    counts = c.read_abundance(inputs["abundance"])
    groups = c.read_groups(inputs["groups"], counts.columns)
    taxonomy = c.read_labels(inputs["taxonomy"]) if inputs["taxonomy"] else None
    rank = settings["rank"]
    if rank:
        if taxonomy is None:
            raise c.TableError(f"--set rank={rank} needs the table of taxa: --input taxonomy=FILE")
        counts, taxonomy = taxa.at_rank(counts, taxonomy, rank), None
    what = (f"类群（按 {rank} 合并）", f"taxa ({rank})") if rank else ("特征", "features")
    frame = design_frame(groups, settings)
    notes = []
    try:
        if (counts.to_numpy() != np.floor(counts.to_numpy())).any():
            raise Unsuited(
                [
                    both(
                        "丰度表里有小数，不是原始计数。这两种方法要用每个特征的 reads 条数来估计误差，请换成没有标准化过的计数表。",
                        "The table is not read counts, which both methods need.",
                    )
                ]
            )
        counts, frame, notes = prepare(counts, frame, settings)
        with tempfile.TemporaryDirectory() as folder:
            table, pairs, kept, needed, tries = analyse(counts, frame, settings, Path(folder))
    except Unsuited as reason:
        for name in ("differential_abundance.tsv", "comparisons.tsv"):
            c.write_table(out / name, pd.DataFrame(columns=COLUMNS))
        c.write_table(out / "sensitivity.tsv", pd.DataFrame(columns=TRIED))
        blank_figure(out / "differential_abundance")
        c.write_summary(
            out / "summary.json",
            module="differential_abundance",
            question=QUESTION,
            method=method_text(settings, settings["min_units"], "-", False),
            findings=[],
            limits=reason.args[0],
            settings=settings,
            state=c.NOT_APPLICABLE,
        )
        return
    names = {feature: taxa.called(feature, taxonomy) for feature in counts.index}
    zeros = table["zeros"].dropna().iloc[0]
    table = table.assign(name=table["feature"].map(names), log2fc=table["linda_log2fc"])
    c.write_table(out / "differential_abundance.tsv", table[COLUMNS])
    parts, rows = [], []
    for a, b in pairs:
        part = table[(table["numerator"] == a) & (table["denominator"] == b)]
        parts.append(part)
        rows.append(
            {
                "numerator": a,
                "denominator": b,
                "numerator_units": int((frame["group"] == a).sum()),
                "denominator_units": int((frame["group"] == b).sum()),
                **{k: int((part["support"] == k).sum()) for k in (BOTH, ONE_LINDA, ONE_ALDEX, NEITHER)},
                FILTERED: int((part["support"] == FILTERED).sum()),
            }
        )
    c.write_table(out / "comparisons.tsv", pd.DataFrame(rows))
    c.write_table(out / "sensitivity.tsv", pd.DataFrame(columns=TRIED) if tries is None else tries[TRIED])
    order = sorted(range(len(pairs)), key=lambda i: (-rows[i][BOTH], i))
    # Of several comparisons only those with something found have a sentence of their own
    told = [i for i in order if rows[i][BOTH] or len(pairs) == 1]
    alone = len(pairs) == 1
    findings = [finding(parts[i], rows[i], taxonomy, settings["alpha"], what, tries, alone) for i in told]
    if not alone:
        findings.insert(0, over_all(rows, int(kept.sum()), what, tries))
    if tries is not None and all(r[BOTH] for r in rows):
        findings.append(overall(tries))
    shown = [pairs[i] for i in sorted(order[:6])]
    files, found = draw(table, shown, taxonomy, out / "differential_abundance", settings["alpha"])
    share = 100 * counts[~kept].to_numpy().sum() / counts.to_numpy().sum()
    least = min(min(r["numerator_units"], r["denominator_units"]) for r in rows)
    hard = None
    if tries is not None:
        hard = hard_to_find(tries, counts[kept], least, what, coarser(counts, taxonomy, settings))
    limits = [
        *([hard] if hard else []),
        {
            "zh": "测序只能得到相对的多少：一个类群“变多”，也可能是别的类群变少了。这里假定多数特征没有变；要知道绝对数量得另做 qPCR 或加内标。",
            "en": "Sequencing gives relative amounts; the methods assume that most features do not change.",
        },
        {"zh": "组间差异不说明原因。", "en": "A difference between groups does not show its cause."},
        *notes,
    ]
    if (~kept).any():
        limits.append(
            {
                "zh": f"有 {int((~kept).sum())} 个{what[0]}因为太少见（不到 {needed} 个独立样品测到）没有检验，占全部计数的 {share:.1f}%，"
                "在表里标为 not_tested。没有检验不等于没有差异。",
                "en": f"{int((~kept).sum())} features detected in fewer than {needed} {UNITS} ({share:.1f}% of counts) were not tested.",
            }
        )
    depth = counts.sum().groupby(frame["group"], sort=False).median()
    if depth.max() > 3 * depth.min():
        limits.append(
            {
                "zh": f"各组测序量相差 {depth.max() / depth.min():.1f} 倍（{depth.idxmax()} 最多，{depth.idxmin()} 最少），"
                "少见的特征在测得浅的组里更容易测不到，它们的差异要谨慎看。",
                "en": f"Median depth differs {depth.max() / depth.min():.1f}-fold between groups; treat rare features with care.",
            }
        )
    used = [settings["group"], settings["block"], *settings["covariates"]]
    limits[:0] = c.repeats_limit(
        groups, c.group_labels(groups, settings["group"]), used, "差异", settings["block"]
    )
    if least < 8 and not hard:
        limits.append(
            {
                "zh": f"最少的组只有 {least} 个独立样品，只能找到相差很大的特征，漏掉的会不少。",
                "en": f"The smallest group has {least} {UNITS}; only large differences can be found.",
            }
        )
    crowded = [r for r in rows if r[BOTH] > 0.3 * (r[BOTH] + r[ONE_LINDA] + r[ONE_ALDEX] + r[NEITHER])]
    if crowded:
        listed = "、".join(f"{r['numerator']} 和 {r['denominator']}" for r in crowded)
        limits.insert(
            0,
            {
                "zh": f"{listed} 之间超过 30% 的特征都有差异，“多数特征没有变”这个前提可能不成立，倍数甚至方向都可能不准。"
                "请配合总量测定（如 qPCR）再下结论。",
                "en": "More than 30% of features differ in a comparison, so the assumption that most do not change is in doubt.",
            },
        )
    if len(pairs) > len(shown):
        limits.append(
            {
                "zh": f"共 {len(pairs)} 个两两比较，图里只画了差异最多的 {len(shown)} 个，其余看表。",
                "en": f"The figure shows {len(shown)} of {len(pairs)} comparisons.",
            }
        )
    c.write_summary(
        out / "summary.json",
        module="differential_abundance",
        question=QUESTION,
        method=method_text(settings, needed, zeros, "block" in frame, tries is not None),
        findings=findings,
        limits=limits,
        tables=[
            {
                "file": "differential_abundance.tsv",
                "title": {
                    "zh": "每个特征的倍数、区间和两种方法的 p 值",
                    "en": "Fold changes, intervals and p values",
                },
            },
            {
                "file": "comparisons.tsv",
                "title": {
                    "zh": "每个比较里各种情况的特征数",
                    "en": "Number of features per comparison and outcome",
                },
            },
            {
                "file": "sensitivity.tsv",
                "title": {
                    "zh": "这份数据能查出多大的差别：人为造出的差别个数，和两种方法一起、LinDA 单独、ALDEx2 单独各找回几个",
                    "en": "Differences made for a test, and how many both methods, LinDA and ALDEx2 found",
                },
            },
        ],
        figures=[
            {
                "file": files[1],
                "title": both(
                    f"{'左：' if found else ''}每个点是一个{what[0]}，横轴是它在前一组为后一组的几倍，纵轴是两种方法里较大的那个校正后 p 值，"
                    "越高越可信。"
                    + (
                        "虚线以上、两种方法方向也一致的才算有差异。右：算有差异的，横线是 95% 区间"
                        if found
                        else "虚线是界限，没有一个越过它"
                    ),
                    (
                        "Left: every feature tested, fold change and adjusted p of the less certain method. Right: those "
                        if found
                        else "Every feature tested, fold change and adjusted p of the less certain method; none "
                    )
                    + "supported by both methods",
                ),
            }
        ],
        settings=settings,
    )


if __name__ == "__main__":
    try:
        main()
    except (c.TableError, RuntimeError) as error:
        raise SystemExit(f"differential_abundance: {error}") from None
