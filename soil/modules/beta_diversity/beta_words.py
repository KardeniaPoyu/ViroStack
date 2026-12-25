"""What the report says of the tests: all distances together, first whether the groups differ, then in what way."""

import pandas as pd
from community import permanova
from community.text import both, p, quoted

BRAY, JACCARD, AITCHISON = "bray_curtis", "jaccard", "aitchison"
# Name, what it looks at (zh, en).
MEASURES = {
    BRAY: ("Bray-Curtis", "主要看丰度高的类群", "mostly the abundant taxa"),
    JACCARD: ("Jaccard", "只看有没有，不看多少", "presence only, not amounts"),
    AITCHISON: ("Aitchison", "看类群之间的比例", "ratios between taxa"),
}
NUMBERS = {1: "这种距离", 2: "两种距离都", 3: "三种距离都"}


def name(measure):
    return MEASURES[measure][0]


def explained(measures, zh=True):
    """What each distance looks at, once."""
    sep = "；" if zh else "; "
    return sep.join(f"{name(m)} {MEASURES[m][1 if zh else 2]}" for m in measures)


def shares(results, measures):
    """``12%（Bray-Curtis）、10%（Jaccard）``, or one number where all are the same."""
    rounded = [f"{100 * results[m]['overall'].r2:.0f}%" for m in measures]
    if len(set(rounded)) == 1:
        return rounded[0], rounded[0]
    return (
        "、".join(f"{share}（{name(m)}）" for share, m in zip(rounded, measures)),
        ", ".join(f"{share} ({name(m)})" for share, m in zip(rounded, measures)),
    )


def by_chance(test):
    """The share that groups of these sizes have on average when labels are dealt out at random (inside blocks)."""
    inside = 1 if pd.isna(test.block_r2) else 1 - test.block_r2
    return inside * test.df1 / (test.df1 + test.df2)


def about_all(results, labels, blocked):
    """Do the groups differ? One sentence for all distances, with what chance alone would give next to the shares."""
    usable = [m for m in results if results[m]["overall"].state in (permanova.TESTED, permanova.UNREACHABLE)]
    tests = {m: results[m]["overall"] for m in usable}
    values = {
        m: {"r2": t.r2, "by_chance": by_chance(t), "p": t.p, "p_adjusted": t.adjusted}
        for m, t in tests.items()
    }
    share, share_en = shares(results, usable)
    chance = [100 * by_chance(test) for test in tests.values()]
    count = labels.value_counts()
    groups = int((count >= permanova.MINIMUM).sum())
    chance = f"{min(chance):.0f}%" if round(min(chance)) == round(max(chance)) else span(chance)
    compared = f"分组占全部差异的 {share}；随便分成这样的 {groups} 组，平均也会占 {chance}"
    compared_en = (
        f"The groups account for {share_en} of all variation; dealt out at random such groups would have {chance} "
        "on average"
    )
    test = tests[usable[0]]
    if test.state == permanova.UNREACHABLE:
        values |= {"smallest_possible_p": test.smallest_p, "missing": test.missing}
        more = f"再加 {test.missing} 个区组" if blocked else f"每组再加 {test.missing} 个独立样品"
        more_en = (
            f"{test.missing} more blocks" if blocked else f"{test.missing} more independent samples per group"
        )
        text = (
            f"各组的群落组成有没有差别，这里下不了结论：样品太少，分组标签一共只有 {test.permutations} 种排法，p 最小也有 "
            f"{test.smallest_p:.2f}，差别再大也不可能显著。{more}才有可能检出。{compared}。"
        )
        text_en = (
            f"Whether the groups differ stays open: with so few samples there are only {test.permutations} ways to "
            f"assign the groups and p cannot go below {test.smallest_p:.2f}, however large the difference. It takes at "
            f"least {more_en}. {compared_en}."
        )
        return finish(results, text, text_en, values)

    yes = [m for m in usable if tests[m].adjusted < 0.05]
    no = [m for m in usable if m not in yes]
    listed = {m: f"{name(m)} {p(tests[m].adjusted)}" for m in usable}
    many = NUMBERS[len(usable)]
    if not no:
        text = f"各组的群落组成不同：{many}检出差别（PERMANOVA，校正后 {'，'.join(listed.values())}）。{compared}"
        text_en = f"The groups differ in composition for every distance (PERMANOVA, adjusted: {', '.join(listed.values())}). "
        text_en += compared_en
        if max(test.r2 for test in tests.values()) < 0.5:
            text += "。大部分差异不在组和组之间"
            text_en += ". Most of the variation is not between the groups"
    elif not yes:
        text = (
            f"没有检出各组的群落组成有差别：{many}没有（PERMANOVA，校正后 {'，'.join(listed.values())}）。{compared}。"
            "没有检出，不等于各组相同"
        )
        text_en = (
            f"No difference in composition between groups was detected for any distance (PERMANOVA, adjusted: "
            f"{', '.join(listed.values())}). {compared_en}. That does not show that the groups are equal"
        )
    else:
        text = (
            f"各组的群落组成是否不同，和用哪种距离有关：{'，'.join(listed[m] for m in yes)}，检出差别；"
            f"{'，'.join(listed[m] for m in no)}，没有检出（PERMANOVA，校正后）。{compared}"
        )
        text_en = (
            f"Whether the groups differ depends on the distance: detected with {', '.join(listed[m] for m in yes)}, not "
            f"with {', '.join(listed[m] for m in no)} (PERMANOVA, adjusted). {compared_en}"
        )
    text, text_en = f"{text}。", f"{text_en}."
    hints = [m for m in no if tests[m].p < 0.05]
    if hints:
        alone = "、".join(f"{name(m)}（{p(tests[m].p)}）" for m in hints)
        text += f"{alone}单看是显著的，但几种距离一起校正后不显著，只能当线索。"
        alone = ", ".join(f"{name(m)} ({p(tests[m].p)})" for m in hints)
        text_en += (
            f" On its own significant, but not after adjustment over the distances, a hint only: {alone}."
        )
    return finish(results, text, text_en, values)


def span(percent):
    return f"{min(percent):.0f}–{max(percent):.0f}%"


def finish(results, text, text_en, values):
    """The distances explained, and those that hold nothing to compare."""
    flat = [m for m in results if results[m]["overall"].state == permanova.CONSTANT]
    if flat:
        text += f"{'、'.join(map(name, flat))}：所有样品之间的距离都是 0，没有差别可比。"
        text_en += f" {', '.join(map(name, flat))}: all distances are 0; there is nothing to compare."
    rest = [m for m in results if m not in flat]
    text += f"（{explained(rest)}。）"
    text_en += f" ({explained(rest, zh=False)}.)"
    return {"text": both(text, text_en), "values": values}


def about_spread(results, labels):
    """Do samples lie further apart in some groups? If so a significant PERMANOVA need not mean another composition."""
    usable = [m for m in results if results[m]["overall"].state == permanova.TESTED]
    if not usable:
        return None
    differ = {m: results[m]["overall"].adjusted < 0.05 for m in usable}
    tested = [m for m in usable if results[m]["dispersion"].state == permanova.TESTED]
    if not tested:
        if not any(differ.values()):
            return None
        return {
            "text": both(
                "各组内部的离散程度没法检验，所以上面的差别也可能来自有的组里样品更杂。",
                "The spread within groups could not be tested and may be behind the difference.",
            ),
            "values": {},
        }
    values = {m: {"dispersion_p": results[m]["dispersion"].p} for m in tested}
    uneven = [m for m in tested if results[m]["dispersion"].p < 0.05]
    even = [m for m in tested if m not in uneven]
    listed = {m: f"{name(m)} {p(results[m]['dispersion'].p)}" for m in tested}
    if not uneven:
        text = (
            f"没有检出哪一组内部更杂（离散度检验 PERMDISP，{'，'.join(listed.values())}；样品少时它不灵敏）。"
        )
        text_en = f"No difference in spread within groups was detected (PERMDISP, {', '.join(listed.values())}; not a "
        text_en += "sensitive test with few samples)."
        if any(differ.values()):
            text += "所以上面的差别更可能来自组成本身。"
            text_en += " The difference above rather comes from composition."
        return {"text": both(text, text_en), "values": values}
    sizes, parts, parts_en = labels.value_counts(), [], []
    cases = {}
    for m in uneven:
        means = pd.Series(results[m]["scatter"]).groupby(labels.to_numpy(), sort=False).mean()
        means = means[[group for group in means.index if sizes[group] >= permanova.MINIMUM]]
        values[m]["mean_distance_to_median"] = means.to_dict()
        cases.setdefault((means.idxmax(), means.idxmin(), differ[m]), []).append(m)
    for (wide, tight, significant), measures in cases.items():
        found = "，".join(listed[m] for m in measures)
        text = f"各组内部的离散程度不同：{quoted(wide)} 的样品彼此差得最多，{quoted(tight)} 最少（PERMDISP，{found}）"
        text_en = f"Samples of {quoted(wide, zh=False)} differ most among themselves, those of {quoted(tight, zh=False)} "
        text_en += f"least (PERMDISP, {', '.join(listed[m] for m in measures)})"
        more = int(sizes[wide]) - int(sizes[tight])
        if significant and more < 0:
            text += "。上面的显著可能来自离散度，不一定是组成变了；而且最杂的组样品反而少，这时 p 值会严重偏小，不能当证据"
            text_en += ". The result above may come from that and not from a shift of composition; as the widest group has "
            text_en += "fewer samples, p is far too small: do not use it as evidence"
        elif significant and more == 0:
            text += "。上面的显著可能来自离散度，不一定是组成变了；请看排序图里各组的中心是不是分开"
            text_en += (
                ". The result above may come from that and not from a shift of composition; look whether the "
            )
            text_en += "centres of the groups are apart in the ordination"
        elif significant:
            text += (
                "。上面的显著有一部分可能来自离散度；不过最杂的组样品也多，这时检验偏保守，差别更可能是真的"
            )
            text_en += ". Part of the result above may come from that; the widest group is also the larger one, though, "
            text_en += "which makes the test cautious"
        elif more > 0:
            text += "。最杂的组样品也多，这时 PERMANOVA 偏保守，可能漏掉真实的差异"
            text_en += (
                ". The widest group is also the larger one, which makes PERMANOVA miss real differences"
            )
        parts.append(f"{text}。")
        parts_en.append(f"{text_en}.")
    if even:
        parts.append(f"没有检出离散程度差别的：{'，'.join(listed[m] for m in even)}。")
        parts_en.append(f"No difference in spread: {', '.join(listed[m] for m in even)}.")
    return {"text": both("".join(parts), " ".join(parts_en)), "values": values}


def about_pairs(results):
    """Which groups differ, for the distances with a difference; None for two groups."""
    measures = [m for m in results if results[m]["pairs"] and results[m]["overall"].adjusted < 0.05]
    if not measures:
        return None
    apart = {m: [pair for pair, t in results[m]["pairs"].items() if t.adjusted < 0.05] for m in measures}
    total = len(results[measures[0]]["pairs"])
    values = {m: {"pairs_different": len(apart[m]), "pairs": total} for m in measures}
    same = len({tuple(pairs) for pairs in apart.values()}) == 1
    parts, parts_en = [], []
    for m in measures[:1] if same else measures:
        tests, found = results[m]["pairs"], apart[m]
        lowest = min(test.smallest_p for test in tests.values()) * total
        if len(found) == total:
            zh, en = "每两组之间都不同", "every two groups differ"
        elif found:
            listed = [f"{quoted(a)} 和 {quoted(b)}" for a, b in found[:6]]
            listed_en = [f"{quoted(a, zh=False)} and {quoted(b, zh=False)}" for a, b in found[:6]]
            more, more_en = (
                ("等，全部见 permanova.tsv", ", all in permanova.tsv") if len(found) > 6 else ("", "")
            )
            zh = f"{total} 对里有 {len(found)} 对不同，{'，'.join(listed)}{more}"
            en = f"{len(found)} of {total} pairs differ, {', '.join(listed_en)}{more_en}"
            if len(found) <= 6 and (rest := [pair for pair in tests if pair not in found])[:4] == rest:
                zh += f"；没有检出差别的是 {'，'.join(f'{quoted(a)} 和 {quoted(b)}' for a, b in rest)}"
        elif lowest >= 0.05:
            values[m]["smallest_possible_pair_p"] = least = min(lowest, 1)
            zh = f"说不出是哪几组：每对的样品太少，校正后的 p 最小也有 {least:.2f}，两两比较不可能显著"
            en = f"which groups differ stays open: with so few samples the adjusted p cannot go below {least:.2f}"
        else:
            zh, en = "没有哪一对单独达到显著", "no single pair reaches significance"
        parts.append(zh if same else f"{name(m)}，{zh}")
        parts_en.append(en if same else f"{name(m)}, {en}")
    head = "两两比较（Holm 校正"
    head += f"，{NUMBERS[len(measures)]}一样）" if same and len(measures) > 1 else "）"
    return {
        "text": both(f"{head}：{'；'.join(parts)}。", f"Pairs (Holm): {'; '.join(parts_en)}."),
        "values": values,
    }
