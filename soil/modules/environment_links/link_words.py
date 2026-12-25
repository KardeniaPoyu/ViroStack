"""What the numbers of environment_links say. Every function returns (Chinese, English, values)."""

import numpy as np
from community.factors import with_shares
from community.text import some

SET_NAMES = {"climate": "气候", "soil": "土壤", "space": "空间位置", "environment": "环境因子"}
LISTED = 5  # correlations told one by one
NEARNESS = "它们的关系可能只是因为离得近的地方群落和土壤都相似，也可能是样品太少，分不开"


def percent(value):
    return f"{100 * value:.1f}%"


def p_text(p):
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def plain_number(value):
    """Digits a reader can take in: no exponent, no trailing zeros."""
    return f"{value:,.4f}".rstrip("0").rstrip(".")


def about_factors(tested, spatial, alpha):
    """Every factor alone; with a map, first those that nearness does not explain away."""
    values = {r.factor: r.adjusted_r2 for r in tested.itertuples()}
    clear, best = tested[tested["q"] <= alpha], tested.iloc[0]
    if clear.empty:
        return (
            f"{len(tested)} 个因子单独检验都没有达到显著（解释最多的是 {best['factor']}，校正 R² {percent(best['adjusted_r2'])}，"
            f"校正后 {p_text(best['q'])}）。没有找到关系，不等于没有关系。",
            f"None of {len(tested)} factors is significant alone; this is not evidence of no relation.",
            values,
        )
    if not spatial:
        listed, listed_en = with_shares(clear, 1)
        return (
            f"{len(tested)} 个因子单独检验，{len(clear)} 个和群落差异显著相关，括号里是它一个能解释的份额（校正 R²）：{listed}。",
            f"Alone, {len(clear)} of {len(tested)} factors are related to community differences (adjusted R2): "
            f"{listed_en}.",
            values,
        )
    holds = clear["q_beyond_space"] <= alpha
    stay, lost = clear[holds], clear[~holds]
    if len(stay):
        parts, parts_en = [], []
        for r in stay.itertuples():
            few, few_en = (f"，只测了 {r.samples} 个样品", f", {r.samples} samples") if r.few else ("", "")
            left = percent(r.adjusted_r2_beyond_space)
            parts.append(f"{r.factor}（{percent(r.adjusted_r2)}，扣除后 {left}{few}）")
            parts_en.append(f"{r.factor} ({percent(r.adjusted_r2)}, beyond space {left}{few_en})")
        zh = (
            f"和群落差异关系最明确的因子有 {len(stay)} 个，扣除地理位置的影响后仍然显著：{'、'.join(parts)}。"
            "百分数是它一个能解释的群落差异（校正 R²）。"
        )
        en = f"Related to community differences also beyond space (adjusted R2): {', '.join(parts_en)}."
    else:
        zh = "扣除地理位置的影响后，没有一个因子和群落差异的关系仍然显著。"
        en = "Beyond space, no factor is significantly related to community differences."
    if len(lost):
        listed, listed_en = with_shares(lost, 1)
        zh += (
            f"单独看显著、扣除后不显著的{'还' if len(stay) else ''}有 {len(lost)} 个：{listed}。{NEARNESS}。"
        )
        en += f" Significant only without allowing for space: {listed_en}."
    if absent := [r.factor for r in tested.itertuples() if not r.q <= alpha]:
        zh += f"没有检出关系的：{some(absent)}。"
    return zh, en, values


def about_joint(kept, selected, tested, final, joint, spatial, alpha):
    """Several factors in one model: which were chosen, and why that is not the list of the sentence before."""
    if not selected:
        return (
            f"几个因子一起看（{'、'.join(kept)}），整体没有达到显著（{p_text(joint.p)}），所以没有再挑选因子。",
            f"All factors together are not significant ({p_text(joint.p)}), so none was selected.",
            {"adjusted_r2": joint.adjusted, "p": joint.p},
        )
    zh = (
        f"几个因子一起放进模型，逐步选出 {'、'.join(selected)}，{'合起来' if len(selected) > 1 else ''}解释 {percent(final.adjusted)} 的"
        f"群落差异（校正 R²，{p_text(final.p)}）。"
    )
    en = f"Together, {', '.join(selected)} were selected; adjusted R2 {percent(final.adjusted)} ({p_text(final.p)})."
    column = "q_beyond_space" if spatial else "q"
    alone = tested.set_index("factor")[column]
    only_here = [name for name in selected if not alone[name] <= alpha]
    if only_here:
        zh += (
            f"其中 {'、'.join(only_here)} 单独看{'、扣除地理位置后' if spatial else ''}并不显著，"
            "是在模型里已经有别的因子时才有补充。"
        )
    if left := [name for name in kept if name not in selected]:
        zh += f"没有选进来的（{some(left)}）不等于没有关系：它们和选出的因子重叠，再加进去没有明显的补充。"
    return zh, en, {"adjusted_r2": final.adjusted, "p": final.p, "selected": selected}


def about_partition(split):
    """Fractions in plain words: what only one set explains, what cannot be told apart, what nothing explains."""
    only = split[split["p"].notna()]
    names = [r.fraction.removesuffix(" only") for r in only.itertuples()]
    shared = split[split["fraction"].str.startswith("shared")]["adjusted_r2"].sum()
    rest = split.iloc[-1]["adjusted_r2"]
    zh = "，".join(
        f"只有{SET_NAMES.get(name, name)}能解释的占 {percent(r.adjusted_r2)}（{p_text(r.p)}）"
        for name, r in zip(names, only.itertuples())
    )
    en = ", ".join(f"{r.fraction} {percent(r.adjusted_r2)}" for r in only.itertuples())
    return (
        f"把群落差异拆开看（校正 R²）：{zh}，{'两者' if len(only) == 2 else '几组'}都能解释、分不清归谁的占 {percent(shared)}，"
        f"都解释不了的占 {percent(rest)}。",
        f"Variation partitioning: {en}, shared {percent(shared)}, unexplained {percent(rest)}.",
        dict(zip(split["fraction"], split["adjusted_r2"])),
    )


def members(sets, space_names):
    """Which columns stand behind the names of the sets, for the caption of their figure."""
    zh = [f"{SET_NAMES.get(name, name)}是 {'、'.join(columns)}" for name, columns in sets.items()]
    if space_names:
        patterns = sum(name.startswith("mem") for name in space_names)
        parts = ["经纬度"] if len(space_names) > patterns else []
        parts += [f"{patterns} 个描述“哪些样品离得近”的变量（dbMEM）"] if patterns else []
        zh.append(f"空间位置是{'和 '.join(parts)}")
    return "；".join(zh)


def seen_in(row, total):
    """The number of samples behind a correlation, where the factor was not measured in all of them."""
    few = row["samples"] < total
    return (f"，{row['samples']} 个样品", f", {row['samples']} samples") if few else ("", "")


def about_taxa(taxa, total, alpha):
    """Main taxa and factors: with a map, those that nearness does not explain away come first."""
    tried = int(taxa["p"].notna().sum())
    sure = taxa[taxa["q"] <= alpha].sort_values("spearman", key=np.abs, ascending=False, kind="stable")
    if sure.empty:
        return (
            f"主要类群和因子的 {tried} 个相关，校正后没有一个显著。",
            "No taxon-factor correlation is significant after adjustment.",
            {"significant": 0},
        )

    def listed(rows, zh):
        return some(
            [
                f"{r['taxon']} {'和' if zh else 'with'} {r['factor']}"
                + (f"（ρ = {r['spearman']:.2f}" if zh else f" (rho {r['spearman']:.2f}")
                + seen_in(r, total)[0 if zh else 1]
                + ("）" if zh else ")")
                for _, r in rows.iterrows()
            ],
            LISTED,
            zh,
        )

    top = sure.iloc[0]
    values = {
        "significant": len(sure),
        "taxon": top["taxon"],
        "factor": top["factor"],
        "rho": top["spearman"],
    }
    if "q_beyond_space" not in taxa:
        return (
            f"主要类群和因子的 {tried} 个相关里，校正后有 {len(sure)} 个显著（Spearman ρ）：{listed(sure, True)}。",
            f"{len(sure)} of {tried} taxon-factor correlations are significant: {listed(sure, False)}.",
            values,
        )
    stays = sure[sure["q_beyond_space"] <= alpha]
    values["significant_beyond_space"] = len(stays)
    zh = f"主要类群和因子的 {tried} 个相关里，校正后有 {len(sure)} 个显著"
    if len(stays):
        zh += f"，扣除地理位置的影响后还剩 {len(stays)} 个（Spearman ρ）：{listed(stays, True)}。"
        en = f"{len(sure)} of {tried} taxon-factor correlations are significant, {len(stays)} of them also beyond "
        en += f"space: {listed(stays, False)}."
        if not top["q_beyond_space"] <= alpha:
            zh += (
                f"不扣除时最强的 {listed(sure.head(1), True)}不在其中（扣除后校正 {p_text(top['q_beyond_space'])}），"
                "不能排除只是因为离得近。"
            )
            en += f" The strongest without allowing for space, {listed(sure.head(1), False)}, is not one of them."
    else:
        zh += (
            f"，最强的是 {listed(sure.head(1), True)}。但扣除地理位置的影响后一个都不剩：这些相关可能只是因为离得近的地方本来就相似，"
            "也可能是样品太少，分不开。"
        )
        en = (
            f"{len(sure)} of {tried} taxon-factor correlations are significant; strongest: "
            f"{listed(sure.head(1), False)}. None of them remains once nearness is allowed for: they may come from "
            "nearby places being alike, or the samples are too few to tell."
        )
    return zh, en, values


def about_distance(r, p, slope, falls):
    values = {"mantel_rho": r, "p": p, "slope_per_log10_km": slope}
    if falls:
        way = "降低" if slope < 0 else "升高"
        return (
            f"离得越远群落越不同（Mantel ρ = {r:.2f}，{p_text(p)}）：距离每增加到 10 倍，相似度（1 − Bray-Curtis，0 到 1）{way} "
            f"{abs(slope):.3f}。",
            f"Communities differ more with distance (Mantel rho {r:.2f}, {p_text(p)}); similarity changes {slope:+.3f} "
            "per tenfold distance.",
            values,
        )
    return (
        f"没有看到“离得越远群落越不同”（Mantel ρ = {r:.2f}，{p_text(p)}）。",
        f"No distance decay (Mantel rho {r:.2f}, {p_text(p)}).",
        values,
    )


def about_far_values(found, notes):
    """One warning per factor, however many samples it has that lie far from the others."""
    for name in dict.fromkeys(item[0] for item in found):
        own = [item for item in found if item[0] == name]
        middle = plain_number(own[0][3])
        listed = some([f"{sample}（{plain_number(value)}）" for _, sample, value, _ in own], LISTED)
        listed_en = some(
            [f"{sample} ({plain_number(value)})" for _, sample, value, _ in own], LISTED, zh=False
        )
        notes.say(
            f"{name} 有 {len(own)} 个样品和其他样品差得很远：{listed}，中位数是 {middle}。请先查是不是录入错误或单位不同。"
            "这样的值会左右按距离做的检验（dbRDA），真的关系可能因此查不出来；按秩算的相关不受影响，所以两处结论可能对不上。",
            f"{name} lies far from the median of {middle} in {listed_en}; check it before reading the tests.",
        )
