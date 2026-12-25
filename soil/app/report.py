"""One HTML file from the modules' summary.json. It quotes them; it adds no reading of its own."""

from __future__ import annotations

import base64
import io
import json
import re
from html import escape
from pathlib import Path
from typing import Iterable

from community.design import ONCE

from .intake import CONFIG, HOW, OVERVIEW, RESULTS, ROLE_NAMES, config_line

NAME = "报告.html"
SETTING_NAMES = {
    "group": "分组列",
    "block": "区组列",
    "unit": "重复取样列",
    "variables": "环境因子",
    "latitude": "纬度列",
    "longitude": "经度列",
}
STYLE = """
:root{--ink:#1d2b26;--soft:#5b6b64;--line:#d9e0dc;--ground:#f5f7f5;--card:#fff;--mark:#0b6b4f;--warn:#8a4b00;--warnbg:#fff5e6}
*{box-sizing:border-box}body{margin:0;background:var(--ground);color:var(--ink);
font:16px/1.75 "PingFang SC","Microsoft YaHei","Noto Sans CJK SC",sans-serif}
main{max-width:960px;margin:0 auto;padding:32px 20px 80px}h1{font-size:28px;margin:0 0 4px}
h2{font-size:21px;margin:44px 0 12px;padding-bottom:6px;border-bottom:2px solid var(--mark)}
h3{font-size:18px;margin:0 0 4px}p{margin:8px 0}.soft{color:var(--soft);font-size:14px}
.card{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:18px 20px;margin:16px 0;overflow-wrap:anywhere}
.key{display:grid;grid-template-columns:200px 1fr;gap:18px;align-items:start}.key img{width:100%;border:1px solid var(--line)}
.key.alone{grid-template-columns:1fr}.lead{font-weight:600}.limit{border-left:3px solid #d9a441;padding-left:12px;font-size:15px}
.warn{background:var(--warnbg);border-color:#ecc98f;color:var(--warn)}figure{margin:16px 0}figure img{max-width:100%}
figcaption{font-size:14px;color:var(--soft)}ul{padding-left:22px;margin:8px 0}a{color:var(--mark)}summary{cursor:pointer;color:var(--mark)}
table{border-collapse:collapse;font-size:14px}th,td{border-bottom:1px solid var(--line);padding:5px 14px 5px 0;text-align:left;vertical-align:top}
.wide{overflow-x:auto;margin:10px 0}.wide td,.wide th{white-space:nowrap}dt{font-weight:600;margin-top:10px}dd{margin:0}
code{font-size:13px}@media(max-width:640px){.key{grid-template-columns:1fr}}
@media print{body{background:#fff}.card{break-inside:avoid}details>*{display:block}}
"""

# Words that a reader without the code asked about, each explained only in a report that uses it: what to look
# for, the word, its meaning. Nothing in them depends on the data or on an analysis.
WORDS = (
    (
        "特征|类群",
        "特征、类群",
        "丰度表里的一行：一个 OTU、ASV、物种或基因。写成“Bradyrhizobium (148890)”的，前面是能分到的最细的名字，括号里是它在您的表里的编号。",
    ),
    (
        "独立样品",
        "独立样品",
        "能互相当重复的样品。同一块地取的几个样彼此相似，只能算一个；把它们当成几个重复，会报出本来没有的差别。",
    ),
    (
        "reads",
        "reads、抽平",
        "一条 reads 就是测到的一条序列。测得越多，看到的种类越多，所以要数种类时，每个样品只随机取同样多的 reads，这叫抽平。",
    ),
    (
        "覆盖度",
        "覆盖度",
        "估计群落里有多大比例的个体属于已经测到的类群。覆盖度 70%，就是还有大约 30% 的个体属于没测到的类群。",
    ),
    (
        "区组",
        "区组",
        "试验里一起安排的一组小区（例如同一块田的几个处理）。只在同一个区组里互相比，地块之间本来的差别就不会算到处理头上。",
    ),
    (
        r"\bp [=<]",
        "p 值",
        "假如各组其实没有差别，碰巧也能差这么多的可能性。习惯上小于 0.05 才算“检出”。没有检出不等于没有差别，也可能是样品太少。",
    ),
    (
        "校正后",
        "校正后的 p 值",
        "一次做很多个检验，总有几个碰巧小于 0.05，所以先把 p 值按检验的个数调大（Benjamini-Hochberg 法），再和 0.05 比。",
    ),
    ("95% ", "95% 区间", "真实的数多半在这个范围里。范围很宽，说明样品少，估不准。"),
    (
        "R²|解释",
        "R²、“解释”",
        "群落或多样性的差别里，有多大一部分能和这个因素对应上。样品少、分组多时，毫无关系的因素碰巧也能对应上一些，所以要看旁边写的“碰巧”是多少。对应得上不等于由它造成。",
    ),
    (
        "扣除(?:地理位置|空间)|空间自相关|离得近",
        "扣除地理位置",
        "离得近的样品，群落和土壤本来就像。先去掉只用位置就能说明的部分，剩下的才算土壤性质自己的。",
    ),
    ("VIF", "VIF", "一个因子能被其他因子推算出来的程度。太大时，数据分不清是哪一个在起作用。"),
    (
        "Bray-Curtis|Jaccard|Aitchison",
        "Bray-Curtis、Jaccard、Aitchison",
        "三种衡量两个样品的群落差多远的办法：按各类群的多少、只看有没有、按各类群之间的比例。",
    ),
    (
        "ρ",
        "ρ（秩相关）",
        "两样东西是不是一起变大变小：1 是完全一致，−1 是正好相反，0 是没有关系。只看高低次序，不怕个别特别大的值。",
    ),
)


def e(text) -> str:
    return escape(str(text), quote=True)


def picture(path: Path, width: int | None = None) -> str:
    """The PNG as a data URI, made smaller when only a thumbnail is needed."""
    raw = path.read_bytes()
    if width:
        from PIL import Image

        image = Image.open(io.BytesIO(raw)).convert("RGB")
        image.thumbnail((width, width * 2))
        small = io.BytesIO()
        image.save(small, "PNG", optimize=True)
        raw = small.getvalue()
    return "data:image/png;base64," + base64.b64encode(raw).decode()


def bullets(items, kind: str = "") -> str:
    return f"<ul{f' class={kind}' if kind else ''}>" + "".join(f"<li>{e(i)}</li>" for i in items) + "</ul>"


def in_soil_yaml(text: str, module: str, repeats: Iterable[str] = ()) -> str:
    """Advice written for the command line of a module, in the words of the file the reader has.

    Some modules have no setting for plots sampled repeatedly and ask for a block; soil.yaml keeps the two
    apart, so a column that ``repeats`` names is written there as the unit. Brackets that begin with 单独运行
    are for who runs a module by hand: the app has done by itself what they ask for.
    """

    def line(name: str, value: str) -> str:
        entry = config_line("unit" if name == "block" and value in repeats else name, value)
        if name in ("block", "group", "unit"):
            return f"在 {CONFIG} 里写“{entry}”"
        return f"在 {CONFIG} 里写“settings: {{{module}: {{{entry}}}}}”"

    text = re.sub(r"（单独运行(?:[^（）]|（[^（）]*）)*）", "", text)
    # The name of a column may itself have brackets, 地点（县）, but not half a pair
    text = re.sub(
        r"(?:加|用)? ?--set (\w+)=((?:[^，。；（）]|（[^（）]*）)+?) 重跑",
        lambda m: f"{line(m[1], m[2])}再运行一次",
        text,
    )
    return re.sub(
        r"(?:加|用)? ?--set (\w+)=((?:[^\s，。；（）]|（[^（）]*）)+)", lambda m: line(m[1], m[2]), text
    )


def reworded(record: dict, module: str, repeats: Iterable[str]) -> dict:
    """The record of a module with its advice as this reader can follow it."""
    for text in (*(f["text"] for f in record["findings"]), *record["limits"]):
        text["zh"] = in_soil_yaml(text["zh"], module, repeats)
    return record


def topic(limit: dict) -> str:
    """What a limit is about: the line it asks for in soil.yaml, else its own words but for what is in brackets.
    Of a note on the samples only what was done with them counts, not how it begins to say why."""
    text = limit["zh"]
    if advice := re.search(rf"在 {re.escape(CONFIG)} 里写“([^”]+)”", text):
        return advice[1]
    if limit.get("about") == "samples":
        text = text.split(ONCE["zh"])[-1]
    return re.sub("（[^（）]*）", "", text)


def common_limits(done: list[tuple[str, dict, dict]]) -> dict[str, tuple[dict, list[dict]]]:
    """Limits to say once, above the findings, {topic: (the fullest text, analyses)}: those of several analyses,
    and all that say which samples were used."""
    found: dict[str, list[tuple[dict, dict]]] = {}
    for _, entry, record in done:
        for limit in record["limits"]:
            found.setdefault(topic(limit), []).append((entry, limit))
    return {
        about: (max((limit for _, limit in given), key=lambda i: len(i["zh"])), [entry for entry, _ in given])
        for about, given in found.items()
        if len(given) > 1 or given[0][1].get("about") == "samples"
    }


def who(entries: list[dict], done: list[tuple[str, dict, dict]], zh: bool = True) -> str:
    """Which analyses, by name, or all but a few."""
    key = "title" if zh else "title_en"
    given = [entry.get(key) or entry["title"] for entry in entries]
    others = [entry.get(key) or entry["title"] for _, entry, _ in done if entry not in entries]
    if len(given) < 4 or len(others) > 3:
        return "、".join(given) if zh else ", ".join(given)
    if zh:
        return f"各项分析（{'、'.join(others)}除外）" if others else "各项分析"
    return f"All analyses except {', '.join(others)}" if others else "All analyses"


def on_samples(common: dict, done: list, language: str, reason: bool) -> list[str]:
    """Which samples every analysis used, one line for each way; why several count as one only in the first."""
    lines = []
    for limit, entries in common.values():
        if limit.get("about") != "samples":
            continue
        text, short = limit[language].strip(), limit[language].split(ONCE[language])[-1].strip()
        if short and (lines or not reason):
            text = short if language == "zh" else short[0].upper() + short[1:]
        whose = who(entries, done, language == "zh")
        lines.append(f"{whose}：{text}" if language == "zh" else f"{whose}: {text}")
    return lines


def shown(record: dict) -> list[dict]:
    return [f for f in record["figures"] if f["file"].lower().endswith(".png")]


def key_card(name: str, record: dict, base: Path, said: Iterable[str] = ()) -> str:
    figures = shown(record)
    image = ""
    if figures:
        image = (
            f'<a href="#{e(name)}"><img alt="{e(figures[0]["title"]["zh"])}" '
            f'src="{picture(base / figures[0]["file"], 640)}"></a>'
        )
    limit = next((i["zh"] for i in record["limits"] if topic(i) not in said), "")
    limit = f'<p class="limit">局限：{e(limit)}</p>' if limit else ""
    return (
        f'<div class="card key{"" if image else " alone"}">{image}<div>'
        f'<p class="lead">{e(record["findings"][0]["text"]["zh"])}</p>{limit}'
        f'<p class="soft"><a href="#{e(name)}">看这项分析的全部结果</a></p></div></div>'
    )


def data_card(state: dict, table: Path, notes: list[str]) -> str:
    """What went in: the samples of every group, which of them count as one, and which were used where."""
    parts = []
    if table.is_file():
        rows = [line.split("\t") for line in table.read_text(encoding="utf-8").splitlines()]
        head = "".join(f"<th>{e(cell)}</th>" for cell in rows[0])
        body = "".join(f"<tr>{''.join(f'<td>{e(cell)}</td>' for cell in row)}</tr>" for row in rows[1:])
        parts.append(f'<div class="wide"><table><tr>{head}</tr>{body}</table></div>')
    if told := [*state.get("counted", []), *notes]:
        parts.append(bullets(told))
    if not parts:
        return ""
    group = (state.get("roles") or {}).get("group")
    by = f"，按“{e(group)}”分组" if group else ""
    return f'<div class="card" id="samples"><h3>数据概况{by}</h3>{"".join(parts)}</div>'


def words(page: str) -> str:
    """The words of the page that need explaining."""
    text = re.sub(r"<[^>]*>", "", re.sub(r'src="data:[^"]*"', "", page))
    items = "".join(
        f"<dt>{e(term)}</dt><dd>{e(means)}</dd>" for sign, term, means in WORDS if re.search(sign, text)
    )
    if not items:
        return ""
    return f'<details class="card"><summary>怎么读这份报告：几个词的意思</summary><dl>{items}</dl></details>'


def section(name: str, entry: dict, record: dict, base: Path, said: Iterable[str] = ()) -> str:
    parts = [f'<section class="card" id="{e(name)}"><h3>{e(entry["title"])}</h3>']
    parts.append(f'<p class="soft">{e(record["question"]["zh"])}</p>')
    parts.append(bullets(f["text"]["zh"] for f in record["findings"]))
    for item in shown(record):
        parts.append(
            f'<figure><img alt="{e(item["title"]["zh"])}" src="{picture(base / item["file"])}">'
            f"<figcaption>{e(item['title']['zh'])}（<code>{e(item['file'])}</code>）</figcaption></figure>"
        )
    own = [i["zh"] for i in record["limits"] if topic(i) not in said]
    told = [i for i in record["limits"] if topic(i) in said]
    if own:
        parts.append(f'<div class="limit"><b>这项分析不能说明什么</b>{bullets(own)}</div>')
    if any(i.get("about") == "samples" for i in told):
        parts.append('<p class="soft">用了哪些样品，见<a href="#samples">数据概况</a>。</p>')
    if any(i.get("about") != "samples" for i in told):
        parts.append('<p class="soft">开头的<a href="#common">提醒</a>里也有说这项分析的。</p>')
    if record["tables"]:
        links = "".join(
            f'<li><a href="modules/{e(name)}/{e(t["file"])}">{e(t["file"])}</a>：{e(t["title"]["zh"])}</li>'
            for t in record["tables"]
        )
        parts.append(f"<details><summary>结果表（可以用 Excel 打开）</summary><ul>{links}</ul></details>")
    parts.append("</section>")
    return "".join(parts)


def value_text(value) -> str:
    if isinstance(value, list):
        return "、".join(map(str, value)) or "无"
    return "无" if value in (None, "") else str(value)


def methods(done: list[tuple[str, dict, dict]], software: str, common: dict) -> str:
    """One paragraph per analysis, and first what was done with the samples."""
    parts = []
    for language, heading, first in (("zh", "中文", "样品。"), ("en", "English", "Samples. ")):
        zh, end = language == "zh", "。" if language == "zh" else ". "
        used = on_samples(common, done, language, True)
        lines = [(first, ("" if zh else " ").join(used))] if used else []
        for _, entry, record in done:
            title = entry["title"] if zh else entry.get("title_en") or entry["title"]
            lines.append((title + end, record["method"][language].strip()))
        text = "".join(f"<p><b>{e(title)}</b>{e(line)}</p>" for title, line in lines)
        parts.append(f'<div class="card"><h3>{heading}</h3>{text}</div>')
    tools = {}
    for _, entry, _ in done:
        for tool in entry["tools"]:
            tools[(tool["name"], str(tool["version"]))] = tool
    rows = [f"{t['name']} {t['version']}（{t['licence']}）：{t['citation']}" for t in tools.values()]
    parts.append(
        f'<div class="card"><h3>软件版本</h3><p>{e(software)}</p>{bullets(rows) if rows else ""}</div>'
    )
    items = []
    for _, entry, record in done:
        settings = "；".join(
            f"{SETTING_NAMES.get(k, k)}={value_text(v)}" for k, v in record["settings"].items()
        )
        items.append(f"{entry['title']}：{settings or '无'}")
    parts.append(f'<details class="card"><summary>各项分析用的参数</summary>{bullets(items)}</details>')
    return "".join(parts)


def build(folder: Path, state: dict, changed: bool = False) -> Path:
    results = folder / RESULTS
    done, unsuited, other = [], [], []
    for name, entry in state["modules"].items():
        record_path = results / "modules" / name / "summary.json"
        if entry["status"] != "done":
            other.append((name, entry))
            continue
        record = json.loads(record_path.read_text(encoding="utf-8"))
        record = reworded(record, name, state.get("repeats", ()))
        (done if record["state"] == "completed" else unsuited).append((name, entry, record))
    page = ["<h1>土壤群落分析报告</h1>"]
    count = f"，{state['samples']} 个样品" if state.get("samples") else ""
    page.append(f'<p class="soft">{e(state["finished"])} 生成{count}</p>')
    if changed:
        page.append(
            '<div class="card warn"><b>表格在分析之后改过。</b>下面还是改之前的结果，请重新运行 run。</div>'
        )
    failed = [entry["title"] for _, entry in other if entry["status"] == "failed"]
    if failed:
        page.append(
            f'<div class="card warn"><b>有 {len(failed)} 项分析出错，没有结果：</b>{e("、".join(failed))}。'
            '原因见<a href="#undone">没有做成的分析</a>。</div>'
        )
    if state["guesses"]:
        page.append(
            '<div class="card warn"><b>先核对这几条。</b>这是程序看表猜的，猜错了下面的结果就不对。要改就把引号里的那一行写进 '
            f"{CONFIG}（{HOW}），再运行一次。{bullets(state['guesses'])}</div>"
        )
    common, asked = common_limits(done), "".join(state["guesses"])
    used = on_samples(common, done, "zh", not state.get("counted"))
    page.append(data_card(state, results / "tables" / OVERVIEW, used))
    items = [  # what is asked for above need not be asked for twice
        f"{limit['zh']}（{who(entries, done)}都有这一条）"
        for about, (limit, entries) in common.items()
        if limit.get("about") != "samples" and f"“{about}”" not in asked
    ]
    if items:
        page.append(f'<div class="card warn" id="common"><b>好几项分析都有的提醒</b>{bullets(items)}</div>')
    beginning = len(page)
    page.append("<h2>主要发现</h2>")
    leading = [item for item in done if item[2]["findings"]]
    if leading:
        page.append('<p class="soft">每项分析的第一条结论。</p>')
    else:
        page.append("<p>没有得到结论，原因见下面。</p>")
    page += [key_card(name, record, results / "modules" / name, common) for name, _, record in leading]
    if done:
        page.append("<h2>每项分析的全部结果</h2>")
        page += [
            section(name, entry, record, results / "modules" / name, common) for name, entry, record in done
        ]
    if unsuited or other:
        page.append('<h2 id="undone">没有做成的分析</h2>')
        for name, entry, record in unsuited:
            limits = bullets(i["zh"] for i in record["limits"])
            page.append(
                f'<div class="card" id="{e(name)}"><h3>{e(entry["title"])}：这组数据不适用</h3>'
                f'<p class="soft">{e(record["question"]["zh"])}</p>{limits}</div>'
            )
        for name, entry in other:
            if entry["status"] == "failed":
                note = (
                    f'<p class="soft">完整记录在 {RESULTS}/logs/{e(name)}.txt</p>' if "key" in entry else ""
                )
                page.append(
                    f'<div class="card" id="{e(name)}"><h3>{e(entry["title"])}：出错了</h3>'
                    f'<p class="soft">{e(entry["question"])}</p><p>{e(entry["error"])}</p>{note}</div>'
                )
        # Eight analyses that lack a table filled several pages and read like eight failures
        rest = [(name, entry) for name, entry in other if entry["status"] != "failed"]
        if rest:
            items = "".join(
                f"<li><b>{e(entry['title'])}</b>：{e(entry['question'])}<br>{e(entry['error'])}</li>"
                for _, entry in rest
            )
            skipped = any(entry["status"] == "skipped" for _, entry in rest)
            why = "缺它们要的表，或者您写了跳过" if skipped else "缺它们要的表"
            page.append(
                f'<details class="card"><summary>还有 {len(rest)} 项没有做：{why}。这不是出错，点开看各要什么</summary>'
                f"<ul>{items}</ul></details>"
            )
    if done:
        page.append("<h2>方法（改一改可以放进论文）</h2>")
        page.append(methods(done, state.get("software", ""), common))
    page.append("<h2>表格是怎么读的</h2><div class='card'>")
    page.append(bullets(f"{ROLE_NAMES.get(role, role)}：{name}" for role, name in state["found"].items()))
    page.append(bullets(state["changes"]) if state["changes"] else "<p>没有做任何转换。</p>")
    if state["notes"]:
        page.append(f"<p><b>注意</b></p>{bullets(state['notes'])}")
    page.insert(beginning, words("".join(page)))
    page.append("<p class='soft'>原来的文件没有改动；整理过的表在 soil_results/tables/。</p></div>")
    html = (
        '<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        f"<title>土壤群落分析报告</title><style>{STYLE}</style></head><body><main>"
        + "\n".join(page)
        + "</main></body></html>\n"
    )
    target = results / NAME
    target.write_text(html, encoding="utf-8")
    return target
