#!/usr/bin/env python3
"""Build the static manual from local Markdown, source copy and case records."""

import html
import json
from pathlib import Path
import posixpath
import re
import tomllib
from urllib.parse import quote

import markdown
from latex2mathml.converter import convert

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "Source-Code"
ASSETS = "Source-Code/assets/"
VERSION = "TERPSICHORE-lyh2"
BOOK = VERSION + " 理想 MHD 稳定性手册"
CHANGELOG = VERSION + " 改动记录"
SOURCE_DIR = SOURCE / VERSION
RELEASE = html.escape(tomllib.loads((SOURCE_DIR / "pyproject.toml").read_text())["project"]["version"])


def rel(page, dest):
    if re.match(r"(?:https?://|mailto:)", dest):
        return dest
    path, sep, fragment = dest.partition("#")
    return posixpath.relpath(path, posixpath.dirname(page) or ".") + sep + fragment


def a(page, title, dest, active=False):
    return '<a href="' + html.escape(rel(page, dest), quote=True) + '"' + (
        ' aria-current="page"' if active else '') + '>' + html.escape(title) + '</a>'


def md(text):
    saved = []

    def stash(match):
        saved.append(match.group(0))
        return f"CODEBLOCKTOKEN{len(saved)-1}END"

    text = re.sub(r"```.*?```", stash, text, flags=re.S)

    def equation(match, display=False):
        value = convert(match.group(1).strip(), display="block" if display else "inline")
        return '<div class="equation">' + value + '</div>' if display else value

    text = re.sub(r"\$\$(.*?)\$\$", lambda m: equation(m, True), text, flags=re.S)
    text = re.sub(r"\\\[(.*?)\\\]", lambda m: equation(m, True), text, flags=re.S)
    text = re.sub(r"\\\((.*?)\\\)", equation, text, flags=re.S)
    for i, block in enumerate(saved):
        text = text.replace(f"CODEBLOCKTOKEN{i}END", block)
    value = markdown.markdown(text, extensions=["tables", "fenced_code", "toc", "sane_lists", "attr_list"])
    return re.sub(r"(<table>.*?</table>)", r'<div class="table-scroll">\1</div>', value, flags=re.S)


def frame(page, title, body, groups):
    nav = []
    for name, target, items in groups:
        links = ''.join('<li>' + a(page, label, url, page == url) + '</li>' for label, url in items)
        nav.append('<section><h2>' + a(page, name, target) + '</h2><ul>' + links + '</ul></section>')
    extra = ""
    if page == "Source-Code/search.html":
        extra += '<script defer src="assets/search-index.js"></script>'
    crumb = a(page, "TERPSICHORE 首页", "index.html")
    if page != "index.html":
        for name, target, items in groups:
            if any(dest == page for _, dest in items):
                crumb += " / " + a(page, name, target)
                break
        crumb += " / " + html.escape(title)
    return f'''<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title)} | TERPSICHORE</title><meta name="description" content="TERPSICHORE-lyh2 使用手册、TOML 输入参数、VMEC 与 DESC 平衡转换及稳定性算例">
<link rel="stylesheet" href="{rel(page,ASSETS+'book.css')}"><link rel="stylesheet" href="{rel(page,ASSETS+'terpsichore.css')}">
{extra}<script defer src="{rel(page,ASSETS+'site.js')}"></script></head><body>
<a class="book-skip" href="#book-reading">跳至正文</a>
<aside class="book-rail"><div class="book-head"><a class="book-brand" href="{rel(page,'index.html')}"><span>TERPSICHORE<small>lyh2 · {RELEASE} · 理想 MHD 稳定性手册</small></span></a>
<form class="book-find" role="search" action="{rel(page,'Source-Code/search.html')}"><input type="search" name="q" placeholder="搜索方程、参数或算例" aria-label="搜索全站" required></form></div>
<nav class="book-toc" aria-label="全站目录">{''.join(nav)}</nav></aside>
<div class="book-pane"><div class="book-crumb">{crumb}</div><main id="book-reading" class="book-document chapter" tabindex="-1">{body}
<footer><a href="{rel(page,'Source-Code/browse.html')}">TERPSICHORE-lyh2 源码</a> · <a href="{rel(page,'Source-Code/SOURCE_VERSION.json')}">版本与文件校验清单</a> · <a href="https://github.com/Yihui-L/TERPSICHORE-websites">网站仓库</a></footer></main></div>
<dialog id="image-dialog"><button type="button" id="close-image">关闭原图</button><img alt=""><p></p></dialog>
</body></html>'''


def parameter_id(row):
    return "param-" + re.sub(r"[^A-Za-z0-9_-]", "-", row["name"])


def parameter_table(rows):
    labels = ["参数", "类型", "含义", "单位", "wout 决定？", "用户指定？", "默认值", "推荐与条件", "源码"]
    cells = []
    for row in rows:
        source = row["source"]
        if not isinstance(source, list):
            source = [source]
        refs = []
        for reference in source:
            match = re.fullmatch(r"([^#:\s]+)(?:#L|:)(\d+)", reference)
            if not match:
                raise ValueError("Malformed source location: " + reference)
            path, line = match.groups()
            refs.append(f'<a href="browse.html?file={quote(path)}#L{line}">{html.escape(path)}:{line}</a>')
        default = row["default"]
        value = "必填" if default == "必填" else json.dumps(default, ensure_ascii=False)
        cols = [f'<code>{html.escape(row["name"])}</code>', html.escape(row["type"]),
                md(row["meaning"]), html.escape(row["units"]), md(row["wout"]),
                md(row["user"]), f"<code>{html.escape(value)}</code>",
                md(row["recommended"]), "<br>".join(refs)]
        content = ''.join(f'<td data-label="{label}">{v}</td>' for label, v in zip(labels, cols))
        group = html.escape(row["group"], quote=True)
        cells.append(f'<tr data-group="{group}" id="{parameter_id(row)}">{content}</tr>')
    options = ''.join('<option>'+html.escape(group)+'</option>' for group in dict.fromkeys(row["group"] for row in rows))
    headings = ''.join(f'<th scope="col">{title}</th>' for title in labels)
    return f'''<div class="param-tools"><label>检索参数<input id="parameter-query" type="search" placeholder="例如 ivac、al0、device"></label>
<label>参数分组<select id="parameter-group"><option value="">全部</option>{options}</select></label>
<button type="button" id="parameter-reset">重置</button></div>
<p id="parameter-count" role="status">共 {len(rows)} 个参数</p>
<div class="table-scroll"><table class="parameter-table"><thead><tr>{headings}</tr></thead><tbody>{''.join(cells)}</tbody></table></div>'''


def searchable(body):
    return html.unescape(re.sub(r"\s+", " ", re.sub('<[^>]+>', ' ', body))).strip()


def build():
    catalog = json.loads((SOURCE / "content" / "chapters.json").read_text())
    manifest = json.loads((SOURCE / "SOURCE_VERSION.json").read_text())
    if manifest["version"] != VERSION:
        raise ValueError("Sync the requested source version before building")
    pages = {}
    search = []
    groups = []
    for name in ("使用手册", "输入参数表", CHANGELOG):
        chapters = [c for c in catalog if c["group"] == name]
        links = [(c["title"], "Source-Code/"+c["slug"]+".html") for c in chapters]
        groups.append((name, links[0][1], links))
        for c, (_, page) in zip(chapters, links):
            body = md((SOURCE / "content" / c["file"]).read_text())
            if c.get("parameters"):
                rows = json.loads((SOURCE_DIR / c["parameters"]).read_text())
                body += parameter_table(rows)
                for row in rows:
                    details = " · ".join(str(row[k]) for k in ("meaning", "units", "recommended"))
                    search.append({"title": row["name"], "group": name,
                                   "url": page + '#' + parameter_id(row), "text": details})
            pages[page] = (c["title"], body)
            search.append({"title": c["title"], "group": name, "url": page,
                           "text": searchable(body)})
    groups[0][2].append(("源码浏览与下载", "Source-Code/browse.html"))
    manual_links = ''.join('<div><dt>'+a('Source-Code/index.html',c['title'],'Source-Code/'+c['slug']+'.html')+'</dt><dd>'+html.escape(c['group'])+'</dd></div>' for c in catalog)
    pages['Source-Code/index.html'] = ('完整目录', '<h1>TERPSICHORE-lyh2 完整目录</h1><dl class="book-list">'+manual_links+'</dl>')
    cases = []
    for file in sorted(ROOT.glob("EX-*/case.json")):
        info = json.loads(file.read_text())
        folder = file.parent.name
        page = folder+"/index.html"
        text = (file.parent/info.get("content", "README.md")).read_text()
        body = md(text)
        for fig in info.get("figures", []):
            image = fig["path"]
            if not (file.parent/image).is_file():
                raise FileNotFoundError(file.parent/image)
            body += f'''<figure><figcaption><strong>{html.escape(fig['title'])}</strong><br>{html.escape(fig.get('caption',''))}</figcaption><a href="{image}" data-full-image><img src="{image}" alt="{html.escape(fig['title'],quote=True)}" loading="lazy"></a></figure>'''
        pages[page] = (info["title"], body)
        cases.append((info["title"],page,info["summary"]))
        search.append({"title":info["title"],"group":"算例","url":page,"text":searchable(body)})
    groups.append(("算例", "index.html#cases", [(x,y) for x,y,_ in cases]))
    rows = ''.join('<div><dt>'+a('index.html',title,url)+'</dt><dd>'+html.escape(summary)+'</dd></div>' for title,url,summary in cases)
    home = f'''<h1>TERPSICHORE-lyh2 理想 MHD 稳定性手册</h1>
<p><strong>{RELEASE}</strong> 只需一份 TOML 配置和一个 VMEC NetCDF 或 DESC HDF5 平衡文件。指定扰动谱和边界条件后即可求解理想 MHD 本征值问题，无需预先生成 <code>fort.18</code>。</p>
<dl class="book-list"><div><dt><a href="Source-Code/physics.html">使用手册</a></dt><dd>了解物理模型，按<a href="Source-Code/build.html">安装说明</a>准备环境，用<a href="Source-Code/ipo.html">输入与输出指南</a>完成第一次计算。</dd></div>
<div><dt><a href="Source-Code/parameters.html">输入参数表</a></dt><dd>按 TOML 分组查找类型、含义、单位、默认值、选择依据和源码位置。</dd></div>
<div><dt><a href="Source-Code/lyh2.html">TERPSICHORE-lyh2 改动记录</a></dt><dd>查看 Python 实现、NVIDIA Warp 加速范围、<a href="Source-Code/wout2terps.html">平衡转换</a>和<a href="Source-Code/validation.html">模块校验</a>。</dd></div></dl>
<h2 id="cases">算例</h2><p>先看<a href="Source-Code/validation.html#benchmark">同输入耗时与残差对照</a>，再进入算例下载平衡、配置与模态数据。</p><dl class="book-list">'''+rows+'''</dl>
<p class="book-note">在动能为正且本征对通过核验时，负的势能与动能之比表示该解不稳定。一个本征向量可以含多个 Fourier 谐波；不能把单个主导谐波或一个稳定解当成整个模族的判据。</p>
<h2>源码与复现</h2><p>本站保存可独立下载的完整版本。复现算例时，请同时保留代码提交、平衡来源、配置和运行记录。</p>
<p><a href="Source-Code/browse.html">浏览源码</a> · <a href="Source-Code/TERPSICHORE-lyh2.zip">下载源码 ZIP</a> · <a href="Source-Code/TERPSICHORE-lyh2/LICENSE">Apache 2.0 许可</a></p>'''
    pages["index.html"] = (BOOK, home)
    pages["Source-Code/search.html"] = ("全站搜索", '''<h1>全站搜索</h1><form id="search-form" role="search"><label for="search-query">检索使用手册、输入参数表、改动记录和算例</label><input id="search-query" type="search" name="q"></form><p id="search-count" role="status"></p><ol id="search-results"></ol><noscript>搜索需要 JavaScript，全部章节与参数表均可直接浏览。</noscript>''')
    options = []
    for entry in manifest["files"]:
        name = entry["path"]
        path = SOURCE_DIR / name
        if path.suffix.lower() in {".nc", ".npz", ".h5", ".npy", ".bin", ".png", ".zip"}:
            continue
        try:
            path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        title = html.escape(name, quote=True)
        options.append(f'<option value="{title}">{title}</option>')
    pages["Source-Code/browse.html"] = ("源码浏览与下载", f'''<h1>源码浏览与下载</h1>
<p>TERPSICHORE-lyh2 {RELEASE} · 源码提交 <code>{manifest["source_commit"][:12]}</code>。
<a href="SOURCE_VERSION.json">文件清单及 SHA-256</a>覆盖源码副本与压缩包。选择文本文件后，点击行号可取得指向该行的链接。</p>
<label for="source-file">源码文件</label> <select id="source-file" data-root="{VERSION}/">{''.join(options)}</select>
<p><a id="raw-source" href="{VERSION}/README.md" download>下载原文件</a> · <a href="{VERSION}.zip">整个版本 ZIP</a></p>
<p id="source-status" role="status"></p><div class="source-code" id="source-lines"></div>''')
    for page,(title,body) in pages.items():
        (ROOT/page).parent.mkdir(parents=True,exist_ok=True)
        (ROOT/page).write_text(frame(page,title,body,groups))
    (SOURCE/"assets/search-index.js").write_text("window.bookIndex="+json.dumps(search,ensure_ascii=False,separators=(',',':'))+";\n")
    (SOURCE/"content/navigation.json").write_text(json.dumps(groups,ensure_ascii=False,indent=2)+"\n")
    print(json.dumps({"pages":len(pages),"chapters":len(catalog),"cases":len(cases),"search_entries":len(search)},ensure_ascii=False))


if __name__ == "__main__":
    build()
