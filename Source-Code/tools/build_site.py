#!/usr/bin/env python3
"""Build the static manual from local Markdown, source copy and case records."""

import hashlib
import html
import json
from pathlib import Path
import posixpath
import re
import sys

import markdown
from latex2mathml.converter import convert

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "Source-Code"
ASSETS = "Source-Code/assets/"
BOOK = "TERPSICHORE 理想 MHD 稳定性手册"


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
    value = markdown.markdown(text, extensions=["tables", "fenced_code", "toc", "sane_lists"])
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
        crumb += " / " + html.escape(title)
    return f'''<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title)} | TERPSICHORE</title><meta name="description" content="TERPSICHORE源码知识、wout2terps转换约定与官方算例同参数对比">
<link rel="stylesheet" href="{rel(page,ASSETS+'book.css')}"><link rel="stylesheet" href="{rel(page,ASSETS+'terpsichore.css')}">
{extra}<script defer src="{rel(page,ASSETS+'site.js')}"></script></head><body>
<a class="book-skip" href="#book-reading">跳至正文</a>
<aside class="book-rail"><div class="book-head"><a class="book-brand" href="{rel(page,'index.html')}"><span>TERPSICHORE<small>理想 MHD 稳定性手册</small></span></a>
<form class="book-find" role="search" action="{rel(page,'Source-Code/search.html')}"><input type="search" name="q" placeholder="搜索方程、参数或算例" aria-label="搜索全站" required></form></div>
<nav class="book-toc" aria-label="全站目录">{''.join(nav)}</nav></aside>
<div class="book-pane"><div class="book-crumb">{crumb}</div><main id="book-reading" class="book-document chapter" tabindex="-1">{body}
<footer>源码基线：TERPSICHORE-lyh1 · <a href="{rel(page,'Source-Code/SOURCE_VERSION.json')}">版本与文件校验清单</a> · <a href="https://github.com/Yihui-L/TERPSICHORE-websites">网站仓库</a></footer></main></div>
<dialog id="image-dialog"><button type="button" id="close-image">关闭原图</button><img alt=""><p></p></dialog>
</body></html>'''


def parameter_table(rows):
    cells = []
    for row in rows:
        name = row.get("name", "")
        source = row.get("source", "")
        if isinstance(source, list):
            source = "; ".join(source)
        link = html.escape(str(source))
        match = re.search(r"(?:TERPSICHORE-lyh1/)?((?:srcs|wout2terps)/[^#:\s]+)(?:#L|:)(\d+)", str(source))
        if match:
            path, line = match.groups()
            link = f'<a href="browse.html?file={html.escape(path,quote=True)}#L{line}">{html.escape(path)}:{line}</a>'
        values = [name, row.get("type", ""), row.get("meaning",row.get("description","")), row.get("wout",""), row.get("user",""), row.get("default", ""), row.get("recommended", "")]
        cells.append('<tr data-group="'+html.escape(row.get('group',''),quote=True)+'" id="param-'+re.sub(r'[^A-Za-z0-9_-]', '-', name)+'">'+''.join('<td>'+md(str(v))+'</td>' for v in values)+'<td>'+link+'</td></tr>')
    options = ''.join('<option>'+html.escape(group)+'</option>' for group in dict.fromkeys(row.get('group','') for row in rows))
    return '''<div class="param-tools"><label>检索参数<input id="parameter-query" type="search" placeholder="例如 AL0、NOWALL、iotas"></label><label>参数分组<select id="parameter-group"><option value="">全部</option>'''+options+'''</select></label></div>
<p id="parameter-count" role="status"></p><div class="table-scroll"><table class="parameter-table"><thead><tr><th>参数</th><th>类型</th><th>含义</th><th>wout 决定？</th><th>用户指定？</th><th>模板/样例值</th><th>推荐与条件</th><th>源码</th></tr></thead><tbody>'''+''.join(cells)+'</tbody></table></div>'


def build():
    catalog = json.loads((SOURCE / "content" / "chapters.json").read_text())
    pages = {}
    search = []
    groups = []
    for name in ("源码知识", "改动记录"):
        chapters = [c for c in catalog if c["group"] == name]
        links = [(c["title"], "Source-Code/"+c["slug"]+".html") for c in chapters]
        groups.append((name, links[0][1], links))
        for c, (_, page) in zip(chapters, links):
            text = (SOURCE / "content" / c["file"]).read_text()
            body = md(text)
            if c.get("parameters"):
                rows = json.loads((SOURCE / "content" / c["parameters"]).read_text())
                if isinstance(rows, dict):
                    rows = rows.get("parameters", list(rows.values()))
                body += parameter_table(rows)
                for row in rows:
                    search.append({"title":row["name"],"group":"输入参数","url":page+'#param-'+re.sub(r'[^A-Za-z0-9_-]', '-', row["name"]),"text":json.dumps(row,ensure_ascii=False)})
            pages[page] = (c["title"], body)
            search.append({"title":c["title"],"group":name,"url":page,"text":re.sub('<[^>]+>', ' ', body)})
    groups[0][2].append(("源码浏览与下载", "Source-Code/browse.html"))
    manual_links = ''.join('<div><dt>'+a('Source-Code/index.html',c['title'],'Source-Code/'+c['slug']+'.html')+'</dt><dd>'+html.escape(c['group'])+'</dd></div>' for c in catalog)
    pages['Source-Code/index.html'] = ('源码知识与改动记录', '<h1>源码知识与改动记录</h1><p>以下章节以本站公开保存的 TERPSICHORE-lyh1 源码为依据；每项实际计算与参考结果分别记录在算例页。</p><dl class="book-list">'+manual_links+'</dl>')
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
        search.append({"title":info["title"],"group":"算例","url":page,"text":re.sub('<[^>]+>',' ',body)})
    groups.append(("算例", "index.html#cases", [(x,y) for x,y,_ in cases]))
    rows = ''.join('<div><dt>'+a('index.html',title,url)+'</dt><dd>'+html.escape(summary)+'</dd></div>' for title,url,summary in cases)
    home = '''<h1>TERPSICHORE 理想 MHD 稳定性手册</h1>
<p>从三维磁流体平衡出发，构造位移扰动的势能与动能二次型，求解理想 MHD 本征值问题。本站以 TERPSICHORE-lyh1 的实际源码为依据，说明平衡文件如何进入程序、输入如何选择，以及本征解如何验证。</p>
<dl class="book-list"><div><dt>源码知识</dt><dd>物理模型、平衡重构、矩阵与迭代、输入参数及输出判读；提供可定位至行号的源码浏览器。</dd></div>
<div><dt>改动记录</dt><dd>区分上游求解器、lyh1 集成构建和 wout2terps 转换器，明确网格、符号、归一化与校验范围。</dd></div></dl>
<p class="book-note">稳定性属于完整的本征向量；一个主导 Fourier 谐波不是独立的稳定性判据。在动能为正、本征对已核验的前提下，最终 WP/WK 为负表示该解不稳定；稳定的单个本征解不能证明整个模族稳定。</p>
<h2 id="cases">官方算例与同参数重算</h2><dl class="book-list">'''+rows+'''</dl>
<h2>来源与可重复执行</h2><p>网站公开保存实际源码副本、输入与对比数据，浏览和常规构建不依赖私有源码仓库。原求解器许可及引用说明随源码保存。</p>
<p><a href="Source-Code/TERPSICHORE-lyh1/README.md">lyh1 使用说明</a> · <a href="Source-Code/TERPSICHORE-lyh1/LICENSE">上游 Apache 2.0 许可</a> · <a href="Source-Code/TERPSICHORE-lyh1.zip">下载源码 ZIP</a></p>'''
    pages["index.html"]=(BOOK,home)
    pages["Source-Code/search.html"]=("全站搜索",'''<h1>全站搜索</h1><form id="search-form" role="search"><label for="search-query">检索源码知识、改动记录、参数和算例</label><input id="search-query" type="search" name="q"></form><p id="search-count" role="status"></p><ol id="search-results"></ol><noscript>搜索需要 JavaScript，全部章节与参数表均可直接浏览。</noscript>''')
    files = sorted(p.relative_to(SOURCE/"TERPSICHORE-lyh1").as_posix() for p in (SOURCE/"TERPSICHORE-lyh1").rglob("*") if p.is_file())
    options = ''.join('<option value="'+html.escape(p,quote=True)+'">'+html.escape(p)+'</option>' for p in files)
    pages["Source-Code/browse.html"]=("源码浏览与下载",'''<h1>源码浏览与下载</h1><p>这里读取本站保存的实际源码副本，行号与源码校验清单对应。选择文件后可查看、搜索或下载原文件。</p><label for="source-file">源码文件</label><select id="source-file">'''+options+'''</select><p><a id="raw-source" href="TERPSICHORE-lyh1/README.md">下载原文件</a> · <a href="TERPSICHORE-lyh1.zip">整个版本 ZIP</a></p><p id="source-status" role="status"></p><div class="source-code" id="source-lines"></div>''')
    for page,(title,body) in pages.items():
        (ROOT/page).parent.mkdir(parents=True,exist_ok=True)
        (ROOT/page).write_text(frame(page,title,body,groups))
    (SOURCE/"assets/search-index.js").write_text("window.bookIndex="+json.dumps(search,ensure_ascii=False,separators=(',',':'))+";\n")
    (SOURCE/"content/navigation.json").write_text(json.dumps(groups,ensure_ascii=False,indent=2)+"\n")
    print(json.dumps({"pages":len(pages),"chapters":len(catalog),"cases":len(cases),"search_entries":len(search)},ensure_ascii=False))


if __name__ == "__main__":
    build()
