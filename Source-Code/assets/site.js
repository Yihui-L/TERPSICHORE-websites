"use strict";
document.addEventListener("DOMContentLoaded", () => {
  const query = document.querySelector("#parameter-query");
  if (query) {
    const rows = [...document.querySelectorAll(".parameter-table tbody tr")];
    const group = document.querySelector("#parameter-group");
    const apply = () => {
      const terms = query.value.toLowerCase().trim().split(/\s+/).filter(Boolean);
      let n = 0;
      for (const row of rows) {
        const text = row.textContent.toLowerCase();
        row.hidden = !terms.every(t => text.includes(t)) ||
          (group.value !== "" && row.dataset.group !== group.value);
        if (!row.hidden) n++;
      }
      document.querySelector("#parameter-count").textContent = "显示 " + n + " / " + rows.length + " 个参数";
    };
    function reset() {
      query.value = "";
      group.value = "";
      apply();
    }
    query.addEventListener("input", apply);
    group.addEventListener("change", apply);
    document.querySelector("#parameter-reset").addEventListener("click", reset);
    function reveal() {
      const row = document.getElementById(location.hash.slice(1));
      if (row && row.matches(".parameter-table tr")) {
        if (row.hidden) reset();
        row.scrollIntoView({block: "center"});
      }
    }
    apply();
    reveal();
    window.addEventListener("hashchange", reveal);
  }

  const search = document.querySelector("#search-query");
  if (search) {
    const list = document.querySelector("#search-results");
    search.value = new URLSearchParams(location.search).get("q") || "";
    const apply = () => {
      const terms = search.value.toLowerCase().trim().split(/\s+/).filter(Boolean);
      const hits = terms.length ? (window.bookIndex || []).filter(x =>
        terms.every(t => (x.title + " " + x.text).toLowerCase().includes(t))) : [];
      list.replaceChildren();
      for (const hit of hits) {
        const li = document.createElement("li"), a = document.createElement("a");
        const small = document.createElement("small"), p = document.createElement("p");
        a.textContent = hit.title;
        a.href = "../" + hit.url;
        small.textContent = hit.group;
        const text = hit.text.replace(/\s+/g, " ");
        const at = Math.max(0, text.toLowerCase().indexOf(terms[0]) - 50);
        p.textContent = (at ? "…" : "") + text.slice(at, at+180) + (text.length > at+180 ? "…" : "");
        li.append(a, small, p);
        list.append(li);
      }
      document.querySelector("#search-count").textContent = terms.length ?
        "找到 " + hits.length + " 项结果" : "输入方程、参数名或算例名称。";
    };
    document.querySelector("#search-form").addEventListener("submit", e => {
      e.preventDefault();
      history.replaceState(null, "", "?q=" + encodeURIComponent(search.value));
      apply();
    });
    search.addEventListener("input", apply);
    apply();
  }

  const dialog = document.querySelector("#image-dialog");
  document.querySelectorAll("a[data-full-image]").forEach(a => a.addEventListener("click", e => {
    if (!dialog.showModal || e.ctrlKey || e.metaKey || e.shiftKey) return;
    e.preventDefault();
    dialog.querySelector("img").src = a.href;
    dialog.querySelector("img").alt = a.querySelector("img").alt;
    dialog.querySelector("p").textContent = a.closest("figure").querySelector("figcaption").textContent;
    dialog.showModal();
  }));
  document.querySelector("#close-image").addEventListener("click", () => dialog.close());
  dialog.addEventListener("click", e => { if (e.target === dialog) dialog.close(); });

  const files = document.querySelector("#source-file");
  if (files) {
    const status = document.querySelector("#source-status"), lines = document.querySelector("#source-lines");
    let serial = 0;
    const load = async () => {
      const request = ++serial, file = files.value;
      const url = files.dataset.root + file.split("/").map(encodeURIComponent).join("/");
      document.querySelector("#raw-source").href = url;
      status.textContent = "正在读取源码…";
      lines.replaceChildren();
      try {
        const response = await fetch(url);
        if (!response.ok) throw Error(response.status);
        const text = await response.text();
        if (request !== serial) return;
        const fragment = document.createDocumentFragment();
        const rows = text.replace(/\r?\n$/, "").split(/\r?\n/);
        for (const [i, s] of rows.entries()) {
          const row = document.createElement("div"), n = document.createElement("a");
          const code = document.createElement("code");
          row.className = "source-line";
          row.id = "L" + (i+1);
          n.href = "#" + row.id;
          n.textContent = i + 1;
          code.textContent = s;
          row.append(n, code);
          fragment.append(row);
        }
        lines.append(fragment);
        status.textContent = file + " · " + rows.length + " 行";
        const target = document.getElementById(location.hash.slice(1));
        if (target && target.classList.contains("source-line")) target.scrollIntoView({block: "center"});
      } catch (error) {
        if (request === serial) status.textContent = "源码加载失败：" + error.message;
      }
    };
    const chosen = new URLSearchParams(location.search).get("file");
    files.value = chosen && [...files.options].some(x => x.value === chosen) ? chosen : "README.md";
    files.addEventListener("change", () => {
      history.replaceState(null, "", "?file=" + encodeURIComponent(files.value));
      load();
    });
    load();
  }
});
