#!/usr/bin/env python3
"""Leva o gráfico funcional por banco para o repositório público (rodar depois do 91 e do 89).

Grava no repositório:
  figures/functional/<banco>.png      um gráfico por banco, para os blocos clicáveis (<details>) do README
  docs/functional_annotation.html     página interativa autônoma (mesmo gráfico da página funcional do portal)
  results/functional/functional_charts.json
e atualiza, no README, o trecho entre os marcadores <!-- functional-charts --> e <!-- /functional-charts -->.
Da página do portal sai só o gráfico: o aviso aos coautores, o menu e os autores não vão para o repositório.
"""
import json
import pathlib
import re
import shutil
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

P = pathlib.Path.home() / "projetos/asf/seminigra"
PORTAL, REPO = P / "portal_mmerrillae", P / "melipona_merrillae"
FC = json.load(open(PORTAL / "data/functional_charts.json"))
PAGES = "https://thiagomaframg.github.io/melipona_merrillae"   # GitHub Pages, servido de docs/
SLUG = {"InterPro": "interpro", "Pfam": "pfam", "GO": "go", "KEGG KO": "kegg", "eggNOG": "eggnog_cog",
        "Swiss-Prot (insects)": "swissprot", "SignalP": "signalp", "Transmembrane helix (Phobius)": "phobius"}

plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
(REPO / "figures/functional").mkdir(parents=True, exist_ok=True)
for s in FC["sources"]:
    labels = [textwrap.fill(b[0], 52) for b in s["bars"]][::-1]
    values = [b[1] for b in s["bars"]][::-1]
    rows = sum(1 + lab.count("\n") * 0.6 for lab in labels)
    fig, ax = plt.subplots(figsize=(9, 0.9 + 0.26 * rows))
    y = range(len(values))
    ax.barh(y, values, color="#8a63a8")
    ax.set_yticks(list(y), labels)
    for i, v in enumerate(values):
        ax.text(v + max(values) * 0.008, i, f"{v:,}", va="center", fontsize=8, color="#6b7280")
    ax.set_xlim(0, max(values) * 1.1)
    ax.set_ylim(-0.7, len(values) - 0.3)
    ax.set_xlabel("genes")
    ax.set_title(s["title"], loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(REPO / f"figures/functional/{SLUG[s['name']]}.png", dpi=150, facecolor="white")
    plt.close(fig)

# página autônoma: o widget e o estilo são os da página do portal
page = (PORTAL / "functional.html").read_text()
widget = page[page.index('<div class="fx">'):page.index('<details class="fx-static">')]
css = (PORTAL / "assets/style.css").read_text()
(REPO / "docs/functional_annotation.html").write_text(f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Melipona merrillae — functional annotation</title>
<style>{css}</style></head><body>
<main><h1><i>Melipona merrillae</i> — functional annotation</h1>
<p class="sub">{FC['total']:,} protein-coding genes; longest isoform of each gene.
<a href="https://github.com/thiagomaframg/melipona_merrillae">Repository</a></p>
{widget}</main></body></html>
""")
(REPO / "docs/.nojekyll").write_text("")
(REPO / "results/functional").mkdir(parents=True, exist_ok=True)
shutil.copy(PORTAL / "data/functional_charts.json", REPO / "results/functional/functional_charts.json")

blocks = ["<!-- functional-charts -->", "#### Charts by database", "",
          "Click a database to open its chart.", ""]
for s in FC["sources"]:
    pct = 100 * s["n"] / FC["total"]
    blocks += [f"<details>\n<summary><b>{s['name']}</b>: {s['n']:,} genes ({pct:.1f}%)</summary>", "",
               f"![{s['title']}](figures/functional/{SLUG[s['name']]}.png)", "", s["note"], "", "</details>", ""]
blocks += [f"**[Open the interactive version]({PAGES}/functional_annotation.html)**: click a database in panel (a) and "
           "its chart appears in panel (b).", "<!-- /functional-charts -->"]
readme = (REPO / "README.md").read_text()
new, n = re.subn(r"<!-- functional-charts -->.*?<!-- /functional-charts -->", lambda m: "\n".join(blocks), readme,
                 flags=re.S)
assert n == 1, "faltam os marcadores no README"
(REPO / "README.md").write_text(new)
print("ok:", len(FC["sources"]), "gráficos, página interativa e README")
