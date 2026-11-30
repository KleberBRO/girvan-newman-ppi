"""Reproduz os números do artigo para a rede de S. cerevisiae.

Uso (na raiz do projeto):
    python artigo/analise_levedura.py            # métricas e comunidades
    python artigo/analise_levedura.py --string   # + enriquecimento no STRING

A opção --string consulta a API pública do STRING v12.5 (envia apenas os
identificadores das proteínas das 12 maiores comunidades).
"""

from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

import networkx as nx
import numpy as np

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))

from girvan_newman_ppi.algorithms import girvan_newman  # noqa: E402
from girvan_newman_ppi.data import (  # noqa: E402
    carregar_string,
    construir_grafo_fisico,
    filtrar_interacoes_fisicas,
)

ARQUIVO = RAIZ / "data" / "4932.protein.physical.links.v12.5.txt.gz"
SCORE = 990
API = "https://version-12-5.string-db.org/api/json/"


def consultar_string(metodo: str, ids: list[str]):
    dados = urllib.parse.urlencode(
        {"identifiers": "\r".join(ids), "species": 4932, "caller_identity": "girvan_newman_ppi"}
    ).encode()
    with urllib.request.urlopen(urllib.request.Request(API + metodo, data=dados), timeout=120) as r:
        return json.load(r)


def main() -> None:
    interacoes = carregar_string(ARQUIVO)
    print(f"Arquivo: {len(interacoes):,} registros, escore mediano "
          f"{interacoes.combined_score.median():.0f}")

    print("\n# Tabela de filtros")
    for score in (150, 400, 700, 900, 950, 990):
        _, unicas = filtrar_interacoes_fisicas(interacoes, score)
        g = construir_grafo_fisico(unicas)
        comps = [len(c) for c in nx.connected_components(g)]
        print(f">= {score}: {g.number_of_nodes():,} proteínas, {g.number_of_edges():,} "
              f"interações, {len(comps)} componentes, maior {max(comps):,}")

    _, unicas = filtrar_interacoes_fisicas(interacoes, SCORE)
    g = construir_grafo_fisico(unicas)
    n, m = g.number_of_nodes(), g.number_of_edges()
    graus = np.array([d for _, d in g.degree()])
    comps = sorted(nx.connected_components(g), key=len, reverse=True)
    gigante = g.subgraph(comps[0])
    print(f"\n# Métricas topológicas (escore >= {SCORE})")
    print(f"proteínas {n:,} | interações {m:,} | componentes {len(comps)} | "
          f"maior {gigante.number_of_nodes():,}/{gigante.number_of_edges():,}")
    print(f"grau médio {2 * m / n:.2f} | mediano {np.median(graus):.0f} | máximo {graus.max()} | "
          f"grau 1: {(graus == 1).sum()} ({(graus == 1).mean():.1%})")
    print(f"densidade {nx.density(g):.4f} | agrupamento médio {nx.average_clustering(g):.3f} | "
          f"transitividade {nx.transitivity(g):.3f} | "
          f"assortatividade {nx.degree_assortativity_coefficient(g):.3f}")
    print(f"distância média (maior componente) {nx.average_shortest_path_length(gigante):.2f} | "
          f"diâmetro {nx.diameter(gigante)}")
    print("hubs:", sorted(g.degree(), key=lambda x: -x[1])[:10])
    print("distribuição de graus:", sorted(Counter(graus.tolist()).items()))

    inicio = time.perf_counter()
    resultado = girvan_newman(g)
    print(f"\n# Girvan-Newman ({time.perf_counter() - inicio:.1f} s, inclui compilação)")
    comunidades = resultado.comunidades()
    rotulo = {no: i for i, c in enumerate(comunidades) for no in c}
    internas = sum(rotulo[u] == rotulo[v] for u, v in g.edges())
    print(f"níveis {resultado.niveis} | divisões até o máximo {resultado.melhor_nivel} | "
          f"comunidades {len(comunidades)} | Q {resultado.modularidades.max():.4f} | "
          f"internas {internas:,} ({internas / m:.1%})")
    tamanhos = np.array([len(c) for c in comunidades])
    for a, b in ((2, 2), (3, 5), (6, 10), (11, 20), (21, 50), (51, 100), (101, 10**6)):
        sel = (tamanhos >= a) & (tamanhos <= b)
        print(f"  tamanho {a}-{b}: {sel.sum()} comunidades, {tamanhos[sel].sum()} proteínas")
    for i, c in enumerate(comunidades[:12]):
        sub = g.subgraph(c)
        externas = sum(1 for no in c for v in g[no] if rotulo[v] != i)
        hub = max(c, key=sub.degree)
        e = sub.number_of_edges()
        print(f"  C{i + 1}: {len(c)} proteínas, {e} internas, internas {e / (e + externas):.0%}, "
              f"hub {hub} ({sub.degree(hub)})")

    if "--string" in sys.argv:
        print("\n# Enriquecimento funcional (STRING)")
        for i, c in enumerate(comunidades[:12]):
            termos = consultar_string("enrichment", sorted(c))
            print(f"C{i + 1}:")
            for cat in ("Process", "Component", "KEGG"):
                for t in sorted((t for t in termos if t["category"] == cat), key=lambda t: t["fdr"])[:3]:
                    print(f"  {cat:9s} {t['description'][:60]:60s} "
                          f"{t['number_of_genes']}/{t['number_of_genes_in_background']} "
                          f"FDR={t['fdr']:.1e}")
            time.sleep(1.2)  # Intervalo pedido pelo STRING entre consultas.


if __name__ == "__main__":
    main()
