"""Rede pequena usada para demonstrar o Girvan-Newman."""

from __future__ import annotations

import networkx as nx

_CLUBE = {"Mr. Hi": "instrutor (Mr. Hi)", "Officer": "presidente (Officer)"}


def criar_grafo_exemplo() -> nx.Graph:
    """Clube de caratê de Zachary (1977): 34 membros e 78 amizades.

    É o exemplo clássico do artigo de Girvan e Newman (2002): o clube se
    dividiu em dois após um conflito entre o instrutor e o presidente, e o
    algoritmo recupera essa divisão a partir apenas das arestas.
    """
    original = nx.karate_club_graph()
    grafo = nx.Graph()
    grafo.add_nodes_from(original.nodes())
    grafo.add_edges_from(original.edges())  # sem pesos
    return grafo


def detalhes_exemplo() -> dict[int, str]:
    """Grupo que cada membro seguiu após a divisão real do clube."""
    original = nx.karate_club_graph()
    return {
        no: f"Seguiu o {_CLUBE[dados['club']]}"
        for no, dados in original.nodes(data=True)
    }
