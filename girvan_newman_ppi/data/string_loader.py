"""Leitura e preparação das interações físicas do STRING."""

from __future__ import annotations

import io
from pathlib import Path
from typing import BinaryIO

import networkx as nx
import pandas as pd

COLUNAS_OBRIGATORIAS = {"protein1", "protein2", "combined_score"}


def carregar_string(arquivo: str | Path | bytes | bytearray | BinaryIO) -> pd.DataFrame:
    """Carrega um arquivo de links do STRING (.txt ou .txt.gz).

    ``arquivo`` pode ser um caminho local, bytes (por exemplo, upload do Streamlit)
    ou um objeto binário com método ``read``.
    """
    if isinstance(arquivo, (str, Path)):
        fonte = str(arquivo)
        compressao = "gzip" if fonte.lower().endswith(".gz") else "infer"
    else:
        if isinstance(arquivo, (bytes, bytearray)):
            conteudo = bytes(arquivo)
        else:
            conteudo = arquivo.read()
            if hasattr(arquivo, "seek"):
                arquivo.seek(0)
        fonte = io.BytesIO(conteudo)
        compressao = "gzip" if conteudo[:2] == b"\x1f\x8b" else "infer"

    dados = pd.read_csv(
        fonte,
        sep=r"\s+",
        compression=compressao,
        dtype={"protein1": "string", "protein2": "string"},
    )
    dados.columns = dados.columns.str.lstrip("#")

    faltantes = COLUNAS_OBRIGATORIAS.difference(dados.columns)
    if faltantes:
        raise ValueError(
            "O arquivo não possui as colunas esperadas do STRING: "
            + ", ".join(sorted(faltantes))
        )

    dados["combined_score"] = pd.to_numeric(
        dados["combined_score"], errors="raise"
    )
    if dados.empty:
        raise ValueError("O arquivo STRING não contém interações.")
    if dados["combined_score"].isna().any():
        raise ValueError("Há linhas sem combined_score no arquivo STRING.")
    if not dados["combined_score"].between(0, 1000).all():
        raise ValueError("O combined_score deve estar entre 0 e 1000.")

    return dados


def filtrar_interacoes_fisicas(
    interacoes: pd.DataFrame,
    score_minimo: int = 700,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Filtra por confiança e consolida registros recíprocos A-B/B-A.

    Retorna (registros_filtrados, arestas_unicas). Para uma rede física não
    direcionada, A-B e B-A representam a mesma aresta; quando houver registros
    duplicados, conserva-se o maior combined_score.
    """
    if not 1 <= int(score_minimo) <= 1000:
        raise ValueError("O score mínimo deve estar entre 1 e 1000.")

    filtradas = interacoes.loc[
        interacoes["combined_score"] >= int(score_minimo),
        ["protein1", "protein2", "combined_score"],
    ].copy()

    filtradas = filtradas.loc[filtradas["combined_score"] > 0]
    if filtradas.empty:
        raise ValueError(
            f"Nenhuma interação possui combined_score >= {score_minimo}."
        )

    # Canonicalizar os pares para eliminar a duplicação recíproca do arquivo.
    primeiro = filtradas[["protein1", "protein2"]].min(axis=1)
    segundo = filtradas[["protein1", "protein2"]].max(axis=1)
    filtradas["protein1"] = primeiro
    filtradas["protein2"] = segundo

    unicas = (
        filtradas.groupby(["protein1", "protein2"], as_index=False)
        ["combined_score"].max()
    )
    return filtradas, unicas


def construir_grafo_fisico(arestas: pd.DataFrame) -> nx.Graph:
    """Constrói um grafo não direcionado; o score fica como atributo da aresta."""
    obrigatorias = {"protein1", "protein2", "combined_score"}
    faltantes = obrigatorias.difference(arestas.columns)
    if faltantes:
        raise ValueError(
            "Faltam colunas para construir o grafo: " + ", ".join(sorted(faltantes))
        )

    return nx.from_pandas_edgelist(
        arestas,
        source="protein1",
        target="protein2",
        edge_attr=["combined_score"],
        create_using=nx.Graph(),
    )


def obter_maiores_componentes(grafo: nx.Graph, quantidade: int = 5) -> list[nx.Graph]:
    """Retorna cópias dos ``quantidade`` maiores componentes conectados.

    A ordem é decrescente por número de vértices; empates são desfeitos pelo
    número de arestas e, por fim, pelo menor identificador, para que a
    numeração dos componentes seja sempre a mesma.
    """
    if grafo.number_of_nodes() == 0:
        raise ValueError("O grafo não possui vértices.")
    if quantidade < 1:
        raise ValueError("A quantidade de componentes deve ser pelo menos 1.")

    subgrafos = [grafo.subgraph(c) for c in nx.connected_components(grafo)]
    subgrafos.sort(
        key=lambda g: (-g.number_of_nodes(), -g.number_of_edges(), min(map(str, g)))
    )
    return [g.copy() for g in subgrafos[:quantidade]]


def obter_maior_componente(grafo: nx.Graph) -> nx.Graph:
    """Retorna uma cópia do maior componente conectado do grafo."""
    return obter_maiores_componentes(grafo, 1)[0]
