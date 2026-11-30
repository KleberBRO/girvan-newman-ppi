"""Visualização das comunidades encontradas pelo Girvan-Newman (vis-network).

O layout agrupa cada comunidade em uma região própria do desenho: primeiro
cada comunidade recebe um layout interno (``spring_layout``), depois as
comunidades são empacotadas como círculos sem sobreposição, aproximando as
que têm mais arestas entre si. No navegador, cada comunidade é destacada por
uma cor e por um contorno (envoltória convexa) desenhado atrás dos vértices.
"""

from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path
from typing import Any, Hashable, Iterable

import networkx as nx
import numpy as np
from scipy.spatial import ConvexHull, QhullError, cKDTree

_PASTA_ESTATICA = Path(__file__).parent / "static"

# Paleta categórica (Tableau 20 sem os tons claros demais) usada nas comunidades.
# Comunidades vizinhas no desenho nunca recebem a mesma cor quando possível.
PALETA = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948",
    "#B07AA1", "#FF9DA7", "#9C755F", "#17BECF", "#BCBD22", "#8C564B",
    "#D62728", "#1F77B4", "#2CA02C", "#9467BD",
]


@lru_cache(maxsize=None)
def _ler_estatico(nome: str) -> str:
    return (_PASTA_ESTATICA / nome).read_text(encoding="utf-8")


# ---------------------------------------------------------------- layout


def separar_vertices(
    coordenadas: np.ndarray,
    distancia_minima: float,
    max_iteracoes: int = 1000,
    seed: int = 42,
) -> np.ndarray:
    """Afasta vértices mais próximos que ``distancia_minima``.

    A cada iteração, todo par próximo demais (encontrado com uma KD-tree) é
    empurrado em direções opostas até ficar na distância mínima. Os vértices
    se deslocam apenas o necessário, preservando o desenho geral do layout.
    """
    pontos = np.asarray(coordenadas, dtype=float).copy()
    if len(pontos) < 2 or distancia_minima <= 0:
        return pontos

    rng = np.random.default_rng(seed)
    for _ in range(max_iteracoes):
        pares = cKDTree(pontos).query_pairs(distancia_minima, output_type="ndarray")
        if len(pares) == 0:
            break
        i, j = pares[:, 0], pares[:, 1]
        delta = pontos[i] - pontos[j]
        dist = np.linalg.norm(delta, axis=1)

        # Vértices na mesma posição: escolhe uma direção aleatória.
        coincidentes = dist < 1e-9
        if coincidentes.any():
            angulos = rng.uniform(0, 2 * np.pi, int(coincidentes.sum()))
            delta[coincidentes] = np.c_[np.cos(angulos), np.sin(angulos)]
            dist[coincidentes] = 1.0

        # Cada vértice anda metade do que falta (com 5% de folga).
        empurrao = ((distancia_minima - dist) / (2 * dist))[:, None] * delta * 1.05
        movimento = np.zeros_like(pontos)
        np.add.at(movimento, i, empurrao)
        np.add.at(movimento, j, -empurrao)
        pontos += movimento
    return pontos


def _layout_interno(
    grafo: nx.Graph, nos: list[Hashable], distancia_minima: float, seed: int
) -> np.ndarray:
    """Layout de uma comunidade centrado na origem."""
    k = len(nos)
    if k == 1:
        return np.zeros((1, 2))
    posicoes = nx.spring_layout(
        grafo.subgraph(nos), seed=seed, iterations=100 if k < 300 else 60
    )
    coords = np.array([posicoes[no] for no in nos], dtype=float)
    coords -= coords.mean(axis=0)
    alcance = np.linalg.norm(coords, axis=1).max()
    if alcance > 0:
        # Área proporcional ao número de vértices: densidade parecida em todas.
        coords *= 0.8 * distancia_minima * np.sqrt(k) / alcance
    return separar_vertices(coords, distancia_minima, seed=seed)


def _empacotar_circulos(
    centros: np.ndarray,
    raios: np.ndarray,
    folga: float,
    iteracoes: int = 400,
) -> np.ndarray:
    """Aproxima os círculos do centro sem deixar que se sobreponham."""
    p = centros.astype(float).copy()
    if len(p) < 2:
        return p - p.mean(axis=0) if len(p) else p
    area = raios**2
    raio_max = raios.max()

    def resolver(p: np.ndarray) -> bool:
        pares = cKDTree(p).query_pairs(2 * raio_max + folga, output_type="ndarray")
        if len(pares) == 0:
            return False
        i, j = pares[:, 0], pares[:, 1]
        delta = p[i] - p[j]
        dist = np.linalg.norm(delta, axis=1)
        necessario = raios[i] + raios[j] + folga
        sobre = dist < necessario
        if not sobre.any():
            return False
        i, j, delta, dist, necessario = (
            i[sobre], j[sobre], delta[sobre], dist[sobre], necessario[sobre]
        )
        zero = dist < 1e-9
        delta[zero] = [1.0, 0.0]
        dist[zero] = 1.0
        direcao = delta / dist[:, None]
        falta = (necessario - dist) * 1.02
        # O círculo menor se move mais (proporção inversa à área).
        peso_i = area[j] / (area[i] + area[j])
        mov = np.zeros_like(p)
        np.add.at(mov, i, direcao * (falta * peso_i)[:, None])
        np.add.at(mov, j, -direcao * (falta * (1 - peso_i))[:, None])
        p += mov
        return True

    for t in range(iteracoes):
        # "Gravidade" decrescente puxa tudo para o centro; depois desfaz sobreposições.
        p -= (p - np.average(p, axis=0, weights=area)) * 0.05 * (1 - t / iteracoes)
        for _ in range(3):
            if not resolver(p):
                break
    for _ in range(2000):
        if not resolver(p):
            break
    return p - np.average(p, axis=0, weights=area)


def layout_comunidades(
    grafo: nx.Graph,
    comunidades: list[Iterable[Hashable]],
    distancia_minima: float = 30,
    seed: int = 42,
) -> dict[Hashable, tuple[float, float]]:
    """Posições em que cada comunidade ocupa uma região separada do desenho."""
    comunidades = [list(c) for c in comunidades]
    rotulo = {no: i for i, c in enumerate(comunidades) for no in c}

    internos, raios = [], []
    for i, nos in enumerate(comunidades):
        coords = _layout_interno(grafo, nos, distancia_minima, seed + i)
        internos.append(coords)
        raios.append(np.linalg.norm(coords, axis=1).max() + distancia_minima)
    raios = np.array(raios)

    # Grafo das comunidades: peso = número de arestas entre elas.
    meta = nx.Graph()
    meta.add_nodes_from(range(len(comunidades)))
    for u, v in grafo.edges():
        a, b = rotulo[u], rotulo[v]
        if a != b:
            peso = meta[a][b]["weight"] + 1 if meta.has_edge(a, b) else 1
            meta.add_edge(a, b, weight=peso)
    escala = float(np.sqrt((raios**2).sum()))
    inicial = nx.spring_layout(meta, seed=seed, weight="weight", scale=escala)
    centros = _empacotar_circulos(
        np.array([inicial[i] for i in range(len(comunidades))]),
        raios,
        folga=distancia_minima,
    )

    return {
        no: (float(cx + x), float(cy + y))
        for nos, coords, (cx, cy) in zip(comunidades, internos, centros)
        for no, (x, y) in zip(nos, coords)
    }


def colorir_comunidades(
    grafo: nx.Graph,
    comunidades: list[Iterable[Hashable]],
    posicoes: dict[Hashable, tuple[float, float]],
) -> list[str]:
    """Escolhe cores para que comunidades vizinhas tenham cores diferentes.

    São vizinhas as comunidades ligadas por arestas ou próximas no desenho.
    """
    comunidades = [list(c) for c in comunidades]
    k = len(comunidades)
    rotulo = {no: i for i, c in enumerate(comunidades) for no in c}
    vizinhas: list[set[int]] = [set() for _ in range(k)]
    for u, v in grafo.edges():
        a, b = rotulo[u], rotulo[v]
        if a != b:
            vizinhas[a].add(b)
            vizinhas[b].add(a)

    centros = np.array([np.mean([posicoes[no] for no in c], axis=0) for c in comunidades])
    raios = np.array(
        [
            max(np.hypot(*(np.array(posicoes[no]) - centros[i])) for no in c)
            for i, c in enumerate(comunidades)
        ]
    )
    if k > 1:
        alcance = 2 * raios.max() + 200
        for a, b in cKDTree(centros).query_pairs(alcance):
            if np.hypot(*(centros[a] - centros[b])) < raios[a] + raios[b] + 200:
                vizinhas[a].add(b)
                vizinhas[b].add(a)

    cores = [-1] * k
    uso = np.zeros(len(PALETA))
    for i in range(k):  # comunidades já vêm da maior para a menor
        conflito = np.zeros(len(PALETA))
        for j in vizinhas[i]:
            if cores[j] >= 0:
                conflito[cores[j]] += 1
        # Menos conflitos primeiro; depois a cor menos usada (distribui a paleta).
        escolha = int(np.lexsort((np.arange(len(PALETA)), uso, conflito))[0])
        cores[i] = escolha
        uso[escolha] += 1
    return [PALETA[c] for c in cores]


def _envoltoria(pontos: np.ndarray) -> list[list[float]]:
    """Vértices da envoltória convexa (ou os próprios pontos, se degenerada)."""
    if len(pontos) >= 3:
        try:
            return pontos[ConvexHull(pontos).vertices].round(1).tolist()
        except QhullError:  # pontos colineares
            pass
    if len(pontos) >= 2:
        # Segmento entre os dois pontos mais afastados.
        d = np.linalg.norm(pontos[:, None] - pontos[None], axis=2)
        i, j = np.unravel_index(int(d.argmax()), d.shape)
        return pontos[[i, j]].round(1).tolist()
    return pontos.round(1).tolist()


# ---------------------------------------------------------------- HTML


def preparar_dados_comunidades(
    grafo: nx.Graph,
    comunidades: list[Iterable[Hashable]],
    posicoes: dict[Hashable, tuple[float, float]],
    cores: list[str],
    detalhes: dict[Hashable, str] | None = None,
) -> dict[str, Any]:
    """Serializa vértices, arestas e comunidades para o navegador."""
    comunidades = [sorted(c, key=str) for c in comunidades]
    detalhes = detalhes or {}
    nos, indice = [], {}
    for c, membros in enumerate(comunidades):
        for no in membros:
            indice[no] = len(nos)
            x, y = posicoes[no]
            item = {"id": str(no), "x": round(x, 1), "y": round(y, 1), "c": c,
                    "g": grafo.degree(no)}
            if no in detalhes:
                item["info"] = detalhes[no]
            nos.append(item)

    # Arestas como lista plana de índices: [u0, v0, u1, v1, ...].
    arestas = [i for u, v in grafo.edges() if u != v for i in (indice[u], indice[v])]

    internas = [0] * len(comunidades)
    for u, v in grafo.edges():
        a = nos[indice[u]]["c"]
        if a == nos[indice[v]]["c"] and u != v:
            internas[a] += 1

    lista = []
    for c, membros in enumerate(comunidades):
        pontos = np.array([posicoes[no] for no in membros], dtype=float)
        lista.append(
            {
                "cor": cores[c],
                "tamanho": len(membros),
                "internas": internas[c],
                "casco": _envoltoria(pontos),
            }
        )
    return {"nos": nos, "arestas": arestas, "comunidades": lista}


def _json_para_script(objeto: Any) -> str:
    texto = json.dumps(objeto, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    return texto.replace("</", "<\\/")


def gerar_html_comunidades(
    grafo: nx.Graph,
    comunidades: list[Iterable[Hashable]],
    posicoes: dict[Hashable, tuple[float, float]],
    cores: list[str],
    *,
    detalhes: dict[Hashable, str] | None = None,
    altura: int = 720,
    tamanho_no: float = 7,
    rotulo_vertice: str = "Proteína",
    titulo: str = "Comunidades (Girvan-Newman)",
) -> str:
    """Gera um HTML independente com o grafo colorido por comunidade.

    O identificador de cada vértice aparece apenas ao passar o mouse.
    ``detalhes`` acrescenta uma linha de texto ao tooltip de alguns vértices.
    """
    dados = preparar_dados_comunidades(grafo, comunidades, posicoes, cores, detalhes)
    config = {
        "altura": int(altura),
        "tamanhoNo": tamanho_no,
        "rotuloVertice": rotulo_vertice,
        "titulo": titulo,
    }
    html = _ler_estatico("comunidades.html")
    return (
        html.replace("/*__DADOS_JSON__*/", _json_para_script(dados))
        .replace("/*__CONFIG_JSON__*/", _json_para_script(config))
        .replace("/*__VIS_NETWORK_JS__*/", _ler_estatico("vis-network.min.js"))
    )
