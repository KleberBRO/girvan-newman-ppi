"""Algoritmo de Girvan-Newman para detecção de comunidades.

O algoritmo remove, repetidamente, a aresta de maior *edge betweenness*
(número de caminhos mínimos que passam por ela) e recalcula a betweenness
das arestas restantes. Quando a remoção desconecta um componente, surge uma
nova comunidade. O resultado é uma hierarquia (dendrograma) de partições; a
partição escolhida por padrão é a de maior modularidade.

Implementação:

* A betweenness é calculada com o algoritmo de Brandes (BFS a partir de cada
  vértice), sem pesos, como na formulação original de Girvan e Newman.
* Após cada remoção, a betweenness só é recalculada no componente que
  continha a aresta removida: os caminhos mínimos dos outros componentes não
  mudam. O resultado é idêntico ao do algoritmo original, só que mais rápido.
* O laço principal é compilado com Numba, pois o algoritmo é O(m²·n), e as
  fontes do Brandes são divididas entre os núcleos do processador.
* A modularidade é atualizada de forma incremental a cada divisão.
"""

from __future__ import annotations

import threading
from dataclasses import dataclass, field
from typing import Any, Hashable

import networkx as nx
import numpy as np
from numba import get_num_threads, njit, prange

# Tolerância para empates de betweenness causados por arredondamento: entre
# arestas empatadas, remove-se a de menor índice (resultado determinístico).
_TOLERANCIA_EMPATE = 1e-9

# Componentes menores que isto são processados em uma única thread.
_MINIMO_PARALELO = 32

# O Numba não aceita duas regiões paralelas ao mesmo tempo no mesmo processo
# (o Streamlit atende cada sessão em uma thread).
_TRAVA = threading.Lock()


@njit(cache=True)
def _bfs(inicio, ptr, viz, ids, viva, rotulo, novo_rotulo, saida):
    """Rotula o componente de ``inicio`` (arestas vivas). Retorna o tamanho."""
    rotulo[inicio] = novo_rotulo
    saida[0] = inicio
    cabeca, cauda = 0, 1
    while cabeca < cauda:
        v = saida[cabeca]
        cabeca += 1
        for p in range(ptr[v], ptr[v + 1]):
            w = viz[p]
            if viva[ids[p]] and rotulo[w] != novo_rotulo:
                rotulo[w] = novo_rotulo
                saida[cauda] = w
                cauda += 1
    return cauda


@njit(cache=True)
def _acumular_fonte(s, comp, k, ptr, viz, ids, viva, eb, sigma, dist, delta, fila):
    """Uma iteração de Brandes: caminhos mínimos a partir de ``s``."""
    for j in range(k):
        v = comp[j]
        sigma[v] = 0.0
        dist[v] = -1
        delta[v] = 0.0
    sigma[s] = 1.0
    dist[s] = 0
    fila[0] = s
    cabeca, cauda = 0, 1
    while cabeca < cauda:
        v = fila[cabeca]
        cabeca += 1
        for p in range(ptr[v], ptr[v + 1]):
            if not viva[ids[p]]:
                continue
            w = viz[p]
            if dist[w] < 0:
                dist[w] = dist[v] + 1
                fila[cauda] = w
                cauda += 1
            if dist[w] == dist[v] + 1:
                sigma[w] += sigma[v]
    # A fila em ordem inversa é a ordem não crescente de distância.
    for t in range(cauda - 1, -1, -1):
        w = fila[t]
        coef = (1.0 + delta[w]) / sigma[w]
        for p in range(ptr[w], ptr[w + 1]):
            if not viva[ids[p]]:
                continue
            v = viz[p]
            if dist[v] == dist[w] - 1:
                c = sigma[v] * coef
                eb[ids[p]] += c
                delta[v] += c


@njit(cache=True, parallel=True)
def _betweenness(comp, k, ptr, viz, ids, viva, eb, sigma, dist, delta, fila, eb_t):
    """Brandes restrito aos ``k`` vértices de ``comp``; escreve em ``eb``.

    As fontes são divididas entre as threads (uma linha de cada matriz de
    trabalho por thread); no fim, as contribuições são somadas.
    """
    n_threads = 1 if k < _MINIMO_PARALELO else sigma.shape[0]
    for t in prange(n_threads):
        for i in range(k):
            v = comp[i]
            for p in range(ptr[v], ptr[v + 1]):
                eb_t[t, ids[p]] = 0.0
        for i in range(t * k // n_threads, (t + 1) * k // n_threads):
            _acumular_fonte(
                comp[i], comp, k, ptr, viz, ids, viva,
                eb_t[t], sigma[t], dist[t], delta[t], fila[t],
            )

    # Grafo não direcionado: cada par (s, t) foi contado nos dois sentidos.
    for i in range(k):
        v = comp[i]
        for p in range(ptr[v], ptr[v + 1]):
            if viz[p] > v:
                total = 0.0
                for t in range(n_threads):
                    total += eb_t[t, ids[p]]
                eb[ids[p]] = 0.5 * total


@njit(cache=True, parallel=True)
def _girvan_newman(n, eu, ev, ptr, viz, ids, grau, tolerancia, n_threads):
    m = eu.shape[0]
    viva = np.ones(m, dtype=np.bool_)
    eb = np.zeros(m)
    # Matrizes de trabalho do Brandes: uma linha por thread.
    sigma = np.zeros((n_threads, n))
    dist = np.full((n_threads, n), -1, dtype=np.int64)
    delta = np.zeros((n_threads, n))
    fila = np.empty((n_threads, n), dtype=np.int64)
    eb_t = np.zeros((n_threads, m))
    comp = np.empty(n, dtype=np.int64)
    outro = np.empty(n, dtype=np.int64)
    marca = np.full(n, -1, dtype=np.int64)

    # Comunidades iniciais = componentes conectados do grafo.
    rotulo = np.full(n, -1, dtype=np.int64)
    tamanho = np.zeros(n, dtype=np.int64)
    internas = np.zeros(n)  # arestas originais dentro de cada comunidade
    soma_grau = np.zeros(n)
    n_rotulos = 0
    for v in range(n):
        if rotulo[v] < 0:
            k = _bfs(v, ptr, viz, ids, viva, rotulo, n_rotulos, comp)
            tamanho[n_rotulos] = k
            _betweenness(comp, k, ptr, viz, ids, viva, eb, sigma, dist, delta, fila, eb_t)
            n_rotulos += 1
    for v in range(n):
        soma_grau[rotulo[v]] += grau[v]
    for e in range(m):
        internas[rotulo[eu[e]]] += 1.0

    rotulo_inicial = rotulo.copy()
    modularidade_inicial = 0.0
    if m > 0:
        for c in range(n_rotulos):
            modularidade_inicial += internas[c] / m - (soma_grau[c] / (2.0 * m)) ** 2

    ordem = np.empty(m, dtype=np.int64)
    # Divisões: passo, rótulo novo, rótulo de origem, início/fim em nos_div.
    div_passo = np.empty(n, dtype=np.int64)
    div_novo = np.empty(n, dtype=np.int64)
    div_origem = np.empty(n, dtype=np.int64)
    div_inicio = np.empty(n + 1, dtype=np.int64)
    div_q = np.empty(n)
    # Cada vértice só muda para o lado menor: no máximo n·log2(n) entradas.
    nos_div = np.empty(n * (int(np.log2(max(n, 2))) + 2), dtype=np.int64)
    n_div = 0
    div_inicio[0] = 0
    q = modularidade_inicial

    for passo in range(m):
        # Aresta viva de maior betweenness (empate: menor índice).
        melhor = -1
        maior = -1.0
        for e in range(m):
            if viva[e] and eb[e] > maior + tolerancia:
                maior = eb[e]
                melhor = e
        ordem[passo] = melhor
        viva[melhor] = False
        u, v = eu[melhor], ev[melhor]
        c = rotulo[u]

        ku = _bfs(u, ptr, viz, ids, viva, marca, passo, comp)
        if marca[v] == passo:
            # O componente continua conectado: recalcula nele.
            _betweenness(comp, ku, ptr, viz, ids, viva, eb, sigma, dist, delta, fila, eb_t)
            continue

        kv = _bfs(v, ptr, viz, ids, viva, marca, m + passo, outro)
        # O lado menor recebe o rótulo novo.
        if ku <= kv:
            menor, km, maior_lado, kM = comp, ku, outro, kv
        else:
            menor, km, maior_lado, kM = outro, kv, comp, ku
        novo = n_rotulos
        n_rotulos += 1
        dentro, corte, graus = 0.0, 0.0, 0.0
        for i in range(km):
            rotulo[menor[i]] = novo
        for i in range(km):
            x = menor[i]
            graus += grau[x]
            for p in range(ptr[x], ptr[x + 1]):
                r = rotulo[viz[p]]
                if r == novo:
                    dentro += 0.5
                elif r == c:
                    corte += 1.0
        # Atualização incremental da modularidade.
        antes = internas[c] / m - (soma_grau[c] / (2.0 * m)) ** 2
        internas[novo] = dentro
        internas[c] = internas[c] - dentro - corte
        soma_grau[novo] = graus
        soma_grau[c] -= graus
        tamanho[novo] = km
        tamanho[c] -= km
        depois = (
            internas[c] / m - (soma_grau[c] / (2.0 * m)) ** 2
            + internas[novo] / m - (soma_grau[novo] / (2.0 * m)) ** 2
        )
        q += depois - antes

        inicio = div_inicio[n_div]
        for i in range(km):
            nos_div[inicio + i] = menor[i]
        div_passo[n_div] = passo
        div_novo[n_div] = novo
        div_origem[n_div] = c
        div_q[n_div] = q
        div_inicio[n_div + 1] = inicio + km
        n_div += 1

        _betweenness(menor, km, ptr, viz, ids, viva, eb, sigma, dist, delta, fila, eb_t)
        _betweenness(maior_lado, kM, ptr, viz, ids, viva, eb, sigma, dist, delta, fila, eb_t)

    return (
        ordem,
        rotulo_inicial,
        modularidade_inicial,
        div_passo[:n_div].copy(),
        div_novo[:n_div].copy(),
        div_origem[:n_div].copy(),
        div_inicio[: n_div + 1].copy(),
        nos_div[: div_inicio[n_div]].copy(),
        div_q[:n_div].copy(),
    )


@dataclass
class ResultadoGirvanNewman:
    """Dendrograma produzido pelo Girvan-Newman.

    O nível ``k`` corresponde à partição após ``k`` divisões; o nível 0 são os
    componentes conectados do grafo original.
    """

    nos: list[Hashable]
    arestas: list[tuple[Hashable, Hashable]]
    ordem_remocao: np.ndarray
    rotulo_inicial: np.ndarray
    modularidades: np.ndarray
    passos_divisao: np.ndarray
    _novo: np.ndarray = field(repr=False)
    _inicio: np.ndarray = field(repr=False)
    _nos_div: np.ndarray = field(repr=False)

    @property
    def niveis(self) -> int:
        """Número de partições disponíveis (níveis 0 a ``niveis - 1``)."""
        return len(self.modularidades)

    @property
    def melhor_nivel(self) -> int:
        """Nível de maior modularidade (o primeiro, em caso de empate)."""
        return int(np.argmax(self.modularidades))

    def comunidades_no_nivel(self, nivel: int) -> int:
        return int(self.rotulo_inicial.max(initial=-1)) + 1 + nivel

    def rotulos(self, nivel: int | None = None) -> np.ndarray:
        """Rótulo de comunidade de cada vértice (na ordem de ``nos``)."""
        if nivel is None:
            nivel = self.melhor_nivel
        if not 0 <= nivel < self.niveis:
            raise ValueError(f"O nível deve estar entre 0 e {self.niveis - 1}.")
        rotulos = self.rotulo_inicial.copy()
        for i in range(nivel):
            rotulos[self._nos_div[self._inicio[i] : self._inicio[i + 1]]] = self._novo[i]
        return rotulos

    def comunidades(self, nivel: int | None = None) -> list[set[Hashable]]:
        """Comunidades do nível, da maior para a menor."""
        grupos: dict[int, set[Hashable]] = {}
        for no, r in zip(self.nos, self.rotulos(nivel)):
            grupos.setdefault(int(r), set()).add(no)
        return sorted(grupos.values(), key=lambda g: (-len(g), min(map(str, g))))


def girvan_newman(grafo: nx.Graph) -> ResultadoGirvanNewman:
    """Executa o Girvan-Newman completo (até remover todas as arestas).

    Arestas são tratadas sem peso e sem direção, como no algoritmo original.
    """
    if grafo.is_directed():
        raise ValueError("O Girvan-Newman implementado requer um grafo não direcionado.")
    if grafo.number_of_nodes() == 0:
        raise ValueError("O grafo não possui vértices.")

    # Ordem estável dos vértices para que o resultado seja reprodutível.
    nos = sorted(grafo.nodes(), key=str)
    indice = {no: i for i, no in enumerate(nos)}
    arestas = sorted(
        {tuple(sorted((indice[u], indice[v]))) for u, v in grafo.edges() if u != v}
    )
    n, m = len(nos), len(arestas)
    eu = np.array([a for a, _ in arestas], dtype=np.int64).reshape(m)
    ev = np.array([b for _, b in arestas], dtype=np.int64).reshape(m)

    # Lista de adjacência em formato CSR, com o índice da aresta de cada entrada.
    origem = np.concatenate([eu, ev])
    destino = np.concatenate([ev, eu])
    id_aresta = np.concatenate([np.arange(m), np.arange(m)])
    ordem = np.lexsort((destino, origem))
    viz = destino[ordem].astype(np.int64)
    ids = id_aresta[ordem].astype(np.int64)
    grau = np.bincount(origem, minlength=n).astype(np.float64)
    ptr = np.zeros(n + 1, dtype=np.int64)
    ptr[1:] = np.cumsum(grau.astype(np.int64))

    with _TRAVA:
        (ordem_rem, rotulo_inicial, q0, passos, novo, _origem, inicio, nos_div, qs) = (
            _girvan_newman(
                n, eu, ev, ptr, viz, ids, grau, _TOLERANCIA_EMPATE, get_num_threads()
            )
        )
    return ResultadoGirvanNewman(
        nos=nos,
        arestas=[(nos[a], nos[b]) for a, b in arestas],
        ordem_remocao=ordem_rem,
        rotulo_inicial=rotulo_inicial,
        modularidades=np.concatenate([[q0], qs]),
        passos_divisao=passos,
        _novo=novo,
        _inicio=inicio,
        _nos_div=nos_div,
    )
