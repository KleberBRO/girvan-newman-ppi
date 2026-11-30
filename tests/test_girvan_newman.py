import unittest

import networkx as nx
from networkx.algorithms.community import modularity

from girvan_newman_ppi.algorithms import girvan_newman
from girvan_newman_ppi.examples import criar_grafo_exemplo


def girvan_newman_referencia(grafo: nx.Graph) -> list[frozenset]:
    """Versão direta do algoritmo com networkx, com a mesma regra de desempate.

    A cada passo recalcula a betweenness do grafo inteiro e remove a aresta de
    maior valor (empate: menor índice na ordem dos vértices por ``str``).
    """
    nos = sorted(grafo, key=str)
    indice = {no: i for i, no in enumerate(nos)}
    chave = lambda e: tuple(sorted((indice[e[0]], indice[e[1]])))
    h = grafo.copy()
    niveis = [frozenset(map(frozenset, nx.connected_components(h)))]
    while h.number_of_edges():
        eb = nx.edge_betweenness_centrality(h, normalized=False)
        melhor, maior = None, -1.0
        for e in sorted(eb, key=chave):
            if eb[e] > maior + 1e-9:
                melhor, maior = e, eb[e]
        antes = nx.number_connected_components(h)
        h.remove_edge(*melhor)
        if nx.number_connected_components(h) > antes:
            niveis.append(frozenset(map(frozenset, nx.connected_components(h))))
    return niveis


class TestGirvanNewman(unittest.TestCase):
    def verificar_igual_a_referencia(self, grafo):
        resultado = girvan_newman(grafo)
        referencia = girvan_newman_referencia(grafo)
        self.assertEqual(resultado.niveis, len(referencia))
        for nivel, esperado in enumerate(referencia):
            obtido = frozenset(map(frozenset, resultado.comunidades(nivel)))
            self.assertEqual(obtido, esperado, f"nível {nivel}")
            self.assertAlmostEqual(
                resultado.modularidades[nivel], modularity(grafo, esperado), places=9
            )

    def test_igual_a_referencia_em_redes_classicas(self):
        self.verificar_igual_a_referencia(criar_grafo_exemplo())
        # Sem pesos: o algoritmo e a modularidade tratam as arestas sem peso.
        self.verificar_igual_a_referencia(nx.Graph(nx.les_miserables_graph().edges()))

    def test_varios_componentes_e_vertice_isolado(self):
        grafo = nx.disjoint_union(nx.karate_club_graph(), nx.cycle_graph(7))
        grafo = nx.Graph(grafo.edges())
        grafo.add_node("isolado")
        resultado = girvan_newman(grafo)
        # O nível 0 são os três componentes conectados.
        self.assertEqual(resultado.comunidades_no_nivel(0), 3)
        self.assertEqual(len(resultado.comunidades(0)), 3)
        self.verificar_igual_a_referencia(grafo)

    def test_clube_de_carate(self):
        resultado = girvan_newman(criar_grafo_exemplo())
        # Resultado conhecido: Q máxima = 0,401 com 5 comunidades.
        self.assertAlmostEqual(resultado.modularidades.max(), 0.4013, places=4)
        self.assertEqual(len(resultado.comunidades()), 5)
        # A primeira divisão separa o instrutor (0) do presidente (33).
        primeira = resultado.comunidades(1)
        self.assertEqual(len(primeira), 2)
        self.assertFalse(any({0, 33} <= c for c in primeira))

    def test_duas_cliques_ligadas_por_uma_ponte(self):
        grafo = nx.barbell_graph(5, 0)  # cliques {0..4} e {5..9}, ponte 4-5
        resultado = girvan_newman(grafo)
        self.assertEqual(int(resultado.ordem_remocao[0]), resultado.arestas.index((4, 5)))
        self.assertEqual(
            set(map(frozenset, resultado.comunidades())),
            {frozenset(range(5)), frozenset(range(5, 10))},
        )

    def test_entradas_invalidas(self):
        with self.assertRaises(ValueError):
            girvan_newman(nx.DiGraph([(1, 2)]))
        with self.assertRaises(ValueError):
            girvan_newman(nx.Graph())
        resultado = girvan_newman(nx.path_graph(4))
        with self.assertRaises(ValueError):
            resultado.rotulos(resultado.niveis)


if __name__ == "__main__":
    unittest.main()
