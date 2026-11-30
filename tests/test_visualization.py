import json
import re
import unittest

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree

from girvan_newman_ppi.algorithms import girvan_newman
from girvan_newman_ppi.examples import criar_grafo_exemplo
from girvan_newman_ppi.visualization import (
    colorir_comunidades,
    gerar_html_comunidades,
    layout_comunidades,
    preparar_dados_comunidades,
    separar_vertices,
)


def _extrair_json(html: str, nome: str):
    m = re.search(rf"const {nome} = (.*?);\n", html)
    return json.loads(m.group(1))


class TestVisualizacao(unittest.TestCase):
    def setUp(self):
        self.grafo = criar_grafo_exemplo()
        self.comunidades = girvan_newman(self.grafo).comunidades()
        self.posicoes = layout_comunidades(self.grafo, self.comunidades, distancia_minima=30)
        self.cores = colorir_comunidades(self.grafo, self.comunidades, self.posicoes)

    def test_layout_separa_comunidades(self):
        pontos = np.array([self.posicoes[no] for no in self.grafo])
        menor = cKDTree(pontos).query(pontos, k=2)[0][:, 1].min()
        self.assertGreaterEqual(menor, 30 * 0.99)
        # Cada vértice fica mais perto do centro da sua comunidade que de outra.
        centros = [np.mean([self.posicoes[no] for no in c], axis=0) for c in self.comunidades]
        for i, c in enumerate(self.comunidades):
            for no in c:
                d = [np.hypot(*(np.array(self.posicoes[no]) - centro)) for centro in centros]
                self.assertEqual(int(np.argmin(d)), i)

    def test_comunidades_ligadas_tem_cores_diferentes(self):
        rotulo = {no: i for i, c in enumerate(self.comunidades) for no in c}
        for u, v in self.grafo.edges():
            if rotulo[u] != rotulo[v]:
                self.assertNotEqual(self.cores[rotulo[u]], self.cores[rotulo[v]])

    def test_dados_serializados(self):
        dados = preparar_dados_comunidades(
            self.grafo, self.comunidades, self.posicoes, self.cores, {0: "instrutor"}
        )
        self.assertEqual(len(dados["nos"]), 34)
        self.assertEqual(len(dados["arestas"]), 2 * 78)
        self.assertEqual(sum(c["tamanho"] for c in dados["comunidades"]), 34)
        self.assertEqual(
            sum(c["internas"] for c in dados["comunidades"]),
            sum(1 for u, v in self.grafo.edges()
                if any(u in c and v in c for c in self.comunidades)),
        )
        no0 = next(n for n in dados["nos"] if n["id"] == "0")
        self.assertEqual(no0["info"], "instrutor")
        self.assertEqual(no0["g"], self.grafo.degree(0))

    def test_html_independente_e_seguro(self):
        grafo = nx.Graph()
        grafo.add_edge("511145.b1", "511145.b2", combined_score=905)
        grafo.add_edge("511145.b2", "</script>", combined_score=820)
        comunidades = girvan_newman(grafo).comunidades()
        posicoes = layout_comunidades(grafo, comunidades)
        cores = colorir_comunidades(grafo, comunidades, posicoes)

        html = gerar_html_comunidades(grafo, comunidades, posicoes, cores)

        self.assertIn("vis-network", html)
        self.assertNotIn("/*__", html)
        # Um identificador malicioso não pode fechar a tag <script>.
        self.assertEqual(html.count("</script>"), 2)
        dados = _extrair_json(html, "DADOS")
        self.assertIn("</script>", {n["id"] for n in dados["nos"]})
        # Pesos não são exibidos: as arestas só carregam os índices dos vértices.
        self.assertTrue(all(isinstance(i, int) for i in dados["arestas"]))

    def test_separar_vertices_remove_sobreposicao(self):
        rng = np.random.default_rng(0)
        pontos = rng.normal(scale=20, size=(300, 2))
        pontos[1] = pontos[0]  # dois vértices exatamente na mesma posição
        separados = separar_vertices(pontos, distancia_minima=10)
        menor = cKDTree(separados).query(separados, k=2)[0][:, 1].min()
        self.assertGreaterEqual(menor, 10 * 0.99)
        isolados = np.array([[0.0, 0.0], [100.0, 0.0]])
        np.testing.assert_allclose(separar_vertices(isolados, 10), isolados)


if __name__ == "__main__":
    unittest.main()
