import gzip
import unittest
from pathlib import Path

from girvan_newman_ppi.data.string_loader import (
    carregar_string,
    filtrar_interacoes_fisicas,
    construir_grafo_fisico,
    obter_maior_componente,
    obter_maiores_componentes,
)


class TestStringLoader(unittest.TestCase):
    def setUp(self):
        conteudo = (
            "#protein1 protein2 combined_score\n"
            "511145.b1 511145.b2 800\n"
            "511145.b2 511145.b1 700\n"
            "511145.b2 511145.b3 900\n"
            "511145.b4 511145.b5 600\n"
        )
        self.arquivo = gzip.compress(conteudo.encode("utf-8"))

    def test_carrega_arquivo_gzip_com_cabecalho_com_hash(self):
        dados = carregar_string(self.arquivo)
        self.assertEqual(
            list(dados.columns),
            ["protein1", "protein2", "combined_score"],
        )
        self.assertEqual(len(dados), 4)

    def test_filtra_e_consolida_interacoes_reciprocas(self):
        dados = carregar_string(self.arquivo)
        filtradas, unicas = filtrar_interacoes_fisicas(dados, 700)
        self.assertEqual(len(filtradas), 3)
        self.assertEqual(len(unicas), 2)
        self.assertEqual(int(unicas.iloc[0]["combined_score"]), 800)

        grafo = construir_grafo_fisico(unicas)
        maior = obter_maior_componente(grafo)
        self.assertEqual(grafo.number_of_edges(), 2)
        self.assertEqual(maior.number_of_nodes(), 3)

    def test_maiores_componentes_ordenados(self):
        dados = carregar_string(self.arquivo)
        _, unicas = filtrar_interacoes_fisicas(dados, 600)
        grafo = construir_grafo_fisico(unicas)
        componentes = obter_maiores_componentes(grafo, 5)
        # Só existem dois componentes: {b1, b2, b3} e {b4, b5}.
        self.assertEqual([c.number_of_nodes() for c in componentes], [3, 2])
        self.assertEqual(set(componentes[1]), {"511145.b4", "511145.b5"})
        self.assertEqual(componentes[1]["511145.b4"]["511145.b5"]["combined_score"], 600)
        with self.assertRaises(ValueError):
            obter_maiores_componentes(grafo, 0)

    def test_arquivos_incluidos_em_data(self):
        """Os arquivos do STRING em data/ têm o formato esperado."""
        pasta = Path(__file__).parents[1] / "data"
        arquivos = sorted(pasta.glob("*.protein.physical.links.*.txt.gz"))
        self.assertGreaterEqual(len(arquivos), 2)
        for caminho in arquivos:
            taxon = caminho.name.split(".")[0]
            with gzip.open(caminho, "rt", encoding="utf-8") as arquivo:
                cabecalho = arquivo.readline().lstrip("#").split()
                primeira = arquivo.readline().split()
            self.assertEqual(cabecalho, ["protein1", "protein2", "combined_score"])
            self.assertTrue(primeira[0].startswith(taxon + "."), caminho.name)
            self.assertTrue(0 <= int(primeira[2]) <= 1000)


if __name__ == "__main__":
    unittest.main()
