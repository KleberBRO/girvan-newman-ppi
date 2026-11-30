"""Aplicação web Girvan-Newman em redes PPI, construída com Streamlit."""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import networkx as nx
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from girvan_newman_ppi.algorithms import ResultadoGirvanNewman, girvan_newman
from girvan_newman_ppi.data import (
    carregar_string,
    construir_grafo_fisico,
    filtrar_interacoes_fisicas,
    obter_maior_componente,
)
from girvan_newman_ppi.examples import criar_grafo_exemplo, detalhes_exemplo
from girvan_newman_ppi.visualization import (
    colorir_comunidades,
    gerar_html_comunidades,
    layout_comunidades,
)

PASTA_DADOS = Path(__file__).parent / "data"

REDE_EXEMPLO = "Exemplo didático (clube de caratê de Zachary)"


@dataclass(frozen=True)
class Organismo:
    """Uma rede de interações físicas do STRING incluída em ``data/``."""

    nome: str
    taxon: int
    arquivo: str
    # Filtro padrão de combined_score. O conjunto inteiro é pesado demais para
    # o Girvan-Newman, que é O(m²·n): veja o README.
    score_padrao: int

    @property
    def caminho(self) -> Path:
        return PASTA_DADOS / self.arquivo


ORGANISMOS = {
    o.nome: o
    for o in (
        Organismo(
            nome="Escherichia coli K-12 MG1655",
            taxon=511145,
            arquivo="511145.protein.physical.links.v12.5.txt.gz",
            score_padrao=700,
        ),
        Organismo(
            nome="Saccharomyces cerevisiae (levedura)",
            taxon=4932,
            arquivo="4932.protein.physical.links.v12.5.txt.gz",
            score_padrao=990,
        ),
    )
}

# Acima deste número de interações o Girvan-Newman levaria horas; a aplicação
# pede um filtro mais forte em vez de travar. O conjunto inteiro de E. coli
# (46.854 interações, ~29 min) ainda é permitido.
LIMITE_ARESTAS = 50_000

# Espaço extra do componente para a barra de controles.
ALTURA_CONTROLES = 60

st.set_page_config(
    page_title="Girvan-Newman em redes PPI",
    page_icon="🧬",
    layout="wide",
)


@dataclass
class Rede:
    """Tudo o que a página precisa para detectar e desenhar as comunidades."""

    chave: str
    grafo: nx.Graph
    rotulo_vertice: str
    altura: int
    tamanho_no: float
    detalhes: dict[Any, str] = field(default_factory=dict)


# ---------------------------------------------------------------- cache


@st.cache_resource(show_spinner="Lendo o arquivo do STRING...")
def carregar_interacoes(arquivo: str) -> pd.DataFrame:
    return carregar_string(PASTA_DADOS / arquivo)


@st.cache_resource(show_spinner="Construindo a rede...", max_entries=16)
def preparar_rede(arquivo: str, score_minimo: int, apenas_maior: bool):
    interacoes = carregar_interacoes(arquivo)
    filtradas, arestas_unicas = filtrar_interacoes_fisicas(interacoes, score_minimo)
    grafo = construir_grafo_fisico(arestas_unicas)
    componentes = nx.number_connected_components(grafo)
    if apenas_maior:
        grafo = obter_maior_componente(grafo)
    estatisticas = {
        "interacoes_no_arquivo": len(interacoes),
        "registros_apos_filtro": len(filtradas),
        "interacoes_unicas": len(arestas_unicas),
        "componentes_conectados": componentes,
        "proteinas_analisadas": grafo.number_of_nodes(),
        "interacoes_analisadas": grafo.number_of_edges(),
    }
    return grafo, estatisticas


@st.cache_resource(show_spinner="Compilando o Girvan-Newman (só na primeira vez)...")
def compilar_girvan_newman() -> bool:
    """O Numba compila o algoritmo na primeira chamada do processo."""
    girvan_newman(nx.path_graph(3))
    return True


@st.cache_resource(show_spinner=False)
def executar_girvan_newman(chave: str, _grafo: nx.Graph):
    """Executa o algoritmo uma vez por rede; ``chave`` identifica a rede."""
    compilar_girvan_newman()
    inicio = time.perf_counter()
    resultado = girvan_newman(_grafo)
    return resultado, time.perf_counter() - inicio


@st.cache_data(show_spinner="Organizando o desenho por comunidade...", max_entries=32)
def desenhar(
    chave: str,
    nivel: int,
    _rede: Rede,
    _resultado: ResultadoGirvanNewman,
) -> tuple[str, list[list[str]]]:
    """Layout, cores e HTML de um nível do dendrograma."""
    comunidades = _resultado.comunidades(nivel)
    posicoes = layout_comunidades(_rede.grafo, comunidades)
    cores = colorir_comunidades(_rede.grafo, comunidades, posicoes)
    html = gerar_html_comunidades(
        _rede.grafo,
        comunidades,
        posicoes,
        cores,
        detalhes=_rede.detalhes,
        altura=_rede.altura,
        tamanho_no=_rede.tamanho_no,
        rotulo_vertice=_rede.rotulo_vertice,
    )
    membros = [sorted(map(str, c)) for c in comunidades]
    return html, membros


# ---------------------------------------------------------------- redes


def montar_exemplo() -> Rede:
    st.caption(
        "Rede de amizades entre os 34 membros de um clube de caratê (Zachary, "
        "1977). O clube se dividiu em dois grupos; passe o mouse sobre um "
        "vértice para ver qual grupo cada membro seguiu e compare com as "
        "comunidades encontradas."
    )
    return Rede(
        chave="exemplo",
        grafo=criar_grafo_exemplo(),
        rotulo_vertice="Membro",
        altura=520,
        tamanho_no=14,
        detalhes=detalhes_exemplo(),
    )


def montar_organismo(organismo: Organismo) -> Rede | None:
    st.caption(
        f"Interações físicas do STRING v12.5 · Taxonomy ID {organismo.taxon}. "
        "O grafo é não direcionado e sem pesos: o filtro de confiança decide "
        "quais interações entram na rede."
    )
    if not organismo.caminho.exists():
        st.error(
            f"Arquivo não encontrado: `data/{organismo.arquivo}`. "
            "Veja `data/README.md` para obtê-lo."
        )
        return None

    try:
        interacoes = carregar_interacoes(organismo.arquivo)
    except Exception as exc:
        st.error(f"Não foi possível ler o arquivo: {exc}")
        return None
    menor = int(interacoes["combined_score"].min()) // 10 * 10
    maior = int(interacoes["combined_score"].max()) // 10 * 10

    col_score, col_comp = st.columns([3, 1])
    score_minimo = col_score.slider(
        "Confiança mínima (combined_score)",
        min_value=menor,
        max_value=maior,
        value=min(max(organismo.score_padrao, menor), maior),
        step=10,
        key=f"score_{organismo.taxon}",
        help=f"O score do STRING vai de 0 a 1000. {menor} mantém o conjunto "
        "inteiro; valores maiores mantêm só as interações mais confiáveis e "
        "deixam o Girvan-Newman bem mais rápido.",
    )
    apenas_maior = col_comp.checkbox(
        "Só o maior componente",
        value=False,
        key=f"maior_{organismo.taxon}",
        help="Descarta os componentes pequenos (pares e trios de proteínas "
        "isolados do resto da rede).",
    )

    try:
        grafo, estatisticas = preparar_rede(organismo.arquivo, score_minimo, apenas_maior)
    except Exception as exc:  # Mensagem amigável para filtro/arquivo inválido.
        st.error(f"Não foi possível montar a rede: {exc}")
        return None
    with st.expander("Detalhes do processamento"):
        st.json(estatisticas)

    arestas = grafo.number_of_edges()
    if arestas > LIMITE_ARESTAS:
        st.error(
            f"Com combined_score ≥ {score_minimo} a rede tem {arestas:,} "
            f"interações, acima do limite de {LIMITE_ARESTAS:,}: o Girvan-Newman "
            "levaria horas. Aumente a confiança mínima."
        )
        return None
    if score_minimo < organismo.score_padrao:
        st.warning(
            "Filtros abaixo do padrão deixam a rede muito maior, e o "
            "Girvan-Newman pode levar muitos minutos na primeira execução."
        )

    return Rede(
        chave=f"{organismo.taxon}_s{score_minimo}{'_maior' if apenas_maior else ''}",
        grafo=grafo,
        rotulo_vertice="Proteína",
        altura=720,
        tamanho_no=7,
    )


# ---------------------------------------------------------------- página


def exibir_html(html: str, altura: int) -> None:
    """Embute o HTML (st.iframe nas versões novas do Streamlit)."""
    if hasattr(st, "iframe"):
        st.iframe(html, height=altura)
    else:  # Streamlit antigo: API de componentes.
        components.html(html, height=altura)


def tabela_comunidades(grafo: nx.Graph, membros: list[list[str]]) -> pd.DataFrame:
    rotulo = {no: i for i, c in enumerate(membros) for no in c}
    internas = [0] * len(membros)
    for u, v in grafo.edges():
        if rotulo[str(u)] == rotulo[str(v)]:
            internas[rotulo[str(u)]] += 1
    return pd.DataFrame(
        {
            "Comunidade": range(1, len(membros) + 1),
            "Vértices": [len(c) for c in membros],
            "Arestas internas": internas,
            "Membros": [", ".join(c) for c in membros],
        }
    )


def mostrar_comunidades(rede: Rede) -> None:
    grafo = rede.grafo
    with st.spinner(
        "Executando o Girvan-Newman (na primeira vez para esta rede pode "
        "levar de segundos a minutos)..."
    ):
        resultado, segundos = executar_girvan_newman(rede.chave, grafo)

    k0 = resultado.comunidades_no_nivel(0)
    k_melhor = resultado.comunidades_no_nivel(resultado.melhor_nivel)
    k_max = resultado.comunidades_no_nivel(resultado.niveis - 1)

    st.markdown("#### Comunidades")
    if k_max > k0:
        quantidade = st.slider(
            "Número de comunidades (corte do dendrograma)",
            min_value=k0,
            max_value=k_max,
            value=k_melhor,
            key=f"comunidades_{rede.chave}",
            help="O Girvan-Newman gera uma hierarquia de partições. O padrão "
            "é a partição de maior modularidade; mova para ver partições "
            "mais grossas ou mais finas.",
        )
    else:
        quantidade = k0
    nivel = quantidade - k0

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Vértices", f"{grafo.number_of_nodes():,}")
    c2.metric("Arestas", f"{grafo.number_of_edges():,}")
    c3.metric("Comunidades", f"{quantidade:,}")
    c4.metric(
        "Modularidade (Q)",
        f"{resultado.modularidades[nivel]:.4f}",
        help="Mede o quanto as arestas ficam dentro das comunidades em "
        "comparação com uma rede aleatória de mesmos graus. Máximo desta rede: "
        f"{resultado.modularidades.max():.4f} com {k_melhor} comunidades.",
    )
    st.caption(
        f"Girvan-Newman executado em {segundos:.1f} s: "
        f"{grafo.number_of_edges():,} arestas removidas uma a uma, recalculando "
        "a betweenness a cada remoção."
    )

    with st.expander("Modularidade por número de comunidades"):
        curva = pd.DataFrame(
            {
                "Comunidades": [
                    resultado.comunidades_no_nivel(i) for i in range(resultado.niveis)
                ],
                "Modularidade": resultado.modularidades,
            }
        ).set_index("Comunidades")
        st.line_chart(curva, height=240)

    html, membros = desenhar(rede.chave, nivel, rede, resultado)
    st.caption(
        "Cada cor e contorno é uma comunidade. Passe o mouse sobre um vértice "
        "para ver o identificador; clique em um vértice ou na lista para "
        "destacar a comunidade."
    )
    exibir_html(html, rede.altura + ALTURA_CONTROLES)

    tabela = tabela_comunidades(grafo, membros)
    with st.expander("Tabela de comunidades"):
        st.dataframe(tabela, hide_index=True)
    col_html, col_csv = st.columns(2)
    col_html.download_button(
        "Baixar visualização (HTML)",
        data=html,
        file_name=f"comunidades_{rede.chave}.html",
        mime="text/html",
    )
    csv = pd.DataFrame(
        [(no, i + 1) for i, c in enumerate(membros) for no in c],
        columns=["vertice", "comunidade"],
    ).to_csv(index=False)
    col_csv.download_button(
        "Baixar comunidades (CSV)",
        data=csv,
        file_name=f"comunidades_{rede.chave}.csv",
        mime="text/csv",
    )


def main() -> None:
    st.title("🧬 Girvan-Newman em redes PPI")
    st.write(
        "Detecção de comunidades em redes de interações proteicas com o "
        "algoritmo de Girvan-Newman implementado manualmente."
    )

    escolha = st.radio(
        "Rede",
        [REDE_EXEMPLO, *ORGANISMOS],
        horizontal=True,
        key="rede",
    )
    if escolha == REDE_EXEMPLO:
        rede = montar_exemplo()
    else:
        rede = montar_organismo(ORGANISMOS[escolha])
    if rede is None:
        return

    mostrar_comunidades(rede)

    if escolha != REDE_EXEMPLO:
        st.caption(
            "Interpretação: comunidades são grupos de proteínas com muitas "
            "interações físicas entre si e poucas com o resto da rede, como "
            "complexos proteicos e módulos funcionais. A divisão depende do "
            "filtro de confiança e não comprova, sozinha, uma função comum."
        )


if __name__ == "__main__":
    main()
