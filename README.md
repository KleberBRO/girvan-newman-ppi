# Girvan-Newman em redes PPI

Aplicação Python para detectar comunidades com o algoritmo de **Girvan-Newman** em redes de interações físicas de proteínas obtidas no STRING: *Escherichia coli* K-12 MG1655 e *Saccharomyces cerevisiae* (levedura).

## Funcionalidades

- Implementação própria do algoritmo de Girvan-Newman: remoção sucessiva da aresta de maior *edge betweenness* (algoritmo de Brandes), com o dendrograma completo de partições e a modularidade de cada uma.
- Página única com seletor de rede: **Exemplo didático** (clube de caratê de Zachary, o exemplo clássico do artigo original), ***Escherichia coli* K-12 MG1655** ou ***Saccharomyces cerevisiae*** (interações físicas do STRING v12.5, incluídas em `data/`).
- Filtro por `combined_score` (padrão: 700 para *E. coli* e 990 para levedura) e opção de analisar só o maior componente conectado.
- Escolha do número de comunidades (corte do dendrograma); o padrão é a partição de maior modularidade. Gráfico da modularidade por número de comunidades.
- Visualização em que cada comunidade ocupa uma região própria, com cor e contorno; comunidades vizinhas recebem cores diferentes.
- O identificador do vértice aparece apenas ao passar o mouse; clique em um vértice ou na lista para destacar a comunidade; busca por ID.
- Tabela de comunidades e download da visualização (HTML independente, funciona sem internet) e da atribuição de comunidades (CSV).

## Estrutura

```text
girvan-newman-ppi/
├── app.py
├── requirements.txt
├── README.md
├── run_windows.bat
├── .gitignore
├── .streamlit/
│   └── config.toml
├── data/
│   ├── README.md
│   ├── 511145.protein.physical.links.v12.5.txt.gz
│   └── 4932.protein.physical.links.v12.5.txt.gz
├── girvan_newman_ppi/
│   ├── __init__.py
│   ├── examples.py
│   ├── visualization.py
│   ├── static/
│   │   ├── comunidades.html
│   │   └── vis-network.min.js
│   ├── algorithms/
│   │   ├── __init__.py
│   │   └── girvan_newman.py
│   └── data/
│       ├── __init__.py
│       └── string_loader.py
└── tests/
    ├── test_girvan_newman.py
    ├── test_string_loader.py
    └── test_visualization.py
```

## Requisitos

- Python 3.10 ou superior.
- Navegador web para abrir a interface local.

Os arquivos de interações físicas (STRING v12.5) de *E. coli* (~365 KB) e de levedura (~1,7 MB) já estão incluídos em `data/`. Veja `data/README.md` para a origem, a licença e como atualizá-lo.

## Executar no Windows

Abra o PowerShell na pasta do projeto e execute:

```powershell
py -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -r requirements.txt
streamlit run app.py
```

Se a política do PowerShell bloquear a ativação do ambiente, também é possível executar diretamente:

```powershell
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe -m streamlit run app.py
```

Ou, depois de instalar as dependências, dê dois cliques em `run_windows.bat`.

## Executar no Linux / macOS

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
streamlit run app.py
```

O Streamlit abrirá a aplicação no navegador, normalmente em `http://localhost:8501`.

## Utilizar a aplicação

1. No topo da página, escolha a rede: **Exemplo didático**, ***Escherichia coli* K-12 MG1655** ou ***Saccharomyces cerevisiae***.
2. Para os organismos, escolha o `combined_score` mínimo e, se quiser, marque **Só o maior componente**.
3. O Girvan-Newman é executado uma vez por rede e fica em cache. A primeira execução do processo também compila o algoritmo (alguns segundos).
4. Ajuste o **número de comunidades** se quiser outra partição além da de maior modularidade.
5. Explore o grafo: passe o mouse para ver o ID, clique para destacar uma comunidade, use a busca para localizar uma proteína.

## Desempenho e filtro

O Girvan-Newman é O(m²·n): para cada aresta removida, a betweenness é recalculada. Para torná-lo viável nas redes do STRING:

- a betweenness é recalculada apenas no componente que continha a aresta removida (o resultado é idêntico ao do algoritmo original);
- o laço principal é compilado com [Numba](https://numba.pydata.org/) e o algoritmo de Brandes é dividido entre os núcleos do processador.

Tempos medidos (12 threads, após a compilação):

| Rede | Filtro (`combined_score`) | Proteínas | Interações | Tempo |
|---|---|---|---|---|
| *E. coli* | ≥ 900 | 1.476 | 8.122 | ~2,5 s |
| *E. coli* | ≥ 700 (padrão) | 1.716 | 10.983 | ~5,5 s |
| *E. coli* | ≥ 400 | 2.251 | 28.684 | ~2,5 min |
| *E. coli* | ≥ 150 (conjunto inteiro) | 3.173 | 46.854 | ~29 min |
| Levedura | ≥ 990 (padrão) | 3.103 | 13.051 | ~31 s |
| Levedura | ≥ 950 | 3.582 | 20.003 | ~2,2 min |
| Levedura | ≥ 150 (conjunto inteiro) | 5.801 | 177.374 | inviável |

A rede de levedura é bem mais densa: mesmo com ≥ 700 ela tem 61.691 interações, mais que o conjunto inteiro de *E. coli*. Por isso o padrão dela é 990 (Q = 0,87 com 270 comunidades). Para não travar, a aplicação recusa redes com mais de 50.000 interações e pede um filtro mais forte.

No *E. coli*, o conjunto inteiro funciona, mas é pesado demais para uso interativo e dá um resultado pior: a melhor partição (Q = 0,54) tem uma comunidade gigante de 767 proteínas e 420 proteínas isoladas, porque as interações de baixa confiança ligam quase tudo a tudo. Com o filtro padrão de 700, a melhor partição tem Q = 0,72 e 246 comunidades. Por isso a aplicação usa 700 como padrão e avisa quando um filtro menor é escolhido; cada resultado fica em cache enquanto a aplicação estiver aberta.

## Testes

Na pasta raiz, execute:

```bash
python -m unittest discover -s tests -v
```

Os testes conferem o formato dos arquivos em `data/`, comparam a implementação, nível a nível, com uma versão direta do algoritmo usando `networkx` (com a mesma regra de desempate) e conferem o resultado conhecido do clube de caratê (modularidade máxima 0,401 com 5 comunidades).

## Publicar gratuitamente no Streamlit Community Cloud

1. Crie um repositório GitHub e envie esta pasta, incluindo `data/` (o arquivo do STRING é pequeno e é lido pela aplicação).
2. Acesse https://share.streamlit.io/ e conecte sua conta GitHub.
3. Escolha o repositório, a branch e `app.py` como arquivo principal.
4. Publique a aplicação.

A aplicação será acessível por uma URL `*.streamlit.app`. A hospedagem gratuita possui poucos núcleos de processador, então o Girvan-Newman será mais lento que nos tempos acima.

## Notas metodológicas

O arquivo `protein.physical.links` representa interações físicas não direcionadas. O grafo é criado com `networkx.Graph`, e o Girvan-Newman é executado sem pesos, como na formulação original: o `combined_score` só decide, pelo filtro, quais interações entram na rede.

A cada remoção, a aresta escolhida é a de maior betweenness; em caso de empate, a de menor índice (vértices ordenados pelo identificador), o que torna o resultado reprodutível. A partição padrão é a de maior modularidade Q ao longo do dendrograma.

Comunidades são grupos de proteínas com muitas interações entre si e poucas com o resto da rede, como complexos proteicos e módulos funcionais. A divisão depende do filtro de confiança e não comprova, sozinha, uma função biológica comum.

## Créditos

A visualização usa a biblioteca [vis-network](https://visjs.github.io/vis-network/) 9.1.2 (licença dupla Apache 2.0 / MIT), incluída em `girvan_newman_ppi/static/vis-network.min.js`.

Os dados de interações vêm do [STRING](https://string-db.org/) (licença CC BY 4.0).

O exemplo didático é a rede de W. W. Zachary, "An Information Flow Model for Conflict and Fission in Small Groups" (1977). O algoritmo é descrito em M. Girvan e M. E. J. Newman, "Community structure in social and biological networks", PNAS (2002).
