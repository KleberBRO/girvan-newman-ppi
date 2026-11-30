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
