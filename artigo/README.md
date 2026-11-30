# Artigo (modelo SBC)

- `artigo.tex`: texto do artigo.
- `referencias.bib`: referências (BibTeX, estilo `sbc.bst`).
- `analise_levedura.py`: reproduz todos os números das tabelas e figuras
  (`python artigo/analise_levedura.py`, na raiz do projeto; acrescente
  `--string` para repetir o enriquecimento funcional pela API do STRING).

## Compilar

O modelo da SBC não está incluído. Coloque nesta pasta os arquivos
`sbc-template.sty` e `sbc.bst` do pacote oficial da SBC (ou crie o projeto a
partir do modelo "SBC Conferences Template" no Overleaf e envie `artigo.tex` e
`referencias.bib`). Depois:

```bash
pdflatex artigo
bibtex artigo
pdflatex artigo
pdflatex artigo
```

Pacotes usados além do modelo: `babel` (brazil), `amsmath`, `booktabs`,
`tikz` e `pgfplots`, todos presentes no TeX Live, no MiKTeX e no Overleaf.

## Pendências (marcadas com `TODO` no `.tex`)

- Autores, instituição e e-mails.
- Data de obtenção do arquivo do STRING (Seção 3.1).
- Figura da rede completa (`fig:rede`) e figura com uma comunidade destacada
  (`fig:detalhe`): capturas da aplicação com *S. cerevisiae*, escore ≥ 990.
  Substitua o `\espacofigura{...}` por `\includegraphics`.
