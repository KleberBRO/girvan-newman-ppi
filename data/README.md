# Dados

Interações físicas proteína–proteína obtidas no [STRING](https://string-db.org/)
versão 12.5:

| Arquivo | Organismo | Taxonomy ID |
|---|---|---|
| `511145.protein.physical.links.v12.5.txt.gz` | *Escherichia coli* K-12 MG1655 | 511145 |
| `4932.protein.physical.links.v12.5.txt.gz` | *Saccharomyces cerevisiae* (levedura) | 4932 |

- Formato: texto separado por espaços, comprimido com gzip.
- Colunas: `protein1`, `protein2`, `combined_score` (0 a 1000).
- Cada interação aparece duas vezes (A–B e B–A); a aplicação consolida os pares.
- Os identificadores têm a forma `<taxon>.<locus>`, por exemplo
  `511145.b1886` (*E. coli*) e `4932.YER061C` (levedura, nome sistemático do ORF).

A aplicação lê estes arquivos diretamente ao escolher o organismo. Para
atualizar os dados, baixe o arquivo `protein.physical.links` do organismo na
página de downloads do STRING e substitua o arquivo, mantendo o nome. Para
incluir outro organismo, coloque o arquivo aqui e acrescente uma entrada em
`ORGANISMOS` no `app.py`.

Os dados do STRING são distribuídos sob a licença
[Creative Commons BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Ao usá-los, cite o STRING (Szklarczyk et al., *Nucleic Acids Research*).
