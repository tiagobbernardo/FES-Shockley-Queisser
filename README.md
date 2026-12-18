# Modelação e Análise Numérica do Limite de Shockley–Queisser

Projeto da unidade curricular de **Física do Estado Sólido (FES)** — Licenciatura em Engenharia Física Aplicada, ISEL.  
**Autores:** Tiago Bernardo & Gabriel Marques.

## Arquitetura do Projeto

O código separa estritamente a **Fase 1 (cálculos físicos)** da **Fase 2 (geração e exportação de figuras)**:

- `calculo/Main.py`: motor de cálculo puro (sem dependências gráficas) baseado no princípio do balanço detalhado sob o espetro solar terrestre AM1.5G (`astmg173.csv`). Inclui monojunção (0,5–3,0 eV), curvas $I\text{--}V$ e $P\text{--}V$ do Si, efeito térmico (25–85 °C) e extensões complementares (Tandem 4T, CPV e ERE).
- `calculo/figuras.py`: gera as figuras e tabelas numéricas do relatório/artigo (`figuras/`).
- `calculo/apresentacao.py`: gera as figuras formatadas para os diapositivos (`figuras/apresentacao/`).
- `calculo/extras.py`: gera os gráficos das simulações complementares (`figuras/extras/`).
- `gerar_tudo.py`: ponto de entrada único — calcula tudo uma vez em memória e exporta todos os conjuntos de figuras.

## Execução

```bash
pip install -r requirements.txt
python gerar_tudo.py