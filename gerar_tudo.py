import argparse
from pathlib import Path
import sys

PASTA = Path(__file__).resolve().parent / 'calculo'
sys.path.insert(0, str(PASTA))

import Main
import figuras
import apresentacao
import extras


def gerar_tudo(incluir_extras=True):
    # Fase 1: Cálculos físicos (executados uma única vez)
    resultados = Main.executar_calculos(
        PASTA / 'astmg173.csv',
        incluir_extras=incluir_extras,
    )

    # Fase 2: Geração e exportação de figuras
    print("\n--- FASE 2: GERAÇÃO DE FIGURAS ---")
    figuras.resultados_numericos(resultados)
    figuras.dois_fotoes()
    figuras.perdas(resultados)
    figuras.potencia(resultados)
    figuras.rendimento(resultados)
    apresentacao.gerar(resultados)

    if incluir_extras:
        extras.gerar(resultados)

    print(f'\nFiguras do artigo       -> {figuras.SAIDA}')
    print(f'Figuras da apresentação -> {apresentacao.SAIDA}')
    if incluir_extras:
        print(f'Figuras complementares  -> {extras.SAIDA}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Executa simulações e gera todas as figuras do projeto S-Q.')
    parser.add_argument('--sem-extras', action='store_true', help='Gera apenas as figuras do artigo e da apresentação.')
    args = parser.parse_args()

    gerar_tudo(incluir_extras=not args.sem_extras)