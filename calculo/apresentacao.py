from shutil import copyfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

import Main as sq
import figuras as artigo

SAIDA = artigo.SAIDA / 'apresentacao'
AZUL, VERDE, LARANJA = '#1B6397', '#006F72', '#AD530D'


def dados_apresentacao(r):
    s = r['espectro']
    si = r['silicio_iv']
    m = si['mpp']
    limite = r['limite_sq']
    termicas = r['degradacao_termica']

    nm = np.arange(280, 2001, 2)
    intensidade = np.interp(nm, s['lambda_nm'], s['irradiancia'])
    energia = sq.h * sq.c * 1e9 / nm / sq.q
    absorcao = energia >= si['Eg']
    pares = np.where(absorcao, intensidade * si['Eg'] / energia, 0)
    calor = np.where(absorcao, intensidade - pares, 0)
    transmissao = np.where(absorcao, 0, intensidade)

    return {
        'nm': nm,
        'pares': np.round(pares, 5),
        'calor': np.round(calor, 5),
        'transmissao': np.round(transmissao, 5),
        'V': np.round(m['V'], 8),
        'J': np.round(m['J_mA'], 8),
        'P': np.round(m['P_mW'] * 10, 8),
        'Eg': np.round(limite['vetor_Eg'], 8),
        'eta': np.round(limite['vetor_eficiencia'] / 100, 8),
        'temperatura': np.array([t['temp_C'] for t in termicas]),
        'eta_T': np.round([t['mpp']['P_mpp'] * 10 / s['P_in'] for t in termicas], 8),
    }


def guardar(fig, nome):
    for extensao in ('pdf', 'png'):
        fig.savefig(SAIDA / f'{nome}.{extensao}', dpi=300)
    plt.close(fig)


def eixos(ax, titulo_x, titulo_y, xlim, ylim, xticks, yticks, percentagem=False):
    ax.set(xlim=xlim, ylim=ylim, xticks=xticks, yticks=yticks)
    ax.set_xlabel(titulo_x, fontsize=12, weight='bold', labelpad=8)
    ax.set_ylabel(titulo_y, fontsize=12, weight='bold', labelpad=7)
    ax.tick_params(labelsize=11, length=0, pad=5)
    ax.set_axisbelow(True)
    ax.grid(axis='y', color='#D5E2EB', linewidth=.85)
    if percentagem:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y:.0%}'))


def espectro(d):
    fig, ax = plt.subplots(figsize=(8.4, 4.9), layout='constrained')
    eixos(ax, 'Comprimento de onda (nm)', 'Irradiância espetral (W/(m²·nm))',
          (280, 2000), (0, 1.8), np.arange(280, 2001, 200), np.arange(7) * .3)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: artigo.numero(y)))
    ax.stackplot(d['nm'], d['pares'], d['calor'], d['transmissao'],
                 colors=['#55B8AD', '#EDAC62', '#91A7B7'], linewidth=0,
                 labels=['Energia dos pares', 'Termalização', 'Transmissão'])
    ax.legend(loc='upper right', frameon=False, fontsize=11)
    guardar(fig, 'figura_2_balanco_espectral')


def curvas_si(d):
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.2, 4.1), layout='constrained')
    i = np.argmax(d['P'])
    for ax, y, titulo, ymax, passo, cor in (
        (a, d['J'], 'Densidade de corrente (mA/cm²)', 50, 10, AZUL),
        (b, d['P'], 'Potência por área (W/m²)', 360, 100, VERDE)
    ):
        eixos(ax, 'Tensão (V)', titulo, (0, .9), (0, ymax),
              np.arange(5) * .2, np.arange(0, ymax + 1, passo))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: artigo.numero(x)))
        ax.plot(d['V'], y, color=cor, lw=2.8)
        ax.scatter(d['V'][i], y[i], s=104, c=LARANJA, edgecolors='white', zorder=3)
    guardar(fig, 'figura_3_corrente_potencia')


def hiato(d):
    fig, ax = plt.subplots(figsize=(8, 4.8), layout='constrained')
    eixos(ax, 'Hiato energético (eV)', 'Eficiência', (.5, 3), (0, .4),
          np.arange(.5, 3.01, .5), np.arange(5) / 10, True)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: artigo.numero(x)))
    i = np.argmax(d['eta'])
    ax.plot(d['Eg'], d['eta'], color=VERDE, lw=2.8)
    ax.scatter(d['Eg'][i], d['eta'][i], s=104, c=LARANJA, edgecolors='white', zorder=3)
    guardar(fig, 'figura_4_eficiencia_hiato')


def temperatura(d):
    fig, ax = plt.subplots(figsize=(8, 4.8), layout='constrained')
    eixos(ax, 'Temperatura da célula (°C)', 'Eficiência', (24, 86), (.29, .34),
          d['temperatura'], np.arange(29, 35) / 100, True)
    ax.plot(d['temperatura'], d['eta_T'], '-o', color=AZUL, lw=2.8, ms=10,
            markeredgecolor='white', clip_on=False)
    guardar(fig, 'figura_5_eficiencia_temperatura')


def gerar(resultados):
    SAIDA.mkdir(parents=True, exist_ok=True)
    for extensao in ('pdf', 'png'):
        copyfile(artigo.SAIDA / f'dois_fotoes.{extensao}',
                 SAIDA / f'figura_1_dois_fotoes.{extensao}')
    dados = dados_apresentacao(resultados)
    espectro(dados)
    curvas_si(dados)
    hiato(dados)
    temperatura(dados)


if __name__ == '__main__':
    resultados = sq.executar_calculos(artigo.AQUI / 'astmg173.csv')
    artigo.dois_fotoes()
    gerar(resultados)
