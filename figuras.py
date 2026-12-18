"""
Orquestrador de Visualização — Limite de Shockley-Queisser (S-Q)
Autores: Tiago Bernardo & Gabriel Marques

Fase 2: Importa o motor de cálculo (Main.py), executa as simulações uma única vez
e gera todos os gráficos de forma individual em formato PNG (300 DPI).
"""

from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
import numpy as np

import Main as sq


# ==============================================================================
# 1. CONFIGURAÇÃO VISUAL E EXPORTAÇÃO (APENAS PNG)
# ==============================================================================
PASTA_SAIDA = Path(__file__).resolve().parent / 'figuras'
DPI = 300

TINTA = '#142F44'
CINZA = '#455C6C'
AZUL = '#246299'
VERDE = '#006F72'
OURO = '#B95B1A'
VIOLETA = '#794B89'
GRELHA = '#D6E0E2'
LINHA = '#8DA4AE'

CORES_TEMP = ('#246299', '#006F72', '#B95B1A', '#A62639')
CORES_ERE = ('#006F72', '#D9822B', '#C84B31', '#7A1C1C')

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
    'mathtext.fontset': 'dejavusans',
    'font.size': 10,
    'text.color': TINTA,
    'axes.titlecolor': TINTA,
    'axes.titlesize': 12,
    'axes.titleweight': 'bold',
    'axes.titlepad': 12,
    'axes.labelcolor': TINTA,
    'axes.labelsize': 10.5,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'axes.linewidth': 0.75,
    'axes.edgecolor': LINHA,
    'xtick.color': CINZA,
    'ytick.color': CINZA,
    'xtick.labelsize': 9.5,
    'ytick.labelsize': 9.5,
    'lines.solid_capstyle': 'round',
    'axes.unicode_minus': False,
    'figure.facecolor': 'white',
})


def _num(x, casas=1):
    return f'{x:.{casas}f}'.replace('.', ',')


def _formatar_eixos(ax, dx=None, dy=None, grid_eixo='y'):
    ax.set_axisbelow(True)
    ax.grid(axis=grid_eixo, color=GRELHA, linewidth=0.7)
    if dx is not None:
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: _num(x, dx)))
    if dy is not None:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: _num(y, dy)))


def _guardar_png(fig, nome_ficheiro):
    PASTA_SAIDA.mkdir(parents=True, exist_ok=True)
    caminho = PASTA_SAIDA / nome_ficheiro
    fig.savefig(caminho, dpi=DPI, bbox_inches='tight')
    plt.close(fig)
    return caminho


# ==============================================================================
# 2. GRÁFICOS INDIVIDUAIS (COMPONENTES INTRÍNSECOS À SIMULAÇÃO)
# ==============================================================================

def fig_espectro_am15g(r):
    esp = r['espectro']
    x = esp['energia_fotao_eV'][::-1]
    y = esp['fluxo_fotoes'][::-1]

    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.plot(x, y, color=OURO, lw=1.4, label='Espetro AM1.5G (ASTM G173-03)')
    ax.fill_between(x, 0, y, color='#F5B977', alpha=0.45)

    ax.set_title('Densidade de Fluxo de Fotões — Espetro Solar AM1.5G')
    ax.set_xlabel('Energia do fotão (eV)')
    ax.set_ylabel(r'Fluxo de fotões ($\mathrm{m}^{-2}\cdot\mathrm{s}^{-1}\cdot\mathrm{nm}^{-1}$)')
    ax.set_xlim(0.3, 4.0)
    ax.set_ylim(0, None)
    _formatar_eixos(ax, dx=1)
    ax.legend(frameon=False, loc='upper right')
    fig.tight_layout()
    return fig


def fig_balanco_espectral_si(r):
    esp = r['espectro']
    bal = r['balanco_si']
    l = esp['lambda_nm']
    I = esp['irradiancia']
    m = bal['mascara_abs']
    pares = bal['irrad_pares']

    fig, ax = plt.subplots(figsize=(9.5, 4.8))
    ax.fill_between(l[m], 0, pares[m], facecolor='#76C3BF', lw=0,
                    label=f"Energia dos pares ({_num(bal['frac_pares'])}%)")
    ax.fill_between(l[m], pares[m], I[m], facecolor='#F5B977', lw=0,
                    label=f"Termalização ({_num(bal['frac_termalizacao'])}%)")
    ax.fill_between(l[~m], 0, I[~m], facecolor='#B7C7D2', lw=0,
                    label=f"Transmissão ({_num(bal['frac_transmissao'])}%)")
    ax.plot(l, I, color=TINTA, lw=0.6)
    ax.plot(l[m], pares[m], color=VERDE, lw=0.7)
    ax.axvline(bal['lambda_g_nm'], color=CINZA, ls='--', lw=1.1,
               label=f"Limiar do Si ({bal['lambda_g_nm']:.0f} nm)")

    ax.set_title('Balanço Espectral de Energia no Silício (1,10 eV — AM1.5G)')
    ax.set_xlabel('Comprimento de onda (nm)')
    ax.set_ylabel(r'Irradiância espetral ($\mathrm{W}/(\mathrm{m}^2\cdot\mathrm{nm})$)')
    ax.set_xlim(280, 2000)
    ax.set_ylim(0, 1.78)
    _formatar_eixos(ax, dy=1)
    ax.legend(frameon=False, loc='upper right')
    fig.tight_layout()
    return fig


def fig_limite_sq_am15g(r):
    d = r['limite_sq_am15g']

    fig, ax = plt.subplots(figsize=(9, 5.2))
    ax.plot(d['vetor_Eg'], d['vetor_eficiencia'], color=VERDE, lw=2.2, label='Limite S-Q (AM1.5G, 300 K)')

    ax.scatter(1.10, d['Ef_silicio'], color=AZUL, s=55, edgecolor='white', lw=1.0, zorder=5,
               label=f"Si (1,10 eV): {_num(d['Ef_silicio'], 2)}%")
    ax.scatter(1.42, d['Ef_gaas'], color=VIOLETA, s=55, edgecolor='white', lw=1.0, zorder=5,
               label=f"GaAs (1,42 eV): {_num(d['Ef_gaas'], 2)}%")
    ax.scatter(d['Eg_pico'], d['Ef_pico'], color=OURO, s=65, edgecolor='white', lw=1.0, zorder=6,
               label=f"Máximo: {_num(d['Ef_pico'], 2)}% @ {_num(d['Eg_pico'], 2)} eV")

    ax.set_title('Limite de Shockley-Queisser sob Espetro Solar AM1.5G (300 K)')
    ax.set_xlabel('Hiato energético — $E_g$ (eV)')
    ax.set_ylabel('Eficiência máxima (%)')
    ax.set_xlim(0.5, 3.0)
    ax.set_ylim(0, 40)
    _formatar_eixos(ax, dx=1, dy=0)
    ax.legend(frameon=False, loc='upper right')
    fig.tight_layout()
    return fig


def fig_limite_sq_corpo_negro(r):
    d = r['limite_sq_corpo_negro']

    fig, ax = plt.subplots(figsize=(9, 5.2))
    ax.plot(d['vetor_Eg'], d['vetor_eficiencia'], color=AZUL, lw=2.2,
            label=f"Limite S-Q (Corpo Negro {d['T_sun']:.0f} K)")

    ax.scatter(1.10, d['Ef_silicio'], color=VERDE, s=55, edgecolor='white', lw=1.0, zorder=5,
               label=f"Si (1,10 eV): {_num(d['Ef_silicio'], 2)}%")
    ax.scatter(1.42, d['Ef_gaas'], color=VIOLETA, s=55, edgecolor='white', lw=1.0, zorder=5,
               label=f"GaAs (1,42 eV): {_num(d['Ef_gaas'], 2)}%")
    ax.scatter(d['Eg_pico'], d['Ef_pico'], color=OURO, s=65, edgecolor='white', lw=1.0, zorder=6,
               label=f"Máximo: {_num(d['Ef_pico'], 2)}% @ {_num(d['Eg_pico'], 2)} eV")

    ax.set_title('Limite de Shockley-Queisser — Modelo Solar de Corpo Negro (5778 K)')
    ax.set_xlabel('Hiato energético — $E_g$ (eV)')
    ax.set_ylabel('Eficiência máxima (%)')
    ax.set_xlim(0.5, 3.0)
    ax.set_ylim(0, 40)
    _formatar_eixos(ax, dx=1, dy=0)
    ax.legend(frameon=False, loc='upper right')
    fig.tight_layout()
    return fig


def fig_curva_iv_silicio(r):
    m = r['silicio']['mpp']
    v_m, j_m = m['V_mpp'], m['J_mpp']

    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    ax.add_patch(Rectangle((0, 0), v_m, j_m, facecolor='#D7EBF5', lw=0,
                           label=f"Área $P_{{máx}}$ = {_num(m['P_mpp_W_m2'], 1)} W/m²"))
    ax.plot([0, v_m, v_m], [j_m, j_m, 0], color=AZUL, lw=1.0, ls='--')
    ax.plot(m['V'], m['J_mA'], color=AZUL, lw=2.3, label='Curva característica J–V')
    ax.scatter(v_m, j_m, color=OURO, s=60, edgecolor='white', lw=1.0, zorder=5,
               label=f"MPP ({_num(v_m, 3)} V; {_num(j_m, 2)} mA/cm²)")

    ax.set_title('Curva Característica J–V do Silício (1,10 eV, 300 K)')
    ax.set_xlabel('Tensão (V)')
    ax.set_ylabel(r'Densidade de corrente ($\mathrm{mA/cm}^2$)')
    ax.set_xlim(0, 0.92)
    ax.set_ylim(0, 50)
    _formatar_eixos(ax, dx=1, dy=0)
    ax.legend(frameon=False, loc='lower left')
    fig.tight_layout()
    return fig


def fig_curva_pv_silicio(r):
    m = r['silicio']['mpp']
    v_m, p_m = m['V_mpp'], m['P_mpp_W_m2']

    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    ax.plot(m['V'], m['P_W_m2'], color=VERDE, lw=2.3, label='Densidade de potência P–V')
    ax.plot([v_m, v_m], [0, p_m], color=VERDE, lw=1.0, ls='--')
    ax.scatter(v_m, p_m, color=OURO, s=60, edgecolor='white', lw=1.0, zorder=5,
               label=f"Máximo: {_num(p_m, 1)} W/m² @ {_num(v_m, 3)} V")

    ax.set_title('Curva de Potência P–V do Silício (1,10 eV, 300 K)')
    ax.set_xlabel('Tensão (V)')
    ax.set_ylabel(r'Densidade de potência ($\mathrm{W/m}^2$)')
    ax.set_xlim(0, 0.92)
    ax.set_ylim(0, 365)
    _formatar_eixos(ax, dx=1, dy=0)
    ax.legend(frameon=False, loc='upper left')
    fig.tight_layout()
    return fig


def fig_degradacao_termica_iv(r):
    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    for curva, cor in zip(r['degradacao_termica'], CORES_TEMP):
        m = curva['mpp']
        ax.plot(m['V'], m['J_mA'], color=cor, lw=2.1,
                label=f"{curva['temp_C']} °C ($V_{{oc}}$ = {_num(m['V_oc'], 3)} V)")

    ax.set_title('Degradação Térmica da Curva J–V do Silício (25 °C a 85 °C)')
    ax.set_xlabel('Tensão (V)')
    ax.set_ylabel(r'Densidade de corrente ($\mathrm{mA/cm}^2$)')
    ax.set_xlim(0, 0.90)
    ax.set_ylim(0, 48)
    _formatar_eixos(ax, dx=1, dy=0)
    ax.legend(title='Temperatura da célula', frameon=False, loc='lower left')
    fig.tight_layout()
    return fig


def fig_eficiencia_temperatura_si(r):
    temps = [c['temp_C'] for c in r['degradacao_termica']]
    efs = [c['eficiencia'] for c in r['degradacao_termica']]

    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    ax.plot(temps, efs, '-o', color=AZUL, lw=2.2, ms=7.5, markeredgecolor='white', markeredgewidth=1.0,
            label='Silício ideal ($E_g$ = 1,10 eV)')
    for t, ef in zip(temps, efs):
        ax.annotate(f'{_num(ef, 2)}%', xy=(t, ef), xytext=(0, 9),
                    textcoords='offset points', ha='center', fontsize=9, fontweight='bold', color=AZUL)

    ax.set_title('Efeito da Temperatura na Eficiência Limite do Silício')
    ax.set_xlabel('Temperatura da célula (°C)')
    ax.set_ylabel('Eficiência (%)')
    ax.set_xlim(19, 91)
    ax.set_ylim(29.3, 33.8)
    ax.set_xticks(temps)
    _formatar_eixos(ax, dy=1)
    ax.legend(frameon=False, loc='lower left')
    fig.tight_layout()
    return fig


def fig_tandem_espectro(r):
    esp = r['espectro']
    t = r['tandem']
    l = esp['lambda_nm']
    I = esp['irradiancia']

    fig, ax = plt.subplots(figsize=(9.5, 4.8))
    ax.plot(l, I, color=TINTA, lw=0.6, alpha=0.7, label='Espetro AM1.5G')
    ax.fill_between(l, 0, I, where=t['mascara_top'], color=VIOLETA, alpha=0.6,
                    label=f"Perovskita ({_num(t['Eg_top'], 2)} eV)")
    ax.fill_between(l, 0, I, where=t['mascara_bot'], color=AZUL, alpha=0.6,
                    label=f"Silício filtrado ({_num(t['Eg_bot'], 2)} eV)")
    ax.fill_between(l, 0, I, where=(l > t['lambda_g_bot']), color='#B7C7D2', alpha=0.6,
                    label='Fotões transmitidos (sub-bandgap)')

    ax.set_title('Divisão Espectral numa Célula Tandem (Perovskita / Silício)')
    ax.set_xlabel('Comprimento de onda (nm)')
    ax.set_ylabel(r'Irradiância espetral ($\mathrm{W}/(\mathrm{m}^2\cdot\mathrm{nm})$)')
    ax.set_xlim(280, 2000)
    ax.set_ylim(0, 1.78)
    _formatar_eixos(ax, dy=1)
    ax.legend(frameon=False, loc='upper right')
    fig.tight_layout()
    return fig


def fig_tandem_curvas(r):
    t = r['tandem']
    top, bot = t['top']['mpp'], t['bot']['mpp']

    fig, ax1 = plt.subplots(figsize=(9.2, 5.2))
    ax1.plot(top['V'], top['J_mA'], color=VIOLETA, lw=2.3,
             label=f"J–V Perovskita ({_num(t['top']['Ef'], 1)}%)")
    ax1.plot(bot['V'], bot['J_mA'], color=AZUL, lw=2.3,
             label=f"J–V Silício ({_num(t['bot']['Ef'], 1)}%)")
    ax1.set_xlabel('Tensão (V)')
    ax1.set_ylabel(r'Densidade de corrente ($\mathrm{mA/cm}^2$)')
    ax1.set_ylim(0, max(top['J_mA'].max(), bot['J_mA'].max()) * 1.15)
    _formatar_eixos(ax1, dx=1, dy=0)

    ax2 = ax1.twinx()
    ax2.spines['right'].set_visible(True)
    ax2.spines['right'].set_color(LINHA)
    ax2.plot(top['V'], top['P_W_m2'], color=VIOLETA, ls='--', lw=1.9, label='P–V Perovskita')
    ax2.plot(bot['V'], bot['P_W_m2'], color=AZUL, ls='--', lw=1.9, label='P–V Silício')
    ax2.set_ylabel(r'Densidade de potência ($\mathrm{W/m}^2$)', color=CINZA)
    ax2.set_ylim(0, max(top['P_W_m2'].max(), bot['P_W_m2'].max()) * 1.25)

    ax1.set_title(f"Curvas J–V e P–V da Célula Tandem 4T (Eficiência Total: {_num(t['Ef_tandem'], 2)}%)")
    l1, r1 = ax1.get_legend_handles_labels()
    l2, r2 = ax2.get_legend_handles_labels()
    ax1.legend(l1 + l2, r1 + r2, frameon=False, loc='upper right')
    fig.tight_layout()
    return fig


def fig_concentracao_cpv(r):
    log_c = [d['log10_C'] for d in r['cpv']]
    efs = [d['eficiencia'] for d in r['cpv']]
    rotulos_c = [f"{d['C']}×" for d in r['cpv']]

    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    ax.plot(log_c, efs, '-o', color=VERDE, lw=2.2, ms=7.5, markeredgecolor='white', markeredgewidth=1.0,
            label='Silício (1,10 eV, 300 K)')
    for x, y in zip(log_c, efs):
        ax.annotate(f'{_num(y, 2)}%', xy=(x, y), xytext=(0, 9),
                    textcoords='offset points', ha='center', fontsize=9, fontweight='bold', color=VERDE)

    ax.set_title('Efeito da Concentração Solar (CPV) na Eficiência do Silício')
    ax.set_xlabel(r'Fator de concentração ($\log_{10} C$)')
    ax.set_ylabel('Eficiência (%)')
    ax.set_xticks(log_c)
    ax.set_xticklabels([f'{int(x)} ({rot})' for x, rot in zip(log_c, rotulos_c)])
    ax.set_ylim(min(efs) - 1.5, max(efs) + 2.5)
    _formatar_eixos(ax, dy=1)
    ax.legend(frameon=False, loc='lower right')
    fig.tight_layout()
    return fig


def fig_perdas_ere(r):
    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    for d, cor in zip(r['perdas_ere'], CORES_ERE):
        m = d['mpp']
        ax.plot(m['V'], m['J_mA'], color=cor, lw=2.1,
                label=f"ERE = {d['ere']:g} (η = {_num(d['eficiencia'], 1)}%)")

    ax.set_title('Impacto das Perdas Não-Radiativas (ERE) no Silício (300 K)')
    ax.set_xlabel('Tensão (V)')
    ax.set_ylabel(r'Densidade de corrente ($\mathrm{mA/cm}^2$)')
    ax.set_xlim(0, 0.90)
    ax.set_ylim(0, 48)
    _formatar_eixos(ax, dx=1, dy=0)
    ax.legend(title='Eficiência Radiativa Externa', frameon=False, loc='lower left')
    fig.tight_layout()
    return fig


# ==============================================================================
# 3. ORQUESTRAÇÃO DA FASE 2
# ==============================================================================

PLANO_FIGURAS = [
    ('01_espectro_am15g.png', fig_espectro_am15g),
    ('02_balanco_espectral_si.png', fig_balanco_espectral_si),
    ('03_limite_sq_am15g.png', fig_limite_sq_am15g),
    ('04_limite_sq_corpo_negro.png', fig_limite_sq_corpo_negro),
    ('05_curva_iv_silicio.png', fig_curva_iv_silicio),
    ('06_curva_pv_silicio.png', fig_curva_pv_silicio),
    ('07_degradacao_termica_iv.png', fig_degradacao_termica_iv),
    ('08_eficiencia_temperatura_si.png', fig_eficiencia_temperatura_si),
    ('09_tandem_espectro.png', fig_tandem_espectro),
    ('10_tandem_curvas_iv_pv.png', fig_tandem_curvas),
    ('11_concentracao_cpv.png', fig_concentracao_cpv),
    ('12_perdas_nao_radiativas_ere.png', fig_perdas_ere),
]


def gerar_todas(resultados):
    """Gera e guarda todas as figuras listadas em PLANO_FIGURAS (apenas PNG)."""
    print('\n=== FASE 2: GERAÇÃO DE FIGURAS (PNG) ===')
    total = len(PLANO_FIGURAS)
    for idx, (nome, funcao) in enumerate(PLANO_FIGURAS, start=1):
        print(f'  [{idx:02d}/{total:02d}] A gerar {nome}...', end=' ', flush=True)
        fig = funcao(resultados)
        _guardar_png(fig, nome)
        print('OK')
    print(f'\nFiguras guardadas em: {PASTA_SAIDA}')


if __name__ == '__main__':
    resultados = sq.executar_calculos()
    sq.imprimir_resumo(resultados)
    gerar_todas(resultados)