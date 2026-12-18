"""
Geração de Gráficos Complementares (Tandem 4T, CPV e Perdas ERE)
Consome os resultados já calculados por Main.executar_calculos().
"""

from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import Main as sq

AQUI = Path(__file__).resolve().parent
SAIDA = AQUI.parent / 'figuras' / 'extras'
CORES_ERE = ('darkgreen', 'orange', 'red', 'darkred')


def _guardar(fig, nome_ficheiro):
    SAIDA.mkdir(parents=True, exist_ok=True)
    fig.savefig(SAIDA / nome_ficheiro, dpi=300, bbox_inches='tight')
    plt.close(fig)


def espectro_tandem(resultados):
    espectro = resultados['espectro']
    tandem = resultados['tandem']

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(espectro['lambda_nm'], espectro['irradiancia'], color='black', alpha=0.5, label='Espetro AM1.5G Original')
    ax.fill_between(
        espectro['lambda_nm'], 0, espectro['irradiancia'],
        where=tandem['mascara_top'], color='purple', alpha=0.6,
        label=f"Absorvido pela Perovskita ({tandem['Eg_top']:.1f} eV)",
    )
    ax.fill_between(
        espectro['lambda_nm'], 0, espectro['irradiancia'],
        where=tandem['mascara_bot'], color='tab:blue', alpha=0.6,
        label=f"Absorvido pelo Silício ({tandem['Eg_bot']:.1f} eV)",
    )
    ax.fill_between(
        espectro['lambda_nm'], 0, espectro['irradiancia'],
        where=(espectro['lambda_nm'] > tandem['lambda_g_bot']), color='gray', alpha=0.3,
        label='Fotões Perdidos (Sub-Bandgap)',
    )
    ax.set_title('Divisão do Espetro Solar numa Célula Tandem')
    ax.set_xlabel('Comprimento de Onda (nm)')
    ax.set_ylabel(r'Irradiância ($W \cdot m^{-2} \cdot nm^{-1}$)')
    ax.set_xlim(300, 2000)
    ax.legend()
    fig.tight_layout()
    _guardar(fig, 'grafico_espectro_tandem.png')


def curvas_tandem(resultados):
    tandem = resultados['tandem']
    mpp_top = tandem['top']['mpp']
    mpp_bot = tandem['bot']['mpp']

    fig, ax1 = plt.subplots(figsize=(10, 6))
    ax1.set_xlabel('Tensão (V)')
    ax1.set_ylabel('Densidade de Corrente ($mA/cm^2$)', color='black')
    ax1.plot(mpp_top['V'], mpp_top['J_mA'], color='purple', linewidth=2.5,
             label=f"I-V Perovskita ({tandem['top']['Ef']:.1f}%)")
    ax1.plot(mpp_bot['V'], mpp_bot['J_mA'], color='tab:blue', linewidth=2.5,
             label=f"I-V Silício Filtrado ({tandem['bot']['Ef']:.1f}%)")
    ax1.set_ylim(0, max(mpp_top['J_mA'].max(), mpp_bot['J_mA'].max()) * 1.1)

    ax2 = ax1.twinx()
    ax2.set_ylabel('Potência ($mW/cm^2$)', color='tab:red')
    ax2.plot(mpp_top['V'], mpp_top['P_mW'], color='purple', linestyle='--', linewidth=2, label='P-V Perovskita')
    ax2.plot(mpp_bot['V'], mpp_bot['P_mW'], color='tab:blue', linestyle='--', linewidth=2, label='P-V Silício')
    ax2.tick_params(axis='y', labelcolor='tab:red')
    ax2.set_ylim(0, max(mpp_top['P_mW'].max(), mpp_bot['P_mW'].max()) * 1.5)

    ax2.text(
        0.9, ax2.get_ylim()[1] * 0.8,
        f"Eficiência Tandem\n{tandem['Ef_tandem']:.2f}%",
        fontsize=12, fontweight='bold', ha='center',
        bbox=dict(boxstyle='round,pad=0.5', fc='white', alpha=0.9),
    )

    ax1.set_title('Curvas Características de uma Célula Tandem (4-Terminais)')
    linhas_1, rotulos_1 = ax1.get_legend_handles_labels()
    linhas_2, rotulos_2 = ax2.get_legend_handles_labels()
    ax1.legend(linhas_1 + linhas_2, rotulos_1 + rotulos_2, loc='center right')
    fig.tight_layout()
    _guardar(fig, 'grafico_curvas_tandem.png')


def concentracao_cpv(resultados):
    dados = resultados['cpv']['dados']
    log_c = [d['log10_C'] for d in dados]
    efs = [d['Eficiencia'] for d in dados]

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(log_c, efs, 'bo-', linewidth=2)
    ax.set_title('Efeito da Concentração Solar na Eficiência S-Q (Silício)')
    ax.set_xlabel('Concentração ($log_{10}$ Sols)')
    ax.set_ylabel('Eficiência (%)')
    ax.grid(alpha=0.3)
    fig.tight_layout()
    _guardar(fig, 'grafico_concentracao_cpv.png')


def perdas_ere(resultados):
    dados = resultados['perdas_ere']['dados']

    fig, ax = plt.subplots(figsize=(10, 6))
    for d, cor in zip(dados, CORES_ERE):
        ax.plot(
            d['mpp']['V'], d['mpp']['J_mA'], color=cor, linewidth=2,
            label=f"ERE = {d['ere']:g} (Ef = {d['Eficiencia']:.1f}%)",
        )

    ax.set_title('Colapso de Eficiência devido a Perdas Não-Radiativas')
    ax.set_xlabel('Tensão (V)')
    ax.set_ylabel('Densidade de Corrente ($mA/cm^2$)')
    ax.set_xlim(0, 0.9)
    ax.set_ylim(0, 45)
    ax.grid(alpha=0.3)
    ax.legend(title='Fator Radiativo (ERE)')
    fig.tight_layout()
    _guardar(fig, 'grafico_limite_empirico_nao_radiativo.png')


def gerar(resultados):
    """Gera todos os gráficos complementares sem repetir cálculos."""
    espectro_tandem(resultados)
    curvas_tandem(resultados)
    concentracao_cpv(resultados)
    perdas_ere(resultados)


if __name__ == '__main__':
    res = sq.executar_calculos(AQUI / 'astmg173.csv', incluir_extras=True)
    gerar(res)
    print(f'Figuras extra guardadas em {SAIDA}')