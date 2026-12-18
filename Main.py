"""
Motor de Cálculo Físico — Limite de Shockley-Queisser (S-Q)
Unidade Curricular: Física do Estado Sólido (FES) - ISEL
Autores: Tiago Bernardo & Gabriel Marques

Fase 1: Cálculos físicos puros (sem dependências de visualização).
Inclui modelo AM1.5G (ASTM G173-03), modelo de Corpo Negro (5778 K),
efeito térmico, célula Tandem 4T, concentração solar (CPV) e perdas ERE.
"""

from pathlib import Path
import numpy as np
import pandas as pd

try:
    from scipy.integrate import trapezoid
except ImportError:
    from numpy import trapezoid


# ==============================================================================
# 1. CONSTANTES FÍSICAS E PARÂMETROS DE REFERÊNCIA
# ==============================================================================
H = 6.626e-34          # Constante de Planck (J·s)
C = 2.998e8            # Velocidade da luz no vácuo (m/s)
Q = 1.602e-19          # Carga elementar (C)
KB = 1.380e-23         # Constante de Boltzmann (J/K)

T_SUN = 5778.0         # Temperatura efetiva do Sol (K)
T_CELL = 300.0         # Temperatura de referência da célula (K)
F_DILUICAO = 2.18e-5   # Fator de diluição geométrica do Sol visto da Terra

_HC = H * C
_PREFATOR_PLANCK = (2.0 * np.pi) / ((H ** 3) * (C ** 2))

PASTA_BASE = Path(__file__).resolve().parent
CSV_PADRAO = PASTA_BASE / 'astmg173.csv'


# ==============================================================================
# 2. FUNÇÕES BASE DE FÍSICA ESTATÍSTICA E FOTOVOLTAICA
# ==============================================================================

def energia_para_lambda_nm(Eg_eV):
    """Converte energia do hiato (eV) no comprimento de onda limiar (nm)."""
    return (_HC / (Eg_eV * Q)) * 1e9


def fluxo_fotoes_corpo_negro(energias_J, T):
    """
    Densidade espectral de fluxo de fotões emitido hemisfericamente (1 face)
    por um corpo negro à temperatura T, segundo a Lei de Planck (m^-2·s^-1·J^-1).
    """
    x = energias_J / (KB * T)
    fluxo = np.zeros_like(energias_J, dtype=float)
    valido = (x > 1e-12) & (x < 700.0)
    fluxo[valido] = _PREFATOR_PLANCK * (energias_J[valido] ** 2) / np.expm1(x[valido])
    return fluxo


def carregar_espectro_am15g(caminho_csv=CSV_PADRAO):
    """Carrega a tabela ASTM G173-03 e calcula energia, fluxo de fotões e P_in."""
    df = pd.read_csv(caminho_csv, sep=';', decimal=',')
    lambda_nm = df.iloc[:, 0].to_numpy(dtype=float)
    irradiancia = df.iloc[:, 1].to_numpy(dtype=float)  # W / (m^2 · nm)

    energia_fotao_J = _HC / (lambda_nm * 1e-9)
    fluxo_fotoes = irradiancia / energia_fotao_J
    energia_fotao_eV = energia_fotao_J / Q
    P_in = float(trapezoid(irradiancia, lambda_nm))

    return {
        'lambda_nm': lambda_nm,
        'irradiancia': irradiancia,
        'energia_fotao_eV': energia_fotao_eV,
        'fluxo_fotoes': fluxo_fotoes,
        'P_in': P_in,
    }


def calcular_Jsc_am15g(fluxo_fotoes, lambda_nm, Eg_eV, Eg_max_eV=None):
    """
    Integra o fluxo de fotões AM1.5G absorvidos para obter J_sc (A/m^2).
    Se Eg_max_eV for dado, restringe à janela [Eg_eV, Eg_max_eV] (Tandem).
    """
    lambda_g = energia_para_lambda_nm(Eg_eV)
    if Eg_max_eV is None:
        mascara = lambda_nm <= lambda_g
    else:
        lambda_min = energia_para_lambda_nm(Eg_max_eV)
        mascara = (lambda_nm > lambda_min) & (lambda_nm <= lambda_g)

    if np.count_nonzero(mascara) < 2:
        return 0.0, mascara

    J_sc = float(Q * trapezoid(fluxo_fotoes[mascara], lambda_nm[mascara]))
    return J_sc, mascara


def calcular_recombinacao_planck(Eg_eV, T=T_CELL, E_max_eV=4.0, faces_emissoras=1):
    """Calcula a corrente de saturação radiativa J_0 (A/m^2) via Balanço Detalhado."""
    energias_J = np.linspace(Eg_eV * Q, E_max_eV * Q, 1000)
    fluxo_emitido = faces_emissoras * fluxo_fotoes_corpo_negro(energias_J, T)
    return float(Q * trapezoid(fluxo_emitido, energias_J))


def calcular_ponto_maxima_potencia(J_sc, J_0, T=T_CELL, num_pontos=500):
    """Resolve J(V) no modelo de díodo ideal e determina V_oc, MPP e FF."""
    if J_sc <= 0.0 or J_0 <= 0.0:
        zeros = np.zeros(1)
        return {
            'V_oc': 0.0, 'V': zeros, 'J_mA': zeros, 'P_mW': zeros, 'P_W_m2': zeros,
            'idx_mpp': 0, 'V_mpp': 0.0, 'J_mpp': 0.0, 'P_mpp': 0.0, 'P_mpp_W_m2': 0.0, 'FF': 0.0,
        }

    V_t = (KB * T) / Q
    V_oc = float(V_t * np.log1p(J_sc / J_0))
    tensoes = np.linspace(0.0, V_oc, num_pontos)
    correntes_A_m2 = J_sc - J_0 * np.expm1(tensoes / V_t)
    correntes_mA_cm2 = correntes_A_m2 * 0.1
    potencias_W_m2 = tensoes * correntes_A_m2
    potencias_mW_cm2 = potencias_W_m2 * 0.1

    idx_mpp = int(np.argmax(potencias_W_m2))
    P_max_W_m2 = float(potencias_W_m2[idx_mpp])
    FF = P_max_W_m2 / (V_oc * J_sc) if (V_oc * J_sc) > 0 else 0.0

    return {
        'V_oc': V_oc,
        'V': tensoes,
        'J_mA': correntes_mA_cm2,
        'P_mW': potencias_mW_cm2,
        'P_W_m2': potencias_W_m2,
        'idx_mpp': idx_mpp,
        'V_mpp': float(tensoes[idx_mpp]),
        'J_mpp': float(correntes_mA_cm2[idx_mpp]),
        'P_mpp': P_max_W_m2 * 0.1,
        'P_mpp_W_m2': P_max_W_m2,
        'FF': float(FF),
    }


def simular_monojuncao_am15g(Eg_eV, espectro, T=T_CELL, faces_emissoras=1):
    """Simula uma célula solar ideal de junção única sob espetro AM1.5G."""
    J_sc, _ = calcular_Jsc_am15g(espectro['fluxo_fotoes'], espectro['lambda_nm'], Eg_eV)
    J_0 = calcular_recombinacao_planck(Eg_eV, T=T, faces_emissoras=faces_emissoras)
    mpp = calcular_ponto_maxima_potencia(J_sc, J_0, T=T)
    eficiencia = (mpp['P_mpp_W_m2'] / espectro['P_in']) * 100.0

    return {
        'Eg': Eg_eV,
        'T_K': T,
        'lambda_g_nm': energia_para_lambda_nm(Eg_eV),
        'J_sc': J_sc,
        'J_0': J_0,
        'mpp': mpp,
        'eficiencia': eficiencia,
    }


def simular_monojuncao_corpo_negro(Eg_eV, P_in_cn, T_sun=T_SUN, T_cell=T_CELL, faces_emissoras=1):
    """Simula uma célula ideal sob radiação solar modelada como Corpo Negro a T_sun."""
    energias_sol = np.linspace(Eg_eV * Q, 10.0 * Q, 2000)
    fluxo_incidente = F_DILUICAO * fluxo_fotoes_corpo_negro(energias_sol, T_sun)
    J_sc = float(Q * trapezoid(fluxo_incidente, energias_sol))

    J_0 = calcular_recombinacao_planck(Eg_eV, T=T_cell, faces_emissoras=faces_emissoras)
    mpp = calcular_ponto_maxima_potencia(J_sc, J_0, T=T_cell)
    eficiencia = (mpp['P_mpp_W_m2'] / P_in_cn) * 100.0

    return {
        'Eg': Eg_eV,
        'J_sc': J_sc,
        'J_0': J_0,
        'mpp': mpp,
        'eficiencia': eficiencia,
    }


# ==============================================================================
# 3. MOTOR DE CÁLCULOS COMPLETO (FASE 1)
# ==============================================================================

def executar_calculos(caminho_csv=CSV_PADRAO):
    """Executa todas as simulações físicas uma única vez e devolve o dicionário de dados."""
    resultados = {}
    print('\n=== FASE 1: EXECUÇÃO DOS CÁLCULOS FÍSICOS ===')

    # 1. Espetro AM1.5G
    print('  [1/8] Espetro solar AM1.5G (ASTM G173-03)...', end=' ', flush=True)
    espectro = carregar_espectro_am15g(caminho_csv)
    resultados['espectro'] = espectro
    print('OK')

    fluxo = espectro['fluxo_fotoes']
    l_nm = espectro['lambda_nm']
    P_in = espectro['P_in']

    # 2. Balanço energético no Silício (1.10 eV)
    print('  [2/8] Balanço espectral e curvas I-V / P-V do Silício...', end=' ', flush=True)
    silicio = simular_monojuncao_am15g(1.10, espectro, T=T_CELL)
    gaas = simular_monojuncao_am15g(1.42, espectro, T=T_CELL)

    mascara_si = l_nm <= silicio['lambda_g_nm']
    irrad_pares = np.where(mascara_si, espectro['irradiancia'] * (1.10 / espectro['energia_fotao_eV']), 0.0)
    P_abs = float(trapezoid(espectro['irradiancia'][mascara_si], l_nm[mascara_si]))
    P_pares = float(trapezoid(irrad_pares[mascara_si], l_nm[mascara_si]))
    P_term = P_abs - P_pares
    P_trans = P_in - P_abs

    resultados['silicio'] = silicio
    resultados['gaas'] = gaas
    resultados['balanco_si'] = {
        'lambda_g_nm': silicio['lambda_g_nm'],
        'mascara_abs': mascara_si,
        'irrad_pares': irrad_pares,
        'P_pares': P_pares,
        'P_termalizacao': P_term,
        'P_transmissao': P_trans,
        'frac_pares': (P_pares / P_in) * 100.0,
        'frac_termalizacao': (P_term / P_in) * 100.0,
        'frac_transmissao': (P_trans / P_in) * 100.0,
    }
    print('OK')

    # 3. Varrimento S-Q sob AM1.5G (0.50 a 3.00 eV)
    print('  [3/8] Limite Shockley-Queisser sob AM1.5G (0.5–3.0 eV)...', end=' ', flush=True)
    vetor_Eg = np.linspace(0.50, 3.00, 100)
    ef_am15g = np.array([simular_monojuncao_am15g(eg, espectro, T=T_CELL)['eficiencia'] for eg in vetor_Eg])
    idx_am15 = int(np.argmax(ef_am15g))

    resultados['limite_sq_am15g'] = {
        'vetor_Eg': vetor_Eg,
        'vetor_eficiencia': ef_am15g,
        'Eg_pico': float(vetor_Eg[idx_am15]),
        'Ef_pico': float(ef_am15g[idx_am15]),
        'Ef_silicio': silicio['eficiencia'],
        'Ef_gaas': gaas['eficiencia'],
        'validacao_ruhle': simular_monojuncao_am15g(1.34, espectro, T=298.15, faces_emissoras=2),
    }
    print('OK')

    # 4. Varrimento S-Q sob Corpo Negro (Sol a 5778 K)
    print('  [4/8] Limite Shockley-Queisser — Modelo de Corpo Negro (5778 K)...', end=' ', flush=True)
    energias_totais = np.linspace(0.01 * Q, 10.0 * Q, 4000)
    P_in_cn = float(trapezoid(
        F_DILUICAO * fluxo_fotoes_corpo_negro(energias_totais, T_SUN) * energias_totais,
        energias_totais,
    ))
    ef_cn = np.array([
        simular_monojuncao_corpo_negro(eg, P_in_cn, T_sun=T_SUN, T_cell=T_CELL)['eficiencia']
        for eg in vetor_Eg
    ])
    idx_cn = int(np.argmax(ef_cn))

    resultados['limite_sq_corpo_negro'] = {
        'T_sun': T_SUN,
        'P_in': P_in_cn,
        'vetor_Eg': vetor_Eg,
        'vetor_eficiencia': ef_cn,
        'Eg_pico': float(vetor_Eg[idx_cn]),
        'Ef_pico': float(ef_cn[idx_cn]),
        'Ef_silicio': simular_monojuncao_corpo_negro(1.10, P_in_cn)['eficiencia'],
        'Ef_gaas': simular_monojuncao_corpo_negro(1.42, P_in_cn)['eficiencia'],
    }
    print('OK')

    # 5. Degradação Térmica no Silício (25 ºC a 85 ºC, hiato fixo)
    print('  [5/8] Degradação térmica do Silício (25–85 ºC)...', end=' ', flush=True)
    temperaturas_C = (25, 45, 65, 85)
    curvas_termicas = []
    for t_c in temperaturas_C:
        t_k = t_c + 273.15
        j0_t = calcular_recombinacao_planck(1.10, T=t_k)
        mpp_t = calcular_ponto_maxima_potencia(silicio['J_sc'], j0_t, T=t_k)
        curvas_termicas.append({
            'temp_C': t_c,
            'T_K': t_k,
            'J_0': j0_t,
            'mpp': mpp_t,
            'eficiencia': (mpp_t['P_mpp_W_m2'] / P_in) * 100.0,
        })
    resultados['degradacao_termica'] = curvas_termicas
    print('OK')

    # 6. Célula Tandem 4T (Perovskita 1.70 eV + Silício 1.10 eV)
    print('  [6/8] Célula Tandem 4T (Perovskita 1.70 eV + Silício 1.10 eV)...', end=' ', flush=True)
    Eg_top, Eg_bot = 1.70, 1.10
    J_sc_top, masc_top = calcular_Jsc_am15g(fluxo, l_nm, Eg_top)
    J_0_top = calcular_recombinacao_planck(Eg_top, T=T_CELL)
    mpp_top = calcular_ponto_maxima_potencia(J_sc_top, J_0_top, T=T_CELL)
    Ef_top = (mpp_top['P_mpp_W_m2'] / P_in) * 100.0

    J_sc_bot, masc_bot = calcular_Jsc_am15g(fluxo, l_nm, Eg_bot, Eg_max_eV=Eg_top)
    J_0_bot = calcular_recombinacao_planck(Eg_bot, T=T_CELL, E_max_eV=Eg_top)
    mpp_bot = calcular_ponto_maxima_potencia(J_sc_bot, J_0_bot, T=T_CELL)
    Ef_bot = (mpp_bot['P_mpp_W_m2'] / P_in) * 100.0

    resultados['tandem'] = {
        'Eg_top': Eg_top,
        'Eg_bot': Eg_bot,
        'lambda_g_top': energia_para_lambda_nm(Eg_top),
        'lambda_g_bot': energia_para_lambda_nm(Eg_bot),
        'mascara_top': masc_top,
        'mascara_bot': masc_bot,
        'top': {'mpp': mpp_top, 'Ef': Ef_top},
        'bot': {'mpp': mpp_bot, 'Ef': Ef_bot},
        'Ef_tandem': Ef_top + Ef_bot,
    }
    print('OK')

    # 7. Concentração Solar Fotovoltaica (CPV: 1 a 1000 Sols)
    print('  [7/8] Concentração Solar Fotovoltaica (CPV)...', end=' ', flush=True)
    dados_cpv = []
    for C_fator in (1, 10, 100, 1000):
        mpp_C = calcular_ponto_maxima_potencia(silicio['J_sc'] * C_fator, silicio['J_0'], T=T_CELL)
        dados_cpv.append({
            'C': C_fator,
            'log10_C': float(np.log10(C_fator)),
            'mpp': mpp_C,
            'eficiencia': (mpp_C['P_mpp_W_m2'] / (P_in * C_fator)) * 100.0,
        })
    resultados['cpv'] = dados_cpv
    print('OK')

    # 8. Perdas Não-Radiativas (ERE)
    print('  [8/8] Perdas não-radiativas via ERE...', end=' ', flush=True)
    dados_ere = []
    for ere in (1.0, 1e-2, 1e-3, 1e-4):
        mpp_ere = calcular_ponto_maxima_potencia(silicio['J_sc'], silicio['J_0'] / ere, T=T_CELL)
        dados_ere.append({
            'ere': ere,
            'mpp': mpp_ere,
            'eficiencia': (mpp_ere['P_mpp_W_m2'] / P_in) * 100.0,
        })
    resultados['perdas_ere'] = dados_ere
    print('OK')

    return resultados


def imprimir_resumo(r):
    """Imprime um resumo conciso dos principais valores simulados."""
    si, gaas = r['silicio'], r['gaas']
    bal = r['balanco_si']
    sq_am = r['limite_sq_am15g']
    sq_cn = r['limite_sq_corpo_negro']
    ruhle = sq_am['validacao_ruhle']
    t25, t85 = r['degradacao_termica'][0], r['degradacao_termica'][-1]

    print('\n--- RESUMO NUMÉRICO DAS SIMULAÇÕES ---')
    print(f"  AM1.5G P_in                : {r['espectro']['P_in']:.2f} W/m²")
    print(f"  Corpo Negro P_in (5778 K)  : {sq_cn['P_in']:.2f} W/m²")
    print(f"  Pico S-Q (AM1.5G, 300 K)   : {sq_am['Ef_pico']:.2f}% @ {sq_am['Eg_pico']:.2f} eV")
    print(f"  Pico S-Q (Corpo Negro)     : {sq_cn['Ef_pico']:.2f}% @ {sq_cn['Eg_pico']:.2f} eV")
    print(f"  Validação Rühle (2 faces)  : {ruhle['eficiencia']:.2f}% (ref: 33.16%)")
    print(
        f"  Silício (1.10 eV, 300 K)   : Jsc={si['J_sc']/10:.2f} mA/cm² | "
        f"Voc={si['mpp']['V_oc']:.3f} V | J0={si['J_0']:.2e} A/m² | eta={si['eficiencia']:.2f}%"
    )
    print(
        f"  GaAs    (1.42 eV, 300 K)   : Jsc={gaas['J_sc']/10:.2f} mA/cm² | "
        f"Voc={gaas['mpp']['V_oc']:.3f} V | eta={gaas['eficiencia']:.2f}%"
    )
    print(
        f"  Balanço Si                 : Pares={bal['frac_pares']:.1f}% | "
        f"Termalização={bal['frac_termalizacao']:.1f}% | Transmissão={bal['frac_transmissao']:.1f}%"
    )
    print(
        f"  Temperatura Si (25->85 ºC) : {t25['eficiencia']:.2f}% -> {t85['eficiencia']:.2f}% "
        f"({t85['eficiencia'] - t25['eficiencia']:+.2f} pp)"
    )
    print(f"  Tandem 4T (1.7 + 1.1 eV)   : {r['tandem']['Ef_tandem']:.2f}%")


if __name__ == '__main__':
    res = executar_calculos()
    imprimir_resumo(res)