"""
Motor de Cálculo Físico — Limite de Shockley-Queisser (S-Q)
Unidade Curricular: Física do Estado Sólido (FES) - ISEL
Autores: Tiago Bernardo & Gabriel Marques

Responsabilidade única: cálculos físicos puros (sem dependências de visualização).
"""

import numpy as np
import pandas as pd

try:
    from scipy.integrate import trapezoid
except ImportError:
    from numpy import trapezoid


# ==============================================================================
# 1. CONSTANTES FÍSICAS UNIVERSAIS
# ==============================================================================
h = 6.626e-34      # Constante de Planck (J·s)
c = 2.998e8        # Velocidade da luz no vácuo (m/s)
q = 1.602e-19      # Carga elementar (C)
k = 1.380e-23      # Constante de Boltzmann (J/K)
T_cell = 300.0     # Temperatura de referência da célula (K)

_PREFATOR_PLANCK = (2.0 * np.pi) / ((h ** 3) * (c ** 2))


# ==============================================================================
# 2. FUNÇÕES DE CÁLCULO FÍSICO
# ==============================================================================

def energia_para_lambda_nm(Eg_eV):
    """Converte a energia do hiato (eV) em comprimento de onda limiar (nm)."""
    return ((h * c) / (Eg_eV * q)) * 1e9


def carregar_espectro_am15g(caminho_csv='astmg173.csv'):
    """Carrega o espetro solar ASTM G173-03 e calcula fluxo de fotões e P_in."""
    df_am15 = pd.read_csv(caminho_csv, sep=';', decimal=',')
    lambda_nm = df_am15.iloc[:, 0].to_numpy(dtype=float)
    irradiancia = df_am15.iloc[:, 1].to_numpy(dtype=float)  # W / (m^2 · nm)

    energia_fotao_J = (h * c) / (lambda_nm * 1e-9)
    fluxo_fotoes = irradiancia / energia_fotao_J
    energia_fotao_eV = energia_fotao_J / q
    P_in = float(trapezoid(irradiancia, lambda_nm))

    return {
        'lambda_nm': lambda_nm,
        'irradiancia': irradiancia,
        'energia_fotao_eV': energia_fotao_eV,
        'fluxo_fotoes': fluxo_fotoes,
        'P_in': P_in,
    }


def calcular_corrente_curto_circuito(fluxo_fotoes, lambda_nm, Eg_eV, Eg_max_eV=None):
    """
    Calcula J_sc (A/m^2) e a máscara espectral de absorção.
    Se Eg_max_eV for especificado, integra apenas na janela [Eg_eV, Eg_max_eV] (Tandem).
    """
    lambda_g = energia_para_lambda_nm(Eg_eV)
    if Eg_max_eV is None:
        mascara = lambda_nm <= lambda_g
    else:
        lambda_min = energia_para_lambda_nm(Eg_max_eV)
        mascara = (lambda_nm > lambda_min) & (lambda_nm <= lambda_g)

    if np.count_nonzero(mascara) < 2:
        return 0.0, mascara

    J_sc = float(q * trapezoid(fluxo_fotoes[mascara], lambda_nm[mascara]))
    return J_sc, mascara


def calcular_recombinacao_planck(Eg_eV, T=T_cell, E_max_eV=4.0, faces_emissoras=1):
    """Calcula a densidade de corrente de saturação radiativa J_0 (A/m^2) via Lei de Planck."""
    energias_rec = np.linspace(Eg_eV * q, E_max_eV * q, 1000)
    fluxo_emitido = (
        faces_emissoras
        * _PREFATOR_PLANCK
        * (energias_rec ** 2)
        / np.expm1(energias_rec / (k * T))
    )
    return float(q * trapezoid(fluxo_emitido, energias_rec))


def calcular_ponto_maxima_potencia(J_sc, J_0, T=T_cell, num_pontos=500):
    """Resolve J(V) no modelo de díodo ideal e determina V_oc, MPP e FF."""
    if J_sc <= 0 or J_0 <= 0:
        return {
            'V_oc': 0.0, 'V': np.array([0.0]), 'J_mA': np.array([0.0]),
            'P_mW': np.array([0.0]), 'idx_mpp': 0,
            'V_mpp': 0.0, 'J_mpp': 0.0, 'P_mpp': 0.0, 'FF': 0.0,
        }

    V_t = (k * T) / q
    V_oc = float(V_t * np.log1p(J_sc / J_0))
    tensoes = np.linspace(0.0, V_oc, num_pontos)
    correntes_A_m2 = J_sc - J_0 * np.expm1(tensoes / V_t)
    correntes_mA_cm2 = correntes_A_m2 * 0.1
    potencias_mW_cm2 = tensoes * correntes_mA_cm2

    idx_mpp = int(np.argmax(potencias_mW_cm2))
    P_max_mW_cm2 = float(potencias_mW_cm2[idx_mpp])
    J_sc_mA_cm2 = J_sc * 0.1
    FF = P_max_mW_cm2 / (V_oc * J_sc_mA_cm2) if (V_oc * J_sc_mA_cm2) > 0 else 0.0

    return {
        'V_oc': V_oc,
        'V': tensoes,
        'J_mA': correntes_mA_cm2,
        'P_mW': potencias_mW_cm2,
        'idx_mpp': idx_mpp,
        'V_mpp': float(tensoes[idx_mpp]),
        'J_mpp': float(correntes_mA_cm2[idx_mpp]),
        'P_mpp': P_max_mW_cm2,
        'FF': float(FF),
    }


def calcular_eficiencia_monojuncao(Eg_eV, fluxo_fotoes, lambda_nm, P_in, T=T_cell):
    """Calcula a eficiência máxima (%) de uma célula solar ideal de junção única."""
    J_sc, _ = calcular_corrente_curto_circuito(fluxo_fotoes, lambda_nm, Eg_eV)
    if J_sc <= 0:
        return 0.0

    J_0 = calcular_recombinacao_planck(Eg_eV, T=T)
    mpp = calcular_ponto_maxima_potencia(J_sc, J_0, T=T)
    return (mpp['P_mpp'] * 10.0 / P_in) * 100.0


# ==============================================================================
# 3. MOTOR DE CÁLCULOS (FASE ÚNICA)
# ==============================================================================

def executar_calculos(caminho_csv='astmg173.csv', incluir_extras=True):
    """
    Executa todos os cálculos físicos do projeto e devolve um dicionário estruturado.
    Os módulos figuras.py, apresentacao.py e extras.py consomem este resultado diretamente.
    """
    resultados = {}
    print("\n--- FASE 1: EXECUÇÃO DOS CÁLCULOS FÍSICOS ---")

    # 1. Espetro AM1.5G
    print("  [1] Leitura do espetro solar AM1.5G...", end=" ", flush=True)
    dados_espectro = carregar_espectro_am15g(caminho_csv)
    resultados['espectro'] = dados_espectro
    print("Concluído.")

    fluxo_fotoes = dados_espectro['fluxo_fotoes']
    lambda_nm = dados_espectro['lambda_nm']
    P_in = dados_espectro['P_in']

    # 2. Varrimento do Limite S-Q (0.5 a 3.0 eV)
    print("  [2] Varrimento do limite Shockley-Queisser (0.5 a 3.0 eV)...", end=" ", flush=True)
    vetor_Eg = np.linspace(0.5, 3.0, 100)
    vetor_eficiencia = np.array([
        calcular_eficiencia_monojuncao(eg, fluxo_fotoes, lambda_nm, P_in, T_cell)
        for eg in vetor_Eg
    ])
    idx_max = int(np.argmax(vetor_eficiencia))

    resultados['limite_sq'] = {
        'vetor_Eg': vetor_Eg,
        'vetor_eficiencia': vetor_eficiencia,
        'Eg_pico': float(vetor_Eg[idx_max]),
        'Ef_pico': float(vetor_eficiencia[idx_max]),
        'Ef_silicio': calcular_eficiencia_monojuncao(1.1, fluxo_fotoes, lambda_nm, P_in, T_cell),
        'Ef_gaas': calcular_eficiencia_monojuncao(1.42, fluxo_fotoes, lambda_nm, P_in, T_cell),
    }
    print("Concluído.")

    # 3. Curvas I-V e P-V do Silício (1.1 eV)
    print("  [3] Caracterização I-V e P-V do silício (1.1 eV)...", end=" ", flush=True)
    J_sc_si, _ = calcular_corrente_curto_circuito(fluxo_fotoes, lambda_nm, 1.1)
    J_0_si = calcular_recombinacao_planck(1.1, T=T_cell)
    mpp_si = calcular_ponto_maxima_potencia(J_sc_si, J_0_si, T=T_cell)

    resultados['silicio_iv'] = {
        'Eg': 1.1,
        'J_sc': J_sc_si,
        'J_0': J_0_si,
        'mpp': mpp_si,
    }
    print("Concluído.")

    # 4. Efeito da temperatura no Silício (25 ºC a 85 ºC, hiato fixo)
    print("  [4] Efeito da temperatura no silício (25 ºC a 85 ºC)...", end=" ", flush=True)
    temperaturas_C = (25, 45, 65, 85)
    resultados['degradacao_termica'] = [
        {
            'temp_C': t_c,
            'mpp': calcular_ponto_maxima_potencia(
                J_sc_si,
                calcular_recombinacao_planck(1.1, T=t_c + 273.15),
                T=t_c + 273.15,
            ),
        }
        for t_c in temperaturas_C
    ]
    print("Concluído.")

    if not incluir_extras:
        return resultados

    # 5. Extra — Célula Tandem 4T (Perovskita 1.7 eV + Silício 1.1 eV)
    print("  [5] Extra: Célula Tandem 4T (Perovskita 1.7 eV + Silício 1.1 eV)...", end=" ", flush=True)
    Eg_top, Eg_bot = 1.7, 1.1
    J_sc_top, mascara_top = calcular_corrente_curto_circuito(fluxo_fotoes, lambda_nm, Eg_top)
    J_0_top = calcular_recombinacao_planck(Eg_top, T=T_cell)
    mpp_top = calcular_ponto_maxima_potencia(J_sc_top, J_0_top, T=T_cell)
    Ef_top = (mpp_top['P_mpp'] * 10.0 / P_in) * 100.0

    J_sc_bot, mascara_bot = calcular_corrente_curto_circuito(
        fluxo_fotoes, lambda_nm, Eg_bot, Eg_max_eV=Eg_top
    )
    J_0_bot = calcular_recombinacao_planck(Eg_bot, T=T_cell, E_max_eV=Eg_top)
    mpp_bot = calcular_ponto_maxima_potencia(J_sc_bot, J_0_bot, T=T_cell)
    Ef_bot = (mpp_bot['P_mpp'] * 10.0 / P_in) * 100.0

    resultados['tandem'] = {
        'Eg_top': Eg_top,
        'Eg_bot': Eg_bot,
        'lambda_g_top': energia_para_lambda_nm(Eg_top),
        'lambda_g_bot': energia_para_lambda_nm(Eg_bot),
        'mascara_top': mascara_top,
        'mascara_bot': mascara_bot,
        'top': {'mpp': mpp_top, 'Ef': Ef_top},
        'bot': {'mpp': mpp_bot, 'Ef': Ef_bot},
        'Ef_tandem': Ef_top + Ef_bot,
    }
    print("Concluído.")

    # 6. Extra — Concentração Solar Fotovoltaica (CPV: 1 a 1000 Sols)
    print("  [6] Extra: Concentração Solar Fotovoltaica (CPV)...", end=" ", flush=True)
    fatores_C = (1, 10, 100, 1000)
    dados_cpv = []
    for C_fator in fatores_C:
        mpp_C = calcular_ponto_maxima_potencia(J_sc_si * C_fator, J_0_si, T=T_cell)
        dados_cpv.append({
            'C': C_fator,
            'log10_C': float(np.log10(C_fator)),
            'mpp': mpp_C,
            'Eficiencia': (mpp_C['P_mpp'] * 10.0 / (P_in * C_fator)) * 100.0,
        })
    resultados['cpv'] = {'dados': dados_cpv}
    print("Concluído.")

    # 7. Extra — Perdas Não-Radiativas via Eficiência Radiativa Externa (ERE)
    print("  [7] Extra: Perdas não-radiativas via ERE...", end=" ", flush=True)
    valores_ERE = (1.0, 1e-2, 1e-3, 1e-4)
    dados_ere = []
    for ere in valores_ERE:
        mpp_ere = calcular_ponto_maxima_potencia(J_sc_si, J_0_si / ere, T=T_cell)
        dados_ere.append({
            'ere': ere,
            'mpp': mpp_ere,
            'Eficiencia': (mpp_ere['P_mpp'] * 10.0 / P_in) * 100.0,
        })
    resultados['perdas_ere'] = {'dados': dados_ere}
    print("Concluído.")

    return resultados