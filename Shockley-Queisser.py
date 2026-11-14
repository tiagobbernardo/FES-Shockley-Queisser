"""
Simulação Computacional do Limite de Shockley-Queisser (S-Q)
Unidade Curricular: Física do Estado Sólido (FES) - ISEL
Autores: Tiago Bernardo & Gabriel Marques
"""

import os
import shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Importação do método trapezoidal (compatível com SciPy e NumPy >= 2.0)
try:
    from scipy.integrate import trapezoid
except ImportError:
    from numpy import trapezoid

# ==============================================================================
# 1. CONSTANTES FÍSICAS UNIVERSAIS
# ==============================================================================
h = 6.626e-34      # Constante de Planck (J.s)
c = 2.998e8        # Velocidade da luz (m/s)
q = 1.602e-19      # Carga do eletrão (C)
k = 1.380e-23      # Constante de Boltzmann (J/K)
T_cell = 300.0     # Temperatura de referência da célula (K)


# ==============================================================================
# 2. FUNÇÕES DE CÁLCULO FÍSICO
# ==============================================================================

def carregar_espectro_am15g(caminho_csv='astmg173.csv'):
    df_am15 = pd.read_csv(caminho_csv, sep=';', decimal=',')
    lambda_nm = df_am15.iloc[:, 0].values
    irradiancia = df_am15.iloc[:, 1].values  # W / (m^2 * nm)
    
    lambda_m = lambda_nm * 1e-9
    energia_fotao_J = (h * c) / lambda_m
    fluxo_fotes = irradiancia / energia_fotao_J
    energia_fotao_eV = energia_fotao_J / q
    P_in = trapezoid(irradiancia, lambda_nm)
    
    return {
        'lambda_nm': lambda_nm,
        'irradiancia': irradiancia,
        'energia_fotao_eV': energia_fotao_eV,
        'fluxo_fotes': fluxo_fotes,
        'P_in': P_in
    }


def calcular_recombinacao_planck(Eg_eV, T=T_cell, E_max_eV=4.0):
    energias_rec = np.linspace(Eg_eV * q, E_max_eV * q, 1000)
    numerador = 2 * np.pi * (energias_rec**2)
    denominador = (h**3) * (c**2) * (np.exp(energias_rec / (k * T)) - 1)
    fluxo_emitido = numerador / denominador
    return q * trapezoid(fluxo_emitido, energias_rec)


def calcular_ponto_maxima_potencia(J_sc, J_0, T=T_cell, num_pontos=500):
    if J_sc <= 0 or J_0 <= 0:
        return {'V_oc': 0.0, 'V': np.array([0]), 'J_mA': np.array([0]), 'P_mW': np.array([0]),
                'V_mpp': 0.0, 'J_mpp': 0.0, 'P_mpp': 0.0, 'FF': 0.0}
    
    V_oc = (k * T / q) * np.log((J_sc / J_0) + 1)
    tensoes = np.linspace(0, V_oc, num_pontos)
    correntes_A_m2 = J_sc - J_0 * (np.exp(q * tensoes / (k * T)) - 1)
    correntes_mA_cm2 = correntes_A_m2 * 0.1
    
    potencias_mW_cm2 = tensoes * correntes_mA_cm2
    idx_mpp = np.argmax(potencias_mW_cm2)
    P_max_mW_cm2 = potencias_mW_cm2[idx_mpp]
    
    J_sc_mA_cm2 = J_sc * 0.1
    FF = P_max_mW_cm2 / (V_oc * J_sc_mA_cm2) if (V_oc * J_sc_mA_cm2) > 0 else 0.0
    
    return {
        'V_oc': V_oc,
        'V': tensoes,
        'J_mA': correntes_mA_cm2,
        'P_mW': potencias_mW_cm2,
        'idx_mpp': idx_mpp,
        'V_mpp': tensoes[idx_mpp],
        'J_mpp': correntes_mA_cm2[idx_mpp],
        'P_mpp': P_max_mW_cm2,
        'FF': FF
    }


def calcular_eficiencia_monojuncao(Eg_eV, fluxo_fotes, lambda_nm, P_in, T=T_cell):
    lambda_g_nm = (h * c) / (Eg_eV * q) * 1e9
    mascara = lambda_nm <= lambda_g_nm
    lambda_util = lambda_nm[mascara]
    fluxo_util = fluxo_fotes[mascara]
    
    if len(lambda_util) < 2:
        return 0.0
    
    J_sc = q * trapezoid(fluxo_util, lambda_util)
    J_0 = calcular_recombinacao_planck(Eg_eV, T=T)
    mpp = calcular_ponto_maxima_potencia(J_sc, J_0, T=T)
    
    P_max_W_m2 = mpp['P_mpp'] * 10.0
    return (P_max_W_m2 / P_in) * 100.0


# ==============================================================================
# 3. MOTOR DE CÁLCULOS (COM PROGRESSO NO TERMINAL)
# ==============================================================================

def executar_calculos(caminho_csv='astmg173.csv'):
    resultados = {}
    print("\n--- EXECUÇÃO DOS CÁLCULOS ---")
    
    # 1. Espectro AM1.5G
    print("A desempenhar: Ingestão do espectro solar AM1.5G...", end=" ", flush=True)
    dados_espectro = carregar_espectro_am15g(caminho_csv)
    resultados['espectro'] = dados_espectro
    print("Concluído.")
    
    fluxo_fotes = dados_espectro['fluxo_fotes']
    lambda_nm = dados_espectro['lambda_nm']
    P_in = dados_espectro['P_in']
    
    # 2. Limite S-Q (0.5 a 3.0 eV)
    print("A desempenhar: Varrimento do limite Shockley-Queisser (0.5 a 3.0 eV)...", end=" ", flush=True)
    vetor_Eg = np.linspace(0.5, 3.0, 100)
    vetor_eficiencia = [calcular_eficiencia_monojuncao(eg, fluxo_fotes, lambda_nm, P_in, T_cell) for eg in vetor_Eg]
    vetor_eficiencia = np.array(vetor_eficiencia)
    idx_max = np.argmax(vetor_eficiencia)
    
    resultados['limite_sq'] = {
        'vetor_Eg': vetor_Eg,
        'vetor_eficiencia': vetor_eficiencia,
        'Eg_pico': vetor_Eg[idx_max],
        'Ef_pico': vetor_eficiencia[idx_max],
        'Ef_silicio': calcular_eficiencia_monojuncao(1.1, fluxo_fotes, lambda_nm, P_in, T_cell),
        'Ef_gaas': calcular_eficiencia_monojuncao(1.42, fluxo_fotes, lambda_nm, P_in, T_cell)
    }
    print("Concluído.")
    
    # 3. Curvas I-V e P-V do Silício (1.1 eV)
    print("A desempenhar: Caracterização das curvas I-V e P-V do Silício (1.1 eV)...", end=" ", flush=True)
    lambda_g_si = (h * c) / (1.1 * q) * 1e9
    mascara_si = lambda_nm <= lambda_g_si
    J_sc_si = q * trapezoid(fluxo_fotes[mascara_si], lambda_nm[mascara_si])
    J_0_si = calcular_recombinacao_planck(1.1, T_cell)
    mpp_si = calcular_ponto_maxima_potencia(J_sc_si, J_0_si, T_cell)
    
    resultados['silicio_iv'] = {
        'Eg': 1.1,
        'J_sc': J_sc_si,
        'J_0': J_0_si,
        'mpp': mpp_si
    }
    print("Concluído.")
    
    # 4. Degradação Térmica (25ºC a 85ºC)
    print("A desempenhar: Simulação da degradação térmica do Silício (25ºC a 85ºC)...", end=" ", flush=True)
    temperaturas_C = [25, 45, 65, 85]
    cores_temp = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']
    curvas_termicas = []
    for t_c, cor in zip(temperaturas_C, cores_temp):
        t_k = t_c + 273.15
        j0_t = calcular_recombinacao_planck(1.1, T=t_k)
        curvas_termicas.append({
            'temp_C': t_c,
            'cor': cor,
            'mpp': calcular_ponto_maxima_potencia(J_sc_si, j0_t, T=t_k)
        })
    resultados['degradacao_termica'] = curvas_termicas
    print("Concluído.")
    
    # 5. Célula Tandem (Perovskita 1.7 eV + Silício 1.1 eV)
    print("A desempenhar: Simulação da célula Tandem 4T (Perovskita + Silício)...", end=" ", flush=True)
    Eg_top, Eg_bot = 1.7, 1.1
    lambda_g_top = (h * c) / (Eg_top * q) * 1e9
    lambda_g_bot = (h * c) / (Eg_bot * q) * 1e9
    
    # Top (Perovskita)
    mascara_top = lambda_nm <= lambda_g_top
    J_sc_top = q * trapezoid(fluxo_fotes[mascara_top], lambda_nm[mascara_top])
    J_0_top = calcular_recombinacao_planck(Eg_top, T_cell)
    mpp_top = calcular_ponto_maxima_potencia(J_sc_top, J_0_top, T_cell)
    Ef_top = ((mpp_top['P_mpp'] * 10.0) / P_in) * 100.0
    
    # Bot (Silício Filtrado)
    mascara_bot = (lambda_nm > lambda_g_top) & (lambda_nm <= lambda_g_bot)
    J_sc_bot = q * trapezoid(fluxo_fotes[mascara_bot], lambda_nm[mascara_bot])
    E_rec_bot = np.linspace(Eg_bot * q, Eg_top * q, 1000)
    num_bot = 2 * np.pi * (E_rec_bot**2)
    den_bot = (h**3) * (c**2) * (np.exp(E_rec_bot / (k * T_cell)) - 1)
    J_0_bot = q * trapezoid(num_bot / den_bot, E_rec_bot)
    mpp_bot = calcular_ponto_maxima_potencia(J_sc_bot, J_0_bot, T_cell)
    Ef_bot = ((mpp_bot['P_mpp'] * 10.0) / P_in) * 100.0
    
    resultados['tandem'] = {
        'lambda_g_top': lambda_g_top,
        'lambda_g_bot': lambda_g_bot,
        'mascara_top': mascara_top,
        'mascara_bot': mascara_bot,
        'top': {'mpp': mpp_top, 'Ef': Ef_top},
        'bot': {'mpp': mpp_bot, 'Ef': Ef_bot},
        'Ef_tandem': Ef_top + Ef_bot
    }
    print("Concluído.")
    
    # 6. Concentração Solar (CPV)
    print("A desempenhar: Simulação de Concentração Solar Fotovoltaica (CPV)...", end=" ", flush=True)
    fatores_C = [1, 10, 100, 1000]
    dados_cpv = []
    for C in fatores_C:
        mpp_C = calcular_ponto_maxima_potencia(J_sc_si * C, J_0_si, T_cell)
        dados_cpv.append({
            'log10_C': np.log10(C),
            'Eficiencia': ((mpp_C['P_mpp'] * 10.0) / (P_in * C)) * 100.0
        })
    resultados['cpv'] = {'dados': dados_cpv}
    print("Concluído.")
    
    # 7. Limite Empírico com ERE (Perdas Não-Radiativas)
    print("A desempenhar: Simulação de perdas não-radiativas via ERE...", end=" ", flush=True)
    valores_ERE = [1.0, 1e-2, 1e-3, 1e-4]
    cores_ere = ['darkgreen', 'orange', 'red', 'darkred']
    dados_ere = []
    for ere, cor in zip(valores_ERE, cores_ere):
        mpp_ere = calcular_ponto_maxima_potencia(J_sc_si, J_0_si / ere, T_cell)
        dados_ere.append({
            'ere': ere,
            'cor': cor,
            'mpp': mpp_ere,
            'Eficiencia': ((mpp_ere['P_mpp'] * 10.0) / P_in) * 100.0
        })
    resultados['perdas_ere'] = {'dados': dados_ere}
    print("Concluído.")
    
    return resultados


# ==============================================================================
# 4. FUNÇÕES INDIVIDUAIS DE GERAÇÃO DE FIGURAS
# ==============================================================================

def salvar_figura(nome_ficheiro, pasta_saida='gráficos teóricos'):
    """
    Guarda o gráfico gerado e mantém uma cópia sincronizada na pasta Relatorio/
    para garantir compatibilidade imediata com a compilação do documento LaTeX.
    """
    os.makedirs(pasta_saida, exist_ok=True)
    caminho = os.path.join(pasta_saida, nome_ficheiro)
    plt.savefig(caminho, dpi=300, bbox_inches='tight')
    plt.close()
    
    pasta_relatorio = os.path.join('Relatorio', pasta_saida)
    if os.path.exists('Relatorio'):
        os.makedirs(pasta_relatorio, exist_ok=True)
        shutil.copy2(caminho, os.path.join(pasta_relatorio, nome_ficheiro))


def figura1(resultados, pasta_saida='gráficos teóricos'):
    """Figura 1: Distribuição espectral do fluxo de fotões AM1.5G."""
    print("A desempenhar: Geração da Figura 1 (Espectro Solar AM1.5G)...", end=" ", flush=True)
    dados = resultados['espectro']
    
    plt.figure(figsize=(10, 5))
    plt.plot(dados['energia_fotao_eV'][::-1], dados['fluxo_fotes'][::-1], color='orange')
    plt.fill_between(dados['energia_fotao_eV'][::-1], dados['fluxo_fotes'][::-1], color='orange', alpha=0.3)
    plt.title('Espectro Solar AM1.5G (Densidade de Fotões)')
    plt.xlabel('Energia do Fotão (eV)')
    plt.ylabel(r'Fluxo de Fotões ($m^{-2} \cdot s^{-1} \cdot nm^{-1}$)')
    plt.xlim(0.3, 4.0)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    salvar_figura('grafico_espectro_am15g.png', pasta_saida)
    print("Concluído.")


def figura2(resultados, pasta_saida='gráficos teóricos'):
    """Figura 2: Curva Limite de Shockley-Queisser em função do Band Gap."""
    print("A desempenhar: Geração da Figura 2 (Limite Shockley-Queisser)...", end=" ", flush=True)
    dados = resultados['limite_sq']
    
    plt.figure(figsize=(10, 6))
    plt.plot(dados['vetor_Eg'], dados['vetor_eficiencia'], label='Limite S-Q (AM1.5G)', color='darkgreen', linewidth=2)
    
    # Silício
    plt.axvline(x=1.1, color='tab:blue', linestyle='--', alpha=0.7)
    plt.scatter(1.1, dados['Ef_silicio'], color='tab:blue', s=60, zorder=5)
    plt.annotate('Silício (1.1 eV)', xy=(1.1, dados['Ef_silicio']), xytext=(0.6, 25),
                 arrowprops=dict(facecolor='black', arrowstyle='->'))
    
    # GaAs
    plt.axvline(x=1.42, color='tab:red', linestyle='--', alpha=0.7)
    plt.scatter(1.42, dados['Ef_gaas'], color='tab:red', s=60, zorder=5)
    plt.annotate('GaAs (1.42 eV)', xy=(1.42, dados['Ef_gaas']), xytext=(1.6, 30),
                 arrowprops=dict(facecolor='black', arrowstyle='->'))
    
    # Pico S-Q
    plt.plot(dados['Eg_pico'], dados['Ef_pico'], 'go', markersize=8,
             label=f"Pico: {dados['Ef_pico']:.1f}% @ {dados['Eg_pico']:.2f} eV")
    
    plt.title('Limite de Shockley-Queisser com Espectro Solar Real', fontsize=14)
    plt.xlabel('Energia do Band Gap - $E_g$ (eV)', fontsize=12)
    plt.ylabel('Eficiência de Conversão Máxima (%)', fontsize=12)
    plt.xlim(0.5, 3.0)
    plt.ylim(0, 40)
    plt.grid(alpha=0.3)
    plt.legend(loc='upper right')
    plt.tight_layout()
    salvar_figura('grafico_limite_sq_real.png', pasta_saida)
    print("Concluído.")


def figura3(resultados, pasta_saida='gráficos teóricos'):
    """Figura 3: Curvas Características I-V e P-V do Silício (1.1 eV)."""
    print("A desempenhar: Geração da Figura 3 (Curvas I-V e P-V do Silício)...", end=" ", flush=True)
    mpp = resultados['silicio_iv']['mpp']
    
    fig, ax1 = plt.subplots(figsize=(10, 6))
    ax1.set_xlabel('Tensão (V)')
    ax1.set_ylabel('Densidade de Corrente ($mA/cm^2$)', color='tab:blue')
    ax1.plot(mpp['V'], mpp['J_mA'], color='tab:blue', linewidth=2, label='Curva I-V')
    ax1.tick_params(axis='y', labelcolor='tab:blue')
    ax1.set_ylim(0, max(mpp['J_mA']) * 1.1)
    
    ax2 = ax1.twinx()
    ax2.set_ylabel('Potência ($mW/cm^2$)', color='tab:red')
    ax2.plot(mpp['V'], mpp['P_mW'], color='tab:red', linestyle='--', linewidth=2, label='Curva P-V')
    ax2.tick_params(axis='y', labelcolor='tab:red')
    ax2.set_ylim(0, max(mpp['P_mW']) * 1.1)
    
    ax1.plot(mpp['V_mpp'], mpp['J_mpp'], 'ko', markersize=6)
    ax1.annotate(f"MPP\n{mpp['V_mpp']:.2f} V\n{mpp['J_mpp']:.2f} $mA/cm^2$",
                 xy=(mpp['V_mpp'], mpp['J_mpp']),
                 xytext=(mpp['V_mpp'] - 0.2, mpp['J_mpp'] - 5),
                 arrowprops=dict(facecolor='black', arrowstyle='->'),
                 bbox=dict(boxstyle="round", fc="white", alpha=0.8))
    
    plt.title('Curvas Características Teóricas I-V e P-V (Silício - $E_g=1.1$ eV)')
    ax1.grid(alpha=0.3)
    fig.tight_layout()
    salvar_figura('grafico_curva_iv_silicio.png', pasta_saida)
    print("Concluído.")


def figura4(resultados, pasta_saida='gráficos teóricos'):
    """Figura 4: Degradação Térmica das Curvas I-V do Silício (25ºC a 85ºC)."""
    print("A desempenhar: Geração da Figura 4 (Degradação Térmica)...", end=" ", flush=True)
    curvas = resultados['degradacao_termica']
    
    plt.figure(figsize=(10, 6))
    for c_t in curvas:
        plt.plot(c_t['mpp']['V'], c_t['mpp']['J_mA'], color=c_t['cor'], linewidth=2,
                 label=f"{c_t['temp_C']} ºC (Voc = {c_t['mpp']['V_oc']:.2f} V)")
        
    plt.title('Colapso Térmico da Curva I-V (Limitação Termodinâmica do Silício)')
    plt.xlabel('Tensão (V)')
    plt.ylabel('Densidade de Corrente ($mA/cm^2$)')
    plt.xlim(0, 0.9)
    plt.ylim(0, 45)
    plt.grid(alpha=0.3)
    plt.legend(title="Temperatura da Célula")
    plt.tight_layout()
    salvar_figura('grafico_degradacao_termica.png', pasta_saida)
    print("Concluído.")


def figura5(resultados, pasta_saida='gráficos teóricos'):
    """Figura 5: Divisão Espectral na Célula Tandem (Perovskita + Silício)."""
    print("A desempenhar: Geração da Figura 5 (Espectro Célula Tandem)...", end=" ", flush=True)
    espectro = resultados['espectro']
    tandem = resultados['tandem']
    
    plt.figure(figsize=(10, 6))
    plt.plot(espectro['lambda_nm'], espectro['irradiancia'], color='black', alpha=0.5, label='Espectro AM1.5G Original')
    plt.fill_between(espectro['lambda_nm'], 0, espectro['irradiancia'],
                     where=tandem['mascara_top'], color='purple', alpha=0.6,
                     label='Absorvido pela Perovskita (1.7 eV)')
    plt.fill_between(espectro['lambda_nm'], 0, espectro['irradiancia'],
                     where=tandem['mascara_bot'], color='tab:blue', alpha=0.6,
                     label='Absorvido pelo Silício (1.1 eV)')
    plt.fill_between(espectro['lambda_nm'], 0, espectro['irradiancia'],
                     where=(espectro['lambda_nm'] > tandem['lambda_g_bot']), color='gray', alpha=0.3,
                     label='Fotões Perdidos (Sub-Bandgap)')
    
    plt.title('Divisão do Espectro Solar numa Célula Tandem')
    plt.xlabel('Comprimento de Onda (nm)')
    plt.ylabel(r'Irradiância ($W \cdot m^{-2} \cdot nm^{-1}$)')
    plt.xlim(300, 2000)
    plt.legend()
    plt.tight_layout()
    salvar_figura('grafico_espectro_tandem.png', pasta_saida)
    print("Concluído.")


def figura6(resultados, pasta_saida='gráficos teóricos'):
    """Figura 6: Curvas I-V e P-V Individuais da Célula Tandem 4T."""
    print("A desempenhar: Geração da Figura 6 (Curvas I-V e P-V Tandem)...", end=" ", flush=True)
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
    ax1.tick_params(axis='y', labelcolor='black')
    ax1.set_ylim(0, max(mpp_top['J_mA'].max(), mpp_bot['J_mA'].max()) * 1.1)
    
    ax2 = ax1.twinx()
    ax2.set_ylabel('Potência ($mW/cm^2$)', color='tab:red')
    ax2.plot(mpp_top['V'], mpp_top['P_mW'], color='purple', linestyle='--', linewidth=2, label='P-V Perovskita')
    ax2.plot(mpp_bot['V'], mpp_bot['P_mW'], color='tab:blue', linestyle='--', linewidth=2, label='P-V Silício')
    ax2.tick_params(axis='y', labelcolor='tab:red')
    ax2.set_ylim(0, max(mpp_top['P_mW'].max(), mpp_bot['P_mW'].max()) * 1.5)
    
    plt.text(0.9, ax2.get_ylim()[1] * 0.8,
             f"Eficiência Tandem\n{tandem['Ef_tandem']:.2f}%",
             fontsize=12, fontweight='bold', ha='center',
             bbox=dict(boxstyle="round,pad=0.5", fc="white", alpha=0.9))
    
    plt.title('Curvas Características de uma Célula Tandem (4-Terminais)')
    linhas_1, rotulos_1 = ax1.get_legend_handles_labels()
    linhas_2, rotulos_2 = ax2.get_legend_handles_labels()
    ax1.legend(linhas_1 + linhas_2, rotulos_1 + rotulos_2, loc='center right')
    fig.tight_layout()
    salvar_figura('grafico_curvas_tandem.png', pasta_saida)
    print("Concluído.")


def figura7(resultados, pasta_saida='gráficos teóricos'):
    """Figura 7: Efeito da Concentração Solar (CPV) na Eficiência."""
    print("A desempenhar: Geração da Figura 7 (Concentração Solar CPV)...", end=" ", flush=True)
    dados = resultados['cpv']['dados']
    log_c = [d['log10_C'] for d in dados]
    efs = [d['Eficiencia'] for d in dados]
    
    plt.figure(figsize=(8, 5))
    plt.plot(log_c, efs, 'bo-', linewidth=2)
    plt.title('Efeito da Concentração Solar na Eficiência S-Q (Silício)')
    plt.xlabel('Concentração ($log_{10}$ Sols)')
    plt.ylabel('Eficiência (%)')
    plt.grid(alpha=0.3)
    plt.tight_layout()
    salvar_figura('grafico_concentracao_cpv.png', pasta_saida)
    print("Concluído.")


def figura8(resultados, pasta_saida='gráficos teóricos'):
    """Figura 8: Colapso de Eficiência devido a Perdas Não-Radiativas (ERE)."""
    print("A desempenhar: Geração da Figura 8 (Perdas Não-Radiativas ERE)...", end=" ", flush=True)
    dados = resultados['perdas_ere']['dados']
    
    plt.figure(figsize=(10, 6))
    for d in dados:
        plt.plot(d['mpp']['V'], d['mpp']['J_mA'], color=d['cor'], linewidth=2,
                 label=f"ERE = {d['ere']} (Ef = {d['Eficiencia']:.1f}%)")
        
    plt.title('Colapso de Eficiência devido a Perdas Não-Radiativas')
    plt.xlabel('Tensão (V)')
    plt.ylabel('Densidade de Corrente ($mA/cm^2$)')
    plt.xlim(0, 0.9)
    plt.ylim(0, 45)
    plt.grid(alpha=0.3)
    plt.legend(title="Fator Radiativo (ERE)")
    plt.tight_layout()
    salvar_figura('grafico_limite_empirico_nao_radiativo.png', pasta_saida)
    print("Concluído.")


# ==============================================================================
# 5. GERADOR CENTRAL DE FIGURAS 
# ==============================================================================

def gerar_figuras(resultados):
    """
    Chama individualmente cada figura.
    Basta comentar com '#' qualquer linha que não pretenda executar.
    """
    print("\n--- GERAÇÃO DE FIGURAS ---")
    figura1(resultados)
    figura2(resultados)
    figura3(resultados)
    figura4(resultados)
    figura5(resultados)
    figura6(resultados)
    figura7(resultados)
    figura8(resultados)
    print("--- PROCESSO CONCLUÍDO ---")


# ==============================================================================
# 6. EXECUÇÃO PRINCIPAL
# ==============================================================================

if __name__ == '__main__':
    # Passo 1: Executa todos os cálculos
    resultados = executar_calculos()
    
    # Passo 2: Gera os gráficos
    gerar_figuras(resultados)