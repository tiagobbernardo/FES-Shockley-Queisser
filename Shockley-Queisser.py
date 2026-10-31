import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import trapezoid

print("A inicializar simulação avançada Shockley-Queisser...")

# ==========================================
# 1. Constantes Físicas Universais
# ==========================================
h = 6.626e-34      # Constante de Planck (J.s)
c = 2.998e8        # Velocidade da luz (m/s)
q = 1.602e-19      # Carga do eletrão (C)
k = 1.380e-23      # Constante de Boltzmann (J/K)
T_cell = 300.0     # Temperatura da célula (K)

print("Constantes físicas carregadas.")

# ==========================================
# 2. Importação e Preparação do Espectro Solar
# ==========================================
print("A ler dados do espectro solar (ASTM G173)...")
try:
    df_am15 = pd.read_csv('astmg173.csv', sep=';', decimal=',') 
    lambda_nm = df_am15.iloc[:, 0].values
    irradiancia = df_am15.iloc[:, 1].values
    print(f"Espectro carregado com sucesso: {len(lambda_nm)} pontos de dados.")
except FileNotFoundError:
    print("ERRO: Ficheiro 'astmg173.csv' não encontrado. Certifica-te que está na mesma pasta.")
    lambda_nm = np.linspace(280, 4000, 1000)
    irradiancia = np.random.rand(1000) * 1.5 

print("A calcular conversões de energia e fluxo de fotões...")
lambda_m = lambda_nm * 1e-9                    
energia_fotao_J = (h * c) / lambda_m           
fluxo_fotes = irradiancia / energia_fotao_J    
energia_fotao_eV = energia_fotao_J / q         

# Potência de Entrada (P_in) global
P_in = trapezoid(irradiancia, lambda_nm)
print(f"Potência de entrada (P_in) calculada: {P_in:.2f} W/m^2")

# ==========================================
# 3. Motor de Cálculo de Shockley-Queisser
# ==========================================
def calcular_eficiencia_am15(Eg_eV, fluxo_fotes, lambda_nm):
    lambda_g_nm = (h * c) / (Eg_eV * q) * 1e9
    mascara = lambda_nm <= lambda_g_nm
    lambda_util = lambda_nm[mascara]
    fluxo_util = fluxo_fotes[mascara]
    
    if len(lambda_util) < 2:
        return 0.0
        
    J_sc = q * trapezoid(fluxo_util, lambda_util)
    
    energias_recombinacao = np.linspace(Eg_eV * q, 4.0 * q, 1000)
    numerador = 2 * np.pi * (energias_recombinacao**2)
    denominador = (h**3) * (c**2) * (np.exp(energias_recombinacao / (k * T_cell)) - 1)
    fluxo_emitido = numerador / denominador
    
    J_0 = q * trapezoid(fluxo_emitido, energias_recombinacao)
    
    if J_sc <= 0 or J_0 <= 0:
        return 0.0
        
    V_oc = (k * T_cell / q) * np.log((J_sc / J_0) + 1)
    
    tensoes = np.linspace(0, V_oc, 500)
    correntes = J_sc - J_0 * (np.exp(q * tensoes / (k * T_cell)) - 1)
    
    potencias = tensoes * correntes
    P_max = np.max(potencias)
    
    return (P_max / P_in) * 100

# ==========================================
# 4. Execução do Varrimento de Materiais
# ==========================================
print("A calcular curva S-Q para múltiplos materiais (0.5 a 3.0 eV)...")
vetor_Eg_real = np.linspace(0.5, 3.0, 100)
vetor_eficiencia_real = []

for eg in vetor_Eg_real:
    ef = calcular_eficiencia_am15(eg, fluxo_fotes, lambda_nm)
    vetor_eficiencia_real.append(ef)

idx_max_real = np.argmax(vetor_eficiencia_real)
Eg_max_real = vetor_Eg_real[idx_max_real]
Ef_max_real = vetor_eficiencia_real[idx_max_real]

print(f"Pico de eficiência teórica AM1.5G: {Ef_max_real:.2f}% a {Eg_max_real:.2f} eV")

# ==========================================
# 5. Visualização: Espectro Solar e Limite S-Q
# ==========================================
print("A gerar Gráficos 1 e 2 (Espectro e Limite S-Q)...")

plt.figure(figsize=(10, 5))
plt.plot(energia_fotao_eV[::-1], fluxo_fotes[::-1], color='orange')
plt.fill_between(energia_fotao_eV[::-1], fluxo_fotes[::-1], color='orange', alpha=0.3)
plt.title('Espectro Solar AM1.5G (Densidade de Fotões)')
plt.xlabel('Energia do Fotão (eV)')
plt.ylabel(r'Fluxo de Fotões ($m^{-2} \cdot s^{-1} \cdot nm^{-1}$)')
plt.xlim(0.3, 4.0)
plt.grid(alpha=0.3)
plt.savefig('gráficos teóricos/grafico_espectro_am15g.png', dpi=300, bbox_inches='tight')
plt.close()

plt.figure(figsize=(10, 6))
plt.plot(vetor_Eg_real, vetor_eficiencia_real, label='Limite S-Q (AM1.5G)', color='darkgreen', linewidth=2)

plt.axvline(x=1.1, color='tab:blue', linestyle='--', alpha=0.7)
plt.scatter(1.1, calcular_eficiencia_am15(1.1, fluxo_fotes, lambda_nm), color='tab:blue', s=60, zorder=5)
plt.annotate('Silício (1.1 eV)', xy=(1.1, 33.3), xytext=(0.6, 25), arrowprops=dict(facecolor='black', arrowstyle='->'))

plt.axvline(x=1.42, color='tab:red', linestyle='--', alpha=0.7)
plt.scatter(1.42, calcular_eficiencia_am15(1.42, fluxo_fotes, lambda_nm), color='tab:red', s=60, zorder=5)
plt.annotate('GaAs (1.42 eV)', xy=(1.42, 33.7), xytext=(1.6, 30), arrowprops=dict(facecolor='black', arrowstyle='->'))

plt.plot(Eg_max_real, Ef_max_real, 'go', markersize=8, label=f'Pico: {Ef_max_real:.1f}% @ {Eg_max_real:.2f} eV')

plt.title('Limite de Shockley-Queisser com Espectro Solar Real', fontsize=14)
plt.xlabel('Energia do Band Gap - $E_g$ (eV)', fontsize=12)
plt.ylabel('Eficiência de Conversão Máxima (%)', fontsize=12)
plt.xlim(0.5, 3.0)
plt.ylim(0, 40)
plt.grid(alpha=0.3)
plt.legend(loc='upper right')
plt.tight_layout()
plt.savefig('gráficos teóricos/grafico_limite_sq_real.png', dpi=300, bbox_inches='tight')
plt.close()

# ==========================================
# 6. Curva I-V Teórica (Silício)
# ==========================================
print("A gerar Curvas I-V e P-V para Silício (1.1 eV)...")

def gerar_curva_iv_silicio(Eg_eV, fluxo_fotes, lambda_nm):
    lambda_g_nm = (h * c) / (Eg_eV * q) * 1e9
    mascara = lambda_nm <= lambda_g_nm
    J_sc = q * trapezoid(fluxo_fotes[mascara], lambda_nm[mascara]) 
    
    energias_recombinacao = np.linspace(Eg_eV * q, 4.0 * q, 1000)
    numerador = 2 * np.pi * (energias_recombinacao**2)
    denominador = (h**3) * (c**2) * (np.exp(energias_recombinacao / (k * T_cell)) - 1)
    J_0 = q * trapezoid(numerador / denominador, energias_recombinacao) 
    
    V_oc = (k * T_cell / q) * np.log((J_sc / J_0) + 1)
    vetor_V = np.linspace(0, V_oc, 200)
    vetor_J_mA_cm2 = (J_sc - J_0 * (np.exp(q * vetor_V / (k * T_cell)) - 1)) * 0.1
    vetor_P = vetor_V * vetor_J_mA_cm2
    
    return vetor_V, vetor_J_mA_cm2, vetor_P

V_teorico, J_teorico, P_teorico = gerar_curva_iv_silicio(1.1, fluxo_fotes, lambda_nm)
idx_mpp = np.argmax(P_teorico)

fig, ax1 = plt.subplots(figsize=(10, 6))
ax1.set_xlabel('Tensão (V)')
ax1.set_ylabel('Densidade de Corrente ($mA/cm^2$)', color='tab:blue')
ax1.plot(V_teorico, J_teorico, color='tab:blue', linewidth=2, label='Curva I-V')
ax1.tick_params(axis='y', labelcolor='tab:blue')
ax1.set_ylim(0, max(J_teorico) * 1.1)

ax2 = ax1.twinx()  
ax2.set_ylabel('Potência ($mW/cm^2$)', color='tab:red')
ax2.plot(V_teorico, P_teorico, color='tab:red', linestyle='--', linewidth=2, label='Curva P-V')
ax2.tick_params(axis='y', labelcolor='tab:red')
ax2.set_ylim(0, max(P_teorico) * 1.1)

ax1.plot(V_teorico[idx_mpp], J_teorico[idx_mpp], 'ko', markersize=6)
ax1.annotate(f'MPP\n{V_teorico[idx_mpp]:.2f} V\n{J_teorico[idx_mpp]:.2f} $mA/cm^2$', 
             xy=(V_teorico[idx_mpp], J_teorico[idx_mpp]), xytext=(V_teorico[idx_mpp]-0.2, J_teorico[idx_mpp]-5),
             arrowprops=dict(facecolor='black', arrowstyle='->'), bbox=dict(boxstyle="round", fc="white", alpha=0.8))

plt.title('Curvas Características Teóricas I-V e P-V (Silício - $E_g=1.1$ eV)')
ax1.grid(alpha=0.3)
fig.tight_layout()
plt.savefig('gráficos teóricos/grafico_curva_iv_silicio.png', dpi=300, bbox_inches='tight')
plt.close()

# ==========================================
# 7. Simulação da Degradação Térmica 
# ==========================================
print("A simular degradação térmica para diferentes temperaturas...")

def calcular_iv_temperatura(Eg_eV, fluxo_fotes, lambda_nm, T_k):
    lambda_g_nm = (h * c) / (Eg_eV * q) * 1e9
    mascara = lambda_nm <= lambda_g_nm
    J_sc = q * trapezoid(fluxo_fotes[mascara], lambda_nm[mascara]) 
    
    energias_recombinacao = np.linspace(Eg_eV * q, 4.0 * q, 1000)
    numerador = 2 * np.pi * (energias_recombinacao**2)
    denominador = (h**3) * (c**2) * (np.exp(energias_recombinacao / (k * T_k)) - 1)
    J_0 = q * trapezoid(numerador / denominador, energias_recombinacao) 
    
    V_oc = (k * T_k / q) * np.log((J_sc / J_0) + 1)
    vetor_V = np.linspace(0, V_oc, 200)
    vetor_J_mA_cm2 = (J_sc - J_0 * (np.exp(q * vetor_V / (k * T_k)) - 1)) * 0.1
    J_sc_mA_cm2 = J_sc * 0.1
    
    P_max = np.max(vetor_V * vetor_J_mA_cm2)
    FF = P_max / (V_oc * J_sc_mA_cm2)
    
    return vetor_V, vetor_J_mA_cm2, V_oc, J_sc_mA_cm2, FF, P_max

plt.figure(figsize=(10, 6))

for temp_C, cor in zip([25, 45, 65, 85], ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']):
    V, J, voc, jsc, ff, pmax = calcular_iv_temperatura(1.1, fluxo_fotes, lambda_nm, temp_C + 273.15)
    plt.plot(V, J, color=cor, linewidth=2, label=f'{temp_C} ºC')

plt.title('Colapso Térmico da Curva I-V (Limitação Termodinâmica do Silício)')
plt.xlabel('Tensão (V)')
plt.ylabel('Densidade de Corrente ($mA/cm^2$)')
plt.xlim(0, 0.9)
plt.ylim(0, 45)
plt.grid(alpha=0.3)
plt.legend(title="Temperatura da Célula")
plt.tight_layout()
plt.savefig('gráficos teóricos/grafico_degradacao_termica.png', dpi=300, bbox_inches='tight')
plt.close()

# ==========================================
# 8. Célula Tandem (Perovskita 1.7 eV + Silício 1.1 eV)
# ==========================================
print("A simular Célula Solar Tandem (Perovskita + Silício)...")

Eg_top, Eg_bot = 1.7, 1.1
lambda_g_top = (h * c) / (Eg_top * q) * 1e9
lambda_g_bot = (h * c) / (Eg_bot * q) * 1e9

# Célula Superior (Perovskita)
mascara_top = lambda_nm <= lambda_g_top
J_sc_top = q * trapezoid(fluxo_fotes[mascara_top], lambda_nm[mascara_top])
E_rec_top = np.linspace(Eg_top * q, 4.0 * q, 1000)
num_top = 2 * np.pi * (E_rec_top**2)
den_top = (h**3) * (c**2) * (np.exp(E_rec_top / (k * T_cell)) - 1)
J_0_top = q * trapezoid(num_top / den_top, E_rec_top)

V_oc_top = (k * T_cell / q) * np.log((J_sc_top / J_0_top) + 1)
V_top = np.linspace(0, V_oc_top, 200)
J_top_mA = (J_sc_top - J_0_top * (np.exp(q * V_top / (k * T_cell)) - 1)) * 0.1
P_top_mW = V_top * J_top_mA
Ef_top = (np.max(P_top_mW) / (P_in * 0.1)) * 100 

# Célula Inferior (Silício Filtrado)
mascara_bot = (lambda_nm > lambda_g_top) & (lambda_nm <= lambda_g_bot)
J_sc_bot = q * trapezoid(fluxo_fotes[mascara_bot], lambda_nm[mascara_bot])
E_rec_bot = np.linspace(Eg_bot * q, Eg_top * q, 1000)
num_bot = 2 * np.pi * (E_rec_bot**2)
den_bot = (h**3) * (c**2) * (np.exp(E_rec_bot / (k * T_cell)) - 1)
J_0_bot = q * trapezoid(num_bot / den_bot, E_rec_bot)

V_oc_bot = (k * T_cell / q) * np.log((J_sc_bot / J_0_bot) + 1)
V_bot = np.linspace(0, V_oc_bot, 200)
J_bot_mA = (J_sc_bot - J_0_bot * (np.exp(q * V_bot / (k * T_cell)) - 1)) * 0.1
P_bot_mW = V_bot * J_bot_mA
Ef_bot = (np.max(P_bot_mW) / (P_in * 0.1)) * 100

Ef_tandem = Ef_top + Ef_bot

# Gráfico Tandem 1: Espectro
plt.figure(figsize=(10, 6))
plt.plot(lambda_nm, irradiancia, color='black', alpha=0.5, label='Espectro AM1.5G Original')
plt.fill_between(lambda_nm, 0, irradiancia, where=mascara_top, color='purple', alpha=0.6, label=f'Absorvido pela Perovskita')
plt.fill_between(lambda_nm, 0, irradiancia, where=mascara_bot, color='tab:blue', alpha=0.6, label=f'Absorvido pelo Silício')
plt.fill_between(lambda_nm, 0, irradiancia, where=(lambda_nm > lambda_g_bot), color='gray', alpha=0.3, label='Fotões Perdidos')
plt.title('Divisão do Espectro Solar numa Célula Tandem')
plt.xlabel('Comprimento de Onda (nm)')
plt.ylabel(r'Irradiância ($W \cdot m^{-2} \cdot nm^{-1}$)')
plt.xlim(300, 2000)
plt.legend()
plt.tight_layout()
plt.savefig('gráficos teóricos/grafico_espectro_tandem.png', dpi=300, bbox_inches='tight')
plt.close()

# Gráfico Tandem 2: Curvas I-V
fig, ax1 = plt.subplots(figsize=(10, 6))
ax1.set_xlabel('Tensão (V)')
ax1.set_ylabel('Densidade de Corrente ($mA/cm^2$)', color='black')
ax1.plot(V_top, J_top_mA, color='purple', linewidth=2.5, label=f'I-V Perovskita ({Ef_top:.1f}%)')
ax1.plot(V_bot, J_bot_mA, color='tab:blue', linewidth=2.5, label=f'I-V Silício Filtrado ({Ef_bot:.1f}%)')
ax1.tick_params(axis='y', labelcolor='black')
ax1.set_ylim(0, max(J_top_mA.max(), J_bot_mA.max()) * 1.1)

ax2 = ax1.twinx()
ax2.set_ylabel('Potência ($mW/cm^2$)', color='tab:red')
ax2.plot(V_top, P_top_mW, color='purple', linestyle='--', linewidth=2, label='P-V Perovskita')
ax2.plot(V_bot, P_bot_mW, color='tab:blue', linestyle='--', linewidth=2, label='P-V Silício')
ax2.tick_params(axis='y', labelcolor='tab:red')
ax2.set_ylim(0, max(P_top_mW.max(), P_bot_mW.max()) * 1.5)

plt.text(0.9, ax2.get_ylim()[1] * 0.8, f'Eficiência Tandem\n{Ef_tandem:.2f}%', fontsize=12, fontweight='bold', ha='center', bbox=dict(boxstyle="round,pad=0.5", fc="white", alpha=0.9))
plt.title('Curvas Características de uma Célula Tandem (4-Terminais)')
linhas_1, rotulos_1 = ax1.get_legend_handles_labels()
linhas_2, rotulos_2 = ax2.get_legend_handles_labels()
ax1.legend(linhas_1 + linhas_2, rotulos_1 + rotulos_2, loc='center right')
fig.tight_layout()
plt.savefig('gráficos teóricos/grafico_curvas_tandem.png', dpi=300, bbox_inches='tight')
plt.close()

# ==========================================
# 9. Concentração Solar (CPV)
# ==========================================
print("A simular Concentração Solar (1 a 1000 Sols)...")

Eg_base = 1.1
lambda_g_base = (h * c) / (Eg_base * q) * 1e9
mascara_base = lambda_nm <= lambda_g_base
J_sc_base_A_m2 = q * trapezoid(fluxo_fotes[mascara_base], lambda_nm[mascara_base])

fatores_C = [1, 10, 100, 1000]
eficiencias_cpv = []

for C in fatores_C:
    J_sc_C = J_sc_base_A_m2 * C 
    E_rec = np.linspace(Eg_base * q, 4.0 * q, 1000)
    num = 2 * np.pi * (E_rec**2)
    den = (h**3) * (c**2) * (np.exp(E_rec / (k * T_cell)) - 1)
    J_0_C = q * trapezoid(num / den, E_rec)
    
    V_oc_C = (k * T_cell / q) * np.log((J_sc_C / J_0_C) + 1)
    V_C = np.linspace(0, V_oc_C, 200)
    J_C = J_sc_C - J_0_C * (np.exp(q * V_C / (k * T_cell)) - 1)
    P_max_C = np.max(V_C * J_C)
    Ef_C = (P_max_C / (P_in * C)) * 100
    eficiencias_cpv.append(Ef_C)

plt.figure(figsize=(8, 5))
plt.plot(np.log10(fatores_C), eficiencias_cpv, 'bo-', linewidth=2)
plt.title('Efeito da Concentração Solar na Eficiência S-Q (Silício)')
plt.xlabel('Concentração ($log_{10}$ Sols)')
plt.ylabel('Eficiência (%)')
plt.grid(alpha=0.3)
plt.savefig('gráficos teóricos/grafico_concentracao_cpv.png', dpi=300, bbox_inches='tight')
plt.close()

# ==========================================
# 10. Limite Empírico (Perdas Não-Radiativas ERE)
# ==========================================
print("A simular Limite Empírico Real (Perdas Auger/SRH)...")

E_rec_limite = np.linspace(Eg_base * q, 4.0 * q, 1000)
num_lim = 2 * np.pi * (E_rec_limite**2)
den_lim = (h**3) * (c**2) * (np.exp(E_rec_limite / (k * T_cell)) - 1)
J_0_limite = q * trapezoid(num_lim / den_lim, E_rec_limite)

valores_ERE = [1.0, 1e-2, 1e-3, 1e-4] 
plt.figure(figsize=(10, 6))

for ere, cor in zip(valores_ERE, ['darkgreen', 'orange', 'red', 'darkred']):
    J_0_efetivo = J_0_limite / ere
    V_oc_real = (k * T_cell / q) * np.log((J_sc_base_A_m2 / J_0_efetivo) + 1)
    V_real = np.linspace(0, V_oc_real, 200)
    J_real = J_sc_base_A_m2 - J_0_efetivo * (np.exp(q * V_real / (k * T_cell)) - 1)
    Ef_real = (np.max(V_real * J_real) / P_in) * 100
    plt.plot(V_real, J_real * 0.1, color=cor, linewidth=2, label=f'ERE = {ere} (Ef = {Ef_real:.1f}%)')

plt.title('Colapso de Eficiência devido a Perdas Não-Radiativas')
plt.xlabel('Tensão (V)')
plt.ylabel('Densidade de Corrente ($mA/cm^2$)')
plt.xlim(0, 0.9)
plt.ylim(0, 45)
plt.grid(alpha=0.3)
plt.legend(title="Fator Radiativo (ERE)")
plt.tight_layout()
plt.savefig('gráficos teóricos/grafico_limite_empirico_nao_radiativo.png', dpi=300, bbox_inches='tight')
plt.close()

print("\nTodas as simulações concluídas! Foram gerados 8 gráficos na pasta 'gráficos teóricos'.")