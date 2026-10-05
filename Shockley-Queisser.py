import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import trapezoid

# ==========================================
# 1. Constantes Físicas Universais
# ==========================================
h = 6.626e-34      # Constante de Planck (J.s)
c = 2.998e8        # Velocidade da luz (m/s)
q = 1.602e-19      # Carga do eletrão (C)
k = 1.380e-23      # Constante de Boltzmann (J/K)
T_cell = 300.0     # Temperatura da célula (K)

# ==========================================
# 2. Importação e Preparação do Espectro Solar
# ==========================================
try:
    # Lê o CSV. Assumimos que a Coluna 1 é Wavelength e a Coluna 2 é Irradiance
    df_am15 = pd.read_csv('astmg173.csv', sep=';', decimal=',') 
    lambda_nm = df_am15.iloc[:, 0].values
    irradiancia = df_am15.iloc[:, 1].values
except FileNotFoundError:
    print("ERRO: Ficheiro 'espectro_am15g.csv' não encontrado. Certifica-te que está na mesma pasta do script.")
    # Valores de emergência apenas para o script não bloquear
    lambda_nm = np.linspace(280, 4000, 1000)
    irradiancia = np.random.rand(1000) * 1.5 

# Conversões fundamentais
lambda_m = lambda_nm * 1e-9                    # Converter nm para metros
energia_fotao_J = (h * c) / lambda_m           # Energia de cada fotão em Joules
fluxo_fotes = irradiancia / energia_fotao_J    # Densidade de fotões
energia_fotao_eV = energia_fotao_J / q         # Converter para eV para o gráfico de espectro

# ==========================================
# 3. Motor de Cálculo de Shockley-Queisser (Espectro Real)
# ==========================================
def calcular_eficiencia_am15(Eg_eV, fluxo_fotes, irradiancia, lambda_nm):
    # 3.1 Potência Total Incidente (P_in) do Sol Real em W/m^2
    P_in = trapezoid(irradiancia, lambda_nm)
    
    # 3.2 Corrente de Curto-Circuito (J_sc)
    # Converter o Band Gap (eV) para Comprimento de Onda de Corte (nm)
    lambda_g_nm = (h * c) / (Eg_eV * q) * 1e9
    
    # A célula absorve fotões com comprimento de onda MENOR ou IGUAL ao lambda_g
    mascara = lambda_nm <= lambda_g_nm
    lambda_util = lambda_nm[mascara]
    fluxo_util = fluxo_fotes[mascara]
    
    # Prevenir erros matemáticos com Band Gaps demasiado altos
    if len(lambda_util) < 2:
        return 0.0
        
    # Integrar o fluxo de fotões absorvidos (no eixo dos nm originais)
    J_sc = q * trapezoid(fluxo_util, lambda_util)
    
    # 3.3 Corrente de Recombinação Radiativa (J_0) da Célula
    energias_recombinacao = np.linspace(Eg_eV * q, 4.0 * q, 1000)
    numerador = 2 * np.pi * (energias_recombinacao**2)
    denominador = (h**3) * (c**2) * (np.exp(energias_recombinacao / (k * T_cell)) - 1)
    fluxo_emitido = numerador / denominador
    
    J_0 = q * trapezoid(fluxo_emitido, energias_recombinacao)
    
    if J_sc <= 0 or J_0 <= 0:
        return 0.0
        
    # 3.4 Cálculo da Tensão de Circuito Aberto (V_oc) e Potência Máxima
    V_oc = (k * T_cell / q) * np.log((J_sc / J_0) + 1)
    
    tensoes = np.linspace(0, V_oc, 500)
    correntes = J_sc - J_0 * (np.exp(q * tensoes / (k * T_cell)) - 1)
    
    potencias = tensoes * correntes
    P_max = np.max(potencias)
    
    # 3.5 Eficiência Final
    eficiencia = (P_max / P_in) * 100
    return eficiencia

# ==========================================
# 4. Execução do Varrimento de Materiais
# ==========================================
vetor_Eg_real = np.linspace(0.5, 3.0, 100)
vetor_eficiencia_real = []

for eg in vetor_Eg_real:
    ef = calcular_eficiencia_am15(eg, fluxo_fotes, irradiancia, lambda_nm)
    vetor_eficiencia_real.append(ef)

idx_max_real = np.argmax(vetor_eficiencia_real)
Eg_max_real = vetor_Eg_real[idx_max_real]
Ef_max_real = vetor_eficiencia_real[idx_max_real]

print(f"Cálculo concluído! Pico de eficiência real AM1.5G: {Ef_max_real:.2f}% a {Eg_max_real:.2f} eV")

# ==========================================
# 5. Visualização e Exportação de Gráficos
# ==========================================

# --- Gráfico 1: Espectro Solar ---
plt.figure(figsize=(10, 5))
# Invertemos apenas para desenhar o gráfico da esquerda (menor energia) para a direita (maior energia)
plt.plot(energia_fotao_eV[::-1], fluxo_fotes[::-1], color='orange')
plt.fill_between(energia_fotao_eV[::-1], fluxo_fotes[::-1], color='orange', alpha=0.3)
plt.title('Espectro Solar AM1.5G (Densidade de Fotões)')
plt.xlabel('Energia do Fotão (eV)')
plt.ylabel(r'Fluxo de Fotões ($m^{-2} \cdot s^{-1} \cdot nm^{-1}$)')
plt.xlim(0.3, 4.0)
plt.grid(alpha=0.3)
plt.savefig('grafico_espectro_am15g.png', dpi=300, bbox_inches='tight')
plt.show()

# --- Gráfico 2: Limite Shockley-Queisser ---
plt.figure(figsize=(10, 6))
plt.plot(vetor_Eg_real, vetor_eficiencia_real, label='Limite S-Q (Espectro AM1.5G)', color='darkgreen', linewidth=2)
plt.axvline(x=1.1, color='gray', linestyle='--', label='Silício (Si) ~ 1.1 eV')
plt.axvline(x=1.43, color='red', linestyle='--', label='Arsenieto de Gálio (GaAs) ~ 1.43 eV')
plt.axvline(x=1.75, color='purple', linestyle='--', label='Perovskita Típica ~ 1.75 eV')
plt.plot(Eg_max_real, Ef_max_real, 'go', markersize=8, 
         label=f'Pico Teórico: {Ef_max_real:.1f}% @ {Eg_max_real:.2f} eV')

plt.title('Limite de Shockley-Queisser com Espectro Solar Real (ASTM G173)', fontsize=14)
plt.xlabel('Energia do Band Gap - $E_g$ (eV)', fontsize=12)
plt.ylabel('Eficiência de Conversão (%)', fontsize=12)
plt.xlim(0.5, 3.0)
plt.ylim(0, 35)
plt.grid(alpha=0.3)
plt.legend(loc='upper right')
plt.tight_layout()
plt.savefig('grafico_limite_sq_real.png', dpi=300, bbox_inches='tight')
plt.show()

# ==========================================
# 6. Curva I-V Teórica (Silício)
# ==========================================

# ==========================================
# 6. Geração da Curva I-V Teórica (Silício)
# ==========================================

def gerar_curva_iv_silicio(Eg_eV, fluxo_fotes, lambda_nm):
    """
    Calcula os vetores de Tensão (V), Corrente (J) e Potência (P)
    para desenhar a Curva I-V característica, sem necessitar da irradiância total.
    """
    # 1. Cálculos base
    lambda_g_nm = (h * c) / (Eg_eV * q) * 1e9
    mascara = lambda_nm <= lambda_g_nm
    lambda_util = lambda_nm[mascara]
    fluxo_util = fluxo_fotes[mascara]
    
    J_sc = q * trapezoid(fluxo_util, lambda_util) # em A/m^2
    
    energias_recombinacao = np.linspace(Eg_eV * q, 4.0 * q, 1000)
    numerador = 2 * np.pi * (energias_recombinacao**2)
    denominador = (h**3) * (c**2) * (np.exp(energias_recombinacao / (k * T_cell)) - 1)
    fluxo_emitido = numerador / denominador
    J_0 = q * trapezoid(fluxo_emitido, energias_recombinacao) # em A/m^2
    
    V_oc = (k * T_cell / q) * np.log((J_sc / J_0) + 1)
    
    # 2. Gerar a varredura de tensões 
    vetor_V = np.linspace(0, V_oc, 200)
    
    # 3. Calcular a corrente correspondente (Equação do Díodo)
    vetor_J = J_sc - J_0 * (np.exp(q * vetor_V / (k * T_cell)) - 1)
    
    # 4. Converter J de A/m^2 para mA/cm^2
    vetor_J_mA_cm2 = vetor_J * 0.1
    
    # 5. Calcular a Potência (mW/cm^2)
    vetor_P = vetor_V * vetor_J_mA_cm2
    
    return vetor_V, vetor_J_mA_cm2, vetor_P

# Executar a função especificamente para o Silício (1.1 eV)
V_teorico, J_teorico, P_teorico = gerar_curva_iv_silicio(1.1, fluxo_fotes, lambda_nm)

# Encontrar o Ponto de Potência Máxima (MPP)
idx_mpp = np.argmax(P_teorico)
V_mpp = V_teorico[idx_mpp]
J_mpp = J_teorico[idx_mpp]
P_max = P_teorico[idx_mpp]

# ==========================================
# 7. Visualização da Curva I-V e P-V
# ==========================================
fig, ax1 = plt.subplots(figsize=(10, 6))

# Eixo esquerdo: Densidade de Corrente (J)
cor_J = 'tab:blue'
ax1.set_xlabel('Tensão (V)', fontsize=12)
ax1.set_ylabel('Densidade de Corrente ($mA/cm^2$)', color=cor_J, fontsize=12)
ax1.plot(V_teorico, J_teorico, color=cor_J, linewidth=2, label='Curva I-V Teórica')
ax1.tick_params(axis='y', labelcolor=cor_J)
ax1.set_ylim(0, max(J_teorico) * 1.1)

# Eixo direito: Potência (P) partilhando o mesmo eixo X
ax2 = ax1.twinx()  
cor_P = 'tab:red'
ax2.set_ylabel('Potência ($mW/cm^2$)', color=cor_P, fontsize=12)
ax2.plot(V_teorico, P_teorico, color=cor_P, linestyle='--', linewidth=2, label='Curva P-V Teórica')
ax2.tick_params(axis='y', labelcolor=cor_P)
ax2.set_ylim(0, max(P_teorico) * 1.1)

# Marcar o Ponto de Potência Máxima (MPP)
ax1.plot(V_mpp, J_mpp, 'ko', markersize=6)
ax1.annotate(f'MPP\n{V_mpp:.2f} V\n{J_mpp:.2f} $mA/cm^2$', 
             xy=(V_mpp, J_mpp), xytext=(V_mpp-0.2, J_mpp-5),
             arrowprops=dict(facecolor='black', arrowstyle='->'),
             fontsize=10, bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", alpha=0.8))

plt.title('Curvas Características Teóricas I-V e P-V (Silício - $E_g=1.1$ eV)', fontsize=14)
ax1.grid(alpha=0.3)
fig.tight_layout()
plt.savefig('grafico_curva_iv_silicio.png', dpi=300, bbox_inches='tight')
plt.show()

# ==========================================
# 8. Simulação da Degradação Térmica (Efeito da Temperatura)
# ==========================================

def calcular_iv_temperatura(Eg_eV, fluxo_fotes, lambda_nm, T_k):
    """
    Calcula a curva I-V para uma temperatura específica (T_k em Kelvin).
    """
    # 1. Corrente de Curto-Circuito (Independente da temperatura neste modelo simplificado)
    lambda_g_nm = (h * c) / (Eg_eV * q) * 1e9
    mascara = lambda_nm <= lambda_g_nm
    J_sc = q * trapezoid(fluxo_fotes[mascara], lambda_nm[mascara]) # A/m^2
    
    # 2. Corrente de Recombinação Térmica (Fortemente dependente de T_k)
    energias_recombinacao = np.linspace(Eg_eV * q, 4.0 * q, 1000)
    numerador = 2 * np.pi * (energias_recombinacao**2)
    # A grande diferença térmica acontece neste denominador:
    denominador = (h**3) * (c**2) * (np.exp(energias_recombinacao / (k * T_k)) - 1)
    
    J_0 = q * trapezoid(numerador / denominador, energias_recombinacao) # A/m^2
    
    # 3. Tensão e Corrente
    V_oc = (k * T_k / q) * np.log((J_sc / J_0) + 1)
    vetor_V = np.linspace(0, V_oc, 200)
    vetor_J = J_sc - J_0 * (np.exp(q * vetor_V / (k * T_k)) - 1)
    
    # Converter para unidades laboratoriais
    vetor_J_mA_cm2 = vetor_J * 0.1
    J_sc_mA_cm2 = J_sc * 0.1
    
    # 4. Cálculo do Fill Factor (FF) e Potência Máxima
    potencias = vetor_V * vetor_J_mA_cm2
    P_max = np.max(potencias)
    FF = P_max / (V_oc * J_sc_mA_cm2)
    
    return vetor_V, vetor_J_mA_cm2, V_oc, J_sc_mA_cm2, FF, P_max

# Temperaturas a testar (em Celsius, convertidas para Kelvin)
temperaturas_C = [25, 45, 65, 85]
cores = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

plt.figure(figsize=(10, 6))

print("\n--- Resultados da Simulação Térmica (Silício 1.1 eV) ---")

for temp_C, cor in zip(temperaturas_C, cores):
    temp_K = temp_C + 273.15
    V, J, voc, jsc, ff, pmax = calcular_iv_temperatura(1.1, fluxo_fotes, lambda_nm, temp_K)
    
    # Desenhar a curva para cada temperatura
    plt.plot(V, J, color=cor, linewidth=2, label=f'{temp_C} ºC')
    
    # Imprimir os dados termodinâmicos na consola
    print(f"T = {temp_C}ºC | Voc: {voc:.3f} V | FF: {ff*100:.1f}% | Pmax: {pmax:.1f} mW/cm^2")

# Formatação do gráfico
plt.title('Colapso Térmico da Curva I-V (Limitação Termodinâmica do Silício)', fontsize=14)
plt.xlabel('Tensão (V)', fontsize=12)
plt.ylabel('Densidade de Corrente ($mA/cm^2$)', fontsize=12)
plt.xlim(0, 0.9)
plt.ylim(0, 45)
plt.grid(alpha=0.3)
plt.legend(title="Temperatura da Célula")
plt.tight_layout()
plt.savefig('grafico_degradacao_termica.png', dpi=300, bbox_inches='tight')
plt.show()