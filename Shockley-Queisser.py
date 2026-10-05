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