import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import trapezoid

# ==========================================
# 1. Constantes Físicas Universais
# ==========================================
h = 6.626e-34      # Constante de Planck (J.s)
c = 2.998e8        # Velocidade da luz (m/s)
k = 1.380e-23      # Constante de Boltzmann (J/K)
q = 1.602e-19      # Carga do eletrão (C)

T_sun = 5778.0     # Temperatura efetiva do Sol (K)
T_cell = 300.0     # Temperatura ambiente da célula (K)
f = 2.18e-5        # Fator de diluição geométrica (ângulo sólido do sol visto da Terra)

# ==========================================
# 2. Funções de Física Estatística
# ==========================================
def fluxo_fotes_corpo_negro(E, T):
    """ 
    Calcula o fluxo de fotões emitido por um corpo negro usando a Lei de Planck.
    E: array de energias (em Joules)
    T: temperatura (K)
    Retorna o fluxo dN/dE
    """
    # Adicionamos um pequeno epsilon no denominador para evitar divisão por zero
    numerador = 2 * np.pi * (E**2)
    denominador = (h**3) * (c**2) * (np.exp(E / (k * T)) - 1 + 1e-12)
    return numerador / denominador

# ==========================================
# 3. Motor de Cálculo de Shockley-Queisser
# ==========================================
def calcular_eficiencia_sq(Eg_eV):
    """
    Calcula a eficiência máxima teórica para um dado Band Gap (Eg) em eV.
    """
    Eg_J = Eg_eV * q  # Converter eV para Joules
    
    # Criar um array de energias desde o Band Gap até um limite alto (ex: 4 eV) para integrar
    energias = np.linspace(Eg_J, 4.0 * q, 1000)
    
    # 3.1. Corrente de Curto-Circuito (J_sc)
    # Todos os fotões incidentes do Sol com E > Eg geram um eletrão
    fluxo_incidente = f * fluxo_fotes_corpo_negro(energias, T_sun)
    J_sc = q * trapezoid(fluxo_incidente, energias)
    
    # 3.2. Corrente de Recombinação Radiativa (J_0)
    # A célula também emite fotões (Balanço Detalhado) de acordo com a sua temperatura
    fluxo_emitido = np.pi * fluxo_fotes_corpo_negro(energias, T_cell) # emissão hemisférica
    J_0 = q * trapezoid(fluxo_emitido, energias)
    
    # 3.3. Tensão de Circuito Aberto (V_oc)
    # Deduzida a partir da equação do díodo ideal: J = J_sc - J_0(exp(qV/kT) - 1)
    # Quando J = 0, V = V_oc
    V_oc = (k * T_cell / q) * np.log((J_sc / J_0) + 1)
    
    # 3.4. Cálculo da Potência Máxima (P_max)
    # O P_max não ocorre a V_oc nem a J_sc, mas num ponto intermédio (V_m, J_m)
    # Testamos várias tensões entre 0 e V_oc para encontrar a que maximiza P = V * J
    tensoes = np.linspace(0, V_oc, 500)
    correntes = J_sc - J_0 * (np.exp(q * tensoes / (k * T_cell)) - 1)
    
    potencias = tensoes * correntes
    P_max = np.max(potencias)
    
    # 3.5. Eficiência
    # Potência incidente total do Sol (integrando todo o espetro solar, mesmo E < Eg)
    energias_totais = np.linspace(0.1*q, 4.0*q, 2000)
    fluxo_energia_sol = f * fluxo_fotes_corpo_negro(energias_totais, T_sun) * energias_totais
    P_in = trapezoid(fluxo_energia_sol, energias_totais)
    
    eficiencia = (P_max / P_in) * 100
    return eficiencia

# ==========================================
# 4. Varrimento de Materiais e Gráficos
# ==========================================
# Vamos testar Band Gaps entre 0.5 eV (ex: Germânio) e 3.0 eV (ex: TiO2)
vetor_Eg = np.linspace(0.5, 3.0, 50)
vetor_eficiencia = [calcular_eficiencia_sq(eg) for eg in vetor_Eg]

# Encontrar o ponto máximo absoluto
idx_max = np.argmax(vetor_eficiencia)
Eg_max = vetor_Eg[idx_max]
Ef_max = vetor_eficiencia[idx_max]

# Plot usando Matplotlib
plt.figure(figsize=(10, 6))
plt.plot(vetor_Eg, vetor_eficiencia, label='Limite de Shockley-Queisser', color='navy', linewidth=2)
plt.axvline(x=1.1, color='gray', linestyle='--', label='Silício (1.1 eV)')
plt.axvline(x=1.43, color='red', linestyle='--', label='Arsenieto de Gálio (1.43 eV)')
plt.plot(Eg_max, Ef_max, 'go', label=f'Máximo Teórico ({Ef_max:.1f}% @ {Eg_max:.2f} eV)')

plt.title('Limite Teórico de Eficiência de Células Solares (T=300K)', fontsize=14)
plt.xlabel('Band Gap - $E_g$ (eV)', fontsize=12)
plt.ylabel('Eficiência Máxima (%)', fontsize=12)
plt.grid(alpha=0.3)
plt.legend()
plt.savefig('shockley_queisser.png', dpi=300, bbox_inches='tight')
plt.show()
