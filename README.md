# Modelação e Análise Experimental do Limite de Shockley-Queisser

**Projeto desenvolvido no âmbito da Unidade Curricular de Física do Estado Sólido (3º ano)**  
**Licenciatura em Engenharia Física Aplicada | Instituto Superior de Engenharia de Lisboa (ISEL)**  

**Autores:** Tiago Bernardo e Gabriel Marques

---

## 📌 Descrição do Projeto

Este projeto consiste no estudo físico e computacional da eficiência de conversão fotovoltaica em semicondutores. O objetivo principal é calcular o limite máximo teórico de eficiência de células solares de junção p-n — o **Limite de Shockley-Queisser (S-Q)** — e confrontar este modelo matemático ideal com dados experimentais reais recolhidos em laboratório.

O projeto divide-se em duas fases principais:
1. **Modelação Computacional (Python):** Integração numérica da densidade de fotões utilizando a aproximação térmica do Sol (Corpo Negro) e o espectro atmosférico global real (AM1.5G / ASTM G173). Simulação da degradação térmica do Silício.
2. **Análise Experimental (Laboratório):** Levantamento das Curvas I-V e P-V de uma célula solar de Silício sob diferentes condições térmicas para analisar as quebras de eficiência e do *Fill Factor* induzidas pela termodinâmica.

## 📚 Fundamentação Teórica: O Limite de Shockley-Queisser

O limite de Shockley-Queisser (1961) estabelece a eficiência máxima teórica que uma célula solar de junção única pode atingir, baseando-se em quatro perdas "inultrapassáveis":

1. **Transparência (Fotões sub-Band Gap):** Fotões incidentes com energia inferior ao hiato de energia ($E < E_g$) não excitam eletrões, resultando em perda total.

2. **Termalização (Fotões super-Band Gap):** Fotões com energia superior ao hiato ($E > E_g$) excitam eletrões que rapidamente perdem o excesso de energia ($E - E_g$) sob a forma de calor (fonões).

3. **Balanço Detalhado (Recombinação Radiativa):** Uma célula solar (ex: $300\text{ K}$) emite inevitavelmente radiação térmica (corpo negro), gerando uma corrente reversa ($J_0$) que limita a Tensão de Circuito Aberto ($V_{oc}$).

4. **Efeito Térmico:** O aumento da temperatura ambiente da célula ($T_{cell}$) provoca um crescimento exponencial da corrente de recombinação térmica ($J_0$), resultando num colapso drástico do $V_{oc}$ e do Fator de Preenchimento (Fill Factor - FF).

## 🚀 Funcionalidades do Motor de Cálculo

O script principal (`main.py`) realiza as seguintes operações:
- Leitura e processamento dos dados experimentais do espectro AM1.5G (NREL).
- Cálculo da Corrente de Curto-Circuito ($I_{sc}$) através de integração trapezoidal no domínio do comprimento de onda.
- Cálculo da Corrente de Recombinação Radiativa ($J_0$) via estatística de Bose-Einstein.
- Otimização numérica para extrair a $V_{oc}$, Potência Máxima ($P_{max}$) e Fator de Preenchimento (*Fill Factor*).
- **[Novo]** Geração de Curvas I-V e P-V teóricas para semicondutores específicos (ex: Silício a 1.1 eV).
- **[Novo]** Simulação da degradação térmica da célula ao longo de um vetor de temperaturas (25ºC a 85ºC).
- Exportação automática de todos os gráficos analíticos.

## 📁 Estrutura de Ficheiros

* `Shockley-Queisser.py`: Motor principal de cálculo e geração de curvas, integrando o espetro atmosférico real e o modelo de degradação térmica.
* `astmg173.csv`: Base de dados oficial do espectro solar padrão (ASTM G173-03).
* `Corpo-negro.py`: Modelo teórico base que utiliza a aproximação do Sol como um emissor de corpo negro a 5778 K.
* `gráficos teóricos/`: Diretório de saída contendo os outputs visuais gerados:
  * `grafico_espectro_am15g.png`
  * `grafico_limite_sq_real.png`
  * `grafico_curva_iv_silicio.png`
  * `grafico_degradacao_termica.png`
  * `Corpo-negro.png`