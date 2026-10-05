# Modelação e Análise Experimental do Limite de Shockley-Queisser

**Projeto desenvolvido no âmbito da Unidade Curricular de Física do Estado Sólido (3º ano)**  
**Licenciatura em Engenharia Física Aplicada | Instituto Superior de Engenharia de Lisboa (ISEL)**  

**Autores:** Tiago Bernardo e Gabriel Marques

---

## 📌 Descrição do Projeto

Este projeto consiste no estudo físico e computacional da eficiência de conversão fotovoltaica em semicondutores. O objetivo principal é calcular o limite máximo teórico de eficiência de células solares de junção p-n — o **Limite de Shockley-Queisser (S-Q)** — e confrontar este modelo matemático ideal com dados experimentais reais recolhidos em laboratório.

O projeto divide-se em duas fases principais:
1. **Modelação Computacional (Python):** Integração numérica da densidade de fotões utilizando tanto a aproximação térmica do Sol (Corpo Negro) como o espectro atmosférico global real (AM1.5G / ASTM G173).
2. **Análise Experimental (Laboratório):** Levantamento da Curva I-V de uma célula solar de Silício sob diferentes condições térmicas para analisar quebras de eficiência (Tensão de Circuito Aberto) induzidas pela termodinâmica.

## 📚 Fundamentação Teórica: O Limite de Shockley-Queisser

O limite de Shockley-Queisser (1961) estabelece a eficiência máxima teórica que uma célula solar de junção única pode atingir. Este limite é ditado por princípios fundamentais da física quântica e da termodinâmica, baseando-se em três perdas inultrapassáveis:

1. **Transparência (Fotões sub-Band Gap):**
   Fotões incidentes com energia inferior ao hiato de energia do semicondutor ($E < E_g$) não possuem energia suficiente para excitar um eletrão da banda de valência para a banda de condução. Estes fotões atravessam o material sem interagir, resultando em perda total dessa parcela de energia.

2. **Termalização (Fotões super-Band Gap):**
   Fotões com energia superior ao hiato ($E > E_g$) excitam eletrões para níveis superiores dentro da banda de condução. No entanto, em frações de picossegundo, o eletrão relaxa para o fundo da banda de condução, libertando o excesso de energia ($E - E_g$) para a rede cristalina sob a forma de calor (fonões).

3. **Balanço Detalhado (Recombinação Radiativa):**
   Pela lei da termodinâmica, qualquer corpo capaz de absorver luz tem obrigatoriamente de a emitir. Uma célula solar à temperatura ambiente (ex: $300\text{ K}$) emite fotões térmicos (radiação de corpo negro). Esta emissão contínua traduz-se numa "corrente de escuro" ($J_0$) inevitável que contraria a fotocorrente gerada, limitando a Tensão de Circuito Aberto ($V_{oc}$) máxima que o dispositivo pode atingir.

**O Compromisso Físico:** 
O Limite S-Q resulta de um compromisso matemático. Um $E_g$ baixo absorve muitos fotões (alta corrente), mas perde quase toda a energia por termalização (baixa tensão). Um $E_g$ alto minimiza a termalização (alta tensão), mas deixa passar a maioria da luz (baixa corrente). Com o espectro solar terrestre AM1.5G, a otimização destas equações revela um pico máximo teórico de eficiência de **~33.7%** para materiais com um $E_g$ próximo de **1.34 eV**.

## 🚀 Funcionalidades do Motor de Cálculo

O script principal (`Shockley-Queisser.py`) realiza as seguintes operações:
- Leitura e processamento dos dados experimentais de irradiação solar do laboratório NREL (EUA).
- Conversão da irradiância ($W \cdot m^{-2} \cdot nm^{-1}$) para fluxo de fotões.
- Cálculo da Corrente de Curto-Circuito ($I_{sc}$) através de integração trapezoidal da luz absorvida acima do *band gap*.
- Cálculo da Corrente de Recombinação Radiativa ($J_0$) via estatística de Bose-Einstein.
- Otimização numérica iterativa para extrair a $V_{oc}$ e o Ponto de Potência Máxima ($P_{max}$).
- Exportação automática de gráficos analíticos em alta resolução (300 DPI).