# Modelação e Análise Numérica do Limite de Shockley–Queisser

Simulação computacional em Python dos limites termodinâmicos da conversão fotovoltaica, baseada no Princípio do Balanço Detalhado (*Detailed Balance*) de Shockley e Queisser.

**Unidade Curricular:** Física do Estado Sólido (FES)  
**Instituição:** Instituto Superior de Engenharia de Lisboa (ISEL) — Licenciatura em Engenharia Física Aplicada  
**Autores:** Tiago Bernardo & Gabriel Marques

---

## O Problema de Shockley–Queisser

Quando as primeiras células solares de junção *p–n* surgiram na década de 1950, as estimativas da sua eficiência máxima eram semi-empíricas e dependiam de parâmetros tecnológicos de cada amostra, como defeitos cristalinos, dopagem e tempos de vida dos portadores. Em 1961, William Shockley e Hans J. Queisser formularam uma questão mais fundamental: **qual é o limite físico absoluto para a eficiência de uma célula solar de junção única, imposto apenas pelas leis da mecânica quântica e da termodinâmica, mesmo num semicondutor perfeito?**

A resposta resulta de um compromisso inevitável governado pelo hiato energético ($E_g$) do semicondutor:

* **Perdas por transmissão ($E < E_g$):** Fotões com energia inferior ao hiato não conseguem excitar eletrões da banda de valência para a banda de condução e atravessam o cristal sem gerar carga.
* **Perdas por termalização ($E > E_g$):** Fotões mais energéticos criam pares eletrão–lacuna, mas o excesso de energia ($E - E_g$) relaxa rapidamente para os extremos das bandas, dissipando-se na rede cristalina sob a forma de calor (emissão de fonões).
* **Recombinação radiativa obrigatória (Balanço Detalhado):** Mesmo num cristal ideal sem defeitos nem perdas não-radiativas, a reciprocidade termodinâmica obriga qualquer material que absorve fotões acima de $E_g$ a emitir radiação térmica à temperatura ambiente ($T = 300$ K), segundo a Lei de Planck. Esta emissão mínima define uma densidade de corrente de saturação no escuro ($J_0$) irredutível, que limita a tensão de circuito aberto ($V_{\text{oc}}$) e impede a conversão integral da energia dos pares em trabalho elétrico.

Este repositório implementa numericamente esta formulação de balanço detalhado, comparando o modelo solar clássico de corpo negro com o espetro terrestre real (AM1.5G) e analisando como a temperatura operacional, arquiteturas multi-junção (Tandem), concentração ótica (CPV) e perdas não-radiativas (ERE) deslocam este limite fundamental.

---

## Arquitetura do Repositório

O projeto segue uma separação estrita em duas fases independentes, sem acoplamento a documentos de relatório ou apresentação:

```text
FES-Shockley-Queisser/
├── Main.py             # Fase 1: motor de cálculo físico puro (sem Matplotlib)
├── figuras.py          # Fase 2: orquestrador de visualização (gera todos os PNG)
├── astmg173.csv        # Espetro solar terrestre de referência AM1.5G (ASTM G173-03)
├── requirements.txt    # Dependências Python
├── .gitignore
├── README.md
└── figuras/            # Criada automaticamente (12 gráficos individuais em PNG, 300 DPI)
```

* **`Main.py` (Fase 1 — Cálculo):** Executa todas as integrações numéricas (regra dos trapézios) e devolve um dicionário estruturado em memória, podendo também correr isoladamente para imprimir o resumo numérico no terminal.
* **`figuras.py` (Fase 2 — Visualização):** Importa `Main.py`, executa os cálculos uma única vez e exporta cada gráfico de forma individual em `.png` (300 DPI) na pasta `figuras/`.

---

## Modelos Físicos Implementados

1. **Espetro Solar Terrestre (AM1.5G):** Leitura da tabela padrão ASTM G173-03 (280 a 4000 nm), conversão de irradiância espetral para densidade de fluxo de fotões e integração de $P_{\text{in}}$.
2. **Balanço Detalhado sob AM1.5G (0,50 a 3,00 eV):** Cálculo da densidade de corrente de curto-circuito ($J_{\text{sc}}$), emissão radiativa de equilíbrio via Lei de Planck ($J_0$), curva característica $J(V)$, ponto de máxima potência ($MPP$) e eficiência limite para monojunção, incluindo caracterização do Silício (1,10 eV), do GaAs (1,42 eV) e validação face a Rühle (2016).
3. **Balanço Espetral no Silício:** Repartição da potência solar incidente entre energia retida pelos pares eletrão–lacuna, termalização na rede cristalina (emissão de fonões) e transmissão sub-hiato ($\lambda > 1127$ nm).
4. **Modelo Solar de Corpo Negro ($T_{\text{sol}} = 5778$ K):** Formulação analítica clássica com fator de diluição geométrica $f = 2,18 \times 10^{-5}$, permitindo comparar diretamente o limite sob corpo negro com o espetro terrestre AM1.5G.
5. **Efeito Térmico Operacional (25 °C a 85 °C):** Avaliação da subida exponencial de $J_0(T)$ e consequente queda de $V_{\text{oc}}$ e da eficiência no Silício (hiato fixo em 1,10 eV).
6. **Célula Tandem de 4 Terminais (Perovskita 1,70 eV + Silício 1,10 eV):** Filtragem espetral em duas junções eletricamente independentes para redução das perdas por termalização.
7. **Concentração Solar Fotovoltaica (CPV):** Variação do fator de concentração ótica (1× a 1000×) e ganho logarítmico em $V_{\text{oc}}$.
8. **Perdas Não-Radiativas (ERE):** Parametrização da recombinação de Auger e Shockley–Read–Hall através da Eficiência Radiativa Externa ($\text{ERE} \in [10^{-4},\,1]$), via $J_{0,\text{efetivo}} = J_0 / \text{ERE}$.

---

## Principais Resultados Numéricos (AM1.5G)

| Simulação / Material | Condições | $J_{\text{sc}}$ (mA/cm²) | $V_{\text{oc}}$ (V) | Eficiência ($\eta$) |
| :--- | :--- | :---: | :---: | :---: |
| **Pico S–Q (varrimento)** | $E_g = 1,33$ eV, 300 K, 1 face | — | — | **33,65%** |
| **Silício (Si)** | $E_g = 1,10$ eV, 300 K, 1 face | 44,22 | 0,858 | **32,90%** |
| **Arsenieto de Gálio (GaAs)** | $E_g = 1,42$ eV, 300 K, 1 face | 32,04 | 1,157 | **33,14%** |
| **Validação Rühle (2016)** | $E_g = 1,34$ eV, 25 °C, 2 faces | — | — | **33,14%** *(ref.: 33,16%)* |
| **Silício — Temperatura** | 25 °C → 85 °C ($E_g$ fixo) | 44,22 | 0,859 → 0,805 | **33,00% → 29,96%** |

No balanço energético do Silício sob $P_{\text{in}} = 1000,37$ W/m², **48,6%** da potência incidente fica retida nos pares após termalização, **32,6%** aquece a rede cristalina e **18,8%** atravessa o material sem absorção.

---

## Figuras Geradas (`figuras/`)

| Ficheiro | Descrição |
| :--- | :--- |
| `01_espectro_am15g.png` | Densidade de fluxo de fotões do espetro AM1.5G em função da energia |
| `02_balanco_espectral_si.png` | Repartição espetral no Silício (pares, termalização e transmissão) |
| `03_limite_sq_am15g.png` | Curva limite de Shockley–Queisser sob AM1.5G a 300 K |
| `04_limite_sq_corpo_negro.png` | Curva limite de Shockley–Queisser no modelo de Corpo Negro (5778 K) |
| `05_curva_iv_silicio.png` | Curva característica J–V do Silício com retângulo de máxima potência |
| `06_curva_pv_silicio.png` | Curva de densidade de potência P–V do Silício |
| `07_degradacao_termica_iv.png` | Evolução térmica das curvas J–V do Silício (25 °C a 85 °C) |
| `08_eficiencia_temperatura_si.png` | Variação da eficiência limite do Silício com a temperatura |
| `09_tandem_espectro.png` | Divisão espetral numa célula Tandem Perovskita/Silício |
| `10_tandem_curvas_iv_pv.png` | Curvas J–V e P–V da célula Tandem de 4 terminais |
| `11_concentracao_cpv.png` | Eficiência limite do Silício sob concentração solar (1× a 1000×) |
| `12_perdas_nao_radiativas_ere.png` | Penalização da curva J–V do Silício em função do fator ERE |

---

## Instalação e Execução

1. **Instalar as dependências:**

```bash
pip install -r requirements.txt
```

2. **Executar os cálculos e gerar todas as figuras (`.png`):**

```bash
python figuras.py
```

3. **Executar apenas os cálculos e imprimir o resumo no terminal (sem gerar imagens):**

```bash
python Main.py
```

Para omitir qualquer gráfico durante a geração, basta comentar a linha correspondente na lista `PLANO_FIGURAS` em `figuras.py`.

---

## Referências Bibliográficas

* M. A. Alam and M. R. Khan. *Shockley–Queisser triangle predicts the thermodynamic efficiency limits of arbitrarily complex multijunction bifacial solar cells*. Proc. Natl. Acad. Sci. U.S.A., 116(48): 23966–23971, 2019. DOI: [10.1073/pnas.1910745116](https://doi.org/10.1073/pnas.1910745116).
* ASTM International. *ASTM G173-03(2020): Standard tables for reference solar spectral irradiances: Direct normal and hemispherical on 37° tilted surface*. West Conshohocken, PA, 2020. Dados obtidos em PVEducation, *Standard Solar Spectra*.
* A. De Vos. *Detailed balance limit of the efficiency of tandem solar cells*. J. Phys. D: Appl. Phys., 13(5): 839–846, 1980. DOI: [10.1088/0022-3727/13/5/018](https://doi.org/10.1088/0022-3727/13/5/018).
* S. Rühle. *Tabulated values of the Shockley–Queisser limit for single junction solar cells*. Sol. Energy, 130: 139–147, 2016. DOI: [10.1016/j.solener.2016.02.015](https://doi.org/10.1016/j.solener.2016.02.015).
* W. Shockley and H. J. Queisser. *Detailed balance limit of efficiency of p–n junction solar cells*. J. Appl. Phys., 32(3): 510–519, 1961. DOI: [10.1063/1.1736034](https://doi.org/10.1063/1.1736034).
* H. Terças. *Física do Estado Sólido*, Aulas 4–7. LEFA, Instituto Superior de Engenharia de Lisboa, 2026–2027.