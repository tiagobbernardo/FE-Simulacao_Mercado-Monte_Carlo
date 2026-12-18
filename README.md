# Simulação de Mercados: Difusão Anómala, Fuga de Kramers e Entropia de Shannon

**Instituto Superior de Engenharia de Lisboa (ISEL)**  
**Licenciatura em Engenharia Física Aplicada (LEFA)**  
**Física Estatística — 2.º Trabalho**  
*Autores:* Tiago Bernardo (53117) & Gabriel Marques (53087)  
*Docente:* Prof. Doutor Pedro Patrício  

---

## 1. Visão Geral do Projeto

Este projeto aplica conceitos da Física Estatística à modelação estocástica de mercados financeiros. Partindo do movimento browniano clássico sem memória estudado na unidade curricular (Capítulo 9), generaliza-se a dinâmica para o **Movimento Browniano Fracionário (fBM)** através de um motor de simulação de Monte Carlo ($N = 5\,000$ trajetórias) com fatorização exata de Cholesky.

Os parâmetros do modelo são calibrados a partir de dados reais do ETF `VWCE.DE` (amostra histórica de 5 anos obtida a 31 de outubro de 2026 via `yfinance`). Comparando diretamente três regimes difusivos definidos pelo expoente de Hurst ($H \in \{0.25, 0.50, 0.75\}$) sob a condição de **igual variância anual**, avalia-se o impacto da memória temporal em quatro observáveis físicos:
- Rugosidade e amplitude intra-anual das trajetórias;
- **Deslocamento Quadrático Médio (MSD)** e autocorrelação *lag-1* dos incrementos;
- **Problema de Fuga de Kramers** face a fronteiras absorventes assimétricas ($+30\% / -20\%$);
- **Seta do Tempo** medida pela evolução monotónica da **Entropia de Shannon**.

---

## 2. Fundamentação Teórica e Formulação Matemática

### 2.1. Equação de Langevin Adaptada e Movimento Browniano Fracionário
Em analogia com a equação de Langevin para o movimento browniano, a modelação de ativos financeiros recorre a ruído multiplicativo. No caso clássico sem memória ($H = 0.50$), esta adaptação conduz ao Movimento Browniano Geométrico (GBM), formulado na convenção de Itô por Peters & Klein (2013):

$$dS_t = \mu S_t\,dt + \sigma S_t\,dW_t$$

A solução exata, $S_t = S_0 \exp[(\mu - \frac{1}{2}\sigma^2)t + \sigma W_t]$, exibe uma correção negativa $-\frac{1}{2}\sigma^2 t$ na evolução logarítmica que separa a taxa de crescimento média do *ensemble* ($\mu$, com $\langle S_t \rangle = S_0 e^{\mu t}$) da taxa temporal típica de uma realização individual ($\mu - \frac{1}{2}\sigma^2$).

Para incorporar memória temporal, substitui-se o processo de Wiener clássico $W_t$ pelo Movimento Browniano Fracionário $W_t^H$ (processo gaussiano centrado de variância $\langle (W_t^H)^2 \rangle = t^{2H}$). Impondo a preservação da mesma média do *ensemble* ($\langle S_t \rangle = S_0 e^{\mu t}$) nos três regimes, obtém-se a generalização exponencial:

$$S_t = S_0 \exp\left(\mu t - \frac{1}{2}\sigma^2 t^{2H} + \sigma W_t^H\right)$$

onde:
- $\mu$: **coeficiente de advecção (*drift*)**, em $\text{ano}^{-1}$, correspondente à tendência média do sistema;
- $\sigma$: **volatilidade anualizada**, análoga à amplitude térmica do banho;
- $W_t^H$: processo de Wiener fracionário governado pelo **expoente de Hurst** ($H \in \,]0, 1[$).

Os microestados elementares definem-se pelos retornos logarítmicos entre passos sucessivos:

$$\Delta x_t = \ln\left(\frac{S_{t+\Delta t}}{S_t}\right)$$

### 2.2. Estrutura de Covariância e Fatorização de Cholesky
A estrutura de memória de $W_t^H$ é totalmente determinada pela sua função de covariância:

$$\langle W_t^H W_s^H \rangle = \frac{1}{2}\left(t^{2H} + s^{2H} - \vert{}t - s\vert{}^{2H}\right)$$

Para gerar trajetórias com a covariância exata ao longo dos $252$ passos diários ($253$ instantes temporais), constrói-se a matriz de covariância $\boldsymbol{\Sigma} \in \mathbb{R}^{253 \times 253}$ (regularizada com $+10^{-8}\mathbf{I}$ na diagonal para evitar a singularidade em $t = 0$) e aplica-se a fatorização de Cholesky:

$$\boldsymbol{\Sigma} = \mathbf{L}\mathbf{L}^\top, \qquad \mathbf{W}^H = \mathbf{L}\mathbf{Z}$$

O fator triangular $\mathbf{L}$ é calculado uma única vez por regime e multiplicado em bloco pela mesma matriz $\mathbf{Z} \in \mathbb{R}^{253 \times 5\,000}$ de choques gaussianos padrão independentes, permitindo comparar exatamente a mesma sequência de choques nos três regimes.

---

## 3. Regimes Difusivos e Memória

O expoente de Hurst $H$ controla a autocorrelação teórica a um passo (*lag-1*) dos incrementos do ruído gaussiano fracionário (fGN), dada por $\rho_H(1) = 2^{2H-1} - 1$. Como os três regimes partilham a mesma variância em $T = 1.0\text{ ano}$, o desvio-padrão de um passo diário escala como $\sigma\,\Delta t^H$:

| Regime Difusivo | Expoente de Hurst ($H$) | $\rho_H(1)$ Teórico | Volatilidade Diária ($\sigma\,\Delta t^H$) | Analogia e Comportamento Dinâmico |
| :--- | :---: | :---: | :---: | :--- |
| **Subdifusão** | $0.25$ | $-0.293$ | $3.46\%$ ($4\times$) | **«Mola»:** autocorrelação negativa com reversão elástica após cada choque e oscilações diárias intensas. |
| **Difusão Normal** | $0.50$ | $0.000$ | $0.87\%$ | **«Sem Memória»:** passeio aleatório clássico de Markov (Capítulo 9), com incrementos independentes e $\text{MSD} \propto t$. |
| **Superdifusão** | $0.75$ | $+0.414$ | $0.22\%$ | **«Inércia»:** autocorrelação positiva com persistência direcional e trajetórias suaves. |

---

## 4. Resultados Numéricos e Análise Física

As simulações foram executadas para $N = 5\,000$ trajetórias ao longo de $T = 1.0\text{ ano}$ ($252$ passos diários, $\Delta t = 1/252\text{ ano}$).

### Resumo Quantitativo

| Regime ($H$) | Vol. diária | Declive MSD | $\rho_H(1)$ | Fuga $+30\% / -20\%$ | Presas no poço | Entropia (Dia $1 \to 1$ ano) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Subdifusão ($0.25$)** | $3.46\%$ | $0.501$ | $-0.293$ | $34.9\% \;/\; 12.1\%$ | $52.9\%$ | $3.63 \to 5.73\text{ bits}$ |
| **Normal ($0.50$)** | $0.87\%$ | $1.001$ | $0.000$ | $17.9\% \;/\; 2.6\%$ | $79.5\%$ | $1.72 \to 5.73\text{ bits}$ |
| **Superdifusão ($0.75$)** | $0.22\%$ | $1.497$ | $+0.414$ | $12.4\% \;/\; 1.1\%$ | $86.4\%$ | $0.30 \to 5.73\text{ bits}$ |

### 4.1. Deslocamento Quadrático Médio (MSD) e Autocorrelação
Removendo a componente determinística, a variância estocástica do *ensemble* confirma em escala log-log a lei de potência $\text{MSD}(t) = \langle x^2(t) \rangle \propto t^{2H}$: declives empíricos de **$0.501$** (teórico $0.50$), **$1.001$** (teórico $1.00$) e **$1.497$** (teórico $1.50$), convergindo todos para a mesma dispersão em $t = 1\text{ ano}$. A autocorrelação *lag-1* dos incrementos reproduz exatamente os valores teóricos: **$-0.293$**, **$0.000$** e **$+0.414$**.

### 4.2. Problema de Fuga de Kramers e Paradoxo do Atrito
Impondo fronteiras absorventes assimétricas em $+30\%$ (lucro) e $-20\%$ (perda) em torno de $S_0$, evidencia-se o **Paradoxo do Atrito**: para atingir a mesma dispersão anual apesar da reversão à média, a subdifusão exige choques diários $4\times$ mais intensos do que na difusão normal. Como consequência:
- A sobrevivência no poço cai para **$52.9\%$** na subdifusão (face a **$79.5\%$** no caso normal e **$86.4\%$** na superdifusão);
- A fuga pela barreira de perda ($-20\%$) atinge **$12.1\%$** na subdifusão — quase cinco vezes mais do que na difusão normal (**$2.6\%$**) e onze vezes mais do que na superdifusão (**$1.1\%$**);
- O rácio ganho/perda degrada-se de cerca de $11:1$ na superdifusão para menos de $3:1$ na subdifusão.

### 4.3. A Seta do Tempo e Entropia de Shannon
Aplicando a definição discreta de entropia em *bits* sobre intervalos espaciais fixos de largura constante ($\Delta S = 2$ unidades, entre $80$ e $340$):

$$H(t) = -\sum_i p_i(t)\log_2 p_i(t)$$

verifica-se o aumento monotónico da incerteza sobre o preço $S_t$ a partir do estado inicial localizado $S(0) = S_0$ ($H(0) = 0\text{ bits}$, em analogia com a difusão de uma gota de tinta). A subdifusão espalha o *ensemble* muito mais rapidamente nos primeiros dias (**$3.63\text{ bits}$** no dia 1, face a **$1.72\text{ bits}$** no caso normal e **$0.30\text{ bits}$** na superdifusão), mas os três regimes convergem em $T = 1.0\text{ ano}$ para **$5.73\text{ bits}$**, em consonância com a igualdade de variância anual.

---

## 5. Parâmetros Calibrados

| Parâmetro | Significado Físico / Estatístico | Valor |
| :---: | :--- | :---: |
| Ativo | Referência empírica (amostra de 5 anos até 31/10/2026 via `yfinance`) | `VWCE.DE` |
| $S_0$ | Preço inicial do ativo | $171.32$ |
| $\mu$ | Coeficiente de advecção (*drift* anualizado) | $0.111\text{ ano}^{-1}$ ($11.1\%/\text{ano}$) |
| $\sigma$ | Volatilidade anualizada (agitação térmica) | $0.138$ ($13.8\%/\text{ano}$) |
| $H$ | Expoente de Hurst | $0.25 \mid 0.50 \mid 0.75$ |
| $T$ | Horizonte temporal de simulação | $1.0\text{ ano}$ |
| $\Delta t$ | Passo temporal ($252$ dias úteis) | $1/252\text{ ano}$ |
| $N$ | Dimensão do *ensemble* de Monte Carlo | $5\,000\text{ trajetórias}$ |

---

## 6. Visualizações Científicas Geradas

O script `simulacao_mercado.py` exporta 12 figuras a 300 DPI para o diretório `Gráficos/`. As seis figuras assinaladas a **negrito** integram o relatório final e a apresentação:

1. **`Gráficos/01_trajetorias_mercado.png`** *(Fig. 1)*: Simulação base de Monte Carlo no regime normal ($H = 0.50$) — primeiras $500$ trajetórias (de $5\,000$) e trajetória média do *ensemble*.
2. `Gráficos/02_distribuicao_final.png`: Distribuição terminal de preços confrontada com a densidade lognormal teórica.
3. `Gráficos/03_distribuicao_retornos.png`: Densidade de probabilidade dos retornos logarítmicos diários e ajuste gaussiano.
4. `Gráficos/04_drawdowns_maximos.png`: Distribuição comparativa dos desvios máximos (*Maximum Drawdown*) nos três regimes.
5. `Gráficos/05_probabilidade_lucro_tempo.png`: Evolução temporal da probabilidade de retorno líquido positivo $P(S_t > S_0)$.
6. `Gráficos/06_sinal_vs_ruido.png`: Razão sinal-ruído e tempo crítico de transição entre difusão e deriva.
7. **`Gráficos/07_difusao_fracionaria.png`** *(Fig. 2)*: A mesma partícula submetida aos mesmos choques térmicos nos três regimes difusivos.
8. **`Gráficos/08_fuga_kramers.png`** *(Fig. 5)*: Histograma dos tempos de primeira passagem para as fronteiras absorventes ($+30\% / -20\%$) e tempos médios de fuga.
9. `Gráficos/09_destino_particulas.png`: Destino final das trajetórias no poço de potencial (fugas superior/inferior e permanência).
10. **`Gráficos/10_deslocamento_quadratico_medio.png`** *(Fig. 3)*: Deslocamento Quadrático Médio em escala log-log confirmando $\text{MSD} \propto t^{2H}$.
11. **`Gráficos/11_autocorrelacao_microestados.png`** *(Fig. 4)*: Autocorrelação *lag-1* dos incrementos simulados em concordância com $\rho_H(1) = 2^{2H-1} - 1$.
12. **`Gráficos/12_entropia_shannon.png`** *(Fig. 6)*: Evolução monotónica da Entropia de Shannon do *ensemble* em *bits* (intervalos fixos $\Delta S = 2$).

---

## 7. Estrutura do Repositório e Reprodução

```text
.
├── parameters.py            # Extração e calibração dos parâmetros a partir de VWCE.DE (yfinance)
├── simulacao_mercado.py     # Motor Monte Carlo, fatorização de Cholesky e exportação dos 12 gráficos
├── README.md                # Documentação técnica e científica do projeto
├── Gráficos/                # 12 figuras geradas a 300 DPI
│   ├── 01_trajetorias_mercado.png
│   └── ...
└── Relatório/               # Documentação académica em LaTeX (XeLaTeX)
    ├── ISELlogo.png         # Emblema institucional
    ├── relatorio.tex        # Código-fonte do relatório
    ├── relatorio.pdf        # Relatório final compilado
    ├── Apresentacao.tex     # Código-fonte da apresentação (Beamer 16:9)
    └── Apresentacao.pdf     # Apresentação final compilada (10 slides)