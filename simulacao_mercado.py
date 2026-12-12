import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm

os.makedirs("Gráficos", exist_ok=True)

plt.rcParams.update({
    "axes.titlesize": 14.5,
    "axes.labelsize": 13,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,
    "legend.fontsize": 10.5,
})

# Paleta de cores
base = "#17B0B0"
claro = "#97F2F2"
escuro = "#083F3F"
negro = "#031717"
branco = "#E8FCFC"

print("\nA INICIAR SIMULAÇÃO ...\n")

# ==========================================
# 1. PARÂMETROS GLOBAIS DO MERCADO (VWCE.DE)
# ==========================================
S0 = 171.32                     # Preço inicial do ativo
mu = 0.111338                   # Tendência de crescimento (ano^-1)
sigma = 0.137911                # Volatilidade anualizada à escala T0 = 1 ano
T = 1.0                         # Horizonte temporal (anos)
dias_uteis = 252                # Dias úteis por ano
N_passos = int(dias_uteis * T)  # 252 intervalos exatos (dt = 1/252 ano)
N_pontos = N_passos + 1         # 253 instantes de tempo (t = 0 até t = T)
N_simulacoes = 5000             # Número de cenários a simular

dt = T / N_passos

# Regimes Termodinâmicos (Expoentes de Hurst)
H_sub = 0.25   # Subdifusão (Reversão à Média)
H_norm = 0.50  # Difusão Normal (Browniano Clássico)
H_sup = 0.75   # Superdifusão (Inércia / Persistência)

# ==========================================
# 2. MOTOR DE MONTE CARLO (3 REGIMES - CHOLESKY)
# ==========================================
print(f"[1/13] A processar Motor de Monte Carlo (3 Regimes x {N_simulacoes} trajetórias)...")

rng = np.random.RandomState(42)
Z = rng.standard_normal((N_pontos, N_simulacoes))
Z[0, :] = 0.0

def gerar_universos_fbm(H, S0, mu, sigma, T, N_pontos, Z):
    t = np.linspace(0.0, T, N_pontos)
    t_power = t**(2 * H)
    Cov = 0.5 * (
        t_power[:, np.newaxis]
        + t_power[np.newaxis, :]
        - np.abs(t[:, np.newaxis] - t[np.newaxis, :])**(2 * H)
    )
    Cov += np.eye(N_pontos) * 1e-8  # Estabilidade numérica em t = 0
    L = np.linalg.cholesky(Cov)

    W_H = np.dot(L, Z).T
    t_matrix = t.reshape(1, -1)
    precos = S0 * np.exp(
        mu * t_matrix - 0.5 * (sigma**2) * (t_matrix**(2 * H)) + sigma * W_H
    )
    return t, precos

tempos, precos_sub = gerar_universos_fbm(H_sub, S0, mu, sigma, T, N_pontos, Z)
_, precos_norm = gerar_universos_fbm(H_norm, S0, mu, sigma, T, N_pontos, Z)
_, precos_sup = gerar_universos_fbm(H_sup, S0, mu, sigma, T, N_pontos, Z)

precos = precos_norm
print("      -> Concluído.\n")

# ==========================================
# 3. VISUALIZAÇÃO 1: CENÁRIOS DE MERCADO
# ==========================================
print("[2/13] A gerar Gráfico 1 (Cenários de Mercado)...")
plt.figure(figsize=(10, 6))
plt.plot(tempos, precos[:min(500, N_simulacoes), :].T, lw=1, alpha=0.08, color=base)

plt.xlim(0, T)
preco_medio = np.mean(precos, axis=0)
plt.plot(tempos, preco_medio, lw=2.5, color=escuro, label="Trajetória Média Esperada")

plt.title("Simulação de Monte Carlo: Movimento Browniano Geométrico")
plt.xlabel("Tempo (Anos)")
plt.ylabel("Preço do Ativo")
plt.legend()
plt.grid(alpha=0.3)
plt.savefig("Gráficos/01_trajetorias_mercado.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 4. VISUALIZAÇÃO 2: DISTRIBUIÇÃO LOGNORMAL
# ==========================================
print("[3/13] A gerar Gráfico 2 (Distribuição Lognormal)...")
precos_finais = precos[:, -1]

plt.figure(figsize=(10, 6))
plt.hist(
    precos_finais, bins=60, density=True, alpha=0.6,
    color=base, edgecolor=escuro, label="Simulação Empírica ($N = 5000$)"
)

x = np.linspace(np.min(precos_finais), np.max(precos_finais), 300)
mu_norm = np.log(S0) + (mu - 0.5 * sigma**2) * T
pdf_lognormal = (1 / (x * sigma * np.sqrt(T * 2 * np.pi))) * np.exp(
    -((np.log(x) - mu_norm)**2) / (2 * sigma**2 * T)
)

plt.plot(x, pdf_lognormal, color=negro, lw=2.5, label="Curva Teórica Lognormal")
plt.axvline(S0, color="black", linestyle="--", alpha=0.7, label=f"Preço Inicial ($S_0 = {S0}$)")

plt.title("Validação Estatística: Distribuição dos Preços Finais ($T = 1$ Ano)")
plt.xlabel("Preço Final do Ativo ($S_T$)")
plt.ylabel("Densidade de Probabilidade")
plt.legend()
plt.grid(alpha=0.3)
plt.savefig("Gráficos/02_distribuicao_final.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 5. ANÁLISE DE MICROESTADOS: RETORNOS LOGARÍTMICOS
# ==========================================
print("[4/13] A gerar Gráfico 3 (Termodinâmica e Retornos)...")
retornos_diarios = np.log(precos[:, 1:] / precos[:, :-1])
todos_retornos = retornos_diarios.ravel()

plt.figure(figsize=(10, 6))
plt.hist(
    todos_retornos, bins=100, density=True, alpha=0.6,
    color=base, edgecolor=escuro, label="Retornos Diários Simulados"
)

mu_ret = (mu - 0.5 * sigma**2) * dt
sigma_ret = sigma * np.sqrt(dt)
x_ret = np.linspace(np.min(todos_retornos), np.max(todos_retornos), 300)
pdf_normal = (1 / (sigma_ret * np.sqrt(2 * np.pi))) * np.exp(
    -((x_ret - mu_ret)**2) / (2 * sigma_ret**2)
)

plt.plot(x_ret, pdf_normal, color=negro, lw=2.5, label="Curva Teórica Normal (Gaussiana)")

plt.title("Termodinâmica do Mercado: Distribuição de Retornos Diários")
plt.xlabel("Retorno Logarítmico Diário ($\\Delta x$)")
plt.ylabel("Densidade de Probabilidade")
plt.legend()
plt.grid(alpha=0.3)
plt.savefig("Gráficos/03_distribuicao_retornos.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 6. ANÁLISE DE RISCO: MAXIMUM DRAWDOWN (3 REGIMES)
# ==========================================
print("[5/13] A gerar Gráfico 4 (Maximum Drawdown Comparativo)...")
def calcular_drawdowns(matriz):
    picos = np.maximum.accumulate(matriz, axis=1)
    dds = (matriz - picos) / picos
    return np.min(dds, axis=1) * 100

dd_sub = calcular_drawdowns(precos_sub)
dd_norm = calcular_drawdowns(precos_norm)
dd_sup = calcular_drawdowns(precos_sup)

plt.figure(figsize=(10, 6))
plt.hist(dd_sub, bins=50, density=True, histtype="step", lw=2.5, color=claro,
         label=f"Subdifusão (Méd: {np.mean(dd_sub):.1f}%)")
plt.hist(dd_norm, bins=50, density=True, histtype="step", lw=2.5, color=base,
         label=f"Normal (Méd: {np.mean(dd_norm):.1f}%)")
plt.hist(dd_sup, bins=50, density=True, histtype="step", lw=2.5, color=escuro,
         label=f"Superdifusão (Méd: {np.mean(dd_sup):.1f}%)")

plt.title("Impacto da Memória no Risco: Distribuição dos Drawdowns Máximos")
plt.xlabel("Drawdown Máximo (%)")
plt.ylabel("Densidade")
plt.legend(loc="upper left")
plt.grid(alpha=0.3)
plt.savefig("Gráficos/04_drawdowns_maximos.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 7. A CURVA DO TEMPO: 0 DIAS vs 20 ANOS
# ==========================================
print("[6/13] A gerar Gráfico 5 (Probabilidade no Tempo)...")
T_dias = np.arange(0, 20 * 252 + 1)
T_anos = T_dias / 252.0

drift_efetivo_signed = mu - 0.5 * sigma**2
probabilidades_tempo = norm.cdf((drift_efetivo_signed * np.sqrt(T_anos)) / sigma) * 100

plt.figure(figsize=(10, 6))
plt.plot(T_anos, probabilidades_tempo, color="teal", lw=2.5,
         label="Probabilidade Teórica de Lucro $P(S_T > S_0)$")
plt.axhline(50, color="black", linestyle="--", alpha=0.7, label="Ruído Estocástico (50%)")

milestones = {
    "1 Dia": 1, "1 Semana": 5, "1 Mês": 21,
    "1 Ano": 252, "10 Anos": 252 * 10, "20 Anos": 252 * 20
}
cores_milestones = [branco, claro, base, "#108888", "#054243", negro]

for (label, dias), cor in zip(milestones.items(), cores_milestones):
    idx = min(dias, len(T_anos) - 1)
    prob = probabilidades_tempo[idx]
    tempo = T_anos[idx]
    plt.scatter(tempo, prob, color=cor, s=30, zorder=5, edgecolor=negro, lw=0.6,
                label=f"{label}: {prob:.1f}%")

plt.xlim(-0.8, 20.8)
plt.ylim(bottom=48, top=102)
plt.title("Probabilidade de Lucro vs. Horizonte Temporal (Difusão Normal)")
plt.xlabel("Horizonte Temporal $T$ (Anos)")
plt.ylabel("Probabilidade de Lucro (%)")
plt.legend(loc="lower right")
plt.grid(alpha=0.3)
plt.savefig("Gráficos/05_probabilidade_lucro_tempo.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 8. COMPETIÇÃO SINAL VS RUÍDO (3 REGIMES)
# ==========================================
print("[7/13] A gerar Gráfico 6 (Sinal vs Ruído nos 3 Regimes)...")
minutos_por_ano = 252 * 6.5 * 60
t_minutos = np.logspace(0, np.log10(10 * minutos_por_ano), 500)
t_anos_array = t_minutos / minutos_por_ano

drift_efetivo = np.abs(mu - 0.5 * sigma**2)
magnitude_sinal = drift_efetivo * t_anos_array

ruido_sub = sigma * (t_anos_array**H_sub)
ruido_norm = sigma * (t_anos_array**H_norm)
ruido_sup = sigma * (t_anos_array**H_sup)

plt.figure(figsize=(10, 6))
plt.plot(t_anos_array, magnitude_sinal, color=negro, lw=2.5,
         label=r"Sinal Advectivo ($a\,t$)")
plt.plot(t_anos_array, ruido_sub, color=claro, lw=2.5, linestyle="--",
         label=r"Ruído Subdifusivo ($\sigma (t/T_0)^{0.25}$)")
plt.plot(t_anos_array, ruido_norm, color=base, lw=2.5, linestyle="--",
         label=r"Ruído Normal ($\sigma (t/T_0)^{0.50}$)")
plt.plot(t_anos_array, ruido_sup, color=escuro, lw=2.5, linestyle="--",
         label=r"Ruído Superdifusivo ($\sigma (t/T_0)^{0.75}$)")

plt.xscale("log")
plt.yscale("log")
plt.xlim(left=t_anos_array[0] * 0.5, right=t_anos_array[-1] * 1.5)

desvios_x = [0.75, 1.15, 1.15]
alturas_y = [0.10, 0.10, 0.10]
t_criticos = {}

for H, cor, nome, dev_x, alt_y in zip(
    [H_sub, H_norm, H_sup], [claro, base, escuro],
    ["Sub", "Norm", "Sup"], desvios_x, alturas_y
):
    t_critico = (sigma / drift_efetivo)**(1.0 / (1.0 - H))
    t_criticos[nome] = t_critico
    mag_critica = drift_efetivo * t_critico

    plt.scatter(t_critico, mag_critica, color=cor, s=35, edgecolor="darkslategray", zorder=5)
    plt.axvline(t_critico, color=cor, linestyle=":", alpha=0.85)
    plt.text(
        t_critico * dev_x, mag_critica * alt_y,
        f"$t^*$ {nome}: {t_critico:.1f} anos",
        color=escuro if nome == "Sub" else cor,
        weight="bold", rotation=90, va="top", fontsize=9.5
    )

plt.title("Competição Sinal vs. Ruído e Tempos Críticos ($t^*$)")
plt.xlabel("Horizonte Temporal (Anos — Escala Logarítmica)")
plt.ylabel("Magnitude no Espaço Logarítmico")
plt.legend(loc="upper left")
plt.grid(alpha=0.2, which="both")
plt.savefig("Gráficos/06_sinal_vs_ruido.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 9. TRAJETÓRIA COMPARATIVA (MESMA PARTÍCULA)
# ==========================================
print("[8/13] A gerar Gráfico 7 (Trajetória de Partícula Única)...")
plt.figure(figsize=(10, 6))
plt.plot(tempos, precos_sub[0, :], color=claro, lw=2.5, label="Subdifusão ($H=0.25$): Reversão / Mola")
plt.plot(tempos, precos_norm[0, :], color=base, lw=2.0, alpha=0.85, linestyle="--", label="Normal ($H=0.50$): Difusão Padrão")
plt.plot(tempos, precos_sup[0, :], color=escuro, lw=2.5, linestyle=":", label="Superdifusão ($H=0.75$): Inércia / Tendência")

plt.xlim(0, T)
plt.title("Dinâmica Fora do Equilíbrio: Mesma Partícula em 3 Regimes")
plt.xlabel("Tempo (Anos)")
plt.ylabel("Preço do Ativo ($S_t$)")
plt.legend(loc="upper left")
plt.grid(alpha=0.3)
plt.savefig("Gráficos/07_difusao_fracionaria.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 10. FUGA DE KRAMERS: TEMPOS DE PRIMEIRA PASSAGEM
# ==========================================
print("[9/13] A gerar Gráfico 8 (Fuga de Kramers)...")
limite_sup = S0 * 1.30  # +30% (Escape Superior)
limite_inf = S0 * 0.80  # -20% (Escape Inferior / Ruína)

def analisar_primeiras_colisoes(matriz_precos, tempos_array):
    colisoes = (matriz_precos >= limite_sup) | (matriz_precos <= limite_inf)
    colidiu = np.any(colisoes, axis=1)
    indices_fuga = np.argmax(colisoes, axis=1)
    indices_colisoes = np.flatnonzero(colidiu)

    tempos_fuga = tempos_array[indices_fuga[colidiu]]
    precos_fuga = matriz_precos[indices_colisoes, indices_fuga[colidiu]]
    taxa_lucro = np.count_nonzero(precos_fuga >= limite_sup) / len(matriz_precos) * 100
    taxa_ruina = np.count_nonzero(precos_fuga <= limite_inf) / len(matriz_precos) * 100
    taxa_sobrevivencia = 100.0 - (taxa_lucro + taxa_ruina)
    return tempos_fuga, taxa_sobrevivencia, taxa_lucro, taxa_ruina

fuga_sub, surv_sub, l_sub, r_sub = analisar_primeiras_colisoes(precos_sub, tempos)
fuga_norm, surv_norm, l_norm, r_norm = analisar_primeiras_colisoes(precos_norm, tempos)
fuga_sup, surv_sup, l_sup, r_sup = analisar_primeiras_colisoes(precos_sup, tempos)

plt.figure(figsize=(10, 6))
plt.hist(fuga_sub, bins=50, density=True, histtype="step", lw=2.5, color=claro,
         label=f"Subdifusão (Presas no poço: {surv_sub:.1f}%)")
plt.hist(fuga_norm, bins=50, density=True, histtype="step", lw=2.5, color=base,
         label=f"Normal (Presas no poço: {surv_norm:.1f}%)")
plt.hist(fuga_sup, bins=50, density=True, histtype="step", lw=2.5, color=escuro,
         label=f"Superdifusão (Presas no poço: {surv_sup:.1f}%)")

plt.axvline(np.mean(fuga_sub), color=claro, linestyle=":", lw=1.8)
plt.axvline(np.mean(fuga_norm), color=base, linestyle=":", lw=1.8)
plt.axvline(np.mean(fuga_sup), color=escuro, linestyle=":", lw=1.8)

plt.title("Problema de Fuga de Kramers: Tempos de Primeira Passagem")
plt.xlabel("Tempo Estocástico de Fuga (Anos)")
plt.ylabel("Densidade de Colisões")
plt.legend(loc="upper left")
plt.grid(alpha=0.3)
plt.xlim(0, T)
plt.savefig("Gráficos/08_fuga_kramers.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 11. DESTINO DAS PARTÍCULAS (PROFIT VS LOSS)
# ==========================================
print("[10/13] A gerar Gráfico 9 (Destino Termodinâmico)...")
plt.figure(figsize=(10, 6))

regimes = ["Subdifusão\n($H = 0.25$)", "Difusão Normal\n($H = 0.50$)", "Superdifusão\n($H = 0.75$)"]
lucros = [l_sub, l_norm, l_sup]
ruinas = [r_sub, r_norm, r_sup]
sobrev = [surv_sub, surv_norm, surv_sup]
largura = 0.52

plt.bar(regimes, lucros, largura, label="Escape Superior (+30%)", color=escuro, edgecolor=negro)
plt.bar(regimes, ruinas, largura, bottom=lucros, label="Escape Inferior (-20%)", color=base, edgecolor=negro)
plt.bar(regimes, sobrev, largura, bottom=np.array(lucros) + np.array(ruinas),
        label="Sobrevivência (Presas no Poço)", color=branco, edgecolor=negro)

for i in range(3):
    if lucros[i] > 0.5:
        plt.text(i, lucros[i] / 2, f"{lucros[i]:.1f}%", ha="center", va="center", color=branco, weight="bold")
    if ruinas[i] >= 5:
        plt.text(i, lucros[i] + ruinas[i] / 2, f"{ruinas[i]:.1f}%", ha="center", va="center", color=negro, weight="bold")
    elif ruinas[i] > 0:
        plt.annotate(
            f"{ruinas[i]:.1f}%",
            xy=(i + 0.18, lucros[i] + ruinas[i] / 2),
            xytext=(i + 0.18, lucros[i] + ruinas[i] + 2.0),
            ha="center", va="bottom", color=negro, weight="bold",
            arrowprops=dict(arrowstyle="-", color=negro, lw=1)
        )
    if sobrev[i] > 0.5:
        plt.text(i, lucros[i] + ruinas[i] + sobrev[i] / 2, f"{sobrev[i]:.1f}%",
                 ha="center", va="center", color=negro, weight="bold")

plt.title(f"Assimetria de Fuga: Destino Termodinâmico do Ensemble ($T = {T:.0f}$ Ano)")
plt.ylabel("Percentagem do Ensemble (%)")
plt.ylim(0, 105)
plt.legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
plt.grid(alpha=0.2, axis="y")
plt.savefig("Gráficos/09_destino_particulas.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 12. DESLOCAMENTO QUADRÁTICO MÉDIO (MSD)
# ==========================================
print("[11/13] A gerar Gráfico 10 (Deslocamento Quadrático Médio)...")
# Remoção exata da deriva determinística de cada regime (Eq. 2)
X_sub  = np.log(precos_sub  / S0) - (mu * tempos - 0.5 * sigma**2 * tempos**(2 * H_sub))
X_norm = np.log(precos_norm / S0) - (mu * tempos - 0.5 * sigma**2 * tempos**(2 * H_norm))
X_sup  = np.log(precos_sup  / S0) - (mu * tempos - 0.5 * sigma**2 * tempos**(2 * H_sup))

msd_sub = np.var(X_sub, axis=0)
msd_norm = np.var(X_norm, axis=0)
msd_sup = np.var(X_sup, axis=0)

t_msd = tempos[1:]
slope_sub, _ = np.polyfit(np.log(t_msd), np.log(msd_sub[1:]), 1)
slope_norm, _ = np.polyfit(np.log(t_msd), np.log(msd_norm[1:]), 1)
slope_sup, _ = np.polyfit(np.log(t_msd), np.log(msd_sup[1:]), 1)

plt.figure(figsize=(10, 6))
plt.plot(t_msd, msd_sub[1:], color=claro, lw=2.5,
         label=rf"Subdifusão (Empírico $t^{{{slope_sub:.3f}}}$ | Teórico $t^{{0.50}}$)")
plt.plot(t_msd, msd_norm[1:], color=base, lw=2.5,
         label=rf"Difusão Normal (Empírico $t^{{{slope_norm:.3f}}}$ | Teórico $t^{{1.00}}$)")
plt.plot(t_msd, msd_sup[1:], color=escuro, lw=2.5,
         label=rf"Superdifusão (Empírico $t^{{{slope_sup:.3f}}}$ | Teórico $t^{{1.50}}$)")

plt.xscale("log")
plt.yscale("log")
plt.title("Dispersão Espacial: Deslocamento Quadrático Médio (MSD)")
plt.xlabel("Tempo (Anos — Escala Logarítmica)")
plt.ylabel(r"Variância Estocástica $\langle x^2(t) \rangle$")
plt.legend(loc="upper left")
plt.grid(alpha=0.3, which="both")
plt.savefig("Gráficos/10_deslocamento_quadratico_medio.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 13. AUTOCORRELAÇÃO DOS INCREMENTOS (fGn, LAG-1)
# ==========================================
print("[12/13] A gerar Gráfico 11 (Autocorrelação Lag-1)...")
def calcular_autocorrelacao_lag1(X_detrend):
    dX = np.diff(X_detrend, axis=1)
    return np.corrcoef(dX[:, :-1].ravel(), dX[:, 1:].ravel())[0, 1]

corr_sub  = calcular_autocorrelacao_lag1(X_sub)
corr_norm = calcular_autocorrelacao_lag1(X_norm)
corr_sup  = calcular_autocorrelacao_lag1(X_sup)
rho_teo = [2**(2 * H - 1) - 1 for H in (H_sub, H_norm, H_sup)]

plt.figure(figsize=(10, 6))
x_pos = np.arange(3)
barras = plt.bar(
    x_pos, [corr_sub, corr_norm, corr_sup],
    color=[claro, base, escuro], edgecolor=negro, width=0.48,
    label="Simulação (Ensemble)"
)
plt.scatter(
    x_pos, rho_teo, color="crimson", marker="D", s=65, zorder=6,
    label=r"Valor Teórico $\rho_H(1) = 2^{2H-1} - 1$"
)

plt.axhline(0, color=negro, lw=1)
plt.xticks(x_pos, ["Subdifusão\n($H = 0.25$)", "Difusão Normal\n($H = 0.50$)", "Superdifusão\n($H = 0.75$)"])

for bar in barras:
    yval = bar.get_height()
    offset = 0.035 if yval >= 0 else -0.045
    plt.text(bar.get_x() + bar.get_width() / 2, yval + offset,
             f"{yval:+.3f}", ha="center", va="center", weight="bold", color=negro)

plt.title("Memória Microscópica: Autocorrelação de Incrementos (Lag-1)")
plt.ylabel("Coeficiente de Autocorrelação (Pearson)")
plt.ylim(-0.48, 0.55)
plt.legend(loc="upper left")
plt.grid(alpha=0.2, axis="y")
plt.savefig("Gráficos/11_autocorrelacao_microestados.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 14. ENTROPIA DIFERENCIAL DE SHANNON (GRELHA FIXA)
# ==========================================
print("[13/13] A gerar Gráfico 12 (Entropia Diferencial de Shannon)...")
edges_fixos = np.linspace(80, 340, 131)  # intervalos fixos de largura 2

def entropia_temporal(matriz_precos):
    entropias = []
    passos = range(0, matriz_precos.shape[1], 4)
    for t_idx in passos:
        counts, _ = np.histogram(matriz_precos[:, t_idx], bins=edges_fixos)
        probs = counts[counts > 0] / counts.sum()
        entropias.append(-np.sum(probs * np.log2(probs)))
    return tempos[list(passos)], np.array(entropias)

t_ent, ent_sub = entropia_temporal(precos_sub)
_, ent_norm = entropia_temporal(precos_norm)
_, ent_sup = entropia_temporal(precos_sup)

# Curvas teóricas Gaussianas: h(t) = 0.5 * log2(2 * pi * e * sigma^2 * t^(2H))
h_teo_sub = 0.5 * np.log2(2 * np.pi * np.e * (sigma**2) * (t_ent**(2 * H_sub)))
h_teo_norm = 0.5 * np.log2(2 * np.pi * np.e * (sigma**2) * (t_ent**(2 * H_norm)))
h_teo_sup = 0.5 * np.log2(2 * np.pi * np.e * (sigma**2) * (t_ent**(2 * H_sup)))

plt.figure(figsize=(10, 6))
plt.plot(t_ent, ent_sub, color=claro, lw=2.5, label="Subdifusão ($H=0.25$, Simulação)")
plt.plot(t_ent, h_teo_sub, color=claro, lw=1.4, linestyle="--", alpha=0.9, label="Teórico ($H=0.25$)")

plt.plot(t_ent, ent_norm, color=base, lw=2.5, label="Difusão Normal ($H=0.50$, Simulação)")
plt.plot(t_ent, h_teo_norm, color=base, lw=1.4, linestyle="--", alpha=0.9, label="Teórico ($H=0.50$)")

plt.plot(t_ent, ent_sup, color=escuro, lw=2.5, label="Superdifusão ($H=0.75$, Simulação)")
plt.plot(t_ent, h_teo_sup, color=escuro, lw=1.4, linestyle="--", alpha=0.9, label="Teórico ($H=0.75$)")

plt.title("A Seta do Tempo: Entropia Diferencial de Shannon no Ensemble")
plt.xlabel("Tempo (Anos)")
plt.ylabel("Entropia Diferencial $h(t)$ (Bits)")
plt.legend(loc="lower right", ncol=2, fontsize=9)
plt.grid(alpha=0.3)
plt.xlim(0, T)
plt.savefig("Gráficos/12_entropia_shannon.png", dpi=300, bbox_inches="tight")
plt.close()

# ==========================================
# 15. RESUMO NUMÉRICO NO TERMINAL
# ==========================================
print("=" * 72)
print("RESUMO QUANTITATIVO DOS RESULTADOS (VALIDAÇÃO PARA O RELATÓRIO)")
print("=" * 72)
print(f"Lognormal (H=0.50, T=1): Média emp={np.mean(precos_finais):.2f} "
      f"(teo={S0*np.exp(mu*T):.2f}) | Std emp={np.std(precos_finais):.2f} "
      f"(teo={S0*np.exp(mu*T)*np.sqrt(np.exp(sigma**2*T)-1):.2f})")
print(f"Sub  (H=0.25): vol_d={sigma*dt**H_sub*100:.2f}%, MSD={slope_sub:.4f}, "
      f"rho1={corr_sub:+.3f}, t*={t_criticos['Sub']:.2f}a, "
      f"Kramers(+30/-20/Presas)={l_sub:.1f}%/{r_sub:.1f}%/{surv_sub:.1f}%, "
      f"t_fuga={np.mean(fuga_sub):.3f}a, DD={np.mean(dd_sub):.1f}%")
print(f"Norm (H=0.50): vol_d={sigma*dt**H_norm*100:.2f}%, MSD={slope_norm:.4f}, "
      f"rho1={corr_norm:+.3f}, t*={t_criticos['Norm']:.2f}a, "
      f"Kramers(+30/-20/Presas)={l_norm:.1f}%/{r_norm:.1f}%/{surv_norm:.1f}%, "
      f"t_fuga={np.mean(fuga_norm):.3f}a, DD={np.mean(dd_norm):.1f}%")
print(f"Sup  (H=0.75): vol_d={sigma*dt**H_sup*100:.2f}%, MSD={slope_sup:.4f}, "
      f"rho1={corr_sup:+.3f}, t*={t_criticos['Sup']:.2f}a, "
      f"Kramers(+30/-20/Presas)={l_sup:.1f}%/{r_sup:.1f}%/{surv_sup:.1f}%, "
      f"t_fuga={np.mean(fuga_sup):.3f}a, DD={np.mean(dd_sup):.1f}%")
print(f"Entropia diferencial em t=1.0 ano: Sub={ent_sub[-1]:.2f}, "
      f"Norm={ent_norm[-1]:.2f}, Sup={ent_sup[-1]:.2f} bits "
      f"(Teórico={h_teo_norm[-1]:.2f} bits)")
print("=" * 72)
print("Simulação Concluída.")