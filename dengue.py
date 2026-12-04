"""Modelo compartimental hospedeiro-vetor (SEIR-SEI) para dengue.

Humanos: S_h -> E_h -> I_h -> R_h      Mosquitos (Aedes aegypti): S_v -> E_v -> I_v

Uso:  python dengue.py   (roda o autoteste, as simulações e grava figuras/ e resultados.json)
"""
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

# Parâmetros (taxas em 1/dia). Valores ilustrativos, dentro das faixas da literatura (ver Tabela 1 do artigo).
P = dict(
    N=1.5e6,            # população humana (ordem de grandeza do Recife)
    mu_h=1 / (70 * 365),  # natalidade = mortalidade humana (expectativa de vida de 70 anos)
    b=0.5,              # picadas por mosquito por dia
    beta_h=0.4,         # prob. de transmissão mosquito -> humano por picada
    beta_v=0.6,         # prob. de transmissão humano -> mosquito por picada
    sigma_h=1 / 5.5,    # 1 / incubação intrínseca (humano)
    gamma=1 / 5,        # 1 / período infeccioso humano
    sigma_v=1 / 10,     # 1 / incubação extrínseca (mosquito)
    mu_v=1 / 14,        # mortalidade do mosquito (vida média de 14 dias)
    m=1.0,              # mosquitos fêmeas por pessoa
)
HORIZONTE = 3650  # dias simulados; "taxa de ataque final" = incidência acumulada em 10 anos
JANELA = 730      # dias mostrados nas séries temporais


def r0(p):
    """Número básico de reprodução (matriz de próxima geração): média geométrica dos dois saltos."""
    h_para_v = p["b"] * p["beta_v"] * p["m"] / (p["gamma"] + p["mu_h"]) * p["sigma_h"] / (p["sigma_h"] + p["mu_h"])
    v_para_h = p["b"] * p["beta_h"] / p["mu_v"] * p["sigma_v"] / (p["sigma_v"] + p["mu_v"])
    return np.sqrt(h_para_v * v_para_h)


def r0_numerico(p):
    """Raio espectral de F V^-1, sem usar a fórmula fechada. Estados infectados: E_h, I_h, E_v, I_v."""
    F, V = np.zeros((4, 4)), np.zeros((4, 4))
    F[0, 3] = p["b"] * p["beta_h"]           # I_v gera novos E_h
    F[2, 1] = p["b"] * p["beta_v"] * p["m"]  # I_h gera novos E_v
    V[0, 0], V[1, 0], V[1, 1] = p["sigma_h"] + p["mu_h"], -p["sigma_h"], p["gamma"] + p["mu_h"]
    V[2, 2], V[3, 2], V[3, 3] = p["sigma_v"] + p["mu_v"], -p["sigma_v"], p["mu_v"]
    return max(abs(np.linalg.eigvals(F @ np.linalg.inv(V))))


def elasticidades(p, d=0.01):
    """Variação percentual de R0 para 1 % de variação em cada parâmetro (diferença central)."""
    return {k: float((r0(dict(p, **{k: p[k] * (1 + d)})) - r0(dict(p, **{k: p[k] * (1 - d)}))) / (2 * d * r0(p)))
            for k in ("b", "mu_v", "beta_h", "beta_v", "m", "gamma", "sigma_v", "sigma_h")}


def derivadas(t, y, p, c, tc):
    """Lado direito das EDOs. c = fração de criadouros eliminada a partir do dia tc."""
    Sh, Eh, Ih, Rh, Sv, Ev, Iv, _ = y
    N = p["N"]
    recrutamento = p["mu_v"] * p["m"] * N * (1 - c * (t >= tc))
    inf_h = p["b"] * p["beta_h"] * Sh * Iv / N  # novas infecções humanas por dia
    inf_v = p["b"] * p["beta_v"] * Sv * Ih / N  # novas infecções de mosquitos por dia
    return [
        p["mu_h"] * N - inf_h - p["mu_h"] * Sh,
        inf_h - (p["sigma_h"] + p["mu_h"]) * Eh,
        p["sigma_h"] * Eh - (p["gamma"] + p["mu_h"]) * Ih,
        p["gamma"] * Ih - p["mu_h"] * Rh,
        recrutamento - inf_v - p["mu_v"] * Sv,
        inf_v - (p["sigma_v"] + p["mu_v"]) * Ev,
        p["sigma_v"] * Ev - p["mu_v"] * Iv,
        inf_h,  # incidência acumulada
    ]


def simular(p=P, dias=HORIZONTE, c=0.0, tc=0.0, I0=10):
    """Integra o modelo (Runge-Kutta 4(5)) e devolve t (dias) e a matriz 8 x (dias+1) de estados."""
    N = p["N"]
    y0 = [N - I0, 0, I0, 0, p["m"] * N, 0, 0, 0]
    t = np.arange(dias + 1)
    # max_step=1 para o integrador não pular a descontinuidade em t = tc
    sol = solve_ivp(derivadas, (0, dias), y0, args=(p, c, tc), t_eval=t, method="RK45",
                    rtol=1e-8, atol=1e-6, max_step=1)
    assert sol.success, sol.message
    return t, sol.y


def taxa_ataque(y, p=P):
    """Fração da população infectada até o fim da simulação."""
    return float(y[7, -1] / p["N"])


def autoteste():
    assert abs(r0(P) - r0_numerico(P)) < 1e-9, "fórmula de R0 difere da matriz de próxima geração"
    t, y = simular()
    assert np.allclose(y[:4].sum(axis=0), P["N"], rtol=1e-6), "população humana deveria ser constante"
    assert y.min() > -1e-3, "compartimento negativo"
    assert r0(P) > 1 and taxa_ataque(y) > 0.10, "com R0 > 1 deveria haver epidemia"
    sub = dict(P, m=0.3)
    assert r0(sub) < 1 and taxa_ataque(simular(sub)[1], sub) < 1e-3, "com R0 < 1 não deveria haver epidemia"
    print("autoteste ok")


# ---------------------------------------------------------------- figuras
AZUL, LARANJA, AQUA, AMARELO = "#257de0", "#f47230", "#00b894", "#f2a600"
RAMPA = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]  # sequencial: controle 0 -> 75 %
TINTA, TINTA2, GRADE = "#191919", "#666666", "#e7e7e7"

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": "#c2c2c2", "axes.labelcolor": TINTA2, "text.color": TINTA,
    "xtick.color": TINTA2, "ytick.color": TINTA2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRADE, "grid.linewidth": 0.6, "lines.linewidth": 2,
    "axes.titlesize": 9.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "legend.frameon": False, "savefig.dpi": 220, "savefig.bbox": "tight",
})


def fig_epidemia(t, y, pasta):
    N, Nv = P["N"], y[4:7].sum(axis=0)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9))
    for i, (nome, cor) in enumerate([("Suscetíveis", AZUL), ("Expostos", LARANJA),
                                     ("Infecciosos", AQUA), ("Recuperados", AMARELO)]):
        a.plot(t, 100 * y[i] / N, color=cor, label=nome)
    a.set(title="a  Humanos", xlabel="Dias", ylabel="% da população humana", xlim=(0, JANELA), ylim=(0, 100))
    a.legend(loc="center right")
    b.plot(t, 100 * y[2] / N, color=AQUA, label="Humanos infecciosos")
    b.plot(t, 100 * y[6] / Nv, color=LARANJA, ls="--", label="Mosquitos infecciosos")
    b.set(title="b  Prevalência de infecciosos", xlabel="Dias", ylabel="% da respectiva população",
          xlim=(0, JANELA), ylim=(0, 1.45 * 100 * (y[6] / Nv).max()))  # folga para a legenda
    b.legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(pasta / "fig1_epidemia.png")
    plt.close(fig)


def fig_sensibilidade(ms, r0s, ataques, pasta):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9))
    a.plot(ms, r0s, color=AZUL)
    a.axhline(1, color=TINTA2, lw=1, ls=":")
    a.annotate("limiar R₀ = 1", (ms[-1], 1), xytext=(0, 4), textcoords="offset points",
               ha="right", color=TINTA2, fontsize=8)
    a.set(title="a  Número básico de reprodução", xlabel="Mosquitos por pessoa (m)", ylabel="R₀",
          xlim=(0, ms[-1]), ylim=(0, None))
    b.plot(ms, 100 * np.array(ataques), color=AZUL)
    b.set(title="b  Taxa de ataque final", xlabel="Mosquitos por pessoa (m)",
          ylabel="% da população infectada", xlim=(0, ms[-1]), ylim=(0, 100))
    fig.tight_layout()
    fig.savefig(pasta / "fig2_sensibilidade.png")
    plt.close(fig)


def fig_controle(t, curvas, tc, inicios, ataques_inicio, pasta):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9))
    for (c, y), cor in zip(curvas.items(), RAMPA):
        a.plot(t, 100 * y[2] / P["N"], color=cor, label=f"{int(100 * c)} %" if c else "sem controle")
    a.axvline(tc, color=TINTA2, lw=1, ls=":")
    a.annotate("início do controle", (tc, a.get_ylim()[1]), xytext=(-4, -2), textcoords="offset points",
               ha="right", va="top", color=TINTA2, fontsize=8)
    a.set(title="a  Humanos infecciosos", xlabel="Dias", ylabel="% da população humana",
          xlim=(0, JANELA), ylim=(0, None))
    a.legend(title="Criadouros eliminados", loc="upper right", fontsize=8, title_fontsize=8)
    for (c, ataques), cor in zip(ataques_inicio.items(), RAMPA[1:]):
        b.plot(inicios, 100 * np.array(ataques), color=cor, marker="o", ms=4)
        b.annotate(f"{int(100 * c)} %", (inicios[3], 100 * ataques[3]), xytext=(0, 6),
                   textcoords="offset points", ha="center", color=TINTA, fontsize=8)
    b.set(title="b  Efeito do momento da intervenção", xlabel="Dia de início do controle",
          ylabel="Taxa de ataque final (%)", xlim=(0, inicios[-1]), ylim=(0, 100))
    fig.tight_layout()
    fig.savefig(pasta / "fig3_controle.png")
    plt.close(fig)


def main():
    autoteste()
    pasta = Path(__file__).parent / "figuras"
    pasta.mkdir(exist_ok=True)
    N = P["N"]
    pct = lambda x, casas=2: round(100 * float(x), casas)

    # 1. Cenário-base
    t, y = simular()
    pico = int(y[2].argmax())
    res = {
        "R0": round(float(r0(P)), 2),
        "R0_quadrado": round(float(r0(P)) ** 2, 2),
        "elasticidades_R0": {k: round(v, 2) for k, v in elasticidades(P).items()},
        "base": {
            "dia_pico": pico,
            "pico_infecciosos": round(float(y[2, pico])),
            "pico_infecciosos_pct": pct(y[2, pico] / N),
            "pico_mosquitos_infecciosos_pct": pct((y[6] / y[4:7].sum(axis=0)).max(), 1),
            "taxa_ataque_pct": pct(taxa_ataque(y), 1),
            # o dia do pico depende da semente inicial; a altura do pico e a taxa de ataque, não
            "dia_pico_por_I0": {str(i0): int(simular(dias=JANELA, I0=i0)[1][2].argmax()) for i0 in (1, 10, 100)},
        },
    }
    fig_epidemia(t, y, pasta)

    # 2. Sensibilidade à densidade de mosquitos
    ms = np.linspace(0.1, 4, 40)
    r0s = [float(r0(dict(P, m=m))) for m in ms]
    ataques = [taxa_ataque(simular(dict(P, m=m))[1]) for m in ms]
    res["m_critico"] = round(P["m"] / float(r0(P)) ** 2, 2)  # R0^2 é proporcional a m
    res["taxa_ataque_pct_por_m"] = {f"{m:.1f}": pct(a, 1) for m, a in zip(ms, ataques) if round(m, 1) in (0.4, 0.5, 2.0)}
    fig_sensibilidade(ms, r0s, ataques, pasta)

    # 3. Controle vetorial: eliminar uma fração c dos criadouros a partir do dia tc
    tc = pico - 60
    curvas = {c: simular(c=c, tc=tc)[1] for c in (0.0, 0.25, 0.5, 0.75)}
    desde_inicio = {c: simular(c=c, tc=0)[1] for c in (0.25, 0.5, 0.75)}
    res["controle"] = {
        "c_critico_pct": pct(1 - 1 / float(r0(P)) ** 2, 1),  # leva R0 a 1
        "dia_inicio": tc,
        "cenarios": {f"{int(100 * c)}%": {
            "pico_infecciosos_pct": pct(yc[2].max() / N),
            "taxa_ataque_pct": pct(taxa_ataque(yc), 1),
        } for c, yc in curvas.items()},
        "desde_o_dia_0": {f"{int(100 * c)}%": {
            "R0": round(float(r0(dict(P, m=P["m"] * (1 - c)))), 2),
            "dia_pico": int(yc[2].argmax()),
            "pico_infecciosos_pct": pct(yc[2].max() / N),
            "taxa_ataque_pct": pct(taxa_ataque(yc), 1),
        } for c, yc in desde_inicio.items()},
    }
    inicios = np.arange(0, pico + 61, 20)
    ataques_inicio = {c: [taxa_ataque(simular(c=c, tc=ti)[1]) for ti in inicios] for c in (0.25, 0.5, 0.75)}
    res["controle"]["por_inicio"] = {
        f"{int(100 * c)}%": {str(int(ti)): pct(a, 1) for ti, a in zip(inicios, v)}
        for c, v in ataques_inicio.items()
    }
    fig_controle(t, curvas, tc, inicios, ataques_inicio, pasta)

    Path(__file__).with_name("resultados.json").write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(res, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
