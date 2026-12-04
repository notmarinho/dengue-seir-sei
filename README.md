# Modelo SEIR–SEI para dengue e controle vetorial

Entrega final da disciplina **06280 – Mathematical-Computational Modeling Applied to Epidemiology** (UFRPE, 2026.2).

- **Artigo:** [artigo.pdf](artigo.pdf) (fonte em [artigo.html](artigo.html))
- **Código:** [dengue.py](dengue.py)
- **Prompts de IA usados:** [PROMPTS.md](PROMPTS.md)

## O que é

Modelo compartimental hospedeiro–vetor para dengue: humanos em SEIR, mosquitos *Aedes aegypti* em SEI,
sete EDOs resolvidas por Runge–Kutta (`scipy.integrate.solve_ivp`, RK45). O código responde a uma pergunta:
**quanto e quando é preciso reduzir a população de mosquitos para conter uma epidemia?**

Resultados do cenário-base (cidade de 1,5 milhão de habitantes, 1 mosquito por pessoa):

| | |
|---|---|
| R₀ | 1,56 |
| Taxa de ataque sem controle | 85,5 % |
| Densidade crítica de mosquitos | 0,41 por pessoa |
| Fração crítica de criadouros a eliminar | 59 % |
| Taxa de ataque eliminando 50 % dos criadouros desde o início | 33,6 % |
| Taxa de ataque eliminando 75 % dos criadouros 60 dias antes do pico | 38,2 % |

![Dinâmica do cenário-base](figuras/fig1_epidemia.png)
![Sensibilidade à densidade de mosquitos](figuras/fig2_sensibilidade.png)
![Efeito do controle vetorial](figuras/fig3_controle.png)

## Como rodar

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python dengue.py
```

O programa roda um autoteste (fórmula de R₀ contra a matriz de próxima geração, conservação da população,
não negatividade, limiar R₀ = 1), as simulações, e regrava `figuras/` e `resultados.json`. Leva cerca de 20
segundos. Testado com Python 3.9, NumPy 2.0, SciPy 1.13 e Matplotlib 3.9.

Para regenerar o PDF a partir do HTML (precisa do Google Chrome):

```bash
"/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless --no-pdf-header-footer --print-to-pdf=artigo.pdf artigo.html
```

## Limitações

Os parâmetros são ilustrativos (dentro das faixas da literatura, ver Tabela 1 do artigo) e não foram ajustados
a dados de notificação; o modelo é determinístico, tem um único sorotipo, população homogênea e não tem
sazonalidade. Os números mostram comportamento qualitativo, não uma previsão.
