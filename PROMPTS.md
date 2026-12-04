# Prompts de IA utilizados

O código (`dengue.py`) e o texto do artigo foram produzidos com o assistente **Claude** (Anthropic, modelo
Claude Fable 5.2), usado pelo aplicativo **Claude Code**, em 4 de dezembro de 2026. O assistente escolheu a
doença e o modelo, escreveu e executou o código, gerou as figuras e redigiu o artigo a partir do prompt 1; o
prompt 2 pediu uma revisão. Os dois estão reproduzidos abaixo na íntegra. As demais mensagens trocadas foram
operacionais (publicação no GitHub) e não alteraram código nem texto.

## Prompt 1

> Paguei uma disciplina Epidemologia por pura falta de opcao e essas sao as instrucoes que o professor passou
> para passar nela.
>
> *(seguido do texto das instruções do professor, colado na íntegra:)*
>
> **ENTREGAS FINAIS 2026.2 - 06280 - MATHEMATICAL-COMPUTATIONAL MODELING APPLIED TO EPIDEMIOLOGY - T01**
>
> Caríssimos chamados "participantes" no SIGAA, vulgo Estudantes,
>
> como combinado no 1o dia e registrado por e-mail e no website da INdisciplina e no próprio SIGAA:
> https://jonesalbuquerque.blogspot.com/2016/03/ComputationalEpidemiology.html para quem está na optativa por
> pura falta de opção rsrsrsrs. Código e artigo poderão ser UPLOADED em seus respectivos GITHUBS até dia
> 28.DEZ.2026, 23:59:59, que são 2 dias antes do último dia permitido para "... para consolidação final, pelos
> docentes, das turmas de componentes curriculares referente ao período letivo de 2026.2" isso pelo calendário
> de atividades da escola
> ( https://www.preg.ufrpe.br/sites/ww4.depaacademicos.ufrpe.br/files/CALEND%c3%81RIO_GRADUA%c3%87%c3%83O%20UFRPE_2026.pdf ).
>
> **O QUÊ E COMO?**
>
> 1. Texto em formato científico (modelo Nature 'Scientific Report' ou Science) explicando por que seu código
>    é relevante e para quê ele serve ( min 2 páginas, max 6 páginas , colocar códigos fonte em seu github e
>    texto prompt IA que usou e colocar link de acesso no texto):
>    PLANILHA para colocar link de seu GITHUB com código-fonte e artigo contando o que fez:
>    https://docs.google.com/spreadsheets/d/1-x_Rni046XU9gGRRUXoUfGC0-4zcv_xgJmK8VFywH9g/edit?usp=sharing
>
> 2. Escolha uma doença ou fenômeno de características epidemiológicas e implemente seu modelo
>    compartimental, como desde sempre no nosso website:
>    https://jonesalbuquerque.blogspot.com/2016/03/ComputationalEpidemiology.html
>
> 3. para quem quer fazer uma única entrega para as duas INdisciplinas Epidemio e Automatos Celulares , basta
>    que a implementação seja com um código de simulação epidemiológica com modelos do Capitulo 1 e 2 de
>    https://dokumen.pub/qdownload/modeling-infectious-diseases-in-humans-and-animals-9781400841035.html
>    usando alguma dimensão de similaridade do Cap1 daqui
>    https://drive.google.com/file/d/1lr7yX8Nm9gy7Zpyy5opZ549caaVLmsd3/view?usp=sharing
>
> AVANTEEEE!!!
> #BSINextLevel

## O que o assistente fez a partir do prompt 1

1. Leu a página da disciplina para conferir os requisitos (modelo com EDOs, análise de parâmetros, texto com
   Introdução, Modelo, Análise e Considerações).
2. Escolheu a dengue e um modelo hospedeiro–vetor SEIR–SEI.
3. Escreveu `dengue.py`, executou o autoteste e as simulações e gerou as figuras e o `resultados.json`.
4. Redigiu o artigo usando somente os números produzidos pelo código e conferiu o PDF página a página.

## Prompt 2

> Pode fazer uma revisao mais aprofundada agora no artigo, nos modelos, no repositorio em geral e tambem em
> relacao ao que foi solicitado.

## O que o assistente fez a partir do prompt 2

1. Validou o modelo por caminhos independentes: R₀ pela matriz de próxima geração calculada numericamente,
   taxa de crescimento inicial contra o autovalor dominante da linearização, e três outros integradores
   (DOP853, LSODA, Radau). Tudo coincidiu com a implementação.
2. Conferiu os parâmetros contra a literatura e trocou os que estavam fora das faixas publicadas (β_v de 0,4
   para 0,6, m de 1,5 para 1,0 e expectativa de vida de 75 para 70 anos); R₀ permaneceu 1,56. A Tabela 1 passou
   a mostrar a faixa e a fonte de cada valor.
3. Corrigiu uma conclusão errada da primeira versão: controle abaixo do limiar não "apenas atrasa" a epidemia,
   também a reduz. A causa era medir a taxa de ataque em 2 anos; o horizonte passou a ser de 10 anos.
4. Acrescentou a análise de elasticidade de R₀ e a dependência do dia do pico em relação ao número inicial de
   casos, e incluiu no autoteste a conferência da fórmula de R₀.
5. Ajustou a frase sobre a epidemia de 2024 ao que a fonte da OMS de fato afirma e acrescentou duas
   referências (revisão sistemática de modelos de dengue e períodos de incubação).
