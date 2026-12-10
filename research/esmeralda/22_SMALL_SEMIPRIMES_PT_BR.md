# Etapa 22 — Semiprimos com cofator pequeno: orçamento explícito e síntese das três iterações

10/12/2026. Continuação das Etapas 20–21. Demonstração em texto de uma cota incondicional para semiprimos, seguida de aplicação condicional a RH da redução de Vaughan. Não é prova de Legendre; prioridade perante a literatura não estabelecida.

## 1. Brun–Titchmarsh ponderado

Fixe um expoente a com delta<a<1-3delta/2. Os semiprimos livres de quadrados l=pq com p<q, p<=n^a, X<l<b, têm p<=R<q para n grande. Pelo lema de sinal, só contribuem quando p>V, com coeficiente -log p.

Para um primo p na faixa V<p<=n^a, particione a janela em M subintervalos de igual comprimento H/M, M inteiro fixo. Em cada subintervalo o intervalo permitido de q tem comprimento H/(Mp), tendendo uniformemente a infinito, porque a<1. A desigualdade de Brun–Titchmarsh de Montgomery–Vaughan para módulo 1 dá

    # {q primo: y<q<=y+h} <= 2h/log h   (h>1).

Referência: H. Halberstam e H.-E. Richert, Lectures on Sieve Methods, cap. 8, fórmula (8.20), https://www.math.utoledo.edu/~codenth/Spring_13/3200/NT-books/Lectures_on_Sieve_Methods-Richert.pdf . Utilizamos o enunciado clássico de Brun–Titchmarsh, não um teorema de existência em intervalos curtos. Para M fixo, log(H/(Mp))=(1+o(1))log(H/p) uniformemente em p<=n^a. Majorar W em cada subintervalo e somar dá

    sum_{q primo} W(pq)
       <= (2+o_{a,M}(1)) H/(p log(H/p)) D_M(w),

onde D_M(w) é a soma de Darboux superior para a integral de w em [0,1]. Como w é contínua e normalizada, D_M(w)->1 quando M->infinito.

Multiplicando por log p e somando sobre p, inclusive se quisermos apenas os inteiros que satisfazem P^-(l)>n^c (remover termos só diminui o módulo desta parcela negativa), temos

    limsup (1/H) sum_{V<p<=n^a} log p sum_{q primo} W(pq)
       <= 2 log((1-delta)/(1-a)).

Para justificar a constante, pela estimativa de Mertens, a medida de massas log p/p em p<=y tem cumulativa log y+O(1). Soma parcial com 1/log(H/p) em [V,n^a] mostra que a soma sobre p converge à integral

    integral_delta^a du/(1-u) = log((1-delta)/(1-a)).

O erro dos extremos e da soma parcial é O(1/log n), pois a<1 fixo; V=floor n^delta e H=2n+1. Primeiro tome limsup em n com M fixo, depois M->infinito. Isso dá a constante 2 sem um fator ||W||inf no termo principal. A cota é incondicional e não oferece uma assíntota de semiprimos.

Escolhendo a=1/4,

    2 log((1-delta)/(3/4)) <= 2 log(4/3) = 0.57536414490356...

Portanto é possível remover essa parcela negativa com uma perda inferior a 58% do termo principal, assintoticamente. Em contraste, aplicar a mesma cota até a próximo de 1 não dá margem, pois a expressão cresce sem limite. A margem positiva deste argumento isolado não prova Legendre.

## 2. Restrição necessária a uma eventual lacuna, sob RH

Use a Etapa 20 (proveniente das Etapas 15–18), com e>0 fixo pequeno, delta pequeno, depois c>0 escolhido e fixado para a tolerância do crivo. Reparta o resíduo livre de quadrados em:

- todos os inteiros com dois fatores primos >R (Etapa 21, módulo <=C delta H+o(H));
- semiprimos cujo menor fator é <=n^(1/4) (Seção 1, módulo <=[2 log(4/3)+o(1)] H);
- triprimos com zero ou um fator >R e produtos de quatro primos todos <=R, além dos demais coeficientes não negativos identificados na Etapa 20;
- parte restante B_rest, conservando seus sinais.

Os dois primeiros conjuntos são disjuntos, pois n^(1/4)<R. As contribuições de primos ao resíduo são zero. Assim

    S(n) >= [1-e-C delta-2 log(4/3)]H + B_rest + o(H).

Como 1-2 log(4/3)=0.42463585509644..., podemos escolher delta e e fixos suficientemente pequenos para que a expressão em colchetes exceda 0.4. Isso exige C delta+e<0.0246..., não foi calculado um valor explícito de C ou delta. As escolhas são anteriores ao limite em n; não se toma c ou delta variável sem controle adicional.

Consequentemente, uma eventual janela vazia de primos para n suficientemente grande, para a qual S(n)=O_W(log n loglog n)=o(H), exigiria que

    B_rest <= -0.4 H + o(H),

com esses parâmetros. A parte restante inclui, entre outros, semiprimos com menor primo entre n^(1/4) e R, quatro fatores com exatamente um primo grande e cofator triprimo excepcional, e produtos de cinco ou mais primos de sinal não controlado. Não se obteve uma desigualdade inferior para B_rest. Não há margem demonstrada para S em todas as janelas. A condição necessária acima é uma redução quantitativa, não uma afirmação de que a parte restante de fato tenha essa massa.

## 3. Testes e diagnóstico reais

Código: research/esmeralda/factor_sign_test.py (biblioteca padrão Python).

    python research/esmeralda/factor_sign_test.py --test
    python research/esmeralda/factor_sign_test.py

Execução local efetiva: inicialmente 6 testes passaram. Na revisão, substituímos comparações flutuantes de sinais de quatro fatores por comparações exatas de produtos de potências de primos, adicionamos o teste de quatro fatores com um grande, e corrigimos a configuração de cinco fatores para impor l>R². A versão final executada passou 7/7 testes (0.327 s), hash Git 8b341b6cbe185b324b7d7c2b428a3d7e9fdad00b. Testes de sinais e de divisibilidade são de identidades finitas; não certificam RH, o crivo ou os teoremas assintóticos.

O relatório fatorou inteiros entre quadrados de sete valores n=128,256,512,1024,2048,4096,8192, usando R=floor(n^.85), V=floor(n^.10), w(v)=30 v²(1-v)², e limiar de cofator n^.25. São parâmetros ILUSTRATIVOS diferentes dos teoremas, e o relatório não impõe a restrição P^-(l)>n^c. Os coeficientes e a partição de casos são calculados por fatoração inteira; os pesos logarítmicos são flutuantes.

| n | semiprimos pequenos/H | dois grandes: semiprimos/H | dois grandes: triprimos/H | demais semiprimos/H | triprimos não negativos/H | quatro sem grandes/H | outros/H |
|---:|---:|---:|---:|---:|---:|---:|---:|
|128|-0.10114544|-0.27837770|-0.00492905|-0.34574858|0.40777807|0.12667629|-0.06215211|
|256|-0.06132048|-0.18469594|-0.00892743|-0.35087322|0.46535770|0.22754487|-0.01551712|
|512|-0.07014657|-0.23408414|-0.00714177|-0.40552593|0.51750603|0.16824571|-0.01397658|
|1024|-0.06048415|-0.25533479|-0.00760768|-0.36495421|0.53264903|0.30490507|-0.17602547|
|2048|-0.04653825|-0.30462687|-0.00817312|-0.39282394|0.57031382|0.35283219|-0.18793515|
|4096|-0.06511389|-0.29406353|-0.00802355|-0.36863504|0.60173399|0.35815945|-0.25198160|
|8192|-0.05895094|-0.32660861|-0.00811692|-0.41163808|0.59202251|0.37532789|-0.24593662|

A última janela termina em 8193²=67.125.249. Não fizemos um crivo completo de todos os inteiros até esse limite, somente fatoração das sete janelas. A coluna outros agrega configurações de quatro fatores não incluídas na coluna anterior e de cinco ou mais fatores; seu sinal total nestas amostras é negativo, mas não se infere uniformidade. Os coeficientes de semiprimos pequenos nestes exemplos são muito menores que a cota de Brun–Titchmarsh; essa folga numérica não prova que os coeficientes sejam pequenos uniformemente em n.

## 4. Continuação científica

As três iterações trouxeram um ganho de sinal (triprimos e parte dos quatro fatores), uma cota de crivo para a região de dois fatores grandes com constante independente de c, e uma cota explícita de semiprimos pequenos. O passo crítico agora é estimar a parte restante com sinal, incluindo as configurações negativas de cinco fatores. Não basta somar todos os coeficientes em módulo com constantes de crivo dependentes da rugosidade. Uma via a investigar é decompor os logaritmos dos fatores em regiões de Buchstab e comparar limites superior/inferior correlacionados, cuidando da barreira de paridade; isso ainda não foi feito. Nenhum resultado novo de cancelamento para os primos no intervalo crítico foi demonstrado.

Sem alteração na prova original, merge, PR upstream, execução remota ou gasto iniciado. Main preservada. Todas as provas são em texto; não foram formalizadas em Lean nem estabelecida sua prioridade científica. A auditoria independente de RH é tarefa distinta. Esta rodada encerra as Etapas 20–22, sem processo em segundo plano.
