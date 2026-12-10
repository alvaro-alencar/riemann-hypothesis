# Etapa 26 — Cauda fatorial uniforme para o número de fatores primos

10/12/2026. Continuação da Etapa 25, commit b383851cede32acd1a7622cd994c03209f8ebe65. Demonstração em texto de uma cota superior incondicional, com crivo de dimensão 1. Não é uma cota inferior para primos. A aplicação da redução inicial do projeto (Etapas 17–18) continua condicionada a RH. Originalidade científica e formalização Lean não estabelecidas.

## 1. Enunciado

Fixe 0<c<=1/4, X=n², H=2n+1, b=(n+1)², e cortes R,V das etapas anteriores. Seja w não negativa, contínua, unimodal, normalizada por integral de 0 a 1 igual a 1, e W(l)=w((l-X)/H), zero fora da janela. O resultado vale também para W=1 dentro da janela. O coeficiente b_R(l)=sum_{d|l,d>R} mu(d) alpha_V(l/d), com 0<=alpha_V(m)<=log m.

Escreva j=omega(l) para o número de fatores distintos (os inteiros l aqui são livres de quadrados). Para K>=1, defina

    T_K(n)=sum_{X<l<b, mu(l)^2=1, P^-(l)>n^c, omega(l)>=3K}
                  W(l) |b_R(l)|,
    L_c=1+log((5/6)/c).

**Proposição.** Existe constante absoluta C tal que, para c,K e w fixados antes de n tender a infinito,

    limsup T_K(n)/H
       <= C(1+1/c) sum_{k>=K} (3k+1) ((32/27)L_c)^k/k!.

O termo principal independe de R,V e da altura máxima de w. Os erros e limiares podem depender de c,K,w. Em particular, para toda tolerância eta>0, pode-se escolher K=O(log(1/c)+log(2+1/eta)) com T_K(n)<=eta H+o(H), tomando a constante dessa escolha suficientemente grande. O máximo geométrico de fatores é da ordem de 2/c. O novo corte J=3K-1 é de ordem logarítmica em 1/c para eta fixo e c pequeno. Para c moderado ele pode não melhorar o máximo geométrico. Não foi explicitada numericamente a constante C.

## 2. Muitos divisores curtos por elemento

Para l=p_1...p_j com j>=3, escolha uniformemente um subconjunto de k=floor(j/3) dos fatores e denote seu produto por d. A média de log d é exatamente (k/j) log l. Para n>=16, log b<=(9/4)log n, de modo que essa média é <=(3/4)log n. Pela desigualdade de Markov, pelo menos 1/10 dos subconjuntos satisfazem d<=n^(5/6), já que (3/4)/(5/6)=9/10. Como l é livre de quadrados, cada subconjunto dá um divisor diferente.

Portanto cada l com j fatores é contado pelo menos binom(j,k)/10 vezes ao percorrer d|l com k fatores primos distintos, todos >n^c, e d<=n^(5/6). A restrição de d é a vantagem sobre simplesmente tomar os k menores fatores: ela permite aproveitar o fator binomial de multiplicidade. Para todos esses divisores, m=l/d também é sem fatores primos <=n^c. Não se presume distribuição de primos em intervalos curtos.

## 3. Cota de crivo do cofator

Fixe s0 uma constante absoluta suficientemente grande para o lema fundamental do crivo de dimensão 1, D=floor(n^(1/12)), sigma=min(c/2,1/(12s0)) e z0=n^sigma (ajustes de pisos ou um corte ligeiramente menor são irrelevantes; pode-se usar D^(1/s0) no mínimo). Para um intervalo J'=(Y1,Y2] contido em [X,b], de comprimento h', e cada d<=n^(5/6), conte m com Y1<dm<=Y2 e P^-(m)>n^c. Usando o crivo superior até z0 com densidade g(e)=1/e, a contagem de múltiplos de e em (Y1/d,Y2/d] é h'/(de)+O(1). O lema fundamental e Mertens dão

    #m <= C h'/(d sigma log n)+O(D).

A constante é absoluta e a cota vale mesmo para h' muito pequeno. Os coeficientes superiores combinatórios têm módulo <=1 e suporte e<=D. Referência de entrada conferida: T. Tao, 254A Notes 4: Some sieve theory, Lema 17 e Corolário 19,
https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ .
O produto de Mertens é O(1/log z0). Para o segundo teorema de Mertens, usamos sum_{p<=x}1/p=loglog x+M+O(1/log x), por exemplo Math 531, Teorema 3.4, notas de teoria analítica dos números. O módulo de b_R(l) é <=2^j log b.

Por representação por superníveis de W (cada supernível é um intervalo), a contagem ponderada de cofatores é

    sum_m W(dm) 1_{P^-(m)>n^c}
      <= C H/(d sigma log n)+O(||w||_infty D).

Para W=1 dentro da janela, a mesma estimativa vem diretamente da contagem sem peso. Usando a multiplicidade da seção 2 e o limite de b_R, para cada j=3k+t, t=0,1,2, obtemos

    sum_{omega(l)=j, mu(l)^2=1, P^-(l)>n^c} W(l)|b_R(l)|
      <= C H/sigma * 2^j/binom(j,k) * L_c^k/k!
          + O_{c,w}(n^(11/12) log n).

As somas de l são na janela. Para o termo principal usamos o limite de simétricas elementares

    sum_{d<=n^(5/6), omega(d)=k, mu(d)^2=1, P^-(d)>n^c} 1/d
        <= (sum_{n^c<p<=n^(5/6)}1/p)^k/k! <= L_c^k/k!

para n grande, c fixo. Para o resto de crivo há no máximo n^(5/6) divisores d, e 5/6+1/12=11/12<1. Como j<=3/c para n grande, os fatores dependentes de j, c, w e os cortes são absorvidos no resto. Se não existir nenhum l da classe, a cota continua válida.

## 4. Ganho binomial e escolha de corte

A probabilidade binomial de exatamente k sucessos em 3k tentativas com probabilidade 1/3 é um modo da distribuição, portanto >=1/(3k+1). Logo

    binom(3k,k) >= (27/4)^k/(3k+1).

Como binom(3k+t,k)>=binom(3k,k), resulta

    2^(3k+t)/binom(3k+t,k) <= 2^t(3k+1)(32/27)^k.

Somar t e k>=K, usando 1/sigma<<1+1/c, prova a proposição. O número de classes de fatores que efetivamente aparecem é finito (<=3/c) e o erro total O_{c,w}(n^(11/12)log n)=o(H). A extensão da soma principal a k infinito é por não negatividade.

Escreva lambda=(32/27)L_c. Pela desigualdade k! >= (k/e)^k, para k>=4 e lambda os termos (3k+1)lambda^k/k! são <=(3k+1)4^-k. Sua cauda é O(2^-K). Tomando K suficientemente grande em função de log(1/c) e log(2+1/eta), a perda é <=eta H+o(H), como enunciado.

O limite é uniforme em cada n, não apenas em blocos macroscópicos. Em particular, nas Etapas 17–18, com eta fixo e c escolhido para a tolerância de crivo, podemos restringir o resíduo aos inteiros com no máximo J=3K-1 fatores, pagando mais uma tolerância eta H+o(H). A contribuição negativa de cinco fatores da Etapa 24 não foi eliminada; a proposição controla a cauda com K grande, não os poucos fatores de sinal difícil.

## 5. Testes e diagnóstico

Com Python e biblioteca padrão, executados no ambiente local em 10/12/2026:

    python research/esmeralda/factor_tail_local_test.py --test
    python research/esmeralda/factor_tail_local_test.py

7/7 testes aprovados, 0.015 s. Testes exatos de contagem de subconjuntos, desigualdade binomial, simétricas elementares, limite do coeficiente, expansão pelo maior primo e comparação de cortes móveis. A comparação numérica da série usa ponto flutuante; não certifica o crivo nem as assíntotas.

Para ilustrar o ganho de ordem, calcule o majorante de cauda SEM a constante absoluta C, usando a razão dos termos consecutivos para limitar a soma por uma série geométrica. Busque K com esse majorante normalizado <=0.01:

| c | K | J=3K-1 | referência geométrica 2/c | majorante sem C |
|---:|---:|---:|---:|---:|
|0.01|27|80|200|0.00653929553|
|0.001|37|110|2000|0.00414561539|
|0.0001|46|137|20000|0.00960153977|
|0.000001|66|197|2000000|0.00300351364|
|0.00000001|85|254|200000000|0.00331265458|

Estes K são meramente ilustrativos: não garantem tolerância de 1% no teorema sem explicitar C. Além disso, a escolha original de c da Etapa 17 depende do erro de crivo e pode não coincidir com esses valores. O máximo geométrico real inclui arredondamentos e a pequena variação do extremo b.

Experimento adicional de fatoração segmentada de cinco janelas individuais, W=1, c=1/8, V=floor(n^.01), R=floor(n^.985), cortes calculados em ponto flutuante no relatório. Não são necessariamente parâmetros autorizados pela Etapa 17. As fatorações e os coeficientes de subconjuntos são inteiros exatos; os pesos logarítmicos são flutuantes.

| n | z | compostos considerados | absoluto/H | negativo em módulo/H | absoluto j>=5/H | j>=6/H | j>=7/H |
|---:|---:|---:|---:|---:|---:|---:|---:|
|256|2|156|1.02331825|0.523245483|0.0324657303|0|0|
|1024|2|684|1.22849833|0.646510223|0.0709732706|0|0|
|4096|2|2834|1.3983424|0.71850335|0.126948494|0.0100971534|0|
|16384|3|8246|1.38658741|0.691128834|0.107163158|0.00353085867|0|
|65536|4|33966|1.55812189|0.790777887|0.193780986|0.0108504296|0.00296133231|

A última janela tem extremo superior 65537²=4295098369. Não houve crivo integral até esse número; só fatoramos os inteiros das cinco janelas, usando primos até n+1. Não inferir desses exemplos convergência efetiva nem ausência de casos extremos. Hash Git do código efetivamente executado: 815036ca18449f77fa6ed23f8f55926e1fce9e09.

A próxima etapa estabelece uma estimativa mesoscópica para a soma assinada truncada. Main e prova upstream não alteradas. Nenhum PR, merge ou execução remota. Não estabelecida originalidade.
