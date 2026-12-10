# Etapa 24 — Buchstab assinado e uma família de cinco fatores de massa não desprezível

10/12/2026. Segunda iteração desta rodada, após a Etapa 23. Resultados em texto, incondicionais para as identidades e o limite inferior desta família. Não é uma demonstração de Legendre, uma estimativa inferior da soma total de Vaughan ou um resultado de prioridade estabelecida. Não houve nova formalização Lean.

## 1. Partição assinada de Buchstab

Para l>=2, escreva P^-(l) para o menor fator primo. Com X=n², H=2n+1, R=floor(n^(1-3delta/2)), V=floor(n^delta), W e b_R das etapas anteriores, defina

    B_sf(z)=sum_{X<l<(n+1)², mu(l)^2=1, P^-(l)>z} W(l)b_R(l).

Para z<=y, a partição por menor fator primo dá exatamente

    B_sf(z)=B_sf(y)
       +sum_{z<p<=y} sum_{m: pm na janela, mu(pm)^2=1, P^-(m)>p}
                              W(pm)b_R(pm).

Adote P^-(1)=infinito. A condição >p no cofator vale por estarmos em livres de quadrados. Para a identidade geral de indicadores, sem exigir livre de quadrados, a condição é >=p. A forma acima decorre de atribuir cada l cuja menor prima está em (z,y] à única parcela p=P^-(l). Nenhuma desigualdade de sinal segue da identidade para pesos assinados.

Se y=n, B_sf(n)=0: um composto com menor fator primo >n tem produto >=(n+1)², e b_R é zero nos primos. A partição exata portanto reduz B_sf(z) às contribuições assinadas por menor primo. É uma utilização elementar da identidade de Buchstab, não um mecanismo adicional de cancelamento por si só. A questão é controlar essas contribuições conjuntamente, não usar o crivo superior em cada termo sem seus sinais.

## 2. Proposição: a parte negativa de cinco fatores não é uniformemente o(H)

Fixe 0<delta<=1/100, 0<c<0.3 e um kernel w contínuo e estritamente positivo em (0,1), como nas Etapas 15 e 23. Existe kappa_w>0 tal que, para todo inteiro N suficientemente grande, pelo menos um n em [N,2N) possui

    sum_{l em (n²,(n+1)²), l produto de cinco primos distintos,
        P^-(l)>n^c, b_R(l)=-3 log l} W(l) 3 log l
        >= kappa_w (2n+1).

Esta é uma cota inferior para uma SUBCOLEÇÃO da massa negativa em módulo, não para o módulo do resíduo assinado completo. Não afirmamos que kappa_w exceda 0.4, nem que essa família por si só impossibilite Legendre.

### Contagem em bloco macroscópico

Escolha quatro primos distintos a_1<a_2<a_3<a_4 em [N^0.35,N^0.39], e ponha d=prod a_i. Escolha um quinto primo q no intervalo aberto (N²/d,4N²/d). O teorema dos números primos dá, uniformemente nesses d, para N grande,

    #q >> N²/(d log N).

Isto ocorre porque N²/d>=N^0.44 tende uniformemente ao infinito e a faixa tem razão de extremos 4. Além disso q>N^0.44>a_4, então as fatorações são distintas para escolhas distintas. Mertens dá

    sum_{a_i distintos, ordenados} 1/d
        -> (log(39/35))^4/4! >0.

Para justificar a retirada das repetições, a soma de 1/p² na faixa tende a zero, enquanto a soma de 1/p é limitada. Conclui-se que a família F_N possui pelo menos c0 N²/log N elementos, c0>0 absoluto, todos livres de quadrados, em (N²,4N²). Cada elemento l pertence a uma única janela de quadrados com N<=n=floor sqrt(l)<2N; nenhum l é quadrado.

### Todos os coeficientes são negativos

Os produtos de dois dos quatro primeiros primos são <=N^0.78. O produto q a_i é <=4N²/(prod_{j!=i} a_j)<=4N^0.95. Logo todos os pares de fatores são <=R para N grande, pois R>= (1/2)N^0.985. Os produtos de três primos são >=N^1.05>R (inclusive se um deles for q). Todos os fatores excedem V e n^c para N grande. Em cada complemento de um primo há exatamente os divisores de até dois fatores no corte <=R, logo

    T_R(l/p)=1-4+6=3,
    b_R(l)=-3 log l.

Assim a família inteira tem o coeficiente especificado, assintoticamente. Nos exemplos finitos do script, testamos a desigualdade dos cortes antes de incluir cada elemento na massa.

### Passagem para o kernel dentro das janelas

Para uma constante 0<xi<1/2, separe de cada janela os dois intervalos próximos dos extremos, cada um de comprimento xi(2n+1). Os elementos de F_N são livres de fatores primos <=N^0.35/2 para N grande. Um crivo superior de dimensão 1 pode ser aplicado em cada intervalo, com nível D=N^1/4 e corte z0=D^(1/s0), s0 constante absoluta suficientemente grande. Para uma faixa de comprimento L0, a contagem de múltiplos de e<=D é L0/e+O(1), de forma uniforme nos extremos. Pelo lema fundamental, o número de elementos sobreviventes é O(L0/log N+D). Logo o número de elementos de F_N nos extremos das N janelas é

    O(xi N²/log N + N^(5/4)).

Usamos sum_{N<=n<2N}(2n+1)=3N². Fixe xi suficientemente pequeno para que a primeira parcela seja menor que c0 N²/(4 log N), e tome N grande para que o resto também seja menor que essa quantidade. Pelo menos c0 N²/(2 log N) elementos estão na região central, onde W(l)>=min_{xi<=v<=1-xi}w(v)>0. Como log l>=2 log N, a massa ponderada negativa da família, somada sobre todo o bloco, é >>_w N². Dividir por sum H=3N² fornece a existência de n com a cota desejada. Esta prova é incondicional, sem conjectura de distribuição de primos em intervalos curtos.

Consequência: uma tentativa que descartasse TODA a massa negativa de cinco fatores como o(H) uniformemente em n não pode funcionar com estes coeficientes e kernel. A massa pode ser compensada pelas parcelas positivas, ou majorada por uma constante menor que o orçamento de 0.4H; nenhuma dessas duas coisas foi demonstrada aqui.

## 3. Contexto e decisão de pesquisa

O problema de separar números por quantidade de fatores é o conhecido obstáculo de paridade do crivo. Ver K. Matomäki, Almost primes in almost all very short intervals, J. London Math. Soc. 106 (2022), 1061–1097, https://doi.org/10.1112/jlms.12592 (introdução distingue P_k de E_k e informações do Tipo I); e T. Tao, Some sieve theory, seção sobre paridade, https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/ . Não afirmamos que a proposição seja uma prova geral de impossibilidade de crivos ou uma independência lógica de RH e Legendre. Ela quantifica uma obstrução para a estratégia específica de estimar separadamente todos os resíduos negativos por o(H).

Etapa 23 controlou o último caso negativo de quatro fatores. A Etapa 24 mostra por que não basta tentar reproduzir esse padrão para todos os números de fatores: pelo menos esta família de cinco primos tem massa de ordem H em algumas janelas. O alvo útil deve ser uma comparação ASSINADA entre regiões de Buchstab, ou uma cota quantitativa da massa ainda compatível com a margem de 0.4H. Investigar critérios do Tipo II e regiões de Harman que possam fornecer esse balanço; não pressupor que crivos de quase-primos resolvam a existência de primos em TODAS as janelas. A auditoria formal de RH permanece tarefa separada.

## 4. Testes efetivamente executados

    python research/esmeralda/buchstab_four_five_test.py --test
    python research/esmeralda/buchstab_four_five_test.py

Execução local final: 7/7 testes passaram (0.044 s). Verificadas a identidade exata dos coeficientes da exceção de quatro fatores, a partição de cofatores, a expansão de divisibilidade, os expoentes do orçamento em frações exatas, a identidade de Buchstab para indicadores, o coeficiente -3 de cada log para cinco fatores, e exemplos finitos da família. Estes testes não certificam o crivo, PNT ou os teoremas assintóticos.

O relatório enumera produtos distintos da construção no bloco N<=n<2N, usando o corte R=floor(n^(197/200)) (delta=0.01). Após a primeira execução revisamos o diagnóstico: agora só contabiliza massa negativa quando o maior par e o menor triplo satisfazem exatamente as desigualdades de corte, comparando potências inteiras. V pode ser tomado floor(n^0.01) nestes exemplos (todos os fatores são maiores). Os limites iniciais de busca por quatro primos são calculados em ponto flutuante; a primalidade e o corte de pares/triplos são inteiros exatos. O kernel ilustrativo w(v)=30v²(1-v)², de integral 1, não tem o grau elevado escolhido na Etapa 15. Os logs e a massa ponderada são flutuantes. Sem verificação certificada do erro numérico.

| N | produtos distintos da família | satisfazem corte negativo | desses, no 80% central | massa negativa / (3N²) | maior massa/H numa janela |
|---:|---:|---:|---:|---:|---:|
|65536|1810|1810|1467|0.00000991205325|0.00119671710|
|262144|59337|58715|46981|0.00002197573724|0.00067646421|
|1048576|944580|943398|755398|0.00002451691692|0.00032283869|

A maior faixa macroscópica alcança 4N²=4.398.046.511.104. Foi feita uma enumeração por fatores primos, NÃO um crivo integral de todos os inteiros ou todas as janelas até esse limite. Estes dados ilustram somente a pequena subfamília construída, não um limite superior de todos os cinco fatores. O valor máximo observado não fornece uma constante assintótica efetiva. Hash Git local do código final efetivamente executado: 30af1f85f623377a2d63b9ae35061f78ab6158e5.

Sem alteração da prova formal upstream, merge, PR upstream ou gasto externo. Provas em texto, não formalizadas em Lean nem revisadas por terceiros. Nenhuma prova de Legendre ou afirmação de originalidade estabelecida.
