# Etapa 55 — Obstrução exata local por fibras de valorações

11/12/2026. Base ece566bcff281a67ff6a9ca171c80620469145ce. Lidas Etapas 52–54, 48, 37 e 36. Mudança: não melhorar outra cardinalidade excepcional. Perguntamos se mesmo medidas centradas EXATAS, simultâneas em todos os módulos formados por primos pequenos, conseguem distinguir a massa dos primos. Obtemos um contramodelo local de pesos não negativos, com ótimo exato de perturbação numa classe especificada. Não é uma janela real sem primos, uma prova de Legendre/RH nem uma alegação de prioridade.

## 1. Lema finito incondicional

Fixe n>=2, H=2n+1, X=n², W(t)=w((t-X)/H), w(v)=30v²(1-v)² no suporte [0,1], zero fora, A(t)=sum_{d|t,d²<t} lambda(d)log(t/d²). Tome 1<=z<X. Escreva

    S=sum_{p primo} W(p)log p,
    F_z=sum_{t squarefree,P^-(t)>z} W(t) A(t),
    P=sum_{t squarefree,P^-(t)>z,lambda(t)=1} W(t) max(A(t),0),
    N_-=sum_{t squarefree,P^-(t)>z,lambda(t)=1} W(t) max(-A(t),0).

A identidade da projeção ímpar (Etapa 35) dá F_z=S+P-N_-. Todos os primos da janela excedem z. Se P>0, defina b_n(t)=0 nos primos da janela; b_n(t)=1+S/P nos livres de quadrados rugosos de paridade par com A(t)>0 e W(t)>0; b_n(t)=1 no restante. Se S=0, basta a sequência constante 1 na janela, mesmo quando P=0. Fora da janela podemos definir b_n=1. O peso é não negativo. Ele é escolhido usando a massa REAL dos primos, portanto não é um algoritmo de prova ou de previsão de primos.

Para toda função real ou complexa g do vetor (v_p(t))_{p<=z}, valem simultaneamente, EXATAMENTE,

    sum_t (b_n(t)-1) W(t) A(t) g((v_p(t))_{p<=z}) = 0,
    sum_t (b_n(t)-1) mu²(t) W(t) A(t) g((v_p(t))_{p<=z}) = 0.

Prova: as únicas alterações estão na fibra em que TODAS as valorações são zero, e apenas em livres de quadrados. Nessa fibra a contribuição retirada é S e a contribuição adicionada é (S/P)P=S; multiplicar pela constante g(0) não muda a igualdade. A outra fibra não é alterada. Logo preservamos não apenas F_z, mas A_Q, F_Q para TODOS os Q cujos fatores primos são <=z, sem limite no tamanho ou na multiplicidade de fatores de Q. Também preservamos todos os testes de divisibilidade por inteiros z-rugosos no sentido de ter todos os primos <=z (mais precisamente z-suaves), e qualquer função de suas valorações; não preservamos classes de resíduos reduzidas individuais. O enunciado não é sobre distribuições em progressões arbitrárias.

As somas C_Q corrigidas da Etapa 40 também são preservadas, pois C=A nos livres de quadrados. As contribuições R_Q dos quadrados próprios da Etapa 35 são preservadas EXATAMENTE ao aplicar b_n ao inteiro físico t: R(t)=sum_{a²|t,a>=2} Lambda(t/a²) tem suporte não livre de quadrados. Não se alega que a convolução de Lambda reponderada no cofator seja preservada. O peso b_n não comuta com o dobramento e não satisfaz a multiplicatividade da sequência original. A projeção par de A aumenta de S, enquanto a projeção ímpar de A diminui de S. Isso é um contramodelo de informação linear selecionada, não uma nova função de Liouville.

## 2. Ótimo exato e limiar na janela de pouca massa de primos

Na classe em que só retiramos todos os primos, só permitimos A>0 nos doadores rugosos de paridade par, e deixamos todos os outros pesos 1, o menor máximo de excesso nos doadores é S/P. Com efeito, se 0<=b_n(t)-1<=u nos doadores, a soma adicionada é <=uP; preservar o teste g=1 exige u>=S/P. A construção uniforme atinge a igualdade. Se P=0<S, não existe tal modelo nessa classe. Este ótimo não se refere à classe mais ampla em que é possível diminuir pesos de coeficientes negativos.

Fixe 0<eta<1/4. Pela Etapa 48, escolha K e c=1/[40(4K+6)] fixos de forma que o limite superior de |F_{n^c}/H-2| seja menor que eta/2. Para n suficientemente grande temos F_z/H>=2-eta. Em QUALQUER janela em que S/H<=1+eta,

    P/H >= (F_z-S)/H >= 1-2eta,
    0<=b_n(t)<=1+(1+eta)/(1-2eta)=2+3eta/(1-2eta).

Em particular se S/H<=1-delta para delta>=eta, basta um teto 2 (pois S<=F_z/2). Numa eventual janela sem primos a condição é trivial e não se infere sua existência. O ponto é que o modelo funciona justamente no regime de massa pequena. Não é necessário supor que a sequência de janelas é típica para esta implicação local.

Pela Etapa 54, para N<=n<2N, fora de O_epsilon(N^(1/2+epsilon)) bases, S/H=1+O((loglog N)^-2); as potências próprias na janela pesam O(log N loglog N), pois não entram potências pares e há no máximo uma base para cada expoente ímpar>=3. Logo a hipótese S/H<=1+eta vale em quase todas as janelas, incondicionalmente em relação a RH. Sob RH vale fora do conjunto polilogarítmico da Etapa 54. Estas consequências ASSUMEM as estimativas em texto das Etapas 48 e 54, que ainda requerem revisão independente. O lema finito em si não depende delas. Dado qualquer epsilon>0, escolhe-se eta pequeno o bastante para limitar o teto por 2+epsilon, antes de escolher c. Como as janelas têm interiores disjuntos, pode-se colar os b_n em uma sequência global limitada, zero nos primos das janelas escolhidas, preservando as identidades exatas simultaneamente em cada uma delas. Não há a alegação de que todas as janelas sejam escolhidas, ou que o modelo satisfaça outras relações aritméticas.

## 3. Um dado que NÃO é preservado: escala da soma sem logaritmo

Seja A0(t)=sum_{d|t,d²<t}lambda(d), como na Etapa 37. Para t livre de quadrados composto de paridade par, A0(t)=0: a complementação dos divisores tem o mesmo sinal, e a soma total dos sinais é zero. Nos primos A0=1. Assim, exatamente,

    sum_t (b_n(t)-1) W(t) A0(t) g((v_p(t))_{p<=z})
      = -g(0) sum_p W(p).

Pelo teorema 2 de Montgomery–Vaughan, #primos na janela<=2H/log H, e sup W=15/8. O erro é O(|g(0)| H/log n). Se S/H=1+o(1), então sum_p W(p)=(1+o(1)) H/(2log n), pois log p=2log n+O(1/n). Portanto esse dado detecta NOSSO modelo à escala H/log n, e não à escala H. A estimativa o(H) da Etapa 37 para A0 em módulos fixos não detecta a perturbação. Isto não prova que uma estimativa mais fina de A0 baste para excluir outros modelos; ela deve ainda controlar os compostos ímpares (que podem ter A0 não nulo). Também não se afirma que os testes A0 em classes reduzidas tenham preservação exata: neles a diferença vem somente dos primos retirados na classe.

O ganho lógico em relação às Etapas 52–53 é retirar completamente a tolerância dos testes centrados selecionados. Não é preciso aceitar fator 2 na constante do erro, pois preservamos os valores físicos exatamente, inclusive o setor não livre de quadrados e todos os pesos de crivo que dependam apenas das valorações pequenas. A obstrução permanece mesmo se esses testes forem conhecidos com precisão infinita. É insuficiente repetir otimizações de precisão nessa classe de dados para discriminar o modelo. A próxima direção é testar A0 à escala de contagem e/ou informação conjunta com o cofator longo que não seja constante na fibra rugosa. Nenhuma cota superior nova para o E real foi obtida.

## 4. Fontes e execução

Contexto clássico: A. Granville, Sieving intervals and Siegel zeros, DOI 10.4064/aa201002-25-6, p.2, https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf (página visualizada nesta rodada; exemplos de Iwaniec/Selberg). H. L. Montgomery e R. C. Vaughan, The large sieve, Mathematika 20 (1973), 119–134, teorema 2, p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (página visualizada). A construção por fibras, sua igualdade exata e o ótimo acima são deduzidos aqui, não atribuídos aos artigos.

O corpo de run de local_valuation_fibre_test.js foi efetivamente executado em V8. Relatório: {"windows":121,"cases":605,"feasible":605,"infeasible":0,"signatures":35992,"moduli":15488,"parity":40105,"folds":329120,"optimal":605,"realFeasible":605,"realMin":1.533320737856244,"realMax":5.25078197686396}. O código publicado é a representação textual da mesma função. Usa crivo de menores fatores até 513², corte exato d²<t, peso aditivo inteiro em cada primo em lugar de log p para testes BigInt, e kernel inteiro proporcional a W (fator comum 30/H^4). Compara todas as fibras presentes e vários módulos suaves, prova por teste que a remoção de primos altera A0 pelo número ponderado correspondente, e verifica que R não é tocado. O teste de mínimo usa um numerador inteiro menor com o mesmo denominador; o ótimo real é provado no texto. Também calcula, separadamente, o teto com logaritmos reais em ponto flutuante para cinco cortes ilustrativos por janela. Os valores finitos NÃO certificam a faixa assintótica, a aproximação de S ou F_z, nem as estimativas anteriores. Não se alega execução Node separada ou Lean.

Limites: nenhuma cota para E_Q/H abaixo de 2, nenhuma eliminação de exceções reais, nenhuma prova de que RH implique ou não Legendre. O contramodelo não satisfaz necessariamente as identidades de convolução da sequência reponderada, nem dados finos de resíduos/cofatores. Revisão independente, prioridade científica, limiar efetivo e formalização Lean pendentes. Sem merge, PR, build remoto ou gasto externo solicitado; commit [skip ci].
