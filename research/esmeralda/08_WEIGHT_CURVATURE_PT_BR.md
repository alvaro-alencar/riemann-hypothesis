# Etapa 08 — Peso-alvo comum e curvatura arquimediana dos jatos

10/12/2026. Continuação da Etapa 07, a partir do commit d15dbca76c08050cb82a7b7f27925b9e06404d73. Análise matemática em texto e testes finitos independentes. Nenhuma nova certificação Lean, prova de Legendre ou reivindicação de originalidade. Todas as referências upstream estão fixadas em 0799eb736d828bc0009fa33d0c82c3e8db1fd56b.

## 1. Diagnóstico dos módulos geométricos

Lidos os enunciados e definições pertinentes:

- [JetExponent.lean:67–85](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Divisibility/JetExponent.lean#L67-L85): longRow(ev,tau) é D.a ou 0; a remoção de linhas é por lugares, não por comprimento variável. O termo partnerTerm usa a parte positiva da diferença de linhas longas e colunas baixas.
- [ChainValuation.lean:223–265](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Divisibility/ChainValuation.lean#L223-L265): a cota p-ádica da cadeia soma os expoentes dos levantamentos para uma mesma D.
- [LocalDivisibility.lean:513–522](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Divisibility/LocalDivisibility.lean#L513-L522): existe um submódulo de colength controlado com cota de gauge; o teorema não compara ordens de jatos distintas.
- [NormOfChain.lean:106–124](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Determinant/Chain/NormOfChain.lean#L106-L124): Theta e chainDeterminant, com torções parametrizadas, não ordens da linha longa.
- [SeesawIdentity.lean:675–681](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Seesaw/SeesawIdentity.lean#L675-L681): a identidade seesaw quantifica sobre torções e formas do SourceForm fixo, não fornece comparação entre espaços de pesos diferentes.

A seguir fixamos D como na Etapa 07, x=(n+1)^2, A=#aPlaces, B=#bPlaces, m=D.m, b=D.b, q,d parâmetros fixos. Denotamos por L uma nova ordem LONGA, independente de D.a=xb. Isso significa uma variante de diagramas sobre D, não substituir D.a e afirmar que a nova estrutura é admissível.

## 2. Lema de pesos: alvo comum, origens distintas

Em [Weights.lean:58–89](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/Weights.lean#L58-L89) a única dependência explícita de a no diagrama columnCount, com todos os demais dados fixos, é na coluna de altura 1 em aPlaces. Defina C_L(tau,1)=L 1_{tau em aPlaces} e C_L(tau,h)=D.columnCount(tau,h) para h != 1.

Com K_h=D.keptColumns(h), o diagrama ramificado tem

    C_Y,L(tau,h)=K_h+C_L(tau,h+1)-K_{h+1},  1<=h<rank(Y_m).

Como h+1>=2, ele NÃO depende de L. A última entrada também não depende de L. Pelo critério de interlaçamento, para N=rank(X_m),

    mu_X,L(p)=lastEntry+sum_{p<h<N} C_L(h),
    mu_Y(p)=mu_X,L(p+1)+K_{p+1},  0<=p<N-1.

Como 0<=K_{p+1}<=C_L(p+1), segue mu_X,L(p)>=mu_Y(p)>=mu_X,L(p+1). Para p=0 usa-se K_1=0 (D.k>1) e L>=0. O expoente de ramificação sum(mu_X,L)-sum(mu_Y) varia linearmente com L, com coeficiente 1 nos aPlaces, e é constante nos outros.

Referências: [weightX_eq:369](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/Weights.lean#L369), [weightY_eq_weightX_add:485](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/Weights.lean#L485-L510), [branchExponent_eq:616](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/Weights.lean#L616). O parâmetro do alvo em [LevelAndTwists:173](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Data/LevelAndTwists.lean#L173-L185) depende dos pesos deslocados e dos ranks, não explicitamente da linha longa. Assim há um candidato genuíno a alvo comum no nível dos pesos e parâmetros. Não foi construída uma família inteira de objetos automórficos com todas as hipóteses A/B/C.

**Obstrução à identificação das origens.** Em X_0, lastEntry=0 e D.one_lt_k; a representação algébrica local no a-place tem peso (L,0,...,0), a potência simétrica Sym^L(C^k). Se L != L', qualquer mapa linear GL_k(C)-equivariante entre esses dois pesos é zero: o elemento escalar 2I age por 2^L e 2^L', respectivamente. A mesma distinção de caracteres centrais vale no grupo compacto U(k), escolhendo um escalar de módulo 1 com potências distintas. Trata-se da representação local, não de uma afirmação de inexistência de qualquer mapa entre espaços automórficos globais.

A dimensão local é binom(L+k-1,k-1); a mudança da origem não é uma simples mudança de escala. O PoincareAt efetivamente depende dessa origem e de um funcional em seu WeylIndex ([PoincareMap.lean:150–154](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/PoincareMap.lean#L150-L154)).

Existe, entretanto, o mapa graduado equivariante Sym^L(V) tensor Sym^Delta(V) -> Sym^(L+Delta)(V), dado pela multiplicação no álgebra simétrica. Ele é sobrejetivo porque todo monômio de grau L+Delta pode ser fatorado em monômios desses graus. No modelo de tensores simétricos com norma herdada, é a projeção ortogonal do tensor na parte simétrica; sua norma de operador é <=1 nesse modelo. A avaliação em um covetor fixo é multiplicativa. A escolha de um fator fixo de grau positivo perde a equivariância plena pelo argumento do centro. Não há, nesta etapa, família de seções automórficas, compatibilidade de redes Weyl p-ádicas, controle de índices ou identidade seesaw graduada. Não extrapolar as propriedades do modelo de tensores para os objetos globais.

## 3. Lema quantitativo: curvatura fatorial exata

Em [AdmissibleData.lean:281](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/Reduction/Data/AdmissibleData.lean#L281) jetSize(L)=log(L!)+L log(M/Omega). Em [ArchimedeanSize:203](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ArchimedeanSize.lean#L203) chainSize=m[A jetSize(a)+k sum jetSize(weight)]. O termo de ramificação dependente de a no balanço é -A a log N ([ChainValuation:411–416](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Divisibility/ChainValuation.lean#L411-L416), [ArchimedeanSize:309–318](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ArchimedeanSize.lean#L309-L318)).

Tome z_-=n², z_+=(n+1)², z0=(z_-+z_+)/2, h=(z_+-z_-)/2, L_i=b z_i. Como b é múltiplo de q1 x1 e q é par e divide q1, b é par; todos os L_i são inteiros. Ponha l=L0 e t=bh, 0<t<l. Escreva D2 para a segunda diferença de passo h em z, ou passo t em L.

A identidade exata é

    D2 log(L!) = sum_{i=1}^t log((l+i)/(l-t+i)).

A função g(s)=log((l+s)/(l-t+s)) é decrescente em [0,t]. As somas de Riemann à esquerda e à direita diferem por g(0)-g(t)=log(l²/(l²-t²)). Integrando g, resulta

    b J - log(l²/(l²-t²)) <= D2 log(L!) <= b J,

onde J=z_- log z_- -2z0 log z0 + z_+ log z_+ é precisamente a massa triangular da Etapa 07. Isso ocorre porque a integral é a segunda diferença de L log L-L, e os termos lineares em L, inclusive log b, cancelam. Em particular J=h²/z0+O(h^4/z0^3)->1 e o erro é O(1/x), sem uma hipótese probabilística.

Como os termos proporcionais a L são afins, a mesma cota vale para D2 jetSize(L), e D2(A L log N)=0. Normalizando por m b B,

    D2[m A jetSize(bz) - A bz log N]/(m b B)
       = (A/B) J + O((A/B)/(b x)).

O erro vai a zero uniformemente em D admissível, pois A/B<=log b<=x^(1/100) e b>=x1^100. Esta precisão vale para a expressão fatorial exata, não para a norma de uma cadeia de theta lifts.

## 4. Balanço local: a lacuna agora é uma curvatura geométrica

Use G_p(z) e U da Etapa 07, com q,d fixos. Defina o PROXY aritmético-arquimediano

    C(z)=m A jetSize(bz) - A bz log N -2 sum_{p<x1} G_p(z) log p.

Termos da parte baixa independentes de z, ou perdas fixas, podem ser somados sem afetar a segunda diferença. No ponto z=x a expressão corresponde às parcelas variáveis da comparação original. Para z!=x, é uma função auxiliar, não o log de um determinante comprovadamente realizável.

Pela Etapa 07, condicional a GRH,

    2 D2[sum G_p(z) log p]/(m b B) = U + (A/B-1/phi(q)) J + o(1).

Subtraindo o lema fatorial,

    D2 C/(m b B) = J/phi(q) - U + o(1).

A parte distante e o maior termo geométrico escalar cancelam. A curvatura residual mede o déficit de massa local, não uma nova cota para esse déficit. Sem primo no intervalo aberto, U=o(1) pelo orçamento de potências próprias. Então D2 C/(m b B)->1/phi(q) ao longo de qualquer sequência de janelas vazias.

Um alvo suficiente, e agora inteiramente expresso no balanço dos jatos, seria para algum eta>0 fixo,

    D2 C/(m b B) <= (1-eta) J/phi(q)

para todo n suficientemente grande (ou com erro adicional o(1)). Daria U>=eta/phi(q)-o(1), incompatível com ausência de primos. Isso é mais forte que Legendre para uma classe e torção fixas. A desigualdade NÃO foi provada; é uma condição suficiente que reformula o gargalo da Etapa 07.

Os enunciados atuais A/B/C e star_inequality controlam uma ordem específica. Os limites pontuais superiores de três expressões não dão limite superior para sua segunda diferença; o termo central tem coeficiente -2. Mesmo um alvo comum não resolve por si só esse problema. Uma desigualdade genuinamente correlacionada entre três pesos, com norma, lattice e índice controlados na escala m b B, ainda não existe no material examinado. Não se identificou um mecanismo novo que prove essa cota.

## 5. Experimento e decisão

    python research/esmeralda/weight_curvature_test.py

Executado localmente com Python 3.13.5: 6/6 testes aprovados (0.002 s). Aritmética exata para diagramas, caracteres escalares inteiros, multiplicação e avaliação polinomiais e identidade algébrica do balanço. A desigualdade fatorial foi comparada em ponto flutuante em 15 configurações pequenas; também se testou sua normalização. Não são parâmetros admissíveis de Alpöge, nem provas formais ou testes de GRH. Hash Git do código efetivamente executado: 9442c95b34b421971244721293856f3f548124c3.

**Decisão:** não alterar a prova original e não continuar apenas substituindo uma desigualdade pontual por outra. A próxima tentativa de geometria deve primeiro investigar a possibilidade de uma multiplicação graduada de fontes com nível fixo e avaliação Poincare compatível, ou demonstrar que a construção existente de seesaw não a preserva. Critério de sucesso: obter uma relação efetiva ENTRE as três ordens e controlar a curvatura dos erros, não apenas três cotas independentes. Se não houver relação, considerar encerrar esta linha específica e voltar ao problema aritmético (Selberg/Goldston/Bazzanella) com um alvo quantitativo não redundante.

Nenhum manuscrito privado publicado, PR upstream, merge, alteração de main ou gasto. Lean/Lake/Elan indisponíveis no ambiente local; auditoria formal independente permanece pendente. Os resultados novos são lemas elementares de estrutura e cálculo, sem demonstração de novidade na literatura.
