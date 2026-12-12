# Etapa 88 — Fronteira ótima de sinal por Catalan e concentração da massa excedente

12/12/2026. HEAD de partida confirmado 82c0cb693254e1aa4bbffe0cdc1bd829614e2fb4. Lidas integralmente 50, 51, 84–87. Main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Generalizamos o resultado local de 86–87 a todo setor par de pelo menos seis fatores. O novo sinal controlado depende da paridade de m, não apenas de 2m. Não usa RH ou 65/77; o resultado aritmético reutiliza o crivo da etapa 84.

## 1. Identidade central e fronteira ótima

Conserve A(t)=sum_{d|t} lambda(d)(log t-2log d)_+ para t livre de quadrados, 2m primos distintos, m>=3. No modelo de pesos positivos ordenados a=a_1<=...<=a_{2m}, T=sum a_i, defina

    K=m(2m-1)/(m-1), rho_*=2/K,
    C=binom(2m-2,m-1)/m (Catalan), B=binom(2m,m)/2=(2m-1)C,
    sigma=(-1)^(m-1), O=(-sigma A)_+,
    e_i=a_i-a, E=T-2ma, R=E-e_{2m}, Delta=T-Ka.

O é a parte NEGATIVA para m ímpar, a POSITIVA para m par. Quando T<=2(m+1)a, todo subconjunto de tamanho >=m+1 tem soma >=T/2, e por complementação todo subconjunto de tamanho <=m-1 tem soma <=T/2. As igualdades não causam erro pois a parte positiva vale zero. Logo

    A=sigma(CT-M), M=sum_{|S|=m}(T-2sum_{i in S}a_i)_+.            (1)

De fato a soma para k<m é T sum_{k<m}(-1)^k binom(2m,k)(1-k/m), pois cada índice aparece em binom(2m-1,k-1) subconjuntos. Usando sum_{k<=j}(-1)^k binom(N,k)=(-1)^j binom(N-1,j), o coeficiente é sigma[binom(2m-1,m-1)-2binom(2m-2,m-2)]=sigma C. O termo central tem sinal -sigma.

Por complementação entre subconjuntos centrais, M=B E_S|E-2X|, com S uniforme de tamanho m, X=sum_{i in S}e_i; Y=E-X. Da desigualdade min(X,Y)>=XY/E (E>0) e da probabilidade m/(2m-1) de separar um par de índices distintos,

    E_S XY = m/(2(2m-1)) (E²-sum e_i²)
             >= m/(2(2m-1)) E R,

pois sum e_i²<=e_{2m} E. Portanto M<=B E-m C R. Para E=0 vale diretamente M=R=0. De (1), no regime equilibrado,

    O <= C[(2m-2)Delta - m R]_+.                             (2)

Como K<2(m+1) para m>=3, obtemos sem hipótese adicional

    O>0 => T>Ka, ou p_1^[m(2m-1)] < t^(m-1).                 (3)

A fronteira é ótima no modelo de pesos: escolha 2m-1 pesos iguais a a e o último a+m a/(m-1)+h, com 0<h<=a/m. Então T=Ka+h, R=0, M=B E, e O=(2m-2)C h. A continuidade e o teorema dos números primos permitem aproximar cada configuração de pesos relativos por logs de primos distintos escolhidos em intervalos [Y^u,2Y^u] para u>0 fixo e Y suficientemente grande. Assim o limiar rho_* é afiado como restrição UNIVERSAL do sinal, não como estimativa de massa em toda janela. Em m=3 recuperamos 4/15; em m=4, O é POSITIVO e rho_*=3/14; em m=5, O é NEGATIVO e rho_*=8/45. Não se afirma sinal universal fora da região.

## 2. Identidade exata junto à fronteira e margem de crivo

Suponha O>0 e 0<Delta<=a/m. Este regime está dentro de T<=2(m+1)a, pois K+1/m<2(m+1) para m>=3. Por (2), R<2(m-1)Delta/m. Em particular 2R<4(m-1)a/m²<=a para m>=3, enquanto E=m a/(m-1)+Delta>a. Logo e_{2m}=E-R>=R. Para toda partição central, o lado oposto ao maior excedente tem massa <=R, e é precisamente o menor lado (empate permitido). Cada outro índice fica nesse lado com probabilidade m/(2m-1). Consequentemente E_S min(X,Y)=mR/(2m-1), M=B E-2m C R e

    O=2m C[(m-1)Delta/m - R] >0.                            (4)

Assim todos os 2m-1 fatores exceto o maior concentram seus excedentes numa soma R<(m-1)Delta/m; não é apenas uma condição sobre o menor fator.

Escolha h=p_1 prod U, com U qualquer subconjunto de m-1 dos 2m-2 primos intermediários (exclua o maior). Há exatamente binom(2m-2,m-1)=m C escolhas. Escreva a=log p_1 e V=log h-ma, então 0<=V<=R e, por (4),

    O<=2m C[(m-1)Delta/m - V]_+.

Além disso log h<=ma+R, e

    T/2-log h-a/2 >= a/[2(m-1)] + Delta/2-R
                    > a/[2(m-1)] - (m-2)Delta/(2m) >0,

pela hipótese Delta<=a/m. Logo h sqrt(p_1)<sqrt(t). O complemento t/h é livre de primos <=p_1. Esta família de m fatores (e não m-1 como na etapa 85) é válida justamente na região de concentração. Para m=3 a restrição 87 é recuperada perto da fronteira, mas o presente argumento não pretende estender a faixa inteira de validade daquela etapa.

## 3. Majorante pontual por setor e decaimento de ordem m+1

Conserve X=n², H=2n+1, B_n=2log(n+1), W(t)=30v²(1-v)² com v=(t-X)/H na janela e zero fora. Defina O_{2m}(n,z;Q) como a soma de W(t)O(t) na janela, t livre de quadrados com 2m fatores, P^-(t)>z, (t,Q)=1. Fixe m>=3 e

    2/(K+1/m) < rho < rho_*, z=n^rho.

Para n suficientemente grande B_n<=(K+1/m)log z, de modo que cada termo O>0 satisfaz as hipóteses da seção 2. Defina D_n(p)=(m-1)(B_n-K log p)/m. Somando a desigualdade de (4) sobre todas as m C escolhas de h, dividindo pela multiplicidade e relaxando somente somas NÃO NEGATIVAS, obtemos

    O_{2m} <= 2 sum_{h} (D_n(p)-(log h-m log p))_+
                          sum_{v:P^-(v)>p} W(hv),               (5)

onde h livre de quadrados com m primos, p=P^-(h)>z, h sqrt(p)<=n+1, p<=exp(B_n/K). Pode-se descartar o filtro Q. A etapa 84 prova a forma de Selberg com D=floor(p^alpha), 0<alpha<1/4, dando H/(h G(D))+O(p^(2alpha)), G(D)=log D+O(1), para a soma ponderada dos cofatores. O peso em (5) é <=D_n(p)_+=O_{m,rho}(log p) nessa região. Para P<=p<2P há no máximo (n+1)/sqrt(P) inteiros h, cada qual determina p unicamente. O erro agregado relativo é O_{m,rho,alpha}(z^(2alpha-1/2) log(2z)), que tende a zero. Assim

    O_{2m}/H <= 2[1/alpha+O_alpha(1/log z)]
        sum_h (D_n(p)-(log h-m log p))_+/(h log p)
        + O_{m,rho,alpha}(z^(2alpha-1/2) log(2z)).              (6)

No termo principal podemos retirar h sqrt(p)<=n+1. Denote u=log p/log n, v_i=log q_i/log n (m-1 outros primos em ordem). As coordenadas estão num compacto positivo graças ao suporte do peso. A equação (1.4) de Selberg 1949, por soma parcial, dá convergência fraca de sum 1/p delta_{log p/log n} para du/u em compactos positivos. Produtos das medidas e fronteiras lineares de medida zero justificam o limite; o peso dividido por log p converge uniformemente no compacto, e log(n+1)/log n->1. Primeiro n->infinito para alpha fixo, depois alpha sobe a 1/4. Daí

    limsup sup_Q O_{2m}/H <= 8 integral
        [(2m-1)(rho_*-u)-sum_i(v_i-u)]_+ du/u² prod_i(dv_i/v_i),

sobre rho<=u<=rho_*, u<=v_1<=...<=v_{m-1}. Não se afirma uniformidade em rho variável ou m crescente. Para estimativa explícita, todos os denominadores são >=rho; ponha x_i=v_i-u, D=(2m-1)(rho_*-u). A integral de (D-sum x_i)_+ sobre x_i>=0 é D^m/m! por integração sucessiva (ou volumes de simplex), e a região ordenada tem 1/(m-1)! dessa integral. Integrando u obtemos

    limsup_{n->infinito} sup_Q O_{2m}(n,n^rho;Q)/H
        <= 8(2m-1)^m / [(m+1)! (m-1)!]
                       * ((rho_*-rho)/rho)^(m+1).              (7)

Em m=3 a constante é 125/6, a de 87, mas a faixa atual é mais estreita. Em m=4, rho=21/100 pertence à faixa, e (7) dá para a massa POSITIVA 19208/(720*49^5), inferior a 10^-7. Em m=5, rho=7/40 pertence à faixa, e (7) dá para a massa NEGATIVA 472392/(17280*63^6), inferior a 5*10^-10. As constantes são comparações de racionais, não quadratura experimental. A etapa 85 dava apenas uma cota absoluta de ordem (1/m-rho)^(m-1) junto à fronteira 1/m; aqui a fronteira do sinal oposto é estritamente menor e a ordem de decaimento é m+1. Para rho>=rho_* a massa oposta tem limsup zero por monotonicidade em z e (7). Para rho>rho_* ela é identicamente zero para n grande por (3).

## 4. Fonte, testes e limites

Fonte primária consultada nesta rodada, conferida visualmente p.305, eqs. (1.1) e (1.4): A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), 305–313, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A forma de crivo específica e G(D) são derivadas na etapa 84. As identidades de Catalan, concentração e novo majorante são demonstradas aqui, não atribuídas a Selberg.

Executado o corpo run do código catalan_opposite_sector_test.js em V8 nesta rodada. Saída:
{"weightVectors":16480,"balanced":3007,"opposite":3039,"nearOpposite":1542,"sharp":1540,"centralTerms":8486378,"marginChecks":177346,"physicalVectors":300,"physicalBalanced":300,"physicalNearOpposite":183,"physicalMarginChecks":4974,"physicalDivisorTerms":67200}

Os vetores de pesos inteiros cobrem m=3,4,5,6, incluindo enumeração de todos os pesos ordenados em 1..6, amostras determinísticas e famílias afiadas. A soma A é calculada diretamente por todos os subconjuntos, M pelos centrais; os inteiros são exatos na escala utilizada. O teste físico cobre m=3,4,5 e 300 configurações de primos gerados por divisão de teste; ponto flutuante apenas escolhe candidatos ao último primo, não decide sinais. Produtos, razão exp(A), fronteiras e desigualdades físicas são comparados por BigInt. Os testes não são testes da distribuição de primos em janelas nem dos limites assintóticos; não houve execução Node separada ou Lean.

Decisão: generalizar a restrição de sinal por uma estimativa da massa de excedentes, não supor que o setor oito tenha o mesmo sinal de seis. O setor oito é NEGATIVO na região equilibrada (e o setor dez POSITIVO), de modo que não se pode simplesmente generalizar a supressão do sinal negativo de 86 a todos os setores. O resultado dá controle de ambos os tipos de sinal oposto perto de suas respectivas fronteiras, incluindo uma nova cota superior da contribuição positiva de oito fatores. Não há transporte da redução assinada de baixa rugosidade até essas faixas, melhoria dos quadrados próprios, prova de E_Q/H<2, revisão independente, originalidade científica ou limiar efetivo calculado. Legendre e RH continuam em aberto. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
